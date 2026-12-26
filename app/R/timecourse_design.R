# Design preflight uses the quantitative matrix only to check its two axes.

timecourse_metadata_fields <- c(
  "SampleID", "Time", "TimeUnit", "Stage", "StageOrder", "Condition", "Subject", "Batch",
  "BiologicalReplicate", "ObservationID", "RunID", "TechnicalReplicate", "Fraction",
  "Include", "ExclusionReason"
)

timecourse_metadata_template <- function(data) {
  ids <- colnames(data$quantity)
  if (!length(ids) || any(timecourse_blank(ids)) || anyDuplicated(ids)) {
    stop("Cannot create a template without unique imported SampleIDs.", call. = FALSE)
  }
  template <- as.data.frame(
    setNames(rep(list(rep(NA_character_, length(ids))), length(timecourse_metadata_fields)),
             timecourse_metadata_fields), stringsAsFactors = FALSE
  )
  template$SampleID <- ids
  template$Include <- rep(TRUE, length(ids))
  template
}

read_timecourse_metadata <- function(file) {
  extension <- tolower(tools::file_ext(file))
  if (!extension %in% c("csv", "tsv")) stop("Select a UTF-8 .csv or .tsv metadata file.", call. = FALSE)
  # Consume an optional byte-order mark before parsing quoted column names.
  input <- base::file(file, open = "rb")
  on.exit(close(input))
  if (!identical(readBin(input, "raw", n = 3L), as.raw(c(239, 187, 191)))) seek(input, where = 0)
  contents <- textConnection(readLines(input, encoding = "UTF-8"), encoding = "UTF-8")
  on.exit(close(contents), add = TRUE)
  utils::read.table(
    contents, header = TRUE, sep = if (extension == "csv") "," else "\t", quote = "\"",
    colClasses = "character", check.names = FALSE, na.strings = "", comment.char = "",
    strip.white = FALSE, fill = FALSE, encoding = "UTF-8", row.names = NULL
  )
}

timecourse_blank <- function(x) is.na(x) | !nzchar(trimws(x))

timecourse_duplicate_values <- function(x) unique(x[duplicated(x) & !timecourse_blank(x)])

timecourse_numeric <- function(x) {
  # Accept an explicit decimal syntax independent of the Windows locale.
  valid <- !timecourse_blank(x) & grepl("^[+-]?([0-9]+(\\.[0-9]*)?|\\.[0-9]+)([eE][+-]?[0-9]+)?$", x)
  value <- rep(NA_real_, length(x))
  value[valid] <- as.numeric(x[valid])
  value
}

timecourse_indicator <- function(level_index, level_names) {
  matrix(as.numeric(outer(level_index, seq_along(level_names), `==`)),
         nrow = length(level_index), dimnames = list(NULL, level_names))
}

timecourse_structural_targets <- function(observations, cells, axis, baseline, conditions,
                                          reference, repeated, subject_support, adjust_batch) {
  # Keep empty cell columns so that missing cells cannot redefine a target.
  cell_index <- match(observations$CellID, cells$CellID)
  cell_columns <- timecourse_indicator(cell_index, cells$CellID)
  if (repeated) {
    subject_index <- match(observations$Subject, subject_support$Subject)
    subject_columns <- timecourse_indicator(subject_index, paste0("Subject", seq_len(nrow(subject_support))))
    nonbaseline <- cells$AxisID != baseline
    model <- cbind(subject_columns, cell_columns[, nonbaseline, drop = FALSE])
  } else {
    model <- cell_columns
  }
  batches <- character()
  if (adjust_batch) {
    batches <- sort(unique(observations$Batch), method = "radix")
    batch_columns <- timecourse_indicator(
      match(observations$Batch, batches), paste0("Batch", seq_along(batches))
    )
    model <- cbind(model, batch_columns[, -1L, drop = FALSE])
  }
  rownames(model) <- observations$ObservationID
  # The row space determines estimability even when the design is rank deficient.
  row_space <- qr(t(model), tol = 1e-10)
  basis <- qr.Q(row_space)[, seq_len(row_space$rank), drop = FALSE]
  residual_df <- nrow(model) - row_space$rank
  axis_ids <- axis$AxisID
  cell_at <- function(condition, time) which(cells$Condition == condition & cells$AxisID == time)
  weights <- diag(nrow(cells))
  change <- function(condition, time, from = baseline) weights[cell_at(condition, time), ] -
    weights[cell_at(condition, from), ]
  entries <- list()
  target_weights <- list()
  add <- function(type, condition, other, time, from, contrast, model_forbidden = FALSE) {
    contrast <- as.matrix(contrast)
    used <- colSums(abs(contrast)) > 0
    coefficient <- matrix(0, nrow(contrast), ncol(model), dimnames = list(NULL, colnames(model)))
    mapped <- match(cells$CellID, colnames(model))
    keep <- !is.na(mapped)
    coefficient[, mapped[keep]] <- contrast[, keep, drop = FALSE]
    error <- coefficient - (coefficient %*% basis) %*% t(basis)
    estimable <- !model_forbidden && all(abs(error) <= 1e-9) &&
      qr(t(coefficient), tol = 1e-10)$rank == nrow(contrast)
    # Baseline support still matters when its coefficient is absorbed by Subject.
    relevant_conditions <- unique(cells$Condition[used])
    # Keep algebraic estimability separate from the replication requirement.
    support_reason <- if (model_forbidden) {
      "condition_level_absorbed_by_subject"
    } else if (any(cells$BiologicalN[used] == 0L)) {
      "missing_design_cell"
    } else if (!estimable) {
      "aliased_or_disconnected_target"
    } else if (residual_df <= 0L) {
      "no_residual_degrees_of_freedom"
    } else if (any(cells$BiologicalN[used] < 2L)) {
      "fewer_than_two_biological_units_in_target_cell"
    } else if (repeated && any(vapply(relevant_conditions, function(group) {
      sum(subject_support$Condition == group & subject_support$VisitN > 1L) < 3L
    }, logical(1)))) {
      "fewer_than_three_repeated_subjects_in_target_condition"
    } else {
      NA_character_
    }
    target_id <- sprintf("T%04d", length(entries) + 1L)
    entries[[target_id]] <<- data.frame(
      TargetID = target_id, Type = type, Condition = condition, ReferenceCondition = other,
      AxisID = time, ReferenceAxisID = from, BasisDF = nrow(contrast),
      StructuralEstimable = estimable, StructuralResidualDF = residual_df,
      Availability = if (!is.na(support_reason)) "Unsupported" else if (repeated) "DeferredLongitudinal" else "EligibleForStage2",
      Reason = support_reason, stringsAsFactors = FALSE
    )
    target_weights[[target_id]] <<- list(
      cell_weights = `colnames<-`(contrast, cells$CellID),
      design_weights = if (model_forbidden) NULL else coefficient
    )
  }
  for (condition in conditions) {
    other_times <- axis_ids[axis_ids != baseline]
    add("overall_time", condition, NA_character_, NA_character_, baseline,
        do.call(rbind, lapply(other_times, function(time) change(condition, time))))
    for (time in other_times) {
      add("baseline_contrast", condition, NA_character_, time, baseline,
          rbind(change(condition, time)))
    }
    for (j in seq.int(2L, length(axis_ids))) {
      time <- axis_ids[j]
      from <- axis_ids[j - 1L]
      add("adjacent_contrast", condition, NA_character_, time, from, rbind(change(condition, time, from)))
    }
  }
  interactions <- list()
  for (condition in conditions[conditions != reference]) {
    for (time in axis_ids) {
      add("condition_at_time", condition, reference, time, time,
          rbind(weights[cell_at(condition, time), ] - weights[cell_at(reference, time), ]), repeated)
      if (time == baseline) next
      did <- rbind(change(condition, time) - change(reference, time))
      add("difference_in_differences", condition, reference, time, baseline, did)
      interactions[[length(interactions) + 1L]] <- did
    }
  }
  if (length(interactions)) {
    # The omnibus includes all condition-by-time interaction rows.
    add("overall_interaction", NA_character_, reference, NA_character_,
        baseline, do.call(rbind, interactions))
  }
  list(
    matrix = model, rank = row_space$rank, residual_df = residual_df,
    full_column_rank = row_space$rank == ncol(model),
    batch_levels = batches, batch_reference = if (length(batches)) batches[1L] else NA_character_,
    targets = do.call(rbind, unname(entries)), target_weights = target_weights
  )
}

validate_timecourse_design <- function(data, study_metadata, spec = list()) {
  result <- list(
    schema_version = "1.0", valid = FALSE, ready_for_stage2 = FALSE,
    inference_implemented = FALSE, spec = spec, aligned_metadata = NULL,
    analysis_ids = NULL, sample_to_observation = NULL, axis = NULL,
    conditions = NULL, subject_support = NULL, cells = NULL, observations = NULL,
    design = NULL, targets = NULL
  )
  issues <- list()
  issue <- function(code, field, message, action, ids = character(), severity = "error") {
    issues[[length(issues) + 1L]] <<- data.frame(
      Code = code, Severity = severity, Field = field, Message = message,
      Action = action, stringsAsFactors = FALSE, Keys = I(list(as.character(ids)))
    )
  }
  finish <- function() {
    result$issues <- if (length(issues)) do.call(rbind, issues) else data.frame(
      Code = character(), Severity = character(), Field = character(), Message = character(),
      Action = character(), Keys = I(list())
    )
    result$valid <- !any(result$issues$Severity == "error")
    result
  }
  has_error <- function() any(vapply(issues, function(x) x$Severity == "error", logical(1)))
  valid_keys <- function(x) is.character(x) && length(x) > 0L &&
    !any(timecourse_blank(x)) && !anyDuplicated(x)
  check_keys <- function(keys, expected, field) {
    if (!valid_keys(keys)) {
      duplicates <- if (is.character(keys)) timecourse_duplicate_values(keys) else character()
      blanks <- if (is.character(keys)) which(timecourse_blank(keys)) else integer()
      detail <- if (length(blanks)) paste("Blank rows:", paste(blanks, collapse = ", ")) else ""
      issue("invalid_key", field, paste("Keys must be nonblank, unique text values.", detail),
            "Correct blank or repeated keys in this source.", duplicates)
      return(invisible(NULL))
    }
    missing <- setdiff(expected, keys)
    extra <- setdiff(keys, expected)
    if (length(missing)) issue("missing_keys", field, "Expected keys are missing.", "Restore these exact keys.", missing)
    if (length(extra)) issue("unexpected_keys", field, "Keys are absent from the matrix axis.", "Correct these keys using the importer template.", extra)
  }

  y <- if (is.list(data)) data$quantity else NULL
  if (!is.matrix(y) || !is.numeric(y) || !all(dim(y) > 0L) ||
      !valid_keys(colnames(y)) || !valid_keys(rownames(y))) {
    issue("invalid_quantity", "quantity", "Expected a numeric nonempty matrix with unique SampleID and AnalysisID axes.",
          "Reload or repair the quantitative importer object.")
    return(finish())
  }
  ids <- colnames(y)
  result$analysis_ids <- rownames(y)
  if (!is.null(data$samples)) check_keys(data$samples, ids, "data$samples")
  if (!is.null(data$sample_metadata)) {
    original_keys <- if (is.data.frame(data$sample_metadata)) data$sample_metadata[["original_name"]] else NULL
    check_keys(original_keys, ids, "original_name")
  }
  feature_keys <- if (is.data.frame(data$meta)) data$meta[["AnalysisID"]] else NULL
  check_keys(feature_keys, rownames(y), "AnalysisID")
  if (!is.data.frame(study_metadata) || !valid_keys(names(study_metadata))) {
    issue("invalid_metadata", "metadata", "Metadata must have unique nonblank column names.",
          "Use the exported metadata template or correct the column names.")
    return(finish())
  }
  if (!is.list(spec) || (length(spec) && !valid_keys(names(spec)))) {
    issue("invalid_spec", "spec", "Design options must be a uniquely named list.", "Use the documented design options.")
    return(finish())
  }
  defaults <- list(axis = "time", design = "independent", reference_condition = NULL, baseline = NULL,
                   time_unit = NULL, single_condition = NULL, column_map = NULL,
                   aggregate_technical = FALSE, technical_confirmed = FALSE, adjust_batch = TRUE,
                   upstream_normalization = "Unknown")
  accepts <- function(x, choices = NULL) {
    is.character(x) && length(x) == 1L && !timecourse_blank(x) &&
      (is.null(choices) || x %in% choices)
  }
  unknown <- setdiff(names(spec), names(defaults))
  if (length(unknown)) issue("unknown_option", "spec", "Unrecognized design option.", "Correct the option name.", unknown)
  options <- utils::modifyList(defaults, spec, keep.null = TRUE)
  result$spec <- options
  result$spec$additional_normalization <- "None"
  result$spec$source_zero_mode <- if (is.null(data$missingness_mode)) "source_defined" else data$missingness_mode
  if (!accepts(options$axis, c("time", "stage"))) issue("unsupported_axis", "axis", "A time or stage axis is required.", "Choose time or stage.")
  if (!accepts(options$design, c("independent", "repeated"))) issue("unsupported_design", "design", "Only independent and parallel repeated designs are recognized.", "Review the actual study design. Crossover needs a separate model.")
  for (f in c("aggregate_technical", "technical_confirmed", "adjust_batch")) {
    value <- options[[f]]
    if (!is.logical(value) || length(value) != 1L || is.na(value)) {
      issue("invalid_option", f, "A single logical option is required.", "Set this option explicitly to TRUE or FALSE.")
    }
  }
  if (!accepts(options$upstream_normalization, c("Normalized", "Not normalized", "Unknown"))) {
    issue("invalid_normalization_state", "upstream_normalization", "Upstream normalization state is invalid.",
          "Choose Normalized, Not normalized, or Unknown.")
  }
  for (f in c("time_unit", "single_condition", "reference_condition")) {
    if (!is.null(options[[f]]) && !accepts(options[[f]])) {
      issue("invalid_option", f, "A single nonblank text value is required.", "Specify one exact value.")
    }
  }
  map <- setNames(timecourse_metadata_fields, timecourse_metadata_fields)
  mapping <- options$column_map
  if (!is.null(mapping)) {
    if (!is.character(mapping) || !valid_keys(names(mapping)) || !valid_keys(mapping) ||
        !all(names(mapping) %in% names(map)) || !all(mapping %in% names(study_metadata))) {
      issue("invalid_column_map", "column_map", "Column map must link distinct known fields to existing columns.",
            "Provide a named character vector, for example c(SampleID = 'Sample Key').")
    } else {
      map[names(mapping)] <- mapping
    }
  }
  mapped <- map[map %in% names(study_metadata)]
  result$spec$resolved_columns <- mapped
  if (anyDuplicated(mapped)) {
    issue("duplicate_column_mapping", "column_map", "An input column cannot define multiple contract fields.",
          "Resolve the collision between canonical names and mapped columns.", timecourse_duplicate_values(mapped))
  }
  if (!map[["SampleID"]] %in% names(study_metadata) ||
      !is.character(study_metadata[[map[["SampleID"]]]])) {
    issue("text_sample_key_required", "SampleID", "SampleID must be a text column to preserve exact keys.",
          "Use the UTF-8 text reader and map the exact imported SampleID column.")
  }
  if (has_error()) return(finish())
  check_keys(study_metadata[[map[["SampleID"]]]], ids, "SampleID")
  if (has_error()) return(finish())
  index <- match(ids, study_metadata[[map[["SampleID"]]]])
  meta <- data.frame(SampleID = ids, StudyRow = index, MatrixColumn = seq_along(ids), stringsAsFactors = FALSE)
  text_id_fields <- c("Condition", "Stage", "Subject", "Batch", "BiologicalReplicate",
                      "ObservationID", "RunID", "TechnicalReplicate", "Fraction")
  for (f in setdiff(names(map), "SampleID")) {
    value <- if (map[[f]] %in% names(study_metadata)) study_metadata[[map[[f]]]][index] else rep(NA_character_, length(ids))
    if (!is.atomic(value) || !is.null(dim(value)) ||
        (f %in% text_id_fields && !is.character(value) && !is.factor(value) && !all(is.na(value)))) {
      issue("text_field_required", f, "Identity and label fields require exact text values.",
            "Import the column as text to preserve its identifiers.")
      next
    }
    value <- as.character(value)
    value[timecourse_blank(value)] <- NA_character_
    meta[[f]] <- value
  }
  if (has_error()) return(finish())
  if (map[["Include"]] %in% names(study_metadata)) {
    include <- tolower(meta$Include)
    bad <- !include %in% c("true", "false")
    if (any(bad)) issue("invalid_inclusion", "Include", "Include must be TRUE or FALSE for every row.",
                        "Fill in each inclusion decision.", ids[bad])
    meta$Include <- include == "true"
  } else {
    meta$Include <- rep(TRUE, length(ids))
  }
  excluded <- which(!meta$Include)
  if (anyNA(meta$ExclusionReason[excluded])) issue("missing_exclusion_reason", "ExclusionReason",
    "Explicitly excluded samples require a reason.", "Enter an exclusion reason.", ids[excluded][is.na(meta$ExclusionReason[excluded])])
  result$aligned_metadata <- meta
  if (has_error()) return(finish())
  s <- meta[meta$Include, , drop = FALSE]
  if (!nrow(s)) {
    issue("empty_study", "Include", "No samples are included.", "Include samples for the intended design.")
    return(finish())
  }
  report_rows <- function(flag, code, field, message, action, severity = "error") {
    if (any(flag)) issue(code, field, message, action, s$SampleID[flag], severity)
  }
  if (all(is.na(s$Condition)) && !is.null(options$single_condition)) s$Condition <- options$single_condition
  if (!is.null(options$single_condition) && any(!is.na(s$Condition) & s$Condition != options$single_condition)) {
    report_rows(!is.na(s$Condition) & s$Condition != options$single_condition, "inconsistent_single_condition", "Condition",
      "Condition labels disagree with the declared single condition.", "Use the observed labels or correct the single-condition declaration.")
  }
  report_rows(is.na(s$Condition), "missing_condition", "Condition", "Included samples need a condition.",
              "Map Condition or explicitly declare a single condition.")
  report_rows(!is.na(s$Fraction), "fraction_input_not_supported", "Fraction", "Fraction-level inputs need upstream integration.",
              "Import already integrated biological observations.")
  s$AxisOrder <- timecourse_numeric(if (options$axis == "time") s$Time else s$StageOrder)
  if (options$axis == "time") {
    report_rows(!is.finite(s$AxisOrder), "invalid_time", "Time", "A finite numeric Time in one common unit is required.",
                "Enter numeric times using a decimal point and a shared time origin.")
    if (!is.null(options$time_unit)) {
      report_rows(!is.na(s$TimeUnit) & s$TimeUnit != options$time_unit, "mixed_time_units", "TimeUnit",
                  "Row units disagree with the declared common unit.", "Convert times explicitly before importing metadata.")
      s$TimeUnit[is.na(s$TimeUnit)] <- options$time_unit
    }
    report_rows(is.na(s$TimeUnit), "missing_time_unit", "TimeUnit", "TimeUnit is required.",
                "Specify one common unit in metadata or the study options.")
    if (length(unique(stats::na.omit(s$TimeUnit))) > 1L) issue("mixed_time_units", "TimeUnit",
      "Multiple time units were found.", "Convert times to a common unit before importing metadata.", s$SampleID)
  } else {
    report_rows(is.na(s$Stage) | !is.finite(s$AxisOrder) | s$AxisOrder != floor(s$AxisOrder),
                "invalid_stage", "StageOrder", "Stage requires a label and an explicit integer order.",
                "Assign one integer order per stage.")
    stage_map <- unique(s[, c("Stage", "AxisOrder")])
    if (anyDuplicated(stage_map$Stage) || anyDuplicated(stage_map$AxisOrder)) issue(
      "inconsistent_stage_order", "StageOrder", "Stage labels and orders must be one-to-one.",
      "Use the same stage order across all samples and conditions.",
      s$SampleID[s$Stage %in% stage_map$Stage[duplicated(stage_map$Stage)] |
                   s$AxisOrder %in% stage_map$AxisOrder[duplicated(stage_map$AxisOrder)]]
    )
  }
  if (has_error()) return(finish())
  order_values <- sort(unique(s$AxisOrder))
  axis <- data.frame(
    AxisID = sprintf("Axis%03d", seq_along(order_values)), AxisOrder = order_values,
    Time = if (options$axis == "time") order_values else NA_real_,
    TimeUnit = if (options$axis == "time") s$TimeUnit[1L] else NA_character_,
    Stage = if (options$axis == "stage") s$Stage[match(order_values, s$AxisOrder)] else NA_character_
  )
  result$axis <- axis
  if (nrow(axis) < 2L) {
    issue("insufficient_axis_levels", "axis", "At least two distinct axis values are required.", "Include multiple times or stages.")
    return(finish())
  }
  baseline <- if (is.null(options$baseline)) {
    axis$AxisID[1L]
  } else if (length(options$baseline) == 1L && is.atomic(options$baseline)) {
    if (options$axis == "time") axis$AxisID[match(timecourse_numeric(as.character(options$baseline)), axis$Time)]
    else axis$AxisID[match(as.character(options$baseline), axis$Stage)]
  } else NA_character_
  if (is.na(baseline)) issue("unknown_baseline", "baseline", "Baseline is absent from the included axis.",
                             "Choose an exact numeric Time or Stage label from the included data.")
  condition_order <- sort(unique(s$Condition), method = "radix")
  reference <- if (is.null(options$reference_condition)) {
    if (length(condition_order) == 1L) condition_order else NA_character_
  } else options$reference_condition
  if (!reference %in% condition_order) issue("missing_reference_condition", "reference_condition",
    "An included reference Condition is required for multi-condition studies.", "Choose an exact included reference label.")
  if (has_error()) return(finish())
  conditions <- c(reference, setdiff(condition_order, reference))
  result$spec$baseline_axis_id <- baseline
  result$spec$baseline_source <- if (is.null(options$baseline)) "earliest_axis" else "explicit"
  result$spec$reference_condition <- reference
  result$conditions <- data.frame(Condition = conditions, IsReference = conditions == reference)
  result$axis$IsBaseline <- axis$AxisID == baseline
  s$AxisID <- axis$AxisID[match(s$AxisOrder, axis$AxisOrder)]
  inferred <- is.na(s$ObservationID)
  report_rows(inferred & !is.na(s$TechnicalReplicate), "missing_technical_observation", "ObservationID",
    "A labelled technical replicate needs an explicit ObservationID.",
    "Identify its biological observation before counting model units.")
  s$ObservationID[inferred] <- s$SampleID[inferred]
  repeated <- options$design == "repeated"
  if (repeated) report_rows(is.na(s$Subject), "missing_subject", "Subject", "Repeated records need a Subject.", "Supply stable experimental-unit identifiers.")
  batch_present <- !all(is.na(s$Batch))
  if (options$adjust_batch && batch_present) report_rows(is.na(s$Batch), "missing_batch", "Batch",
    "Included samples need Batch when adjusting for it.", "Complete Batch or explicitly decline batch adjustment.")
  runs <- timecourse_duplicate_values(s$RunID)
  report_rows(s$RunID %in% runs, "duplicate_run", "RunID", "A RunID must identify one technical run.",
              "Correct duplicated run identifiers.")
  # Exclusion removes a run from the design, not from the provenance of its identity.
  assigned <- meta[!is.na(meta$RunID), c("SampleID", "ObservationID", "RunID")]
  missing_observation <- is.na(assigned$ObservationID)
  assigned$ObservationID[missing_observation] <- assigned$SampleID[missing_observation]
  run_pairs <- unique(assigned[, c("RunID", "ObservationID")])
  conflicting_runs <- timecourse_duplicate_values(run_pairs$RunID)
  if (length(conflicting_runs)) issue("conflicting_run_observation", "RunID",
    "A RunID is assigned to more than one ObservationID across the study metadata.",
    "Correct the original run-to-observation mapping, including excluded rows.",
    assigned$SampleID[assigned$RunID %in% conflicting_runs])
  by_observation <- split(seq_len(nrow(s)), match(s$ObservationID, unique(s$ObservationID)))
  shared <- lengths(by_observation) > 1L
  for (ix in by_observation[shared]) {
    id <- s$SampleID[ix]
    if (any(inferred[ix]) || !options$aggregate_technical || !options$technical_confirmed) {
      issue("unconfirmed_technical_group", "ObservationID", "Shared observations require explicit IDs and confirmed technical aggregation.",
            "Confirm that these are comparable technical runs of one biological observation, or correct the observation IDs.", id)
    }
    fields <- c("AxisID", "Condition", "Subject", "Batch", "BiologicalReplicate")
    different <- fields[vapply(s[ix, fields, drop = FALSE], function(x) length(unique(x)) > 1L, logical(1))]
    if (length(different)) issue("inconsistent_technical_group", paste(different, collapse = ", "),
      "Technical runs disagree on observation metadata.", "Resolve the disagreement before declaring a shared observation.", id)
    tech <- s$TechnicalReplicate[ix]
    run <- s$RunID[ix]
    if (!(valid_keys(tech) || valid_keys(run))) issue("technical_run_identity_required", "RunID/TechnicalReplicate",
      "Each shared observation needs distinct run or technical replicate identifiers.", "Identify each technical run.", id)
    if (anyDuplicated(stats::na.omit(tech))) issue("duplicate_technical_replicate", "TechnicalReplicate",
      "Technical replicate identifiers cannot repeat within an observation.", "Correct the technical replicate identifiers.", id)
  }
  result$sample_to_observation <- data.frame(
    SampleID = meta$SampleID, MatrixColumn = meta$MatrixColumn,
    ObservationID = meta$ObservationID, RunID = meta$RunID, TechnicalReplicate = meta$TechnicalReplicate,
    Include = meta$Include, ExclusionReason = meta$ExclusionReason, stringsAsFactors = FALSE
  )
  result$sample_to_observation$ObservationID[meta$Include] <- s$ObservationID
  if (has_error()) return(finish())
  result$spec$technical_rule <- if (any(shared)) "mean_finite_on_analysis_scale_planned" else "none"
  # Collapse metadata to observation units without aggregating the data matrix.
  first <- vapply(by_observation, `[[`, integer(1), 1L)
  obs <- s[first, c("ObservationID", "AxisID", "Condition", "Subject", "Batch", "BiologicalReplicate"), drop = FALSE]
  rownames(obs) <- NULL
  obs$TechnicalRunN <- unname(lengths(by_observation))
  result$observations <- obs
  if (any(shared) && length(unique(obs$TechnicalRunN)) > 1L) issue(
    "unequal_technical_run_counts", "ObservationID", "Observations have unequal included technical run counts.",
    "Review per-protein valid run counts and precision at statistical input preparation.", severity = "warning"
  )
  subject_ids <- sort(unique(stats::na.omit(obs$Subject)), method = "radix")
  subject_groups <- split(seq_len(nrow(obs)), factor(obs$Subject, levels = subject_ids))
  for (ix in subject_groups) {
    related <- s$SampleID[s$ObservationID %in% obs$ObservationID[ix]]
    if (!repeated && length(ix) > 1L) issue("dependent_observations", "Subject",
      "A Subject contributes multiple observations to an independent design.",
      "Verify experimental units and choose repeated if supported by the study.", related)
    if (repeated && length(unique(obs$Condition[ix])) > 1L) issue("crossover_not_supported", "Condition",
      "The same Subject occurs in multiple conditions.", "Check Subject identities. A true crossover needs a separate model.", related)
    if (repeated && anyDuplicated(obs[ix, c("AxisID", "Condition")])) issue("duplicate_subject_visit", "Subject",
      "Multiple biological observations share a Subject, Condition and visit.", "Verify visit labels and technical run mapping.", related)
  }
  subject_support <- data.frame(
    Subject = as.character(subject_ids),
    Condition = vapply(subject_groups, function(ix) obs$Condition[ix[1L]], character(1), USE.NAMES = FALSE),
    VisitN = vapply(subject_groups, function(ix) length(unique(obs$AxisID[ix])), integer(1), USE.NAMES = FALSE),
    ObservedAxisIDs = I(lapply(unname(subject_groups), function(ix) axis$AxisID[axis$AxisID %in% obs$AxisID[ix]])),
    stringsAsFactors = FALSE
  )
  result$subject_support <- subject_support
  if (repeated && !any(subject_support$VisitN > 1L)) issue(
    "no_repeated_subject", "Subject", "No Subject has multiple confirmed visits.",
    "Verify the identities and design. The software will not switch to independent sampling."
  )
  if (repeated && any(subject_support$VisitN == 1L)) issue(
    "singleton_subject", "Subject", "Some Subjects contribute only one visit.",
    "Review subject support; singleton observations cannot supply a within-Subject change.",
    s$SampleID[s$Subject %in% subject_support$Subject[subject_support$VisitN == 1L]], "warning"
  )
  if (!repeated) {
    bio <- obs[, c("Condition", "AxisID", "BiologicalReplicate")]
    duplicated_bio <- !is.na(bio$BiologicalReplicate) & (duplicated(bio) | duplicated(bio, fromLast = TRUE))
    if (any(duplicated_bio)) issue("duplicate_biological_unit", "BiologicalReplicate",
      "A biological replicate label occurs more than once in an independent cell.",
      "Confirm separate biological units or declare a shared observation for technical runs.",
      s$SampleID[s$ObservationID %in% obs$ObservationID[duplicated_bio]])
  }
  if (has_error()) return(finish())
  cells <- expand.grid(AxisID = axis$AxisID, Condition = conditions, stringsAsFactors = FALSE)
  cells$CellID <- sprintf("Cell%03d", seq_len(nrow(cells)))
  cell_at <- match(obs$AxisID, axis$AxisID) + (match(obs$Condition, conditions) - 1L) * nrow(axis)
  obs$CellID <- cells$CellID[cell_at]
  cells$ObservationN <- tabulate(cell_at, nrow(cells))
  cells$BiologicalN <- cells$ObservationN  # Each Subject can occur once per cell.
  result$observations <- obs
  result$cells <- cells
  use_batch <- options$adjust_batch && batch_present && length(unique(obs$Batch)) > 1L
  result$spec$batch_adjusted <- use_batch
  if (batch_present && !use_batch) issue(
    "batch_not_modelled", "Batch", "Batch is present but has no design columns.",
    "Review the constant Batch or the explicit choice to omit adjustment.", severity = "warning"
  )
  structure <- timecourse_structural_targets(
    obs, cells, axis, baseline, conditions, reference, repeated, subject_support, use_batch
  )
  nuisance_rank <- qr(structure$matrix[, !startsWith(colnames(structure$matrix), "Batch"), drop = FALSE], tol = 1e-10)$rank
  batch_df <- sum(startsWith(colnames(structure$matrix), "Batch"))
  structure$batch_rank_increment <- structure$rank - nuisance_rank
  if (use_batch && structure$batch_rank_increment < batch_df) issue(
    "batch_confounding", "Batch", "Batch is structurally aliased with cell or Subject columns.",
    "Inspect the target-specific estimability. Retain Batch or explicitly revise the study question.", severity = "warning"
  )
  if (any(cells$BiologicalN == 0L)) issue(
    "empty_design_cell", "Condition/axis", "At least one condition-visit cell is empty.",
    "Review the complete target basis. A target relying on empty cells will not be reduced silently.", severity = "warning"
  )
  if (any(cells$BiologicalN > 0L & cells$BiologicalN < 2L)) issue(
    "low_biological_replication", "Condition/axis", "At least one nonempty cell has fewer than two biological units.",
    "Review cell counts and target availability.", severity = "warning"
  )
  result$targets <- structure$targets
  structure$targets <- NULL
  result$design <- structure
  result$ready_for_stage2 <- any(result$targets$Availability == "EligibleForStage2")
  finish()
}
