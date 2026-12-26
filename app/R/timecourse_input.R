# The importer matrix is immutable; options declare the scale independently of zero handling.
prepare_timecourse_input <- function(data, design, options = list()) {
  timecourse_prepare_input(data, design, options, "independent")
}

prepare_timecourse_longitudinal_input <- function(data, design, options = list()) {
  timecourse_prepare_input(data, design, options, "repeated")
}

timecourse_prepare_input <- function(data, design, options, design_type) {
  if (!isTRUE(design$valid) || !identical(design$spec$design, design_type)) {
    stop("Time-course inference requires a validated ", design_type, " study design.", call. = FALSE)
  }
  allowed <- c("input_scale", "transform", "minimum_observed_fraction")
  if (!is.list(options) || anyDuplicated(names(options)) ||
      (length(options) && (is.null(names(options)) || !all(names(options) %in% allowed)))) {
    stop("Unrecognized time-course input option.", call. = FALSE)
  }
  y <- data[["quantity"]]
  ids <- data[["meta"]][["AnalysisID"]]
  mapping <- design$sample_to_observation
  if (!is.matrix(y) || !is.numeric(y) || !identical(rownames(y), design$analysis_ids) ||
      !identical(colnames(y), mapping$SampleID) || !is.character(ids) ||
      anyDuplicated(ids) || !setequal(ids, rownames(y)) ||
      !identical(rownames(design$design$matrix), design$observations$ObservationID) ||
      !identical(if (is.null(data$missingness_mode)) "source_defined" else data$missingness_mode,
                 design$spec$source_zero_mode)) {
    stop("Input axes or importer zero semantics differ from the validated study design.", call. = FALSE)
  }
  if (isTRUE(data[["imputed"]]) || isTRUE(data[["is_imputed"]])) {
    stop("Known imputed data cannot be used for time-course inference.", call. = FALSE)
  }
  scale <- options[["input_scale"]]
  if (!identical(scale, "raw") && !identical(scale, "log2")) {
    stop("Declare input_scale as raw or already log2.", call. = FALSE)
  }
  transform <- options[["transform"]]
  if (is.null(transform)) transform <- if (scale == "raw") "log2" else "identity"
  if (length(transform) != 1L ||
      !transform %in% (if (scale == "raw") c("log2", "log2p1") else "identity")) {
    stop("Transform is incompatible with the declared input scale.", call. = FALSE)
  }
  minimum <- options[["minimum_observed_fraction"]]
  if (is.null(minimum)) minimum <- 0
  if (!is.numeric(minimum) || length(minimum) != 1L || !is.finite(minimum) ||
      minimum < 0 || minimum > 1) {
    stop("minimum_observed_fraction must be in [0, 1].", call. = FALSE)
  }
  if (any(is.infinite(y) | is.nan(y)) || (scale == "raw" && any(y < 0, na.rm = TRUE))) {
    stop("Quantities must be finite or NA; raw abundance cannot be negative.", call. = FALSE)
  }

  importer_missing <- is.na(y)
  original_missing <- importer_missing
  raw_source <- data[["raw_quant_matrix"]]
  if (!is.null(raw_source) && identical(dimnames(raw_source), dimnames(y))) {
    original_missing <- is.na(raw_source)
  }
  if (scale == "raw" && identical(design$spec$source_zero_mode, "zero_is_missing")) {
    y[!is.na(y) & y == 0] <- NA_real_
  }
  run <- mapping[mapping$Include, , drop = FALSE]
  y <- y[, run$MatrixColumn, drop = FALSE]
  if (scale == "raw" && transform == "log2") {
    if (any(y == 0, na.rm = TRUE)) {
      stop("Included raw abundance contains true zero. Choose log2p1 explicitly or verify importer zero handling.",
           call. = FALSE)
    }
    y <- log2(y)
  }
  if (transform == "log2p1") y <- log1p(y) / log(2)
  observation <- design$observations$ObservationID
  by_observation <- split(seq_len(nrow(run)), match(run$ObservationID, observation))
  effective_n <- matrix(as.integer(!is.na(y)), nrow(y), dimnames = dimnames(y))
  if (any(lengths(by_observation) > 1L)) {
    stopifnot(isTRUE(design$spec$aggregate_technical), isTRUE(design$spec$technical_confirmed))
    combined <- matrix(NA_real_, nrow(y), length(observation), dimnames = list(rownames(y), observation))
    counts <- matrix(0L, nrow(y), length(observation), dimnames = dimnames(combined))
    for (j in seq_along(by_observation)) {
      values <- y[, by_observation[[j]], drop = FALSE]
      counts[, j] <- rowSums(!is.na(values))
      included <- counts[, j] > 0L
      combined[included, j] <- rowMeans(values[included, , drop = FALSE], na.rm = TRUE)
    }
    y <- combined
    effective_n <- counts
  }
  colnames(y) <- colnames(effective_n) <- observation
  observed <- !is.na(y)
  cell_membership <- timecourse_indicator(match(design$observations$CellID, design$cells$CellID), design$cells$CellID)
  cell_n <- observed %*% cell_membership
  rownames(cell_n) <- rownames(y)
  observed_n <- rowSums(observed)
  reason <- rep(NA_character_, nrow(y))
  reason[observed_n > 0 & observed_n / ncol(y) < minimum] <- "below_minimum_observed_fraction"
  reason[observed_n == 0] <- "all_observations_missing"
  # Equal weighting is confined to comparable observations with equal effective run counts.
  unequal_runs <- rep(FALSE, nrow(y))
  if (any(lengths(by_observation) > 1L)) {
    unequal_runs <- vapply(seq_len(nrow(y)), function(i) {
      length(unique(effective_n[i, observed[i, ]])) > 1L
    }, logical(1))
  }
  source_row <- match(rownames(y), ids)
  list(
    design = design, quantity = y, analysis_metadata = data$meta[source_row, , drop = FALSE],
    analysis_mapping = data.frame(AnalysisID = rownames(y), ImportedMetadataRow = source_row,
                                  MatrixRow = seq_len(nrow(y)), ModelRow = seq_len(nrow(y))),
    original_missing_mask = original_missing, importer_missing_mask = importer_missing,
    observed_mask = observed, effective_run_n = effective_n, cell_n = cell_n,
    filter_reason = reason, unequal_effective_run_n = unequal_runs,
    input_spec = list(source = data[["input_source"]], software = data[["software"]],
      input_scale = scale, analysis_scale = if (transform == "log2p1") "log2p1" else "log2",
      transform = transform, pseudocount = if (transform == "log2p1") 1 else 0,
      effect_interpretation = if (transform == "log2p1") "difference of log2(x+1)" else "log2 fold change",
      source_zero_mode = design$spec$source_zero_mode, imputation = "None",
      upstream_normalization = design$spec$upstream_normalization, additional_normalization = "None",
      minimum_observed_fraction = minimum,
      technical_rule = if (any(lengths(by_observation) > 1L)) "equal-weight mean of finite transformed runs" else "None",
      technical_inference = "equal effective run count across observed units within protein",
      missingness_limit = "Detection-related or informative missingness can bias observed-data inference.")
  )
}

# Custom targets have caller-supplied IDs and use the reviewed Condition labels and AxisIDs.
build_timecourse_targets <- function(design, estimands = list(), longitudinal = FALSE) {
  design_type <- if (longitudinal) "repeated" else "independent"
  if (!isTRUE(design$valid) || !identical(design$spec$design, design_type)) {
    stop("Targets require a validated ", design_type, " study design.", call. = FALSE)
  }
  if (!is.list(estimands) || anyDuplicated(names(estimands)) ||
      (length(estimands) && (is.null(names(estimands)) ||
      !all(names(estimands) %in% c("pairwise", "common_interaction"))))) {
    stop("Unrecognized time-course estimand option.", call. = FALSE)
  }
  x <- design$design$matrix
  cells <- design$cells
  definitions <- design$targets
  matrices <- lapply(design$design$target_weights, function(w) w$design_weights)
  cell_weights_by_target <- lapply(design$design$target_weights, function(w) w$cell_weights)
  if (longitudinal) {
    forbidden <- which(vapply(matrices, is.null, logical(1)))
    matrices[forbidden] <- lapply(definitions$BasisDF[forbidden],
      function(q) matrix(0, q, ncol(x), dimnames = list(NULL, colnames(x))))
    definitions$Availability[definitions$Availability == "DeferredLongitudinal"] <- "EligibleForStage6"
  }
  axis <- design$axis$AxisID
  conditions <- design$conditions$Condition
  cell_row <- function(condition, axis_id) {
    as.numeric(cells$Condition == condition & cells$AxisID == axis_id)
  }
  map_cells <- function(l) {
    mapped <- match(cells$CellID, colnames(x))
    present <- !is.na(mapped)
    out <- matrix(0, nrow(l), ncol(x), dimnames = list(NULL, colnames(x)))
    out[, mapped[present]] <- l[, present, drop = FALSE]
    out
  }
  design_qr <- qr(t(x), tol = 1e-10)
  basis <- qr.Q(design_qr)[, seq_len(design_qr$rank), drop = FALSE]
  make_target <- function(id, type, condition, reference, time, from, cell_weights) {
    used <- colSums(abs(cell_weights)) > 0
    l <- map_cells(cell_weights)
    if (!is.character(id) || length(id) != 1L || timecourse_blank(id) || id %in% names(matrices)) {
      stop("Custom target IDs must be nonblank and unique across all targets.", call. = FALSE)
    }
    estimable <- all(abs(l - (l %*% basis) %*% t(basis)) <= 1e-9) && qr(t(l))$rank == nrow(l)
    counts <- cells$BiologicalN[used]
    reason <- if (any(counts == 0)) "missing_design_cell" else
      if (!estimable) "aliased_or_disconnected_target" else
      if (design$design$residual_df <= 0) "no_residual_degrees_of_freedom" else
      if (any(counts < 2)) "fewer_than_two_biological_units_in_target_cell" else NA_character_
    definitions <<- rbind(definitions, data.frame(
      TargetID = id, Type = type, Condition = condition, ReferenceCondition = reference,
      AxisID = time, ReferenceAxisID = from, BasisDF = nrow(l),
      StructuralEstimable = estimable, StructuralResidualDF = design$design$residual_df,
      Availability = if (!is.na(reason)) "Unsupported" else if (longitudinal) "EligibleForStage6" else "EligibleForStage2",
      Reason = reason))
    colnames(l) <- colnames(x)
    matrices[[id]] <<- l
    cell_weights_by_target[[id]] <<- cell_weights
  }
  pairwise <- estimands[["pairwise"]]
  if (!is.null(pairwise)) {
    required <- c("ContrastID", "Condition", "AxisID", "ReferenceAxisID")
    if (!is.data.frame(pairwise) || !all(required %in% names(pairwise)) ||
        !all(vapply(pairwise[required], is.character, logical(1))) ||
        !all(pairwise$Condition %in% conditions) || !all(pairwise$AxisID %in% axis) ||
        !all(pairwise$ReferenceAxisID %in% axis) || any(pairwise$AxisID == pairwise$ReferenceAxisID)) {
      stop("Pairwise targets require ContrastID, Condition and two distinct, valid AxisIDs.", call. = FALSE)
    }
    for (i in seq_len(nrow(pairwise))) {
      p <- pairwise[i, ]
      l <- cell_row(p$Condition, p$AxisID) - cell_row(p$Condition, p$ReferenceAxisID)
      make_target(p$ContrastID, "user_pairwise", p$Condition, NA_character_, p$AxisID, p$ReferenceAxisID, rbind(l))
    }
  }
  common <- estimands[["common_interaction"]]
  if (!is.null(common)) {
    if (!is.list(common) || length(conditions) < 2L) {
      stop("Common-axis interaction requires a multi-condition study and an explicit specification.", call. = FALSE)
    }
    scope <- common[["axis_ids"]]
    from <- common[["baseline_axis_id"]]
    if (!is.character(scope) || length(scope) < 2L || anyDuplicated(scope) ||
        !all(scope %in% axis) || length(from) != 1L || !from %in% scope ||
        !all(cells$BiologicalN[cells$AxisID %in% scope] > 0L)) {
      stop("Declare at least two shared AxisIDs and an included baseline for the common-axis interaction.", call. = FALSE)
    }
    reference <- design$spec$reference_condition
    l <- do.call(rbind, lapply(setdiff(conditions, reference), function(condition) {
      do.call(rbind, lapply(setdiff(scope, from), function(time) {
        cell_row(condition, time) - cell_row(condition, from) -
          cell_row(reference, time) + cell_row(reference, from)
      }))
    }))
    make_target(common[["test_id"]], "common_axis_interaction", NA_character_, reference,
                NA_character_, from, l)
  }
  colnames_by_target <- lapply(cell_weights_by_target, function(w) cells$CellID[colSums(abs(w)) > 0])
  definitions$CellIDs <- I(unname(colnames_by_target))
  definitions$AxisIDs <- I(lapply(colnames_by_target, function(ids) {
    intersect(axis, cells$AxisID[match(ids, cells$CellID)])
  }))
  definitions$IsOmnibus <- definitions$Type %in% c("overall_time", "overall_interaction", "common_axis_interaction")
  list(definitions = definitions, matrices = matrices, cell_weights = cell_weights_by_target)
}
