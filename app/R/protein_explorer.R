# V2.2 Protein Explorer pure core.
#
# This module works on the imported quantity matrix and T1 metadata only.  It
# deliberately does not call preprocess_expr(), prepare_da_input(), or any
# formal differential-analysis code.  AnalysisID remains the sole quantified
# row key; source group/member fields are evidence for lookup, not new rows.

protein_explorer_supported_fields <- function() {
  c("Auto", "AnalysisID", "Gene", "GeneName", "SourceGenes", "Accession",
    "SourceAccessions", "ProteinName", "ProteinGroup", "SourceProteinGroup",
    "FeatureID")
}

protein_explorer_null_coalesce <- function(x, y) {
  if (is.null(x) || length(x) == 0L) y else x
}

protein_explorer_source_name <- function(data) {
  value <- if (is.list(data)) protein_explorer_null_coalesce(data$software, data$input_source) else NULL
  if (is.null(value) || length(value) == 0L || is.na(value[[1L]])) "" else tolower(as.character(value[[1L]]))
}

protein_explorer_as_matrix <- function(data) {
  mat <- if (is.list(data) && !is.null(data$quantity)) data$quantity else data
  if (!is.matrix(mat) && !is.data.frame(mat)) stop("Protein Explorer quantity input must be a matrix or data.frame.")
  mat <- as.matrix(mat)
  if (!is.numeric(mat)) stop("Protein Explorer quantity input must be numeric.")
  if (length(dim(mat)) != 2L || nrow(mat) == 0L || ncol(mat) == 0L) stop("Protein Explorer requires a non-empty protein-by-sample matrix.")
  if (is.null(rownames(mat)) || any(is.na(rownames(mat)) | !nzchar(rownames(mat))) || anyDuplicated(rownames(mat))) {
    stop("Protein Explorer requires unique, non-blank AnalysisID row names.")
  }
  if (is.null(colnames(mat)) || any(is.na(colnames(mat)) | !nzchar(colnames(mat))) || anyDuplicated(colnames(mat))) {
    stop("Protein Explorer requires unique, non-blank sample columns.")
  }
  if (any(!is.na(mat) & !is.finite(mat))) stop("Protein Explorer quantity input contains non-finite observed values.")
  mat
}

protein_explorer_metadata <- function(data, mat = NULL) {
  mat <- mat %||% protein_explorer_as_matrix(data)
  ids <- rownames(mat)
  supplied <- if (is.list(data)) data$meta else NULL
  if (is.null(supplied)) supplied <- data.frame(stringsAsFactors = FALSE)
  if (!is.data.frame(supplied)) stop("Protein Explorer metadata must be a data.frame when supplied.")
  if (nrow(supplied) > 0L && nrow(supplied) != nrow(mat)) stop("Protein Explorer metadata rows do not match the quantity matrix.")
  if (nrow(supplied) == 0L) supplied <- data.frame(AnalysisID = ids, stringsAsFactors = FALSE)
  if (!"AnalysisID" %in% colnames(supplied)) supplied$AnalysisID <- ids
  supplied$AnalysisID <- as.character(supplied$AnalysisID)
  if (any(is.na(supplied$AnalysisID) | !nzchar(trimws(supplied$AnalysisID))) || anyDuplicated(supplied$AnalysisID)) {
    stop("Protein Explorer metadata requires unique, non-blank AnalysisID values.")
  }
  if (!identical(supplied$AnalysisID, ids)) stop("Protein Explorer metadata AnalysisID order does not match the quantity matrix.")
  supplied
}

protein_explorer_nonblank <- function(x) {
  value <- trimws(as.character(x))
  !is.na(value) & nzchar(value)
}

protein_explorer_first_field <- function(meta, fields) {
  out <- rep(NA_character_, nrow(meta))
  for (field in fields) {
    if (!field %in% colnames(meta)) next
    candidate <- as.character(meta[[field]])
    use <- is.na(out) | !nzchar(trimws(out))
    use <- use & protein_explorer_nonblank(candidate)
    out[use] <- trimws(candidate[use])
  }
  out
}

protein_explorer_tokenize_source_field <- function(value, field, source) {
  value <- trimws(as.character(value))
  if (is.na(value) || !nzchar(value)) return(data.frame(value = character(), match_type = character(), stringsAsFactors = FALSE))
  # Member tokenization is limited to fields whose delimiters are defined by
  # the supported source parsers.  Unknown/standard formats retain whole text.
  member_source <- source %in% c("diann", "spectronaut", "fragpipe", "maxquant", "peaks", "proteome_discoverer")
  if (!member_source || !field %in% c("SourceAccessions", "SourceGenes")) {
    return(data.frame(value = value, match_type = "whole", stringsAsFactors = FALSE))
  }
  parts <- trimws(strsplit(value, ";", fixed = TRUE)[[1L]])
  parts <- parts[nzchar(parts)]
  if (length(parts) == 0L) return(data.frame(value = value, match_type = "whole", stringsAsFactors = FALSE))
  out <- data.frame(value = value, match_type = "whole", stringsAsFactors = FALSE)
  if (length(parts) > 1L) out <- rbind(out, data.frame(value = parts, match_type = "member", stringsAsFactors = FALSE))
  if (field == "SourceAccessions") {
    pipe_hits <- parts[grepl("^(sp|tr)\\|[^|]+\\|[^|]+", parts, ignore.case = TRUE)]
    if (length(pipe_hits) > 0L) {
      accessions <- sub("^(sp|tr)\\|([^|]+)\\|.*$", "\\2", pipe_hits, ignore.case = TRUE)
      out <- rbind(out, data.frame(value = accessions, match_type = "member", stringsAsFactors = FALSE))
    }
  }
  out
}

protein_explorer_empty_index <- function() {
  data.frame(
    Field = character(), MatchValue = character(), MatchType = character(),
    EvidenceField = character(), EvidenceValue = character(), AnalysisID = character(),
    stringsAsFactors = FALSE, check.names = FALSE
  )
}

build_protein_explorer_index <- function(data) {
  mat <- protein_explorer_as_matrix(data)
  meta <- protein_explorer_metadata(data, mat)
  source <- protein_explorer_source_name(data)
  ids <- rownames(mat)
  rep_gene <- protein_explorer_first_field(meta, c("Gene", "GeneName"))
  rep_accession <- protein_explorer_first_field(meta, c("Accession"))
  rep_group <- protein_explorer_first_field(meta, c("ProteinGroup", "SourceProteinGroup"))

  fields <- list(
    AnalysisID = ids,
    Gene = rep_gene,
    GeneName = if ("GeneName" %in% colnames(meta)) meta$GeneName else rep_gene,
    SourceGenes = if ("SourceGenes" %in% colnames(meta)) meta$SourceGenes else rep(NA_character_, nrow(meta)),
    Accession = rep_accession,
    SourceAccessions = if ("SourceAccessions" %in% colnames(meta)) meta$SourceAccessions else rep(NA_character_, nrow(meta)),
    ProteinName = if ("ProteinName" %in% colnames(meta)) meta$ProteinName else rep(NA_character_, nrow(meta)),
    ProteinGroup = rep_group,
    SourceProteinGroup = if ("SourceProteinGroup" %in% colnames(meta)) meta$SourceProteinGroup else rep(NA_character_, nrow(meta)),
    FeatureID = if ("FeatureID" %in% colnames(meta)) meta$FeatureID else rep(NA_character_, nrow(meta))
  )
  actual_evidence <- list(
    AnalysisID = "AnalysisID", Gene = if ("Gene" %in% colnames(meta)) "Gene" else if ("GeneName" %in% colnames(meta)) "GeneName" else "SourceGenes",
    GeneName = if ("GeneName" %in% colnames(meta)) "GeneName" else "Gene", SourceGenes = "SourceGenes", Accession = "Accession",
    SourceAccessions = "SourceAccessions", ProteinName = "ProteinName",
    ProteinGroup = if ("ProteinGroup" %in% colnames(meta)) "ProteinGroup" else "SourceProteinGroup",
    SourceProteinGroup = "SourceProteinGroup", FeatureID = "FeatureID"
  )
  index_parts <- list()
  append_entries <- function(field, values, evidence_field, member_tokens = FALSE, members_only = FALSE) {
    if (is.null(values) || length(values) != nrow(meta)) return(invisible(NULL))
    for (i in seq_along(values)) {
      value <- values[[i]]
      if (!protein_explorer_nonblank(value)) next
      pieces <- if (isTRUE(member_tokens)) protein_explorer_tokenize_source_field(value, evidence_field, source) else {
        data.frame(value = trimws(as.character(value)), match_type = "whole", stringsAsFactors = FALSE)
      }
      if (isTRUE(members_only)) {
        member_pieces <- pieces[pieces$match_type == "member", , drop = FALSE]
        # A known source field containing one token is safely usable as the
        # canonical alias; multi-token fields use member evidence only.
        pieces <- if (nrow(member_pieces) > 0L) member_pieces else pieces[pieces$match_type == "whole", , drop = FALSE]
      }
      if (nrow(pieces) == 0L) next
      index_parts[[length(index_parts) + 1L]] <<- data.frame(
        Field = field, MatchValue = pieces$value, MatchType = pieces$match_type,
        EvidenceField = evidence_field, EvidenceValue = as.character(value), AnalysisID = ids[[i]],
        stringsAsFactors = FALSE, check.names = FALSE
      )
    }
    invisible(NULL)
  }
  append_entries("AnalysisID", fields$AnalysisID, actual_evidence$AnalysisID)
  append_entries("Gene", fields$Gene, actual_evidence$Gene)
  append_entries("GeneName", fields$GeneName, actual_evidence$GeneName)
  append_entries("SourceGenes", fields$SourceGenes, actual_evidence$SourceGenes, TRUE)
  append_entries("Gene", fields$SourceGenes, actual_evidence$SourceGenes, TRUE, TRUE)
  append_entries("Accession", fields$Accession, actual_evidence$Accession)
  append_entries("SourceAccessions", fields$SourceAccessions, actual_evidence$SourceAccessions, TRUE)
  append_entries("Accession", fields$SourceAccessions, actual_evidence$SourceAccessions, TRUE, TRUE)
  append_entries("ProteinName", fields$ProteinName, actual_evidence$ProteinName)
  append_entries("ProteinGroup", fields$ProteinGroup, actual_evidence$ProteinGroup)
  append_entries("SourceProteinGroup", fields$SourceProteinGroup, actual_evidence$SourceProteinGroup)
  append_entries("FeatureID", fields$FeatureID, actual_evidence$FeatureID)
  index <- if (length(index_parts)) unique(do.call(rbind, index_parts)) else protein_explorer_empty_index()
  available <- names(fields)[vapply(fields, function(x) any(protein_explorer_nonblank(x)), logical(1))]
  if ("SourceGenes" %in% colnames(meta) && any(protein_explorer_nonblank(meta$SourceGenes))) available <- unique(c(available, "Gene"))
  if ("SourceAccessions" %in% colnames(meta) && any(protein_explorer_nonblank(meta$SourceAccessions))) available <- unique(c(available, "Accession"))
  unavailable <- setdiff(names(fields), available)
  structure(list(
    index = index, metadata = meta, quantity_row_ids = ids, source = source,
    available_fields = available, unavailable_fields = unavailable,
    member_lookup_fields = if (source %in% c("diann", "spectronaut", "fragpipe", "maxquant", "peaks", "proteome_discoverer")) c("SourceGenes", "SourceAccessions") else character(),
    representative = data.frame(
      AnalysisID = ids, Gene = rep_gene, GeneName = if ("GeneName" %in% colnames(meta)) as.character(meta$GeneName) else rep_gene,
      Accession = rep_accession, ProteinName = if ("ProteinName" %in% colnames(meta)) as.character(meta$ProteinName) else NA_character_,
      ProteinGroup = rep_group, SourceProteinGroup = if ("SourceProteinGroup" %in% colnames(meta)) as.character(meta$SourceProteinGroup) else NA_character_,
      SourceAccessions = if ("SourceAccessions" %in% colnames(meta)) as.character(meta$SourceAccessions) else NA_character_,
      SourceGenes = if ("SourceGenes" %in% colnames(meta)) as.character(meta$SourceGenes) else NA_character_,
      FeatureID = if ("FeatureID" %in% colnames(meta)) as.character(meta$FeatureID) else NA_character_,
      stringsAsFactors = FALSE, check.names = FALSE
    )), class = c("protein_explorer_index", "list"))
}

protein_explorer_resolution_columns <- function() {
  c("Query", "QueriedField", "MatchedField", "MatchType", "AnalysisID", "Gene", "GeneName",
    "Accession", "ProteinName", "ProteinGroup", "SourceProteinGroup", "SourceAccessions",
    "SourceGenes", "FeatureID", "SourceEvidence", "SourceValue", "AmbiguityStatus",
    "CandidateRank", "Selected")
}

protein_explorer_empty_resolution <- function() {
  out <- as.data.frame(setNames(replicate(length(protein_explorer_resolution_columns()), character(), simplify = FALSE), protein_explorer_resolution_columns()), stringsAsFactors = FALSE)
  out$CandidateRank <- integer()
  out$Selected <- logical()
  out
}

resolve_protein_explorer_lookup <- function(index_or_data, query, field = "Auto") {
  index <- if (inherits(index_or_data, "protein_explorer_index")) index_or_data else build_protein_explorer_index(index_or_data)
  if (length(query) != 1L || is.na(query)) stop("Protein Explorer lookup query must be one non-missing string.")
  query <- trimws(as.character(query))
  if (!nzchar(query)) stop("Protein Explorer lookup query cannot be blank.")
  field <- as.character(field)[[1L]]
  supported <- protein_explorer_supported_fields()
  if (!field %in% supported) stop("Unsupported Protein Explorer lookup field: ", field)
  requested <- if (identical(field, "Auto")) setdiff(supported, "Auto") else field
  unavailable <- if (identical(field, "Auto")) character() else setdiff(field, index$available_fields)
  if (length(unavailable) > 0L) {
    return(list(status = "field_unavailable", query = query, queried_field = field,
      reason = paste0("Identifier field is unavailable for this dataset: ", field, "."),
      candidates = protein_explorer_empty_resolution(), resolution = protein_explorer_empty_resolution(),
      selected_analysis_id = NA_character_, index = index))
  }
  hits <- index$index[index$index$Field %in% requested & index$index$MatchValue == query, , drop = FALSE]
  if (nrow(hits) == 0L) {
    return(list(status = "not_found", query = query, queried_field = field,
      reason = "No case-sensitive trimmed exact identifier matched.", candidates = protein_explorer_empty_resolution(),
      resolution = protein_explorer_empty_resolution(), selected_analysis_id = NA_character_, index = index))
  }
  hits <- unique(hits)
  candidate_ids <- unique(hits$AnalysisID)
  status <- if (length(candidate_ids) == 1L) "exact_unique" else "exact_ambiguous"
  representative <- index$representative[match(hits$AnalysisID, index$representative$AnalysisID), , drop = FALSE]
  out <- data.frame(
    Query = query, QueriedField = field, MatchedField = hits$Field, MatchType = hits$MatchType,
    AnalysisID = hits$AnalysisID, Gene = representative$Gene, GeneName = representative$GeneName,
    Accession = representative$Accession, ProteinName = representative$ProteinName,
    ProteinGroup = representative$ProteinGroup, SourceProteinGroup = representative$SourceProteinGroup,
    SourceAccessions = representative$SourceAccessions, SourceGenes = representative$SourceGenes,
    FeatureID = representative$FeatureID,
    SourceEvidence = paste0(hits$EvidenceField, ifelse(hits$MatchType == "member", " (member)", " (whole)")),
    SourceValue = hits$EvidenceValue, AmbiguityStatus = status,
    stringsAsFactors = FALSE, check.names = FALSE
  )
  out <- out[order(out$AnalysisID, out$MatchedField, out$MatchType, out$SourceEvidence), , drop = FALSE]
  out$CandidateRank <- match(out$AnalysisID, unique(out$AnalysisID))
  out$Selected <- if (status == "exact_unique") out$AnalysisID == candidate_ids[[1L]] else FALSE
  list(status = status, query = query, queried_field = field,
    reason = if (status == "exact_ambiguous") "Exact query matched multiple quantified AnalysisIDs; explicit candidate selection is required." else "Exact query resolved to one quantified AnalysisID.",
    candidates = out, resolution = out, selected_analysis_id = if (status == "exact_unique") candidate_ids[[1L]] else NA_character_, index = index)
}

select_protein_explorer_candidate <- function(lookup, analysis_id) {
  if (!is.list(lookup) || !identical(lookup$status, "exact_ambiguous")) stop("Explicit candidate selection requires an exact ambiguous lookup result.")
  if (length(analysis_id) != 1L || is.na(analysis_id) || !as.character(analysis_id) %in% unique(lookup$candidates$AnalysisID)) {
    stop("Selected AnalysisID is not one of the exact lookup candidates.")
  }
  selected <- as.character(analysis_id)
  lookup$candidates$Selected <- lookup$candidates$AnalysisID == selected
  lookup$resolution <- lookup$candidates
  lookup$selected_analysis_id <- selected
  lookup$selection_status <- "explicit_selected"
  lookup$selection_reason <- "User explicitly selected one exact quantified AnalysisID; no rows were merged."
  lookup
}

protein_explorer_sample_alignment <- function(data, mat, sample_metadata = NULL) {
  supplied <- sample_metadata %||% if (is.list(data)) data$sample_metadata else NULL
  if (is.null(supplied)) {
    supplied <- data.frame(original_name = colnames(mat), display_name = colnames(mat), group_suffix = "1", group = "Group1", Subject = NA_character_, stringsAsFactors = FALSE)
  }
  if (!is.data.frame(supplied)) stop("Protein Explorer sample metadata must be a data.frame.")
  if (exists("normalize_sample_metadata", mode = "function")) supplied <- normalize_sample_metadata(supplied)
  required <- c("original_name", "display_name", "group")
  missing <- setdiff(required, colnames(supplied))
  if (length(missing) > 0L) stop("Protein Explorer sample metadata is missing required columns: ", paste(missing, collapse = ", "))
  supplied$original_name <- as.character(supplied$original_name)
  supplied$display_name <- trimws(as.character(supplied$display_name))
  supplied$group <- as.character(supplied$group)
  if (any(is.na(supplied$group) | !nzchar(trimws(supplied$group)))) stop("Protein Explorer sample metadata groups cannot be blank.")
  if (anyDuplicated(supplied$original_name) || anyDuplicated(supplied$display_name)) stop("Protein Explorer sample metadata identifiers and display names must be unique.")
  matrix_samples <- colnames(mat)
  if (setequal(matrix_samples, supplied$original_name)) {
    meta <- supplied[match(matrix_samples, supplied$original_name), , drop = FALSE]
  } else if (setequal(matrix_samples, supplied$display_name)) {
    meta <- supplied[match(matrix_samples, supplied$display_name), , drop = FALSE]
  } else {
    stop("Protein Explorer sample columns do not match metadata original_name or display_name values.")
  }
  rownames(meta) <- NULL
  if (!"Subject" %in% colnames(meta)) meta$Subject <- NA_character_
  meta$Subject <- trimws(as.character(meta$Subject)); meta$Subject[is.na(meta$Subject) | !nzchar(meta$Subject)] <- NA_character_
  meta$Group <- factor(trimws(meta$group), levels = unique(trimws(meta$group)))
  list(metadata = meta, matrix_sample_names = matrix_samples)
}

protein_explorer_axis <- function(long_data) {
  mode <- as.character(long_data$DisplayScale[[1L]])
  if (mode == "raw") "Raw abundance" else abundance_labels[[mode]]
}

protein_explorer_display_values <- function(quantity, display_scale) {
  display_scale <- match.arg(display_scale, c("log2p1", "log2_raw", "raw", "already_log2"))
  if (any(!is.na(quantity) & !is.finite(quantity))) stop("Protein Explorer quantity input contains non-finite observed values.")
  if (display_scale %in% c("log2p1", "raw") && any(quantity < 0, na.rm = TRUE)) stop("Raw quantitative values must be non-negative for Protein Explorer display.")
  out <- if (display_scale == "raw") quantity else transform_abundance(quantity, display_scale)
  if (any(!is.na(out) & !is.finite(out))) stop("Protein Explorer display transform produced non-finite values.")
  out
}

protein_explorer_long_data <- function(data, analysis_ids, sample_metadata = NULL, display_scale = c("log2p1", "log2_raw", "raw", "already_log2")) {
  display_scale <- match.arg(display_scale)
  mat <- protein_explorer_as_matrix(data)
  meta <- protein_explorer_metadata(data, mat)
  ids <- as.character(analysis_ids)
  if (length(ids) == 0L || any(is.na(ids)) || anyDuplicated(ids) || !all(ids %in% rownames(mat))) stop("Protein Explorer selected AnalysisIDs must be unique and present in the quantity matrix.")
  aligned <- protein_explorer_sample_alignment(data, mat, sample_metadata)
  sm <- aligned$metadata
  annotations <- c("ProteinName", "GeneName", "Accession", "SourceProteinGroup", "SourceAccessions", "SourceGenes", "FeatureID")
  blocks <- lapply(ids, function(id) {
    q <- as.numeric(mat[id, aligned$matrix_sample_names, drop = TRUE])
    display <- protein_explorer_display_values(q, display_scale)
    block <- data.frame(
      AnalysisID = rep(id, length(q)), SampleID = sm$original_name, OriginalSample = sm$original_name,
      Sample = sm$display_name, DisplaySample = sm$display_name, Group = sm$Group, Subject = sm$Subject,
      Quantity = q, Missing = is.na(q), DisplayValue = display,
      DisplayScale = rep(display_scale, length(q)), stringsAsFactors = FALSE, check.names = FALSE
    )
    source_row <- meta[match(id, meta$AnalysisID), , drop = FALSE]
    for (field in annotations) block[[field]] <- if (field %in% colnames(source_row)) rep(as.character(source_row[[field]][[1L]]), length(q)) else rep(NA_character_, length(q))
    if (!"ProteinName" %in% colnames(block)) block$ProteinName <- NA_character_
    if (!"Gene" %in% colnames(block)) block$Gene <- if ("GeneName" %in% colnames(block)) block$GeneName else NA_character_
    if (!"ProteinGroup" %in% colnames(block)) block$ProteinGroup <- ifelse(is.na(block$SourceProteinGroup), NA_character_, block$SourceProteinGroup)
    block
  })
  out <- do.call(rbind, blocks)
  rownames(out) <- NULL
  out
}

protein_explorer_group_summaries <- function(long_data) {
  required <- c("AnalysisID", "Group", "Quantity", "Missing", "DisplayValue", "DisplayScale")
  if (!is.data.frame(long_data) || !all(required %in% colnames(long_data))) stop("Protein Explorer long data is missing required observation columns.")
  scales <- unique(as.character(long_data$DisplayScale))
  if (length(scales) != 1L || is.na(scales[[1L]]) || !nzchar(scales[[1L]])) stop("Protein Explorer summaries require one declared display scale per observation table.")
  groups <- unique(as.character(long_data$Group)); ids <- unique(as.character(long_data$AnalysisID))
  rows <- lapply(ids, function(id) lapply(groups, function(group) {
    d <- long_data[as.character(long_data$AnalysisID) == id & as.character(long_data$Group) == group, , drop = FALSE]
    y <- as.numeric(d$DisplayValue); finite <- is.finite(y); n <- sum(finite); total <- nrow(d)
    mean_value <- if (n > 0L) mean(y[finite]) else NA_real_
    sd_value <- if (n >= 2L) stats::sd(y[finite]) else NA_real_
    sem_value <- if (n >= 2L) sd_value / sqrt(n) else NA_real_
    data.frame(AnalysisID = id, Group = group, Total_N = as.integer(total), Observed_N = as.integer(n),
      Missing_N = as.integer(total - n), Detection_Percent = if (total > 0L) 100 * n / total else NA_real_,
      Mean = mean_value, SD = sd_value, SEM = sem_value,
      Scale = as.character(unique(d$DisplayScale)[[1L]] %||% NA_character_), stringsAsFactors = FALSE)
  }))
  out <- do.call(rbind, unlist(rows, recursive = FALSE)); rownames(out) <- NULL
  out$Group <- factor(out$Group, levels = groups)
  out
}

protein_explorer_missingness <- function(long_data) {
  protein_explorer_group_summaries(long_data)[, c("AnalysisID", "Group", "Total_N", "Observed_N", "Missing_N", "Detection_Percent", "Scale"), drop = FALSE]
}

protein_explorer_summary <- function(long_data) {
  group_summary <- protein_explorer_group_summaries(long_data)
  list(group_summary = group_summary, missingness = group_summary[, c("AnalysisID", "Group", "Total_N", "Observed_N", "Missing_N", "Detection_Percent", "Scale"), drop = FALSE], scale = unique(as.character(long_data$DisplayScale)))
}

protein_explorer_plot <- function(long_data, mode = c("boxplot_points", "boxplot", "violin", "points", "violin_points"), summary_overlay = c("none", "mean", "mean_sd", "mean_sem"), palette = "npg", point_size = 1.8, subject_lines = FALSE, group_order = NULL) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Protein Explorer plotting requires ggplot2.")
  mode <- match.arg(mode); summary_overlay <- match.arg(summary_overlay)
  required <- c("AnalysisID", "Group", "DisplayValue", "DisplayScale")
  if (!is.data.frame(long_data) || !all(required %in% colnames(long_data))) stop("Protein Explorer long data is missing plotting columns.")
  group_levels <- unique(as.character(group_order %||% long_data$Group))
  group_levels <- group_levels[group_levels %in% unique(as.character(long_data$Group))]
  display <- long_data[is.finite(long_data$DisplayValue), , drop = FALSE]
  display$Group <- factor(as.character(display$Group), levels = group_levels)
  notes <- character()
  include_points <- mode %in% c("points", "boxplot_points", "violin_points")
  if (mode == "violin") include_points <- FALSE
  if (mode %in% c("violin", "violin_points")) {
    groups <- unique(as.character(long_data$Group))
    safe <- vapply(groups, function(g) {
      y <- display$DisplayValue[as.character(display$Group) == g]
      length(y) >= 3L && length(unique(y)) >= 2L
    }, logical(1))
    unsafe <- groups[!safe]
    if (length(unsafe) > 0L) notes <- c(notes, paste0("Violin density unavailable for ", paste(unsafe, collapse = ", "), ": fewer than 3 finite observed values or fewer than 2 distinct finite values."))
    violin_data <- display[as.character(display$Group) %in% groups[safe], , drop = FALSE]
    if (length(unsafe) > 0L) include_points <- TRUE
    if (nrow(violin_data) == 0L && mode == "violin") {
      include_points <- TRUE
      notes <- c(notes, "All violin densities were suppressed; finite observed sample points were retained as a fallback.")
    }
  } else violin_data <- display[0, , drop = FALSE]
  colors <- stats::setNames(sci_palette(length(group_levels), palette), group_levels)
  aes_base <- ggplot2::aes(x = Group, y = DisplayValue, fill = Group, color = Group)
  p <- ggplot2::ggplot(display, aes_base)
  if (isTRUE(subject_lines)) {
    line_data <- protein_explorer_subject_line_data(long_data, group_order = group_levels)
    if (nrow(line_data) > 0L) {
      p <- p + ggplot2::geom_line(data = line_data, ggplot2::aes(x = Group, y = DisplayValue, group = EdgeID), inherit.aes = FALSE, color = "#777777", alpha = 0.55, linewidth = 0.35)
    }
  }
  if (mode %in% c("boxplot", "boxplot_points")) p <- p + ggplot2::geom_boxplot(na.rm = TRUE, outlier.shape = NA, width = 0.62, linewidth = 0.35)
  if (mode %in% c("violin", "violin_points") && nrow(violin_data) > 0L) p <- p + ggplot2::geom_violin(data = violin_data, aes_base, na.rm = TRUE, trim = FALSE, alpha = 0.35, linewidth = 0.3)
  if (include_points) p <- p + ggplot2::geom_jitter(data = display, aes_base, inherit.aes = FALSE, na.rm = TRUE, width = 0.08, height = 0, size = point_size, alpha = 0.85)
  summaries <- protein_explorer_group_summaries(long_data)
  if (summary_overlay != "none") {
    valid_mean <- summaries[is.finite(summaries$Mean), , drop = FALSE]
    if (nrow(valid_mean) > 0L) p <- p + ggplot2::geom_point(data = valid_mean, ggplot2::aes(x = Group, y = Mean), inherit.aes = FALSE, shape = 23, size = 2.2, fill = "white", color = "black")
    if (summary_overlay %in% c("mean_sd", "mean_sem")) {
      error_col <- if (summary_overlay == "mean_sd") "SD" else "SEM"
      error_data <- summaries[is.finite(summaries$Mean) & is.finite(summaries[[error_col]]), , drop = FALSE]
      if (nrow(error_data) > 0L) p <- p + ggplot2::geom_errorbar(data = error_data, ggplot2::aes(x = Group, ymin = Mean - .data[[error_col]], ymax = Mean + .data[[error_col]]), inherit.aes = FALSE, width = 0.16, linewidth = 0.35)
      omitted <- summaries[is.finite(summaries$Mean) & !is.finite(summaries[[error_col]]), , drop = FALSE]
      if (nrow(omitted) > 0L) notes <- c(notes, paste0(summary_overlay, " error bars omitted where fewer than 2 finite observations were available."))
    }
  }
  p <- p + ggplot2::scale_fill_manual(values = colors, drop = FALSE) + ggplot2::scale_color_manual(values = colors, drop = FALSE) +
    theme_sci() + ggplot2::labs(x = NULL, y = protein_explorer_axis(long_data), fill = "Group", color = "Group")
  attr(p, "protein_explorer_data") <- long_data
  attr(p, "protein_explorer_summary") <- summaries
  attr(p, "protein_explorer_notes") <- unique(notes)
  attr(p, "protein_explorer_mode") <- mode
  attr(p, "protein_explorer_subject_lines") <- isTRUE(subject_lines)
  p
}

protein_explorer_plot_object <- function(long_data, ...) {
  p <- protein_explorer_plot(long_data, ...)
  list(plot = p, data = attr(p, "protein_explorer_data"), group_summary = attr(p, "protein_explorer_summary"),
    missingness = protein_explorer_missingness(long_data), notes = attr(p, "protein_explorer_notes"), mode = attr(p, "protein_explorer_mode"))
}

protein_explorer_subject_line_data <- function(long_data, group_order = NULL) {
  required <- c("AnalysisID", "Group", "Subject", "DisplayValue")
  if (!is.data.frame(long_data) || !all(required %in% colnames(long_data))) stop("Subject connecting lines require AnalysisID, Group, Subject, and DisplayValue columns.")
  groups <- unique(as.character(group_order %||% long_data$Group))
  groups <- groups[groups %in% unique(as.character(long_data$Group))]
  if (length(groups) < 2L) return(long_data[0, c("AnalysisID", "Subject", "Group", "DisplayValue"), drop = FALSE])
  pairs <- cbind(groups[-length(groups)], groups[-1L], deparse.level = 0)
  ids <- unique(as.character(long_data$AnalysisID))
  result <- list(); k <- 0L
  for (id in ids) {
    d_id <- long_data[as.character(long_data$AnalysisID) == id, , drop = FALSE]
    subjects <- unique(trimws(as.character(d_id$Subject)))
    subjects <- subjects[!is.na(subjects) & nzchar(subjects)]
    for (subject in subjects) {
      d_subject <- d_id[trimws(as.character(d_id$Subject)) == subject, , drop = FALSE]
      for (j in seq_len(nrow(pairs))) {
        a <- d_subject[as.character(d_subject$Group) == pairs[j, 1L], , drop = FALSE]
        b <- d_subject[as.character(d_subject$Group) == pairs[j, 2L], , drop = FALSE]
        # Duplicate Subject x Group cells are invalid for pairing and never
        # produce a line. Missing intermediate groups are handled because only
        # adjacent displayed groups are considered here.
        if (nrow(a) != 1L || nrow(b) != 1L) next
        if (!is.finite(a$DisplayValue[[1L]]) || !is.finite(b$DisplayValue[[1L]])) next
        k <- k + 1L
        edge <- paste(id, subject, j, sep = "\u001f")
        result[[k]] <- data.frame(
          AnalysisID = id, Subject = subject,
          Group = factor(c(pairs[j, 1L], pairs[j, 2L]), levels = groups),
          DisplayValue = c(a$DisplayValue[[1L]], b$DisplayValue[[1L]]),
          GroupA = pairs[j, 1L], GroupB = pairs[j, 2L], EdgeID = edge,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (length(result) == 0L) return(data.frame(AnalysisID = character(), Subject = character(), Group = factor(character(), levels = groups), DisplayValue = numeric(), GroupA = character(), GroupB = character(), EdgeID = character(), stringsAsFactors = FALSE))
  out <- do.call(rbind, result); rownames(out) <- NULL; out
}

protein_explorer_subject_pair_report <- function(long_data, group_order = NULL) {
  required <- c("AnalysisID", "SampleID", "Group", "Subject", "DisplayValue", "Quantity")
  if (!is.data.frame(long_data) || !all(required %in% colnames(long_data))) stop("Subject pairing report requires the complete Explorer long observation schema.")
  groups <- unique(as.character(group_order %||% long_data$Group))
  groups <- groups[groups %in% unique(as.character(long_data$Group))]
  ids <- unique(as.character(long_data$AnalysisID))
  if (length(groups) < 2L) return(list(summary = data.frame(), detail = data.frame(), lines = protein_explorer_subject_line_data(long_data, groups), reason = "At least two displayed groups are required."))
  sample_meta <- unique(long_data[c("SampleID", "Group", "Subject")])
  sample_meta$Group <- as.character(sample_meta$Group)
  sample_meta$Subject <- trimws(as.character(sample_meta$Subject)); sample_meta$Subject[is.na(sample_meta$Subject) | !nzchar(sample_meta$Subject)] <- NA_character_
  subjects <- unique(sample_meta$Subject[!is.na(sample_meta$Subject)])
  if (length(subjects) == 0L) {
    empty <- data.frame(AnalysisID = character(), GroupA = character(), GroupB = character(), StructuralCompleteN = integer(), StructuralIncompleteN = integer(), InvalidDuplicateN = integer(), CompleteObservedPairN = integer(), IncompleteObservedPairN = integer(), stringsAsFactors = FALSE)
    return(list(summary = empty, detail = data.frame(), lines = protein_explorer_subject_line_data(long_data, groups), reason = "Subject metadata is unavailable or blank; no connecting lines or paired comparison can be generated."))
  }
  pairs <- cbind(groups[-length(groups)], groups[-1L], deparse.level = 0)
  detail <- list(); k <- 0L
  for (id in ids) for (j in seq_len(nrow(pairs))) for (subject in subjects) {
    a_meta <- sample_meta[sample_meta$Subject == subject & sample_meta$Group == pairs[j, 1L], , drop = FALSE]
    b_meta <- sample_meta[sample_meta$Subject == subject & sample_meta$Group == pairs[j, 2L], , drop = FALSE]
    structural <- if (nrow(a_meta) == 1L && nrow(b_meta) == 1L) "complete" else if (nrow(a_meta) > 1L || nrow(b_meta) > 1L) "invalid_duplicate" else "incomplete"
    d_id <- long_data[as.character(long_data$AnalysisID) == id, , drop = FALSE]
    a <- d_id[as.character(d_id$SampleID) %in% a_meta$SampleID, , drop = FALSE]
    b <- d_id[as.character(d_id$SampleID) %in% b_meta$SampleID, , drop = FALSE]
    observed <- structural == "complete" && nrow(a) == 1L && nrow(b) == 1L && is.finite(a$DisplayValue[[1L]]) && is.finite(b$DisplayValue[[1L]])
    k <- k + 1L
    detail[[k]] <- data.frame(AnalysisID = id, GroupA = pairs[j, 1L], GroupB = pairs[j, 2L], Subject = subject,
      StructuralStatus = structural, GroupA_Observed = if (nrow(a) == 1L) is.finite(a$DisplayValue[[1L]]) else FALSE,
      GroupB_Observed = if (nrow(b) == 1L) is.finite(b$DisplayValue[[1L]]) else FALSE,
      CompleteObservedPair = observed, ExclusionReason = if (observed) "" else if (structural == "invalid_duplicate") "Duplicate Subject x Group cell; not aggregated." else if (structural != "complete") "Structural pair is incomplete." else "One or both protein observations are missing.", stringsAsFactors = FALSE)
  }
  detail <- do.call(rbind, detail); rownames(detail) <- NULL
  key <- interaction(detail$AnalysisID, detail$GroupA, detail$GroupB, drop = TRUE, lex.order = TRUE)
  summary <- do.call(rbind, lapply(split(detail, key), function(d) data.frame(
    AnalysisID = d$AnalysisID[[1L]], GroupA = d$GroupA[[1L]], GroupB = d$GroupB[[1L]],
    StructuralCompleteN = sum(d$StructuralStatus == "complete"), StructuralIncompleteN = sum(d$StructuralStatus == "incomplete"),
    InvalidDuplicateN = sum(d$StructuralStatus == "invalid_duplicate"), CompleteObservedPairN = sum(d$CompleteObservedPair),
    IncompleteObservedPairN = sum(d$StructuralStatus != "complete" | !d$CompleteObservedPair), stringsAsFactors = FALSE)))
  rownames(summary) <- NULL
  list(summary = summary, detail = detail, lines = protein_explorer_subject_line_data(long_data, groups), reason = "")
}

protein_explorer_panel_page_ids <- function(selected_analysis_ids, max_per_page = 12L) {
  ids <- unique(as.character(selected_analysis_ids)); ids <- ids[!is.na(ids) & nzchar(ids)]
  max_per_page <- as.integer(max_per_page[[1L]] %||% 12L)
  if (!is.finite(max_per_page) || max_per_page < 1L) stop("Panel page size must be a positive integer.")
  if (length(ids) == 0L) return(list())
  split(ids, ceiling(seq_along(ids) / max_per_page))
}

protein_explorer_adaptive_columns <- function(n_proteins) {
  n <- as.integer(n_proteins[[1L]] %||% 0L)
  if (!is.finite(n) || n < 1L) return(1L)
  if (n == 1L) return(1L)
  if (n <= 4L) return(2L)
  min(3L, max(2L, ceiling(sqrt(n))))
}

protein_explorer_adaptive_dimensions <- function(n_proteins, width_pt = 250, height_pt = 250) {
  n <- max(1L, as.integer(n_proteins[[1L]] %||% 1L))
  columns <- protein_explorer_adaptive_columns(n)
  rows <- ceiling(n / columns)
  width <- max(as.numeric(width_pt[[1L]]) / 72, 3.2 * columns)
  height <- max(as.numeric(height_pt[[1L]]) / 72, 3.1 + 2.15 * (rows - 1L))
  list(columns = columns, rows = rows, width = width, height = height)
}

protein_explorer_panel_plot <- function(long_data, analysis_ids, mode = c("boxplot_points", "boxplot", "violin", "points", "violin_points"), summary_overlay = c("none", "mean", "mean_sd", "mean_sem"), palette = "npg", point_size = 1.8, subject_lines = FALSE, columns = 2L, y_scale = c("free", "common", "zscore")) {
  if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Protein Explorer panel plotting requires ggplot2.")
  mode <- match.arg(mode); summary_overlay <- match.arg(summary_overlay); y_scale <- match.arg(y_scale)
  ids <- unique(as.character(analysis_ids)); if (length(ids) == 0L || anyDuplicated(ids)) stop("Protein Explorer panel requires one or more unique AnalysisIDs.")
  columns <- protein_explorer_adaptive_columns(length(ids))
  d <- long_data[as.character(long_data$AnalysisID) %in% ids, , drop = FALSE]
  d$AnalysisID <- factor(as.character(d$AnalysisID), levels = ids)
  labels <- stats::setNames(ids, ids)
  plot_data <- d
  notes <- character()
  if (y_scale == "zscore") {
    plot_data$ZScoreAvailable <- TRUE
    for (id in ids) {
      use <- as.character(plot_data$AnalysisID) == id & is.finite(plot_data$DisplayValue)
      sd_value <- if (sum(use) >= 2L) stats::sd(plot_data$DisplayValue[use]) else NA_real_
      if (is.finite(sd_value) && sd_value > 0) plot_data$DisplayValue[use] <- (plot_data$DisplayValue[use] - mean(plot_data$DisplayValue[use])) / sd_value
      else { plot_data$ZScoreAvailable[as.character(plot_data$AnalysisID) == id] <- FALSE; notes <- c(notes, paste0("Display-only z-score unavailable for ", id, "; original displayed values were retained for this facet.")) }
    }
  }
  plot_data$PanelLabel <- unname(labels[as.character(plot_data$AnalysisID)])
  plot_data$Group <- factor(as.character(plot_data$Group), levels = unique(as.character(long_data$Group)))
  display <- plot_data[is.finite(plot_data$DisplayValue), , drop = FALSE]
  safe <- interaction(as.character(display$PanelLabel), as.character(display$Group), drop = TRUE)
  safe_counts <- table(safe)
  distinct_counts <- tapply(display$DisplayValue, safe, function(x) length(unique(x)))
  safe_keys <- names(safe_counts)[safe_counts >= 3L & distinct_counts >= 2L]
  display$key <- interaction(as.character(display$PanelLabel), as.character(display$Group), drop = TRUE)
  violin_data <- display[as.character(display$key) %in% safe_keys, , drop = FALSE]
  unsafe_keys <- setdiff(unique(as.character(display$key)), safe_keys)
  if (length(unsafe_keys)) notes <- c(notes, paste0("Violin density unavailable for ", paste(unsafe_keys, collapse = ", "), "; finite points were retained."))
  include_points <- mode %in% c("points", "boxplot_points", "violin_points") || (mode == "violin" && length(unsafe_keys) > 0L)
  group_levels <- levels(plot_data$Group)
  colors <- stats::setNames(sci_palette(length(group_levels), palette), group_levels)
  aes_base <- ggplot2::aes(x = Group, y = DisplayValue, fill = Group, color = Group)
  p <- ggplot2::ggplot(display, aes_base)
  if (isTRUE(subject_lines)) {
    line_data <- protein_explorer_subject_line_data(plot_data, group_order = group_levels)
    if (nrow(line_data) > 0L) { line_data$PanelLabel <- unname(labels[as.character(line_data$AnalysisID)]); p <- p + ggplot2::geom_line(data = line_data, ggplot2::aes(x = Group, y = DisplayValue, group = EdgeID), inherit.aes = FALSE, color = "#777777", alpha = 0.55, linewidth = 0.35) }
  }
  if (mode %in% c("boxplot", "boxplot_points")) p <- p + ggplot2::geom_boxplot(na.rm = TRUE, outlier.shape = NA, width = 0.62, linewidth = 0.3)
  if (mode %in% c("violin", "violin_points") && nrow(violin_data) > 0L) p <- p + ggplot2::geom_violin(data = violin_data, aes_base, inherit.aes = FALSE, na.rm = TRUE, trim = FALSE, alpha = 0.35, linewidth = 0.25)
  if (include_points) p <- p + ggplot2::geom_jitter(data = display, aes_base, inherit.aes = FALSE, na.rm = TRUE, width = 0.08, height = 0, size = point_size, alpha = 0.85)
  summaries <- protein_explorer_group_summaries(plot_data); summaries$PanelLabel <- unname(labels[as.character(summaries$AnalysisID)])
  if (summary_overlay != "none") {
    valid_mean <- summaries[is.finite(summaries$Mean), , drop = FALSE]
    if (nrow(valid_mean)) p <- p + ggplot2::geom_point(data = valid_mean, ggplot2::aes(x = Group, y = Mean), inherit.aes = FALSE, shape = 23, size = 2.0, fill = "white", color = "black")
    if (summary_overlay %in% c("mean_sd", "mean_sem")) { error_col <- if (summary_overlay == "mean_sd") "SD" else "SEM"; e <- summaries[is.finite(summaries$Mean) & is.finite(summaries[[error_col]]), , drop = FALSE]; if (nrow(e)) p <- p + ggplot2::geom_errorbar(data = e, ggplot2::aes(x = Group, ymin = Mean - .data[[error_col]], ymax = Mean + .data[[error_col]]), inherit.aes = FALSE, width = 0.16, linewidth = 0.3) }
  }
  p <- p + ggplot2::scale_fill_manual(values = colors, drop = FALSE) + ggplot2::scale_color_manual(values = colors, drop = FALSE) + ggplot2::scale_x_discrete(drop = FALSE, labels = ggplot2::label_wrap_gen(width = 14)) + ggplot2::facet_wrap(~PanelLabel, ncol = columns, scales = if (y_scale == "common") "fixed" else "free_y", labeller = ggplot2::labeller(PanelLabel = ggplot2::label_wrap_gen(width = 28))) + theme_sci() + ggplot2::labs(x = NULL, y = if (y_scale == "zscore") "Display-only z-score" else protein_explorer_axis(long_data), fill = "Group", color = "Group") + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 25, hjust = 1, vjust = 1, size = 8), strip.text = ggplot2::element_text(size = 8), legend.position = if (length(ids) > 1L) "bottom" else "right", legend.box = "horizontal", panel.spacing = grid::unit(0.9, "lines"), plot.margin = ggplot2::margin(8, 8, 8, 8))
  attr(p, "protein_explorer_panel_data") <- plot_data
  attr(p, "protein_explorer_panel_summary") <- summaries
  attr(p, "protein_explorer_panel_notes") <- unique(notes)
  attr(p, "protein_explorer_panel_y_scale") <- y_scale
  p
}

protein_explorer_safe_run_directory <- function(parent_dir) {
  dir.create(parent_dir, recursive = TRUE, showWarnings = FALSE)
  existing <- list.files(parent_dir, pattern = "^run_[0-9]{3}$", full.names = FALSE)
  numbers <- suppressWarnings(as.integer(sub("^run_", "", existing)))
  next_number <- if (length(numbers) && any(is.finite(numbers))) max(numbers, na.rm = TRUE) + 1L else 1L
  path <- file.path(parent_dir, sprintf("run_%03d", next_number))
  dir.create(path, recursive = TRUE, showWarnings = FALSE)
  path
}

protein_explorer_export_tables <- function(observations, lookup_resolution, output_dir, exploratory_statistics = NULL, export_csv = TRUE, pair_report = NULL) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  names <- c("lookup_resolution", "observations_long", "matrix", "group_summary", "missingness", "subject_pair_report", "subject_pair_detail", "exploratory_statistics")
  paths <- file.path(output_dir, paste0("protein_explorer_", names, ".csv"))
  if (!isTRUE(export_csv)) { unlink(paths[file.exists(paths)], force = TRUE); return(character()) }
  if (is.null(pair_report)) pair_report <- protein_explorer_subject_pair_report(observations)
  ids <- unique(as.character(observations$AnalysisID)); samples <- unique(as.character(observations$SampleID))
  mat <- matrix(NA_real_, nrow = length(ids), ncol = length(samples), dimnames = list(ids, samples))
  for (i in seq_len(nrow(observations))) mat[as.character(observations$AnalysisID[[i]]), as.character(observations$SampleID[[i]])] <- observations$Quantity[[i]]
  matrix_df <- data.frame(AnalysisID = rownames(mat), mat, check.names = FALSE, stringsAsFactors = FALSE)
  tables <- list(
    lookup_resolution = lookup_resolution %||% protein_explorer_empty_resolution(), observations_long = observations,
    matrix = matrix_df, group_summary = protein_explorer_group_summaries(observations),
    missingness = protein_explorer_missingness(observations), subject_pair_report = pair_report$summary,
    subject_pair_detail = pair_report$detail %||% data.frame(),
    exploratory_statistics = exploratory_statistics %||% data.frame()
  )
  write_these <- seq_along(paths)
  if (is.null(exploratory_statistics) || !nrow(exploratory_statistics)) write_these <- setdiff(write_these, which(names == "exploratory_statistics"))
  for (i in write_these) {
    if (requireNamespace("data.table", quietly = TRUE)) data.table::fwrite(tables[[i]], paths[[i]]) else utils::write.csv(tables[[i]], paths[[i]], row.names = FALSE, na = "")
  }
  paths[file.exists(paths)]
}

protein_explorer_snapshot_state <- function(data, sample_metadata, selected_analysis_ids, settings = list()) {
  mat <- protein_explorer_as_matrix(data)
  meta <- normalize_sample_metadata(sample_metadata)
  list(
    source = list(input_file = data$input_file %||% "", input_family = data$input_family %||% data$input_source %||% "", row_id = data$row_id %||% "", zero_mode = data$missingness_mode %||% ""),
    row_ids = rownames(mat), sample_ids = colnames(mat), quantity = unname(mat),
    sample_metadata = meta[, c("original_name", "display_name", "group_suffix", "group", "Subject"), drop = FALSE],
    selected_analysis_ids = as.character(selected_analysis_ids), settings = settings
  )
}

protein_explorer_snapshot_matches <- function(snapshot, current_state) is.list(snapshot) && identical(snapshot$state %||% snapshot, current_state)

protein_explorer_test_values <- function(long_data, analysis_id, group) {
  d <- long_data[as.character(long_data$AnalysisID) == analysis_id & as.character(long_data$Group) == group, , drop = FALSE]
  list(all = d, finite = d[is.finite(d$DisplayValue), , drop = FALSE])
}

protein_explorer_raw_ratio <- function(a, b, scale = "raw") {
  if (scale == "already_log2") return(list(value = NA_real_, reason = "Raw mean ratio unavailable for already-log2 input."))
  a <- a[is.finite(a)]; b <- b[is.finite(b)]
  mean_a <- if (length(a) > 0L) mean(a) else NA_real_; mean_b <- if (length(b) > 0L) mean(b) else NA_real_
  if (!is.finite(mean_a) || !is.finite(mean_b) || mean_a <= 0 || mean_b <= 0) return(list(value = NA_real_, reason = "Raw mean ratio is unavailable because both corresponding raw means must be finite and > 0; no pseudocount was added."))
  list(value = log2(mean_b / mean_a), reason = NA_character_)
}

protein_explorer_not_testable <- function(analysis_id, group_a, group_b, scale, method, reason, n_a = NA_integer_, n_b = NA_integer_, complete = NA_integer_, structural = NA_integer_, incomplete = NA_integer_, unmatched = NA_integer_) {
  data.frame(AnalysisID = analysis_id, GroupA = group_a, GroupB = group_b, TestMethod = method, Scale = scale,
    Effect = NA_real_, EffectType = NA_character_, RawLog2MeanRatio = NA_real_, Statistic = NA_real_, DF = NA_real_,
    P.Value = NA_real_, Status = "not_testable", Reason = reason, N_A = n_a, N_B = n_b,
    StructuralPairN = structural, CompletePairN = complete, IncompletePairN = incomplete,
    UnmatchedSubjectN = unmatched, ExcludedIncompleteN = incomplete, stringsAsFactors = FALSE)
}

protein_explorer_unpaired_test <- function(long_data, group_a, group_b, analysis_id = NULL) {
  ids <- unique(as.character(long_data$AnalysisID)); analysis_id <- analysis_id %||% if (length(ids) == 1L) ids[[1L]] else NULL
  if (is.null(analysis_id) || !analysis_id %in% ids) stop("Unpaired Explorer test requires exactly one selected AnalysisID.")
  scale <- unique(as.character(long_data$DisplayScale))[[1L]]
  a <- protein_explorer_test_values(long_data, analysis_id, group_a)$finite$DisplayValue
  b <- protein_explorer_test_values(long_data, analysis_id, group_b)$finite$DisplayValue
  if (identical(group_a, group_b)) return(protein_explorer_not_testable(analysis_id, group_a, group_b, scale, "Welch t-test", "The two selected groups must be different.", length(a), length(b)))
  if (length(a) < 2L || length(b) < 2L) return(protein_explorer_not_testable(analysis_id, group_a, group_b, scale, "Welch t-test", "Welch t-test requires at least 2 finite observed samples in each selected group.", length(a), length(b)))
  fit <- tryCatch(stats::t.test(b, a, alternative = "two.sided", paired = FALSE, var.equal = FALSE), error = function(e) e)
  effect <- mean(b) - mean(a); ratio <- protein_explorer_raw_ratio(protein_explorer_test_values(long_data, analysis_id, group_a)$finite$Quantity, protein_explorer_test_values(long_data, analysis_id, group_b)$finite$Quantity, scale)
  if (inherits(fit, "error") || !is.finite(fit$p.value)) return(protein_explorer_not_testable(analysis_id, group_a, group_b, scale, "Welch t-test", if (inherits(fit, "error")) conditionMessage(fit) else "Welch t-test returned a non-finite P-value for these observations.", length(a), length(b)))
  data.frame(AnalysisID = analysis_id, GroupA = group_a, GroupB = group_b, TestMethod = "Welch t-test", Scale = scale,
    Effect = effect, EffectType = "mean_difference", RawLog2MeanRatio = ratio$value, Statistic = unname(fit$statistic), DF = unname(fit$parameter),
    P.Value = unname(fit$p.value), Status = "ok", Reason = ifelse(is.na(ratio$reason), "", ratio$reason), N_A = length(a), N_B = length(b), CompletePairN = NA_integer_, stringsAsFactors = FALSE)
}

protein_explorer_paired_test <- function(long_data, group_a, group_b, analysis_id = NULL) {
  ids <- unique(as.character(long_data$AnalysisID)); analysis_id <- analysis_id %||% if (length(ids) == 1L) ids[[1L]] else NULL
  if (is.null(analysis_id) || !analysis_id %in% ids) stop("Paired Explorer test requires exactly one selected AnalysisID.")
  scale <- unique(as.character(long_data$DisplayScale))[[1L]]
  if (identical(group_a, group_b)) return(protein_explorer_not_testable(analysis_id, group_a, group_b, scale, "Explorer true paired t-test", "The two selected groups must be different."))
  if (!"Subject" %in% colnames(long_data)) return(protein_explorer_not_testable(analysis_id, group_a, group_b, scale, "Explorer true paired t-test", "Subject metadata is unavailable; no paired test was run."))
  a <- protein_explorer_test_values(long_data, analysis_id, group_a)$all
  b <- protein_explorer_test_values(long_data, analysis_id, group_b)$all
  selected <- rbind(a, b)
  subject <- trimws(as.character(selected$Subject)); subject[is.na(subject) | !nzchar(subject)] <- NA_character_; selected$Subject <- subject
  if (anyNA(selected$Subject)) return(protein_explorer_not_testable(analysis_id, group_a, group_b, scale, "Explorer true paired t-test", "Blank Subject values prevent structurally valid exact pairing; no unpaired fallback was used.", sum(is.finite(a$DisplayValue)), sum(is.finite(b$DisplayValue))))
  cell_key <- paste(selected$Subject, as.character(selected$Group), sep = "\u001f")
  duplicate_cells <- unique(cell_key[duplicated(cell_key)])
  if (length(duplicate_cells) > 0L) return(protein_explorer_not_testable(analysis_id, group_a, group_b, scale, "Explorer true paired t-test", "Duplicate Subject x Group cells are invalid for true pairing; samples were not aggregated.", n_a = sum(is.finite(a$DisplayValue)), n_b = sum(is.finite(b$DisplayValue))))
  subjects <- intersect(unique(as.character(a$Subject)), unique(as.character(b$Subject)))
  unmatched_n <- length(setdiff(union(unique(as.character(a$Subject)), unique(as.character(b$Subject))), subjects))
  if (length(subjects) == 0L) return(protein_explorer_not_testable(analysis_id, group_a, group_b, scale, "Explorer true paired t-test", "No Subject occurs exactly once in both selected groups.", n_a = sum(is.finite(a$DisplayValue)), n_b = sum(is.finite(b$DisplayValue)), complete = 0L, structural = 0L, incomplete = 0L, unmatched = unmatched_n))
  pa <- a[match(subjects, a$Subject), , drop = FALSE]; pb <- b[match(subjects, b$Subject), , drop = FALSE]
  complete <- is.finite(pa$DisplayValue) & is.finite(pb$DisplayValue)
  complete_n <- sum(complete); incomplete_n <- length(subjects) - complete_n
  if (complete_n < 3L) return(protein_explorer_not_testable(analysis_id, group_a, group_b, scale, "Explorer true paired t-test", paste0("At least 3 complete observed Subject pairs are required; found ", complete_n, ". Incomplete pairs were excluded without imputation."), sum(is.finite(a$DisplayValue)), sum(is.finite(b$DisplayValue)), complete_n, length(subjects), incomplete_n, unmatched_n))
  av <- pa$DisplayValue[complete]; bv <- pb$DisplayValue[complete]
  fit <- tryCatch(stats::t.test(bv, av, alternative = "two.sided", paired = TRUE), error = function(e) e)
  ratio <- protein_explorer_raw_ratio(pa$Quantity[complete], pb$Quantity[complete], scale)
  if (inherits(fit, "error") || !is.finite(fit$p.value)) return(protein_explorer_not_testable(analysis_id, group_a, group_b, scale, "Explorer true paired t-test", if (inherits(fit, "error")) conditionMessage(fit) else "Paired t-test returned a non-finite P-value for these observations.", sum(is.finite(a$DisplayValue)), sum(is.finite(b$DisplayValue)), complete_n, length(subjects), incomplete_n, unmatched_n))
  pairs <- data.frame(Subject = subjects, GroupA_Value = pa$DisplayValue, GroupB_Value = pb$DisplayValue, CompleteObservedPair = complete, stringsAsFactors = FALSE)
  result <- data.frame(AnalysisID = analysis_id, GroupA = group_a, GroupB = group_b, TestMethod = "Explorer true paired t-test", Scale = scale,
    Effect = mean(bv - av), EffectType = "complete_pair_mean_difference", RawLog2MeanRatio = ratio$value, Statistic = unname(fit$statistic), DF = unname(fit$parameter),
    P.Value = unname(fit$p.value), Status = "ok", Reason = ifelse(is.na(ratio$reason), "", ratio$reason), N_A = sum(is.finite(a$DisplayValue)), N_B = sum(is.finite(b$DisplayValue)),
    StructuralPairN = length(subjects), CompletePairN = complete_n, IncompletePairN = incomplete_n, ExcludedIncompleteN = incomplete_n, stringsAsFactors = FALSE)
  result$Pairs <- list(pairs)
  result
}

protein_explorer_panel_bh <- function(test_results, selected_analysis_ids = NULL, group_a = NULL, group_b = NULL) {
  if (!is.data.frame(test_results) || !all(c("AnalysisID", "P.Value") %in% colnames(test_results))) stop("Panel BH requires AnalysisID and P.Value columns.")
  if (anyDuplicated(test_results$AnalysisID)) stop("Panel BH requires one result row per selected AnalysisID.")
  ids <- as.character(selected_analysis_ids %||% test_results$AnalysisID)
  if (length(ids) == 0L || anyDuplicated(ids) || !all(ids %in% test_results$AnalysisID)) stop("Panel BH selected AnalysisIDs must be a unique predefined subset of test results.")
  out <- test_results[match(ids, test_results$AnalysisID), , drop = FALSE]
  if (all(c("GroupA", "GroupB") %in% colnames(out))) {
    comparison <- unique(paste(out$GroupA, out$GroupB, sep = "\u001f"))
    if (length(comparison) > 1L) stop("Panel BH requires one predefined comparison across selected results.")
    if (!is.null(group_a) && !identical(as.character(out$GroupA[[1L]]), as.character(group_a))) stop("Panel BH group A does not match the result comparison.")
    if (!is.null(group_b) && !identical(as.character(out$GroupB[[1L]]), as.character(group_b))) stop("Panel BH group B does not match the result comparison.")
  }
  valid <- is.finite(out$P.Value) & out$P.Value >= 0 & out$P.Value <= 1
  if ("Status" %in% colnames(out)) valid <- valid & out$Status == "ok"
  out$Panel_BH_P.Value <- NA_real_; out$Panel_BH_P.Value[valid] <- stats::p.adjust(out$P.Value[valid], method = "BH")
  out$TestedN <- sum(valid); out$AdjustmentN <- sum(valid); out$AdjustmentScope <- "selected_proteins_within_comparison"; out$AdjustmentLabel <- "BH within selected protein panel"; out$Exploratory <- TRUE
  if (!is.null(group_a)) out$ComparisonGroupA <- group_a
  if (!is.null(group_b)) out$ComparisonGroupB <- group_b
  out
}

protein_explorer_result <- function(lookup, observations, plot = NULL, exploratory_test = NULL) {
  summaries <- protein_explorer_summary(observations)
  structure(list(lookup = lookup, observations = observations, group_summary = summaries$group_summary,
    missingness = summaries$missingness, exploratory_test = exploratory_test, plot = plot,
    export = list(lookup_resolution = lookup$resolution, observations_long = observations, group_summary = summaries$group_summary, missingness = summaries$missingness)), class = "protein_explorer_result")
}

# Descriptive aliases keep the public core easy to discover without creating a
# second identity or statistical implementation.
build_protein_identifier_index <- build_protein_explorer_index
resolve_protein_identifier <- resolve_protein_explorer_lookup
select_protein_identifier_candidate <- select_protein_explorer_candidate
make_protein_explorer_long_data <- protein_explorer_long_data
summarize_protein_explorer <- protein_explorer_group_summaries
plot_protein_explorer <- protein_explorer_plot
run_protein_explorer_welch_test <- protein_explorer_unpaired_test
run_protein_explorer_paired_test <- protein_explorer_paired_test
adjust_explorer_bh <- protein_explorer_panel_bh
