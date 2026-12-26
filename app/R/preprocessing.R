# Shared expression preprocessing; behavior retained from V2.0.3
preprocess_expr <- function(mat, log2_transform = TRUE, min_valid_fraction = 0.5) {
  mat <- as.matrix(mat)
  mode(mat) <- "numeric"
  mat <- mat[rowSums(!is.na(mat)) > 0, , drop = FALSE]
  if (log2_transform) mat <- log2(mat + 1)
  keep_n <- max(1, ceiling(ncol(mat) * min_valid_fraction))
  mat <- mat[rowSums(!is.na(mat)) >= keep_n, , drop = FALSE]
  imp <- t(apply(mat, 1, function(x) { x[is.na(x)] <- median(x, na.rm = TRUE); x }))
  imp[complete.cases(imp), , drop = FALSE]
}

# 定量图独立选择尺度，保留旧版 Rank 的 log2、log10 参数含义。
abundance_labels <- c(log2p1 = "log2(abundance + 1)", log2_raw = "log2(abundance)",
                      already_log2 = "Already log2", log10 = "log10(abundance + 1)")

transform_abundance <- function(x, mode = "log2p1") {
  if (length(mode) != 1L || !mode %in% names(abundance_labels)) stop("Unknown abundance transformation.")
  if (any(is.nan(x) | is.infinite(x))) stop("Abundance contains NaN or infinity. Check the input matrix.")
  if (mode == "already_log2") return(x)
  if (any(x < 0, na.rm = TRUE)) stop("Negative raw abundance. Select Already log2 only for previously transformed data.")
  if (mode == "log2_raw") {
    zeros <- sum(x == 0, na.rm = TRUE)
    if (zeros > 0) stop("Log2(x) requires positive abundances. Observed zeros: ", zeros,
                        ". Review zero handling or select Log2(x + 1).")
    return(log2(x))
  }
  if (mode == "log10") log10(x + 1) else log2(x + 1)
}

# 只转换一次，筛选与按行中位数填补仍由原函数执行。
prepare_plot_expr <- function(mat, mode, min_valid_fraction) {
  preprocess_expr(transform_abundance(as.matrix(mat), mode), FALSE, min_valid_fraction)
}

# V2.2 DA input preparation. This is intentionally independent from
# preprocess_expr(): it never imputes, mutates the imported matrix, or changes
# the legacy preprocessing contract.
prepare_da_input <- function(data, sample_metadata = NULL, selected_sample_ids = NULL,
                             scale = c("raw_linear", "already_log2", "raw_log2"), zero_mode = NULL,
                             min_valid_fraction = 0, normalization = "none",
                             upstream_imputed = FALSE) {
  scale <- match.arg(scale)
  if (!is.numeric(min_valid_fraction) || length(min_valid_fraction) != 1L ||
      !is.finite(min_valid_fraction) || min_valid_fraction < 0 || min_valid_fraction > 1) {
    stop("DA valid fraction must be one finite number between 0 and 1.")
  }
  if (!identical(normalization, "none")) {
    stop("T1 DA input preparation supports normalization='none' only; no normalization or proDA engine is implemented yet.")
  }

  imported <- if (is.list(data) && !is.null(data$quantity)) data$quantity else data
  if (is.list(data) && is.null(sample_metadata)) sample_metadata <- data$sample_metadata
  if (!is.matrix(imported) && !is.data.frame(imported)) stop("DA input must be a numeric protein-by-sample matrix.")
  imported <- as.matrix(imported)
  if (!is.numeric(imported)) stop("DA input contains non-numeric values; invalid values are not silently converted to NA.")
  if (length(dim(imported)) != 2L || nrow(imported) == 0L || ncol(imported) == 0L) stop("DA input must be a non-empty protein-by-sample matrix.")
  if (is.null(rownames(imported)) || any(is.na(rownames(imported)) | !nzchar(rownames(imported))) || anyDuplicated(rownames(imported))) {
    stop("DA input requires unique, non-blank AnalysisID row names.")
  }
  if (is.null(colnames(imported)) || any(is.na(colnames(imported)) | !nzchar(colnames(imported))) || anyDuplicated(colnames(imported))) {
    stop("DA input requires unique, non-blank immutable sample identity column names.")
  }
  if (any(!is.na(imported) & !is.finite(imported))) {
    stop("DA input contains non-finite observed values; invalid values must be corrected before analysis.")
  }
  imputed_marked <- isTRUE(upstream_imputed) || (is.list(data) && (
    isTRUE(data$imputed) || isTRUE(data$is_imputed) ||
    isTRUE(data$provenance$imputation$applied)
  ))
  if (imputed_marked) {
    stop("DA input must be an explicitly non-imputed imported matrix; conventional imputation is not accepted.")
  }

  if (is.null(sample_metadata)) {
    sample_metadata <- data.frame(
      original_name = colnames(imported), display_name = colnames(imported),
      group_suffix = "1", group = "Group1", Subject = NA_character_,
      stringsAsFactors = FALSE
    )
  }
  validation <- validate_sample_metadata(sample_metadata, matrix_sample_ids = colnames(imported), selected_sample_ids = selected_sample_ids)
  if (!isTRUE(validation$valid_for_unpaired)) stop("Invalid sample metadata for DA input: ", validation$reason)
  meta <- validation$sample_metadata
  selected <- validation$selected_sample_ids
  if (length(selected) == 0L) stop("At least one model sample must be selected.")
  selected_idx <- match(selected, colnames(imported))
  if (anyNA(selected_idx)) stop("Selected sample identities could not be matched to the imported matrix.")
  imported_selected <- imported[, selected_idx, drop = FALSE]

  missing_mask <- if (is.list(data) && !is.null(data$missingness_matrix)) data$missingness_matrix else is.na(imported)
  if (!is.matrix(missing_mask) || !identical(dim(missing_mask), dim(imported)) ||
      !identical(rownames(missing_mask), rownames(imported)) || !identical(colnames(missing_mask), colnames(imported))) {
    stop("Imported missingness mask must have the same rows and immutable sample columns as the input matrix.")
  }
  missing_mask <- missing_mask[, selected_idx, drop = FALSE]
  if (!isTRUE(all.equal(as.logical(missing_mask), as.logical(is.na(imported_selected))))) {
    stop("Imported missingness mask does not match the imported NA positions; no silent missing-value reinterpretation is allowed.")
  }

  source_zero_mode <- if (is.list(data)) data$missingness_mode else NULL
  zero_mode <- zero_mode %||% source_zero_mode
  if (is.null(zero_mode) || length(zero_mode) != 1L || is.na(zero_mode) || !nzchar(as.character(zero_mode))) {
    stop("DA input zero provenance must be explicitly declared (for example source_defined, zero_is_value, or zero_is_missing).")
  }
  zero_mode <- as.character(zero_mode)
  if (!zero_mode %in% c("source_defined", "zero_is_value", "zero_is_missing", "not_applicable")) {
    stop("Unsupported DA input zero provenance: ", zero_mode)
  }
  if (zero_mode == "zero_is_missing" && any(imported_selected == 0, na.rm = TRUE)) {
    stop("zero_is_missing input contains observed zero values; use the existing importer to establish its missingness matrix before DA preparation.")
  }

  if (scale == "raw_log2" && any(imported_selected <= 0, na.rm = TRUE)) stop("Raw log2 requires strictly positive observed abundances. Review zero handling.")
  if (scale == "raw_linear" && any(imported_selected < 0, na.rm = TRUE)) {
    stop("Raw linear abundance cannot contain negative observed values.")
  }
  observed_n <- rowSums(!is.na(imported_selected))
  required_n <- max(1L, ceiling(ncol(imported_selected) * min_valid_fraction))
  all_missing <- observed_n == 0L
  fraction_excluded <- !all_missing & observed_n < required_n
  keep <- !all_missing & !fraction_excluded
  ids <- rownames(imported_selected)
  exclusion_reason <- rep(NA_character_, length(ids))
  exclusion_reason[all_missing] <- "all_missing"
  exclusion_reason[fraction_excluded] <- paste0("valid_fraction_below_", format(min_valid_fraction, trim = TRUE))
  filter_table <- data.frame(
    AnalysisID = ids,
    ObservedN = as.integer(observed_n),
    RequiredObservedN = as.integer(required_n),
    Eligible = keep,
    ExclusionReason = exclusion_reason,
    stringsAsFactors = FALSE
  )

  eligible_imported <- imported_selected[keep, , drop = FALSE]
  transformed <- switch(scale, raw_linear = log2(eligible_imported + 1), raw_log2 = log2(eligible_imported), already_log2 = eligible_imported)
  storage.mode(transformed) <- "numeric"
  selected_meta <- meta[match(selected, meta$original_name), , drop = FALSE]
  rownames(selected_meta) <- NULL
  provenance <- list(
    input_scale = scale,
    transform = switch(scale, raw_linear = "log2(x + 1)", raw_log2 = "log2(x)", already_log2 = "none_already_log2"),
    output_scale = if (scale == "raw_linear") "log2p1" else "log2",
    zero_mode = zero_mode,
    imported_missing_mask = missing_mask,
    sample_universe = selected,
    selected_sample_count = length(selected),
    filter = list(
      valid_fraction = min_valid_fraction,
      required_observed_n = as.integer(required_n),
      eligible_proteins = ids[keep],
      excluded_proteins = ids[!keep],
      exclusion_reasons = stats::setNames(exclusion_reason[!keep], ids[!keep])
    ),
    normalization = list(method = "none", offsets = NULL),
    imputation = list(method = "none", applied = FALSE)
  )
  list(
    fit_input = transformed,
    input_matrix = transformed,
    imported_matrix = imported_selected,
    imported_missing_mask = missing_mask,
    sample_metadata = selected_meta,
    validation = validation,
    selected_sample_ids = selected,
    eligible_proteins = ids[keep],
    excluded_proteins = filter_table[!keep, , drop = FALSE],
    filter_table = filter_table,
    scale = scale,
    zero_mode = zero_mode,
    normalization = "none",
    provenance = provenance
  )
}
