# V2.2 proDA E01 compatibility/input preparation and the validated production
# adapter.  The E01 section owns the frozen scale, zero, provenance, and
# normalization guards; the production section below consumes only successful
# E01 input and reuses the T4 design/contrast contracts.

proda_e01_runtime_metadata <- function() {
  package_info <- function(pkg) {
    available <- requireNamespace(pkg, quietly = TRUE)
    list(
      package = pkg,
      available = available,
      version = if (available) as.character(utils::packageVersion(pkg)) else NA_character_,
      path = if (available) normalizePath(find.package(pkg), winslash = "/", mustWork = TRUE) else NA_character_,
      built = if (available) as.character(utils::packageDescription(pkg, fields = "Built")) else NA_character_
    )
  }
  bioc_version <- if (requireNamespace("BiocManager", quietly = TRUE)) {
    as.character(BiocManager::version())
  } else {
    NA_character_
  }
  list(
    R = as.character(getRversion()),
    R_version_string = R.version.string,
    Bioconductor = bioc_version,
    packages = stats::setNames(lapply(c("proDA", "extraDistr", "limma", "Rcpp", "RcppArmadillo"), package_info),
                               c("proDA", "extraDistr", "limma", "Rcpp", "RcppArmadillo")),
    library_paths = .libPaths()
  )
}

proda_validated_runtime_status <- function(expected_r = "4.5.1", expected_bioc = "3.21",
                                           expected_proda = "1.22.1") {
  runtime <- proda_e01_runtime_metadata()
  if (!isTRUE(runtime$packages$proDA$available)) {
    return(list(available = FALSE, compatible = FALSE, runtime = runtime,
                message = "proDA is unavailable in the active R runtime."))
  }
  actual <- c(R = runtime$R, Bioconductor = runtime$Bioconductor,
              proDA = runtime$packages$proDA$version)
  expected <- c(R = expected_r, Bioconductor = expected_bioc, proDA = expected_proda)
  compatible <- identical(unname(actual), unname(expected))
  message <- if (compatible) {
    paste0("Validated proDA runtime: R ", actual[["R"]], ", Bioconductor ",
           actual[["Bioconductor"]], ", proDA ", actual[["proDA"]], ".")
  } else {
    paste0("Unsupported proDA runtime. ProteoPostZ T6 requires R ", expected_r,
           ", Bioconductor ", expected_bioc, ", proDA ", expected_proda,
           "; detected R ", actual[["R"]], ", Bioconductor ",
           actual[["Bioconductor"]], ", proDA ", actual[["proDA"]], ".")
  }
  list(available = TRUE, compatible = compatible, runtime = runtime,
       actual = actual, expected = expected, message = message)
}

proda_gui_imputation_status <- function(data) {
  if (!is.list(data)) return("unknown")
  provenance <- if (is.list(data$provenance)) data$provenance else list()
  imputation <- if (is.list(provenance$imputation)) provenance$imputation else list()
  if (isTRUE(data$imputed) || isTRUE(data$is_imputed) || isTRUE(imputation$applied)) return("present")
  declared <- provenance$imputation_status %||% data$imputation_status
  if (!is.null(declared)) return(match.arg(as.character(declared), c("confirmed_absent", "present", "unknown")))
  if (isFALSE(data$imputed) || isFALSE(data$is_imputed) || isFALSE(imputation$applied)) return("confirmed_absent")
  # rv$data is an importer-produced snapshot.  No declaration is treated as
  # confirmed absent only for this immutable source snapshot; an explicit
  # unknown/present declaration above always wins and is rejected by E01.
  "confirmed_absent"
}

proda_prepare_da_input <- function(data, sample_metadata = NULL, selected_sample_ids = NULL,
                                   scale = c("raw_linear", "already_log2"), zero_mode = NULL,
                                   min_valid_fraction = 0,
                                   normalization = c("none", "proDA_median_normalization")) {
  scale <- match.arg(scale)
  normalization <- match.arg(normalization)
  payload <- data
  if (!is.list(payload)) payload <- list(quantity = payload)
  if (!is.null(sample_metadata)) payload$sample_metadata <- sample_metadata
  if (is.null(payload$missingness_matrix) && !is.null(payload$quantity)) {
    payload$missingness_matrix <- is.na(payload$quantity)
  }
  payload$provenance <- if (is.list(payload$provenance)) payload$provenance else list()
  status <- proda_gui_imputation_status(payload)
  prepared <- proda_e01_prepare_input(
    payload, selected_sample_ids = selected_sample_ids, scale = scale,
    zero_mode = zero_mode, min_valid_fraction = min_valid_fraction,
    normalization = normalization, imputation_status = status
  )
  if (!is.null(payload$meta)) prepared$meta <- payload$meta
  prepared$sample_metadata <- sample_metadata
  prepared$scale <- scale
  prepared$zero_mode <- zero_mode
  prepared
}

proda_e01_stop <- function(message, reason_code, provenance) {
  condition <- structure(
    list(message = as.character(message), reason_code = as.character(reason_code), provenance = provenance),
    class = c("proda_e01_rejection", "error", "condition")
  )
  stop(condition)
}

proda_e01_input_error <- function(message, reason_code = "PRODA_E01_INPUT_INVALID", provenance = NULL) {
  proda_e01_stop(message, reason_code, provenance %||% list(status = "rejected", reason_code = reason_code))
}

proda_e01_zero_message <- function(n, stage, language = "en") {
  n <- as.integer(n)
  if (identical(language, "zh")) {
    return(sprintf(
      paste0(
        "proDA 1.22.1 \u517c\u5bb9\u6027\u9650\u5236\uff1a\u5728 %s \u7684 log2 \u6570\u636e\u4e2d\u53d1\u73b0 %d ",
        "\u4e2a\u7cbe\u786e\u89c2\u6d4b\u96f6\u3002\u96f6\u5728 ProteoPostZ \u4e2d\u662f\u6709\u6548\u7684 log2 \u89c2\u6d4b\u503c\u3002",
        "\u7531\u4e8e proDA 1.22.1 \u5bf9\u96f6\u7684\u5904\u7406\u4f9d\u8d56\u5176\u4ed6\u4f4d\u7f6e\u662f\u5426\u5b58\u5728 NA\uff0c",
        "\u672c\u9002\u914d\u5668\u7edf\u4e00\u62d2\u7edd\u542b\u7cbe\u786e log2 \u96f6\u7684\u8f93\u5165\u3002",
        "\u672c\u6b21\u8fd0\u884c\u5df2\u505c\u6b62\uff0c\u672a\u6539\u5199\u89c2\u6d4b\u503c\u6216\u7f3a\u5931\u72b6\u6001\u3002"
      ),
      stage, n
    ))
  }
  sprintf(
    "proDA 1.22.1 compatibility limit: %d exact observed zero(s) were found at %s on the log2 scale. Zero is a valid observed log2 value in ProteoPostZ. This proDA adapter rejects exact log2 zeros whether or not other values are NA, because proDA 1.22.1 handles them inconsistently. The run was stopped without changing observed values or missingness.",
    n, stage
  )
}

proda_e01_provenance_base <- function(runtime, input_scale, transformation, normalization,
                                      zero_mode, imputation_status) {
  list(
    status = "rejected",
    input_scale = input_scale,
    transformation = transformation,
    normalization = normalization,
    original_zero_semantics = zero_mode %||% "unspecified",
    no_conventional_imputation = imputation_status,
    runtime = runtime,
    zero_compatibility_policy = "reject_exact_log2_zero_regardless_of_NA",
    input_modified = FALSE,
    zero_guard_translation = "none"
  )
}

proda_e01_guard_exact_zero <- function(x, stage, provenance, language = "en") {
  x <- as.matrix(x)
  zero_mask <- !is.na(x) & x == 0
  zero_count <- sum(zero_mask)
  if (zero_count == 0L) return(invisible(FALSE))
  provenance$status <- "rejected"
  provenance$reason_code <- "PRODA_LOG2_ZERO_UNSUPPORTED"
  provenance$zero_check_stage <- stage
  provenance$exact_zero_count <- as.integer(zero_count)
  provenance$genuine_na_count <- as.integer(sum(is.na(x)))
  proda_e01_stop(proda_e01_zero_message(zero_count, stage, language),
                 "PRODA_LOG2_ZERO_UNSUPPORTED", provenance)
}

proda_e01_validate_imputation_status <- function(data, imputation_status = NULL, upstream_imputed = NULL) {
  if (!is.null(imputation_status)) {
    imputation_status <- match.arg(imputation_status, c("confirmed_absent", "present", "unknown"))
  }
  if (isTRUE(upstream_imputed)) imputation_status <- "present"
  if (isFALSE(upstream_imputed) && is.null(imputation_status)) imputation_status <- "confirmed_absent"
  if (is.list(data)) {
    provenance <- if (is.list(data$provenance)) data$provenance else list()
    imputation <- if (is.list(provenance$imputation)) provenance$imputation else list()
    if (isTRUE(data$imputed) || isTRUE(data$is_imputed) || isTRUE(imputation$applied)) {
      imputation_status <- "present"
    } else if (isFALSE(data$imputed) || isFALSE(data$is_imputed) || isFALSE(imputation$applied)) {
      if (is.null(imputation_status)) imputation_status <- "confirmed_absent"
    }
    declared <- provenance$imputation_status %||% data$imputation_status
    if (!is.null(declared)) imputation_status <- match.arg(as.character(declared), c("confirmed_absent", "present", "unknown"))
  }
  imputation_status %||% "unknown"
}

proda_e01_prepare_input <- function(data, selected_sample_ids = NULL,
                                    scale = c("raw_linear", "already_log2"),
                                    zero_mode = NULL,
                                    min_valid_fraction = 0,
                                    normalization = c("none", "proDA_median_normalization"),
                                    imputation_status = NULL,
                                    upstream_imputed = NULL,
                                    language = c("en", "zh")) {
  scale <- match.arg(scale)
  normalization <- match.arg(normalization)
  language <- match.arg(language)
  if (!is.numeric(min_valid_fraction) || length(min_valid_fraction) != 1L ||
      !is.finite(min_valid_fraction) || min_valid_fraction < 0 || min_valid_fraction > 1) {
    stop("E01 valid fraction must be one finite number between 0 and 1.", call. = FALSE)
  }
  if (!requireNamespace("proDA", quietly = TRUE)) {
    stop("E01 requires the validated proDA package in the active runtime.", call. = FALSE)
  }

  imported <- if (is.list(data) && !is.null(data$quantity)) data$quantity else data
  if (!is.matrix(imported) && !is.data.frame(imported)) {
    stop("E01 input must be a numeric protein-by-sample matrix.", call. = FALSE)
  }
  imported <- as.matrix(imported)
  if (!is.numeric(imported) || length(dim(imported)) != 2L || nrow(imported) == 0L || ncol(imported) == 0L) {
    stop("E01 input must be a non-empty numeric protein-by-sample matrix.", call. = FALSE)
  }
  if (is.null(rownames(imported)) || anyNA(rownames(imported)) || any(!nzchar(rownames(imported))) || anyDuplicated(rownames(imported))) {
    stop("E01 input requires unique, non-blank AnalysisID row names.", call. = FALSE)
  }
  if (is.null(colnames(imported)) || anyNA(colnames(imported)) || any(!nzchar(colnames(imported))) || anyDuplicated(colnames(imported))) {
    stop("E01 input requires unique, non-blank immutable sample identity column names.", call. = FALSE)
  }

  imported_mask <- if (is.list(data) && !is.null(data$missingness_matrix)) data$missingness_matrix else is.na(imported)
  if (!is.matrix(imported_mask) || !identical(dim(imported_mask), dim(imported)) ||
      !identical(rownames(imported_mask), rownames(imported)) || !identical(colnames(imported_mask), colnames(imported)) ||
      !is.logical(imported_mask) || !identical(imported_mask, is.na(imported))) {
    stop("E01 imported missingness mask must exactly match the input NA positions.", call. = FALSE)
  }
  if (any(!is.na(imported) & !is.finite(imported))) {
    stop("E01 input contains non-finite observed values; invalid values must be corrected before analysis.", call. = FALSE)
  }

  selected <- selected_sample_ids %||% colnames(imported)
  selected <- as.character(selected)
  if (!length(selected) || anyDuplicated(selected) || anyNA(match(selected, colnames(imported)))) {
    stop("E01 selected sample identities must be unique and present in the imported matrix.", call. = FALSE)
  }
  selected_idx <- match(selected, colnames(imported))
  x <- imported[, selected_idx, drop = FALSE]
  missing_mask <- imported_mask[, selected_idx, drop = FALSE]
  zero_mode <- zero_mode %||% if (is.list(data)) data$missingness_mode else NULL
  imputation_status <- proda_e01_validate_imputation_status(data, imputation_status, upstream_imputed)
  runtime <- proda_e01_runtime_metadata()
  transformation <- if (identical(scale, "raw_linear")) "log2(x)" else "none_already_log2"
  normalization_provenance <- list(method = if (identical(normalization, "none")) "none" else "proDA::median_normalization")
  base <- proda_e01_provenance_base(runtime, scale, transformation, normalization_provenance, zero_mode, imputation_status)

  if (!identical(imputation_status, "confirmed_absent")) {
    code <- if (identical(imputation_status, "present")) "PRODA_CONVENTIONAL_IMPUTATION_FORBIDDEN" else "PRODA_IMPUTATION_STATUS_REQUIRED"
    message <- if (identical(imputation_status, "present")) {
      "The proDA E01 input is marked as conventionally imputed; the run was stopped before proDA without changing the input."
    } else {
      "The proDA E01 input must explicitly confirm that conventional imputation is absent; the run was stopped before proDA."
    }
    base$reason_code <- code
    base$zero_check_stage <- NA_character_
    base$exact_zero_count <- 0L
    base$genuine_na_count <- sum(is.na(x))
    proda_e01_stop(message, code, base)
  }

  if (identical(scale, "raw_linear")) {
    raw_zero <- !is.na(x) & x == 0
    raw_zero_count <- sum(raw_zero)
    if (raw_zero_count > 0L) {
      base$reason_code <- "PRODA_RAW_ZERO_INVALID"
      base$zero_check_stage <- "raw_input"
      base$exact_zero_count <- as.integer(raw_zero_count)
      base$genuine_na_count <- as.integer(sum(is.na(x)))
      proda_e01_stop(
        "proDA requires strictly positive observed raw abundances for log2(x). An observed raw zero cannot be log2-transformed. The run was stopped without converting zero to missing.",
        "PRODA_RAW_ZERO_INVALID", base
      )
    }
    if (any(!is.na(x) & x < 0)) {
      base$reason_code <- "PRODA_RAW_VALUE_INVALID"
      base$zero_check_stage <- "raw_input"
      base$exact_zero_count <- 0L
      base$genuine_na_count <- as.integer(sum(is.na(x)))
      proda_e01_stop(
        "proDA requires strictly positive observed raw abundances for log2(x). An observed negative raw abundance cannot be log2-transformed. The run was stopped without changing the input.",
        "PRODA_RAW_VALUE_INVALID", base
      )
    }
    transformed <- log2(x)
    zero_stage <- "log2_transform"
  } else {
    transformed <- x
    zero_stage <- "declared_log2_input"
  }

  proda_e01_guard_exact_zero(transformed, zero_stage, base, language)
  if (any(!is.na(transformed) & !is.finite(transformed))) {
    stop("E01 transformation produced a non-finite observed value.", call. = FALSE)
  }

  observed_n <- rowSums(!is.na(transformed))
  keep <- observed_n > 0L
  if (min_valid_fraction > 0) keep <- keep & observed_n >= max(1L, ceiling(ncol(transformed) * min_valid_fraction))
  excluded_ids <- rownames(transformed)[!keep]
  excluded <- data.frame(AnalysisID = excluded_ids,
                         ExclusionReason = ifelse(observed_n[!keep] == 0L, "all_missing", paste0("valid_fraction_below_", min_valid_fraction)),
                         stringsAsFactors = FALSE)
  fit_input <- transformed[keep, , drop = FALSE]
  fit_mask <- missing_mask[keep, , drop = FALSE]
  if (!nrow(fit_input)) stop("E01 input has no eligible proteins after fixed pre-fit filtering.", call. = FALSE)

  offsets <- stats::setNames(rep(0, ncol(fit_input)), colnames(fit_input))
  if (identical(normalization, "proDA_median_normalization")) {
    normalized <- proDA::median_normalization(fit_input)
    if (!is.matrix(normalized) || !identical(dim(normalized), dim(fit_input)) ||
        !identical(rownames(normalized), rownames(fit_input)) || !identical(colnames(normalized), colnames(fit_input))) {
      stop("proDA::median_normalization changed the E01 matrix dimensions or identities.", call. = FALSE)
    }
    offsets <- vapply(seq_len(ncol(fit_input)), function(j) {
      delta <- fit_input[, j] - normalized[, j]
      if (!all(is.na(delta) | abs(delta - stats::median(delta, na.rm = TRUE)) <= 1e-12)) {
        stop("proDA::median_normalization did not produce sample-wise offsets.", call. = FALSE)
      }
      stats::median(delta, na.rm = TRUE)
    }, numeric(1))
    names(offsets) <- colnames(fit_input)
    normalization_provenance$offsets <- offsets
    normalization_provenance$row_universe <- rownames(fit_input)
    normalization_provenance$missing_values <- "ignored"
    normalization_provenance$assumption <- "majority_protein_rows_unchanged"
    base$normalization <- normalization_provenance
    proda_e01_guard_exact_zero(normalized, "median_normalization", base, language)
    fit_input <- normalized
  } else {
    normalization_provenance$row_universe <- rownames(fit_input)
    normalization_provenance$offsets <- offsets
    base$normalization <- normalization_provenance
    proda_e01_guard_exact_zero(fit_input, "log2_transform", base, language)
  }

  if (!identical(dim(fit_input), dim(fit_mask)) || !identical(is.na(fit_input), fit_mask)) {
    stop("E01 normalization changed the imported missingness mask or matrix shape.", call. = FALSE)
  }
  if (any(!is.na(fit_input) & !is.finite(fit_input))) {
    stop("E01 fit input contains a new non-finite observed value.", call. = FALSE)
  }
  base$status <- "ready"
  base$reason_code <- NA_character_
  base$zero_check_stage <- NA_character_
  base$exact_zero_count <- 0L
  base$genuine_na_count <- as.integer(sum(is.na(fit_input)))
  base$selected_sample_ids <- selected
  base$eligible_proteins <- rownames(fit_input)
  structure(list(
    fit_input = fit_input,
    imported_matrix = x,
    imported_missing_mask = missing_mask,
    fit_missing_mask = fit_mask,
    eligible_proteins = rownames(fit_input),
    excluded_proteins = excluded,
    sample_ids = selected,
    provenance = base
  ), class = "proda_e01_input")
}

# Production proDA adapter.  The adapter accepts only a successful E01 input
# object and delegates sample/design/contrast validation to the T4 contracts.

proda_native_capture <- function(expr) {
  warnings <- character()
  value <- tryCatch(
    withCallingHandlers(force(expr), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }),
    error = function(e) structure(list(error = e), class = "proda_native_error")
  )
  list(value = value, warnings = unique(warnings))
}

proda_contrast_expression <- function(spec, design_report, tol = 1e-10) {
  weights <- stats::setNames(numeric(nrow(design_report$coefficient_map)), design_report$coefficient_map$InternalKey)
  weights[names(spec$Weights)] <- as.numeric(spec$Weights)
  subject_keys <- design_report$subject_coefficient_map$InternalKey
  if (length(subject_keys) && any(abs(weights[subject_keys]) > tol)) {
    stop("proDA contrast contains non-zero Subject nuisance weights.", call. = FALSE)
  }
  active <- weights[abs(weights) > tol]
  if (!length(active)) stop("proDA contrast has no non-zero biological weights.", call. = FALSE)
  if (any(!grepl("^[A-Za-z][A-Za-z0-9_.]*$", names(active)))) {
    stop("proDA contrast generation encountered an unsafe internal coefficient name.", call. = FALSE)
  }
  format_weight <- function(x) formatC(abs(x), digits = 17, format = "fg", flag = "#")
  terms <- vapply(seq_along(active), function(i) {
    sign <- if (active[[i]] < 0) "-" else "+"
    paste0(sign, format_weight(active[[i]]), "*", names(active)[[i]])
  }, character(1))
  expression <- paste0(terms, collapse = "")
  sub("^\\+", "", expression)
}

proda_reduced_group_model <- function(design_report) {
  x <- design_report$design
  subject_keys <- design_report$subject_coefficient_map$InternalKey
  subject <- if (length(subject_keys)) x[, subject_keys, drop = FALSE] else matrix(numeric(), nrow = nrow(x), ncol = 0L)
  reduced <- cbind(CommonGroup = rep(1, nrow(x)), subject)
  rownames(reduced) <- rownames(x)
  if (!da_full_rank(reduced)) stop("proDA reduced overall model is not full rank.", call. = FALSE)
  full_rank <- qr(x, tol = 1e-10)$rank
  reduced_rank <- qr(reduced, tol = 1e-10)$rank
  expected_df1 <- length(design_report$group_order) - 1L
  span_fit <- stats::lm.fit(x, reduced)
  span_error <- max(abs(span_fit$residuals), na.rm = TRUE)
  if (!is.finite(span_error) || span_error > 1e-10 || full_rank - reduced_rank != expected_df1) {
    stop("proDA overall reduced model is not the frozen group-equality nested hypothesis.", call. = FALSE)
  }
  list(matrix = reduced, df1 = expected_df1, span_error = span_error,
       full_rank = full_rank, reduced_rank = reduced_rank)
}

proda_validate_e01_fit_input <- function(da_input, design_report) {
  if (!inherits(da_input, "proda_e01_input") || !is.list(da_input$provenance) ||
      !identical(da_input$provenance$status, "ready")) {
    stop("Production proDA fitting requires a successful non-imputed E01 input preparation.", call. = FALSE)
  }
  if (!identical(da_input$provenance$zero_guard_translation, "none")) {
    stop("Production proDA fitting requires zero_guard_translation=none.", call. = FALSE)
  }
  if (!identical(da_input$provenance$no_conventional_imputation, "confirmed_absent")) {
    stop("Production proDA fitting requires explicit confirmation that conventional imputation is absent.", call. = FALSE)
  }
  y <- as.matrix(da_input$fit_input)
  included <- as.character(design_report$included_sample_ids)
  if (!length(included) || !all(included %in% colnames(y))) {
    stop("Production proDA input is missing one or more T4 included sample identities.", call. = FALSE)
  }
  y <- y[, match(included, colnames(y)), drop = FALSE]
  if (!identical(colnames(y), rownames(design_report$design))) {
    stop("Production proDA input and T4 design rows are not explicitly aligned.", call. = FALSE)
  }
  if (!identical(is.na(y), da_input$fit_missing_mask[, match(included, colnames(da_input$fit_missing_mask)), drop = FALSE])) {
    stop("Production proDA input missingness does not match the E01 mask.", call. = FALSE)
  }
  if (any(!is.na(y) & !is.finite(y)) || any(!is.na(y) & y == 0)) {
    stop("Production proDA input contains an invalid non-finite or exact-zero observed value after E01 preparation.", call. = FALSE)
  }
  eligible <- as.character(da_input$eligible_proteins %||% rownames(y))
  eligible <- intersect(rownames(y), eligible)
  if (!length(eligible)) stop("No E01-eligible proteins remain for the production proDA fit.", call. = FALSE)
  list(y = y[eligible, , drop = FALSE], eligible = eligible)
}

proda_validate_convergence <- function(fit, warnings = character()) {
  convergence <- proDA::convergence(fit)
  if (!is.list(convergence) || !isTRUE(convergence$successful)) {
    detail <- if (length(warnings)) paste(unique(warnings), collapse = " | ") else "no native warning was recorded"
    stop("proDA fit did not report successful convergence; run stopped. Diagnostics: ", detail, call. = FALSE)
  }
  convergence
}

proda_tested_rows <- function(native, eligible) {
  if (!is.data.frame(native) || !all(c("name", "pval", "diff", "t_statistic", "se", "df") %in% colnames(native))) {
    stop("Installed proDA contrast output is missing required native fields.", call. = FALSE)
  }
  index <- match(eligible, as.character(native$name))
  if (anyNA(index) || anyDuplicated(as.character(native$name))) {
    stop("proDA native contrast output cannot be aligned one-to-one to the eligible AnalysisID universe.", call. = FALSE)
  }
  native[index, , drop = FALSE]
}

proda_native_consistency <- function(native, tolerance = 1e-10) {
  valid <- is.finite(native$diff) & is.finite(native$se) & is.finite(native$t_statistic) & native$se != 0
  if (!any(valid)) return(list(valid = FALSE, checked = 0L, max_error = NA_real_))
  expected <- native$diff[valid] / native$se[valid]
  error <- abs(expected - native$t_statistic[valid])
  limit <- tolerance + 1e-8 * abs(expected)
  if (any(error > limit)) stop("proDA native diff/se does not match t_statistic within the frozen tolerance.", call. = FALSE)
  list(valid = TRUE, checked = sum(valid), max_error = max(error))
}

fit_da_proda <- function(da_input, design_report, contrasts, run_id = "RUN001",
                         effect_cutoff = 1, q_cutoff = 0.05) {
  if (!isTRUE(design_report$valid) || !isTRUE(design_report$full_rank)) {
    stop("Invalid structural design; proDA fitting was not attempted: ", design_report$failure_reason, call. = FALSE)
  }
  validation <- validate_contrast_specs(design_report, contrasts)
  if (!isTRUE(validation$valid)) {
    stop("Invalid contrast set: ", paste(validation$issues$Reason, collapse = " "), call. = FALSE)
  }
  if (!requireNamespace("proDA", quietly = TRUE)) stop("The proDA package is required for the V2.2 proDA engine.", call. = FALSE)
  prepared <- proda_validate_e01_fit_input(da_input, design_report)
  y <- prepared$y
  eligible <- prepared$eligible
  design_matrix <- design_report$design
  if (!identical(colnames(design_matrix), design_report$coefficient_map$InternalKey)) {
    stop("T4 design coefficient names are not aligned with the coefficient map.", call. = FALSE)
  }
  fit_capture <- proda_native_capture(proDA::proDA(
    y, design = design_matrix, data_is_log_transformed = TRUE,
    n_subsample = nrow(y), max_iter = 20, epsilon = 0.001
  ))
  if (inherits(fit_capture$value, "proda_native_error")) {
    stop("proDA fit failed before result mapping: ", conditionMessage(fit_capture$value$error), call. = FALSE)
  }
  fit <- fit_capture$value
  convergence <- proda_validate_convergence(fit, fit_capture$warnings)
  native_design <- proDA::design(fit)
  if (!identical(rownames(native_design), colnames(y)) || !identical(colnames(native_design), colnames(design_matrix))) {
    stop("proDA native design does not preserve the T4 sample/coefficient mapping.", call. = FALSE)
  }
  feature_parameters <- proDA::feature_parameters(fit)
  if (!all(eligible %in% rownames(feature_parameters))) stop("proDA feature diagnostics cannot be aligned to eligible proteins.", call. = FALSE)
  feature_parameters <- feature_parameters[eligible, , drop = FALSE]
  sample_table <- design_report$sample_table[match(colnames(y), design_report$sample_table$SampleID), , drop = FALSE]
  feature_meta <- da_feature_metadata(da_input, eligible)
  effect_type <- "modeled_log2_difference"
  effect_scale <- "log2"
  contrast_rows <- native_rows <- route_rows <- list()
  consistency <- list()
  all_warnings <- fit_capture$warnings

  for (spec in contrasts) {
    expression <- proda_contrast_expression(spec, design_report)
    tested_capture <- proda_native_capture(proDA::test_diff(
      fit, contrast = expression, pval_adjust_method = "BH", n_max = Inf
    ))
    all_warnings <- unique(c(all_warnings, tested_capture$warnings))
    if (inherits(tested_capture$value, "proda_native_error")) {
      stop("proDA contrast test failed for ", spec$ContrastID, ": ", conditionMessage(tested_capture$value$error), call. = FALSE)
    }
    native <- proda_tested_rows(tested_capture$value, eligible)
    consistency[[spec$ContrastID]] <- proda_native_consistency(native)
    p_value <- as.numeric(native$pval)
    valid <- is.finite(p_value) & p_value >= 0 & p_value <= 1 &
      is.finite(native$diff) & is.finite(native$t_statistic) & is.finite(native$se) &
      is.finite(native$df) & native$df > 0
    q_value <- rep(NA_real_, length(eligible))
    if (any(valid)) q_value[valid] <- stats::p.adjust(p_value[valid], method = "BH")
    reasons <- rep(NA_character_, length(eligible))
    reasons[!valid] <- ifelse(!is.finite(p_value[!valid]) | p_value[!valid] < 0 | p_value[!valid] > 1,
                              "proDA_native_p_value_unavailable", "proDA_native_statistic_unavailable")
    observed_n <- as.integer(feature_parameters[eligible, "n_obs"])
    n_approx <- as.numeric(feature_parameters[eligible, "n_approx"])
    counts_list <- lapply(seq_along(eligible), function(i) da_observation_counts(y[i, ], sample_table, design_report$group_order, design_report$subject_mode))
    native_out <- native
    native_out$ContrastID <- spec$ContrastID
    native_out$Method <- "proDA"
    native_out$native_adj_pval <- native$adj_pval
    native_rows[[length(native_rows) + 1L]] <- native_out
    contrast_rows[[length(contrast_rows) + 1L]] <- do.call(rbind, lapply(seq_along(eligible), function(i) {
      base <- feature_meta[i, , drop = FALSE]
      counts <- counts_list[[i]]
      base$AnalysisID <- eligible[[i]]
      base$RunID <- run_id
      base$ContrastID <- spec$ContrastID
      base$Contrast <- spec$Label
      base$Method <- "proDA"
      base$Effect <- if (valid[[i]]) native$diff[[i]] else NA_real_
      base$EffectType <- effect_type
      base$EffectScale <- effect_scale
      base$log2FC <- base$Effect
      base$Statistic <- if (valid[[i]]) native$t_statistic[[i]] else NA_real_
      base$StatisticType <- "proDA_Wald_t"
      base$P.Value <- if (valid[[i]]) p_value[[i]] else NA_real_
      base$adj.P.Val <- if (valid[[i]]) q_value[[i]] else NA_real_
      base$NativeAdjP.Val <- if (is.finite(native$adj_pval[[i]])) native$adj_pval[[i]] else NA_real_
      base$AdjustmentScope <- "proteins_within_contrast"
      base$Status <- if (valid[[i]]) "OK" else "NotTestable"
      base$Reason <- if (valid[[i]]) NA_character_ else reasons[[i]]
      base$Regulation <- if (valid[[i]]) da_classify(native$diff[[i]], q_value[[i]], effect_cutoff, q_cutoff) else "NotTestable"
      base$ObservedN <- observed_n[[i]]
      base$InformationN <- n_approx[[i]]
      base$SE <- if (valid[[i]]) native$se[[i]] else NA_real_
      base$DF <- if (valid[[i]]) native$df[[i]] else NA_real_
      base$EligibleN <- length(eligible)
      base$TestedN <- sum(valid)
      base$AdjustmentN <- sum(valid)
      base$ContrastExpression <- expression
      for (key in names(counts)[grepl("^ObservedN_G", names(counts))]) base[[key]] <- unname(counts[[key]])
      base$CompletePairN <- unname(counts[["CompletePairN"]])
      base
    }))
    route_rows[[length(route_rows) + 1L]] <- list(ContrastID = spec$ContrastID, expression = expression, statistic_type = "proDA_Wald_t")
  }

  contrast_results <- do.call(rbind, contrast_rows)
  rownames(contrast_results) <- NULL
  overall <- overall_native <- data.frame()
  overall_diagnostics <- NULL
  if (length(design_report$group_order) >= 3L) {
    reduced <- proda_reduced_group_model(design_report)
    overall_capture <- proda_native_capture(proDA::test_diff(
      fit, reduced_model = reduced$matrix, pval_adjust_method = "BH", n_max = Inf
    ))
    all_warnings <- unique(c(all_warnings, overall_capture$warnings))
    if (inherits(overall_capture$value, "proda_native_error")) {
      stop("proDA overall nested-model test failed: ", conditionMessage(overall_capture$value$error), call. = FALSE)
    }
    native_overall <- overall_capture$value
    if (!is.data.frame(native_overall) || !all(c("name", "pval", "f_statistic", "df1", "df2") %in% colnames(native_overall))) {
      stop("Installed proDA overall output is missing required native fields.", call. = FALSE)
    }
    native_overall <- proda_tested_rows(transform(native_overall, diff = NA_real_, t_statistic = NA_real_, se = NA_real_, df = NA_real_), eligible)
    p_value <- as.numeric(native_overall$pval)
    valid <- is.finite(p_value) & p_value >= 0 & p_value <= 1 & is.finite(native_overall$f_statistic) &
      is.finite(native_overall$df1) & native_overall$df1 > 0 &
      (is.finite(native_overall$df2) | is.infinite(native_overall$df2)) & native_overall$df2 > 0
    q_value <- rep(NA_real_, length(eligible)); if (any(valid)) q_value[valid] <- stats::p.adjust(p_value[valid], method = "BH")
    reasons <- rep(NA_character_, length(eligible)); reasons[!valid] <- "proDA_native_overall_statistic_unavailable"
    overall <- do.call(rbind, lapply(seq_along(eligible), function(i) {
      base <- feature_meta[i, , drop = FALSE]
      base$AnalysisID <- eligible[[i]]; base$RunID <- run_id; base$Method <- "proDA"; base$Test <- "overall_group_equal_means"
      base$Statistic <- if (valid[[i]]) native_overall$f_statistic[[i]] else NA_real_; base$StatisticType <- "proDA_nested_F"
      base$P.Value <- if (valid[[i]]) p_value[[i]] else NA_real_; base$adj.P.Val <- if (valid[[i]]) q_value[[i]] else NA_real_
      base$AdjustmentScope <- "proteins_overall"; base$Status <- if (valid[[i]]) "OK" else "NotTestable"; base$Reason <- if (valid[[i]]) NA_character_ else reasons[[i]]
      base$Effect <- NA_real_; base$Regulation <- NA_character_; base$DF1 <- if (valid[[i]]) native_overall$df1[[i]] else NA_real_; base$DF2 <- if (valid[[i]]) native_overall$df2[[i]] else NA_real_
      base$EligibleN <- length(eligible); base$TestedN <- sum(valid); base$AdjustmentN <- sum(valid); base
    }))
    overall_native <- native_overall
    overall_native$Method <- "proDA"
    overall_native$native_adj_pval <- native_overall$adj_pval
    overall_diagnostics <- reduced
  }

  run_provenance <- if (is.list(da_input$provenance)) da_input$provenance else list()
  run_provenance$Method <- "proDA"
  run_provenance$proDA_version <- proda_e01_runtime_metadata()$packages$proDA$version
  run_provenance$R_version <- proda_e01_runtime_metadata()$R_version_string
  run_provenance$Bioconductor_version <- proda_e01_runtime_metadata()$Bioconductor
  run_provenance$zero_guard_translation <- "none"
  run_provenance$normalization <- da_input$provenance$normalization
  structure(list(
    run = list(RunID = run_id, Method = "proDA", Model = if (design_report$subject_mode) "subject_adjusted_fixed_effects" else "unpaired_group_means"),
    sample_metadata = design_report$sample_table,
    input_provenance = run_provenance,
    features = list(eligible = eligible, excluded = da_input$excluded_proteins),
    design = design_report,
    coefficient_map = design_report$coefficient_map,
    contrasts = contrasts,
    results = contrast_results,
    overall = overall,
    native = list(contrast = do.call(rbind, native_rows), overall = overall_native, fit = fit),
    diagnostics = list(eligible_n = length(eligible), contrast_count = length(contrasts),
                       adjustment_scope = "proteins_within_contrast", overall_scope = "proteins_overall",
                       convergence = convergence, warnings = all_warnings, native_design = native_design,
                       contrast_routes = route_rows, statistic_consistency = consistency,
                       overall_nested_model = overall_diagnostics, runtime = proda_e01_runtime_metadata()),
    files = list()
  ), class = c("DAResult", "list"))
}

run_da_proda <- fit_da_proda
