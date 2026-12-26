test_differential_proda_input <- function(ctx) {
  expect_rejection <- function(expr, code, stage = NULL, pattern = NULL) {
    caught <- tryCatch({ force(expr); NULL }, error = function(e) e)
    expect_true(inherits(caught, "proda_e01_rejection"), "Expected an E01 rejection condition")
    expect_equal(caught$reason_code, code, "E01 rejection code differs")
    if (!is.null(stage)) expect_equal(caught$provenance$zero_check_stage, stage, "E01 rejection stage differs")
    if (!is.null(pattern)) expect_true(grepl(pattern, conditionMessage(caught), fixed = TRUE), "E01 rejection message differs")
    caught
  }
  make_data <- function(x, mode = "zero_is_value", imputation = "confirmed_absent") {
    list(
      quantity = x,
      missingness_matrix = is.na(x),
      missingness_mode = mode,
      provenance = list(imputation_status = imputation)
    )
  }

  record_test("runtime_freeze_and_api", {
    runtime <- proda_e01_runtime_metadata()
    expect_equal(runtime$R, "4.5.1", "E01 runtime R version differs")
    expect_equal(runtime$Bioconductor, "3.21", "E01 Bioconductor version differs")
    expect_equal(runtime$packages$proDA$version, "1.22.1", "E01 proDA version differs")
    expect_equal(runtime$packages$extraDistr$version, "1.10.0.5", "E01 extraDistr version differs")
    expect_equal(runtime$packages$limma$version, "3.64.3", "E01 limma version differs")
    expect_true(grepl("Rlibs", runtime$packages$proDA$path, fixed = TRUE), "proDA did not resolve from the portable library")
    expect_true(is.function(proDA::proDA) && is.function(proDA::test_diff) && is.function(proDA::median_normalization), "Installed proDA API is incomplete")
    expect_true(all(c("coefficients", "coefficient_variance_matrices", "convergence", "feature_parameters", "hyper_parameters", "design") %in% getNamespaceExports("proDA")), "Required proDA accessors are not exported")
  })

  record_test("harness_has_no_fit_or_workaround_path", {
    helper_text <- paste(readLines(file.path(ctx$package_root %||% ".", "app", "R", "differential_proda.R"), warn = FALSE), collapse = "\n")
    e01_text <- strsplit(helper_text, "# Production proDA adapter", fixed = TRUE)[[1L]][1L]
    expect_false(grepl("proDA::proDA", e01_text, fixed = TRUE), "E01 harness must stop before native proDA fitting")
    expect_false(grepl("preprocess_expr", e01_text, fixed = TRUE), "E01 harness must not call conventional imputation")
    expect_false(grepl("log2(x + 1)", e01_text, fixed = TRUE), "E01 harness must not use log2(x+1)")
    expect_false(grepl("epsilon|dummy", e01_text, ignore.case = TRUE), "E01 harness must not use a zero workaround")
  })

  record_test("native_zero_na_controls", {
    base <- matrix(c(
      0, 1.2, 2.3, 3.1,
      1.1, 2.4, 1.8, 3.7,
      2.3, 1.7, 3.2, 4.1,
      3.4, 2.8, 4.5, 2.2,
      4.6, 3.3, 2.7, 5.1,
      5.2, 4.9, 6.1, 3.8
    ), nrow = 6, byrow = TRUE, dimnames = list(paste0("P", 1:6), paste0("S", 1:4)))
    warnings <- character()
    fit_zero <- withCallingHandlers(
      proDA::proDA(base, design = matrix(1, nrow = 4, ncol = 1, dimnames = list(colnames(base), "Intercept")), data_is_log_transformed = TRUE),
      warning = function(w) { warnings <<- c(warnings, conditionMessage(w)); invokeRestart("muffleWarning") }
    )
    expect_true(length(warnings) > 0L, "Native complete-log2-zero probe did not warn")
    native_abundance <- proDA::abundances(fit_zero)
    expect_true(is.na(native_abundance[1, 1]), "Native complete-log2-zero probe did not convert zero to NA")
    zero_n <- proDA::feature_parameters(fit_zero)["P1", "n_obs"]
    expect_equal(as.numeric(zero_n), 3, "Native complete-log2-zero n_obs did not decrease")

    mixed <- base
    mixed[1, 4] <- NA_real_
    warnings_mixed <- character()
    fit_mixed <- withCallingHandlers(
      proDA::proDA(mixed, design = matrix(1, nrow = 4, ncol = 1, dimnames = list(colnames(mixed), "Intercept")), data_is_log_transformed = TRUE),
      warning = function(w) { warnings_mixed <<- c(warnings_mixed, conditionMessage(w)); invokeRestart("muffleWarning") }
    )
    expect_true(length(warnings_mixed) > 0L, "Native mixed zero/NA probe did not warn")
    mixed_abundance <- proDA::abundances(fit_mixed)
    expect_equal(as.numeric(mixed_abundance[1, 1]), 0, "Native mixed zero/NA probe did not retain zero")
    mixed_n <- proDA::feature_parameters(fit_mixed)["P1", "n_obs"]
    expect_equal(as.numeric(mixed_n), 3, "Native mixed zero/NA n_obs was changed by zero")
    expect_true(any(grepl("valid input|Replacing", warnings, fixed = FALSE)), "Native zero behavior warning was not captured")
  })

  record_test("raw_positive_na_negative_log2_and_no_double_transform", {
    raw <- matrix(c(2, 4, 0.5, NA, 3, 5, 7, 9), nrow = 2, byrow = TRUE,
                  dimnames = list(c("P_nonunit", "P_full"), paste0("S", 1:4)))
    before <- raw
    out <- proda_e01_prepare_input(make_data(raw), scale = "raw_linear")
    expect_equal(raw, before, "Raw E01 preparation mutated the source matrix")
    observed <- !is.na(raw["P_nonunit", ])
    expect_near(out$fit_input["P_nonunit", observed], log2(raw["P_nonunit", observed]), tolerance = 1e-12, message = "Raw E01 transform was not log2(x)")
    expect_true(out$fit_input["P_nonunit", "S3"] < 0, "Raw abundance below one did not produce a valid negative log2 value")
    expect_true(is.na(out$fit_input["P_nonunit", "S4"]), "Raw imported NA was not retained")
    expect_equal(out$provenance$transformation, "log2(x)", "Raw transform provenance differs")
    expect_equal(out$provenance$input_modified, FALSE, "Raw E01 input mutation provenance differs")
    expect_equal(out$provenance$zero_guard_translation, "none", "E01 zero translation was not none")

    logged <- matrix(c(-3, -1, 2, NA, 1, 2, 3, 4), nrow = 2, byrow = TRUE,
                     dimnames = list(c("P_negative", "P_positive"), paste0("S", 1:4)))
    logged_before <- logged
    logged_out <- proda_e01_prepare_input(make_data(logged), scale = "already_log2")
    expect_equal(logged_out$fit_input, logged, "Already-log2 E01 preparation transformed or imputed values")
    expect_equal(logged, logged_before, "Already-log2 E01 preparation mutated the source matrix")
    expect_equal(logged_out$provenance$transformation, "none_already_log2", "Already-log2 transform provenance differs")
  })

  record_test("raw_zero_negative_and_transformed_unit_rejection", {
    raw_zero <- matrix(c(0, 2, NA, 4), nrow = 1, dimnames = list("P_zero", paste0("S", 1:4)))
    before <- raw_zero
    err_zero <- expect_rejection(proda_e01_prepare_input(make_data(raw_zero), scale = "raw_linear"), "PRODA_RAW_ZERO_INVALID", "raw_input", "cannot be log2-transformed")
    expect_equal(err_zero$provenance$exact_zero_count, 1L, "Raw zero count differs")
    expect_equal(raw_zero, before, "Raw zero rejection mutated the source matrix")

    raw_negative <- matrix(c(-1, 2), nrow = 1, dimnames = list("P_negative", c("S1", "S2")))
    expect_rejection(proda_e01_prepare_input(make_data(raw_negative), scale = "raw_linear"), "PRODA_RAW_VALUE_INVALID", "raw_input", "negative raw abundance")

    raw_one <- matrix(c(1, 2, NA, 4), nrow = 1, dimnames = list("P_one", paste0("S", 1:4)))
    err_one <- expect_rejection(proda_e01_prepare_input(make_data(raw_one), scale = "raw_linear"), "PRODA_LOG2_ZERO_UNSUPPORTED", "log2_transform", "proDA 1.22.1 compatibility limit:")
    expect_equal(err_one$provenance$exact_zero_count, 1L, "Raw one transformed-zero count differs")
    expect_equal(err_one$provenance$genuine_na_count, 1L, "Raw one genuine-NA count differs")
    expect_true(grepl("whether or not other values are NA", conditionMessage(err_one), fixed = TRUE), "Frozen mixed-NA compatibility wording is missing")
  })

  record_test("already_log2_zero_uniform_rejection_and_negative_acceptance", {
    no_na <- matrix(c(0, 1, 2, 3), nrow = 1, dimnames = list("P_zero", paste0("S", 1:4)))
    with_na <- matrix(c(0, 1, NA, 3), nrow = 1, dimnames = list("P_zero", paste0("S", 1:4)))
    e1 <- expect_rejection(proda_e01_prepare_input(make_data(no_na), scale = "already_log2"), "PRODA_LOG2_ZERO_UNSUPPORTED", "declared_log2_input")
    e2 <- expect_rejection(proda_e01_prepare_input(make_data(with_na), scale = "already_log2"), "PRODA_LOG2_ZERO_UNSUPPORTED", "declared_log2_input")
    expect_equal(conditionMessage(e1), conditionMessage(e2), "Already-log2 zero rejection changed when unrelated NA was present")
    expect_equal(e1$provenance$exact_zero_count, e2$provenance$exact_zero_count, "Already-log2 zero count changed with unrelated NA")
    negative <- matrix(c(-4, -1, 2, NA), nrow = 1, dimnames = list("P_negative", paste0("S", 1:4)))
    ok <- proda_e01_prepare_input(make_data(negative), scale = "already_log2")
    expect_equal(ok$fit_input, negative, "Finite negative already-log2 values were not preserved")
  })

  record_test("selected_scope_and_pre_filter_zero_guard", {
    scoped <- matrix(c(2, 3, 0, 4, 5, 6), nrow = 2, byrow = TRUE,
                     dimnames = list(c("P_valid", "P_unselected_zero"), paste0("S", 1:3)))
    ok <- proda_e01_prepare_input(make_data(scoped), selected_sample_ids = c("S1", "S2"), scale = "already_log2")
    expect_equal(colnames(ok$fit_input), c("S1", "S2"), "Selected sample scope was not applied before fitting")
    selected_zero <- scoped
    selected_zero[1, 2] <- 0
    expect_rejection(proda_e01_prepare_input(make_data(selected_zero), selected_sample_ids = c("S1", "S2"), scale = "already_log2"), "PRODA_LOG2_ZERO_UNSUPPORTED", "declared_log2_input")

    filtered <- matrix(c(0, NA, NA, 2, 3, 4), nrow = 2, byrow = TRUE,
                       dimnames = list(c("P_zero_filtered", "P_keep"), paste0("S", 1:3)))
    expect_rejection(proda_e01_prepare_input(make_data(filtered), scale = "already_log2", min_valid_fraction = 1), "PRODA_LOG2_ZERO_UNSUPPORTED", "declared_log2_input")
  })

  record_test("imputation_guard_and_complete_original_acceptance", {
    complete <- matrix(c(2, 3, 4, 5), nrow = 1, dimnames = list("P_complete", paste0("S", 1:4)))
    ok <- proda_e01_prepare_input(make_data(complete), scale = "already_log2", imputation_status = "confirmed_absent")
    expect_equal(ok$provenance$no_conventional_imputation, "confirmed_absent", "Explicit non-imputation state was not recorded")
    marked <- make_data(complete, imputation = "present")
    expect_rejection(proda_e01_prepare_input(marked, scale = "already_log2"), "PRODA_CONVENTIONAL_IMPUTATION_FORBIDDEN")
    expect_rejection(proda_e01_prepare_input(complete, scale = "already_log2"), "PRODA_IMPUTATION_STATUS_REQUIRED")
  })

  record_test("median_normalization_native_mask_identity_and_reproducibility", {
    logged <- matrix(c(0.37, 1.27, 2.71, NA, 1.91, 2.83, 3.64, 4.77, 2.44, NA, 4.13, 5.21), nrow = 3, byrow = TRUE,
                     dimnames = list(paste0("P", 1:3), paste0("S", 1:4)))
    before <- logged
    none <- proda_e01_prepare_input(make_data(logged), scale = "already_log2", normalization = "none")
    normalized <- proda_e01_prepare_input(make_data(logged), scale = "already_log2", normalization = "proDA_median_normalization")
    normalized_again <- proda_e01_prepare_input(make_data(logged), scale = "already_log2", normalization = "proDA_median_normalization")
    expected <- proDA::median_normalization(logged)
    expect_equal(none$fit_input, logged, "Normalization OFF changed E01 input")
    expect_equal(normalized$fit_input, expected, "E01 did not use the installed native median_normalization function")
    expect_equal(normalized$fit_input, normalized_again$fit_input, "Native median normalization was not reproducible")
    expect_equal(is.na(normalized$fit_input), is.na(logged), "Median normalization changed the NA mask")
    expect_equal(dim(normalized$fit_input), dim(logged), "Median normalization changed dimensions")
    expect_equal(rownames(normalized$fit_input), rownames(logged), "Median normalization changed row identity")
    expect_equal(colnames(normalized$fit_input), colnames(logged), "Median normalization changed sample identity")
    expect_equal(logged, before, "Median normalization mutated the source matrix")
    expect_equal(normalized$provenance$normalization$method, "proDA::median_normalization", "Native normalization provenance method differs")
    expect_equal(normalized$provenance$normalization$missing_values, "ignored", "Native normalization missing-value provenance is missing")
    expect_equal(normalized$provenance$normalization$assumption, "majority_protein_rows_unchanged", "Native normalization assumption provenance is missing")
    expect_equal(normalized$provenance$zero_guard_translation, "none", "Median normalization used a zero-guard translation")
  })

  record_test("median_generated_zero_rejected_at_native_stage", {
    generated_zero <- matrix(c(-3, -2, 2, 1, 2, 6), nrow = 3, ncol = 2,
                             dimnames = list(paste0("P", 1:3), c("S1", "S2")))
    expect_true(!any(generated_zero == 0), "Median-generated-zero fixture unexpectedly contains an input zero")
    native <- proDA::median_normalization(generated_zero)
    expect_true(any(!is.na(native) & native == 0), "Native median normalization did not generate the controlled exact zero")
    expect_rejection(proda_e01_prepare_input(make_data(generated_zero), scale = "already_log2", normalization = "proDA_median_normalization"), "PRODA_LOG2_ZERO_UNSUPPORTED", "median_normalization")
  })
  TRUE
}
