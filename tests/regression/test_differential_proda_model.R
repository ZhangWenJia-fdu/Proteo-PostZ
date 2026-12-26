test_differential_proda_model <- function(ctx) {
  expect_error_message <- function(expr, pattern, message) {
    got <- tryCatch({ force(expr); "" }, error = function(e) conditionMessage(e))
    expect_true(nzchar(got) && grepl(pattern, got, fixed = TRUE), paste(message, "Actual:", got))
  }
  compare_numeric <- function(actual, expected, message, tolerance = 1e-10 + 1e-8 * abs(expected)) {
    ok <- is.finite(actual) & is.finite(expected)
    limit <- if (length(tolerance) == 1L) rep(tolerance, length(expected)) else tolerance
    expect_true(length(actual) == length(expected) && all(ok) && all(abs(actual[ok] - expected[ok]) <= limit[ok]), message)
  }
  make_fixture <- function() {
    set.seed(20260912)
    ids <- paste0("S", seq_len(12))
    groups <- rep(c("A", "B", "C"), times = 4)
    subjects <- rep(paste0("Sub", seq_len(4)), each = 3)
    meta <- data.frame(original_name = ids, display_name = ids, group_suffix = groups,
                       group = groups, Subject = subjects, stringsAsFactors = FALSE)
    y <- matrix(rnorm(24 * length(ids), sd = 0.2), nrow = 24, ncol = length(ids),
                dimnames = list(sprintf("P%02d", seq_len(24)), ids))
    y[7:12, groups == "B"] <- y[7:12, groups == "B"] + 2
    y[13:18, groups == "C"] <- y[13:18, groups == "C"] - 2
    y[19, groups == "C"] <- NA_real_
    y[20, c(1, 5, 9)] <- NA_real_
    y[21, ] <- NA_real_
    y[21, 1] <- 2
    y[22, ] <- NA_real_
    y[y == 0] <- 0.123
    list(ids = ids, groups = groups, subjects = subjects, meta = meta, quantity = y)
  }
  prepare <- function(fixture, scale = "already_log2", normalization = "none", ids = fixture$ids) {
    proda_e01_prepare_input(
      list(quantity = fixture$quantity, missingness_matrix = is.na(fixture$quantity),
           missingness_mode = "zero_is_value",
           provenance = list(imputation_status = "confirmed_absent")),
      selected_sample_ids = ids, scale = scale, normalization = normalization
    )
  }
  fixture <- make_fixture()
  group_design <- build_group_design(fixture$meta, fixture$ids, group_order = c("A", "B", "C"), subject_mode = FALSE)
  subject_design <- build_group_design(fixture$meta, fixture$ids, group_order = c("A", "B", "C"), subject_mode = TRUE)
  group_input <- prepare(fixture)
  subject_input <- group_input
  state <- new.env(parent = emptyenv())
  state$group_result <- NULL
  state$subject_result <- NULL

  record_test("fixture_group_only_production_fit", {
    expect_true(isTRUE(group_design$valid), "Synthetic group-only E02 design is invalid")
    expect_equal(group_design$design_rank, 3L, "Group-only design rank differs")
    pair_ba <- da_pair_contrast(group_design, "B", "A", "C001")
    pair_ca <- da_pair_contrast(group_design, "C", "A", "C002")
    weighted <- make_custom_group_contrast(group_design, c(A = -0.5, B = -0.5, C = 1), "C - mean(A,B)", "C003")
    state$group_result <- fit_da_proda(group_input, group_design, list(pair_ba, pair_ca, weighted), run_id = "E02_GROUP")
    expect_equal(unique(state$group_result$results$Method), "proDA", "Production result method is not proDA")
    expect_equal(unique(state$group_result$results$StatisticType), "proDA_Wald_t", "Native Wald statistic type was not preserved")
    expect_true(nrow(state$group_result$results) == length(group_input$eligible_proteins) * 3L, "Group-only result did not preserve contrast/protein identity")
    expect_true(all(state$group_result$results$EligibleN == length(group_input$eligible_proteins)), "Eligible universe changed during proDA testing")
    expect_true(all(is.finite(state$group_result$results$P.Value[state$group_result$results$Status == "OK"])), "Group-only valid P-values are not finite")
  })

  record_test("contrast_direction_reversal_and_weighted_effect", {
    expect_true(!is.null(state$group_result), "Group-only production fit was unavailable")
    set.seed(20260913)
    forward_result <- fit_da_proda(
      group_input, group_design,
      list(da_pair_contrast(group_design, "B", "A", "F001")), run_id = "E02_FORWARD"
    )
    set.seed(20260913)
    reverse_result <- fit_da_proda(
      group_input, group_design,
      list(da_pair_contrast(group_design, "A", "B", "R001")), run_id = "E02_REVERSE"
    )
    forward <- forward_result$results[forward_result$results$ContrastID == "F001", , drop = FALSE]
    backward <- reverse_result$results[reverse_result$results$ContrastID == "R001", , drop = FALSE]
    backward <- backward[match(forward$AnalysisID, backward$AnalysisID), , drop = FALSE]
    compare_numeric(backward$Effect, -forward$Effect, "Reversing a contrast did not reverse Effect")
    compare_numeric(backward$Statistic, -forward$Statistic, "Reversing a contrast did not reverse the native t statistic")
    compare_numeric(backward$P.Value, forward$P.Value, "Reversing a contrast changed the two-sided P-value")
    weighted <- state$group_result$results[state$group_result$results$ContrastID == "C003", , drop = FALSE]
    expect_true(all(weighted$Effect[weighted$AnalysisID %in% sprintf("P%02d", 13:18)] < 0), "Weighted group contrast direction is not comparison-minus-reference")
    expect_true(all(grepl("G001|G002|G003", state$group_result$results$ContrastExpression)), "Weighted contrast did not use safe internal coefficient keys")
  })

  record_test("native_statistic_consistency_and_bh", {
    expect_true(!is.null(state$group_result), "Group-only production fit was unavailable")
    consistency <- state$group_result$diagnostics$statistic_consistency
    expect_true(all(vapply(consistency, function(x) isTRUE(x$valid) && x$checked > 0L && is.finite(x$max_error) && x$max_error <= 1e-10, logical(1))), "Native diff/se/t consistency failed")
    for (id in unique(state$group_result$results$ContrastID)) {
      rows <- state$group_result$results[state$group_result$results$ContrastID == id, , drop = FALSE]
      valid <- rows$Status == "OK"
      expected <- rep(NA_real_, nrow(rows)); expected[valid] <- stats::p.adjust(rows$P.Value[valid], method = "BH")
      compare_numeric(rows$adj.P.Val[valid], expected[valid], paste("ProteoPostZ BH differs for", id))
      expect_equal(unique(rows$AdjustmentScope), "proteins_within_contrast", "Contrast BH scope changed")
      expect_equal(unique(rows$AdjustmentN), sum(valid), "Contrast AdjustmentN differs from the tested family")
    }
    expect_true(all(is.na(state$group_result$results$adj.P.Val[state$group_result$results$Status == "NotTestable"])), "NotTestable contrast rows received q-values")
  })

  record_test("all_missing_exclusion_and_nottestable_contract", {
    expect_true("P22" %in% group_input$excluded_proteins$AnalysisID, "All-missing protein was not excluded before proDA fitting")
    expect_true(any(group_input$excluded_proteins$ExclusionReason == "all_missing"), "All-missing exclusion reason was not recorded")
    expect_true(all(state$group_result$results$Status %in% c("OK", "NotTestable")), "Unexpected proDA result status")
    not_testable <- state$group_result$results[state$group_result$results$Status == "NotTestable", , drop = FALSE]
    if (nrow(not_testable)) expect_true(all(nzchar(not_testable$Reason)), "NotTestable proDA rows have empty reasons")
    expect_true(!"P22" %in% state$group_result$results$AnalysisID, "Structurally excluded all-missing protein entered the result table")
  })

  record_test("balanced_subject_fixed_effect_fit", {
    expect_true(isTRUE(subject_design$valid_for_subject), "Balanced Subject design was rejected by T4")
    spec <- da_pair_contrast(subject_design, "B", "A", "S001")
    set.seed(123)
    state$subject_result <- fit_da_proda(subject_input, subject_design, list(spec), run_id = "E02_SUBJECT")
    expect_equal(state$subject_result$run$Model, "subject_adjusted_fixed_effects", "Subject result was not labeled fixed effects")
    expect_equal(state$subject_result$results$StatisticType[1], "proDA_Wald_t", "Subject result statistic type differs")
    expect_true(any(state$subject_result$results$Effect[state$subject_result$results$AnalysisID %in% sprintf("P%02d", 7:12)] > 0), "Subject-adjusted positive effect direction failed")
    expect_true(all(spec$Weights[subject_design$subject_coefficient_map$InternalKey] == 0), "Subject nuisance entered the biological contrast weights")
    expect_true(isTRUE(state$subject_result$diagnostics$convergence$successful), "Subject proDA convergence was not successful")
  })

  record_test("incomplete_subject_and_dropout_fit", {
    incomplete_ids <- setdiff(fixture$ids, "S12")
    incomplete_meta <- fixture$meta[match(incomplete_ids, fixture$meta$original_name), , drop = FALSE]
    incomplete_design <- build_group_design(incomplete_meta, incomplete_ids, group_order = c("A", "B", "C"), subject_mode = TRUE)
    expect_true(isTRUE(incomplete_design$valid_for_subject), "Valid incomplete multi-group Subject design was rejected")
    incomplete_input <- prepare(fixture, ids = incomplete_design$included_sample_ids)
    set.seed(124)
    incomplete_result <- fit_da_proda(incomplete_input, incomplete_design,
                                      list(da_pair_contrast(incomplete_design, "B", "A", "I001")), run_id = "E02_INCOMPLETE")
    expect_true(all(incomplete_result$results$Method == "proDA"), "Incomplete Subject fit did not use proDA")
    dropout_rows <- state$subject_result$results[state$subject_result$results$AnalysisID %in% c("P19", "P20", "P21"), , drop = FALSE]
    expect_true(all(dropout_rows$ObservedN < ncol(subject_input$fit_input)), "Subject/dropout fixture did not retain reduced observed counts")
    expect_true(any(is.finite(dropout_rows$P.Value)), "Subject/dropout fixture produced no native results")
    expect_true(all(subject_input$fit_missing_mask == is.na(subject_input$fit_input)), "NA mask entering Subject proDA fit changed")
    expect_true(all(incomplete_input$fit_missing_mask == is.na(incomplete_input$fit_input)), "NA mask entering incomplete Subject proDA fit changed")
  })

  record_test("invalid_subject_structures_block_before_fit", {
    duplicate <- fixture$meta
    duplicate$Subject[5] <- duplicate$Subject[2]
    duplicate_design <- build_group_design(duplicate, fixture$ids, group_order = c("A", "B", "C"), subject_mode = TRUE)
    expect_true(!isTRUE(duplicate_design$valid), "Duplicate Subject x Group design was accepted")
    expect_error_message(fit_da_proda(subject_input, duplicate_design, list(da_pair_contrast(subject_design, "B", "A", "BAD1")), run_id = "BAD_DUP"), "Invalid structural design", "Duplicate Subject x Group was not blocked before proDA")
    blank <- fixture$meta
    blank$Subject[1] <- ""
    blank_design <- build_group_design(blank, fixture$ids, group_order = c("A", "B", "C"), subject_mode = TRUE)
    expect_true(!isTRUE(blank_design$valid), "Blank Subject design was accepted")
    expect_error_message(fit_da_proda(subject_input, blank_design, list(da_pair_contrast(subject_design, "B", "A", "BAD2")), run_id = "BAD_BLANK"), "Invalid structural design", "Blank Subject was not blocked before proDA")
    disconnected <- fixture$meta
    disconnected$Subject[disconnected$group == "C"] <- "OnlyC"
    disconnected_design <- build_group_design(disconnected, fixture$ids, group_order = c("A", "B", "C"), subject_mode = TRUE)
    expect_true(!isTRUE(disconnected_design$valid), "Disconnected/under-covered Subject design was accepted")
    expect_error_message(fit_da_proda(subject_input, disconnected_design, list(da_pair_contrast(subject_design, "B", "A", "BAD3")), run_id = "BAD_DISC"), "Invalid structural design", "Disconnected Subject design was not blocked before proDA")
  })

  record_test("group_and_subject_overall_nested_tests", {
    expect_true(!is.null(state$group_result) && !is.null(state$subject_result), "Overall prerequisites were unavailable")
    expect_true(nrow(state$group_result$overall) == length(group_input$eligible_proteins), "Group-only overall did not preserve the eligible protein universe")
    expect_equal(unique(state$group_result$overall$StatisticType), "proDA_nested_F", "Group-only overall statistic type differs")
    expect_true(all(is.na(state$group_result$overall$Effect)) && all(is.na(state$group_result$overall$Regulation)), "Group-only overall is directional")
    expect_true(all(state$group_result$overall$DF1 == 2), "Group-only overall numerator df differs from K-1")
    expect_true(any(is.infinite(state$group_result$overall$DF2) | is.finite(state$group_result$overall$DF2)), "Group-only native DF2 was not preserved")
    expect_true(nrow(state$subject_result$overall) == length(subject_input$eligible_proteins), "Subject overall did not preserve the eligible protein universe")
    expect_equal(unique(state$subject_result$overall$StatisticType), "proDA_nested_F", "Subject overall statistic type differs")
    expect_true(all(is.na(state$subject_result$overall$Effect)) && all(is.na(state$subject_result$overall$Regulation)), "Subject overall is directional")
    expect_true(all(state$subject_result$overall$DF1 == 2), "Subject overall numerator df differs from K-1")
    expect_equal(colnames(state$subject_result$diagnostics$overall_nested_model$matrix), c("CommonGroup", "S003", "S004", "S005"), "Subject reduced model dropped nuisance structure")
  })

  record_test("overall_reference_and_contrast_list_invariance", {
    expect_true(!is.null(state$group_result), "Group-only production fit was unavailable")
    baseline_contrast <- da_pair_contrast(group_design, "B", "A", "BASE")
    all_contrasts <- list(
      baseline_contrast,
      da_pair_contrast(group_design, "C", "A", "BASE2"),
      make_custom_group_contrast(group_design, c(A = -0.5, B = -0.5, C = 1), "C - mean(A,B)", "BASE3")
    )
    set.seed(20260914)
    baseline <- fit_da_proda(group_input, group_design, all_contrasts, run_id = "E02_BASE")
    set.seed(20260914)
    one_contrast <- fit_da_proda(group_input, group_design, list(baseline_contrast), run_id = "E02_ONLY")
    compare_numeric(one_contrast$overall$Statistic, baseline$overall$Statistic, "Overall statistic changed with selected contrast list")
    compare_numeric(one_contrast$overall$P.Value, baseline$overall$P.Value, "Overall P changed with selected contrast list")
    ref_design <- build_group_design(fixture$meta, fixture$ids, group_order = c("B", "A", "C"), subject_mode = FALSE)
    ref_contrasts <- make_all_pairwise_contrasts(ref_design)
    set.seed(20260915)
    ref_baseline <- fit_da_proda(group_input, group_design, all_contrasts, run_id = "E02_REF_BASE")
    set.seed(20260915)
    ref_result <- fit_da_proda(group_input, ref_design, ref_contrasts, run_id = "E02_REF")
    a <- ref_baseline$overall[order(ref_baseline$overall$AnalysisID), , drop = FALSE]
    b <- ref_result$overall[order(ref_result$overall$AnalysisID), , drop = FALSE]
    compare_numeric(a$Statistic, b$Statistic, "Overall statistic changed with reference/group parameterization", tolerance = 1e-5)
    compare_numeric(a$P.Value, b$P.Value, "Overall P changed with reference/group parameterization", tolerance = 1e-6)
  })

  record_test("normalization_raw_path_and_provenance", {
    normalized_input <- prepare(fixture, normalization = "proDA_median_normalization")
    normalized_repeat <- prepare(fixture, normalization = "proDA_median_normalization")
    expect_equal(normalized_input$fit_input, normalized_repeat$fit_input, "Native median normalization was not reproducible in E02")
    expect_equal(is.na(normalized_input$fit_input), is.na(group_input$fit_input), "E02 normalization changed the NA mask")
    expect_equal(normalized_input$provenance$normalization$method, "proDA::median_normalization", "E02 normalization provenance differs")
    normalized_result <- fit_da_proda(normalized_input, group_design, list(da_pair_contrast(group_design, "B", "A", "N001")), run_id = "E02_NORM")
    expect_true(any(normalized_result$results$Status == "OK"), "Native-normalized E02 fit produced no valid results")
    raw_fixture <- fixture
    raw_fixture$quantity <- 2^(fixture$quantity + 0.25)
    raw_input <- prepare(raw_fixture, scale = "raw_linear")
    expect_equal(raw_input$provenance$transformation, "log2(x)", "Raw-linear E02 transformation provenance differs")
    expect_true(all(is.na(raw_input$fit_input) | raw_input$fit_input != 0), "Successful raw-linear E02 input contains an exact log2 zero")
    raw_result <- fit_da_proda(raw_input, group_design, list(da_pair_contrast(group_design, "B", "A", "RAW1")), run_id = "E02_RAW")
    expect_true(any(raw_result$results$Status == "OK"), "Raw-linear E02 fit produced no valid results")
    expect_equal(raw_result$input_provenance$zero_guard_translation, "none", "Raw-linear E02 provenance changed zero semantics")
  })

  record_test("runtime_diagnostics_and_provenance", {
    expect_true(!is.null(state$subject_result), "Subject production result was unavailable")
    imputed_input <- subject_input
    imputed_input$provenance$no_conventional_imputation <- "present"
    expect_error_message(
      fit_da_proda(imputed_input, subject_design,
                   list(da_pair_contrast(subject_design, "B", "A", "IMPUTED")),
                   run_id = "E02_IMPUTED"),
      "explicit confirmation that conventional imputation is absent",
      "Production adapter did not hard-stop on conventionally imputed provenance"
    )
    expect_true(isTRUE(state$subject_result$diagnostics$convergence$successful), "Convergence diagnostics did not expose successful native fit")
    expect_true(is.list(state$subject_result$diagnostics$runtime), "Runtime provenance is missing")
    expect_equal(state$subject_result$input_provenance$Method, "proDA", "Run provenance method differs")
    expect_equal(state$subject_result$input_provenance$proDA_version, "1.22.1", "Run provenance proDA version differs")
    expect_equal(state$subject_result$input_provenance$Bioconductor_version, "3.21", "Run provenance Bioconductor version differs")
    expect_equal(state$subject_result$input_provenance$zero_guard_translation, "none", "Run provenance zero translation differs")
    expect_true(all(nzchar(state$subject_result$results$Reason[state$subject_result$results$Status == "NotTestable"])), "Native unavailable results lack reasons")
  })
  TRUE
}
