# T5 progressive DA adapters, result viewing/export, and legacy/UI boundaries.

test_differential_workflow <- function(ctx) {
  make_meta <- function(groups, subjects = NULL) {
    n <- length(groups)
    data.frame(
      original_name = paste0("S", seq_len(n)), display_name = paste0("Sample", seq_len(n)),
      group_suffix = sub("^Group", "", groups), group = groups,
      Subject = subjects %||% rep(NA_character_, n), stringsAsFactors = FALSE
    )
  }
  groups <- rep(c("A", "B", "C"), each = 4)
  meta <- make_meta(groups)
  set.seed(505)
  y <- matrix(rnorm(12 * 10, mean = 6, sd = 0.4), nrow = 10,
              dimnames = list(paste0("P", seq_len(10)), meta$original_name))
  y[1, groups == "C"] <- y[1, groups == "C"] + 2
  da_input <- list(fit_input = y, meta = data.frame(AnalysisID = rownames(y), GeneName = paste0("G", seq_len(nrow(y))), stringsAsFactors = FALSE),
                   eligible_proteins = rownames(y), scale = "already_log2", provenance = list(input_scale = "already_log2"))

  record_test("group_selection_order_and_reference", {
    d <- build_group_design(meta, meta$original_name, selected_sample_ids = meta$original_name,
                            group_order = c("C", "A", "B"), selected_groups = c("C", "A", "B"))
    expect_true(isTRUE(d$valid), "Valid three-group design was rejected")
    expect_equal(d$group_order, c("C", "A", "B"), "User-visible group order was not retained")
    generated <- da2_generate_contrasts(d, "reference_vs_others", reference_group = "A")
    expect_true(isTRUE(generated$valid), "Reference-vs-others contrasts failed T4 validation")
    expect_equal(vapply(generated$contrasts, `[[`, character(1), "Label"), c("C - A", "B - A"), "Reference direction changed")
    expect_true(all(grepl("positive means", generated$review$Direction, fixed = TRUE)), "Contrast direction was not displayed")
  })

  record_test("contrast_generation_and_safe_weights", {
    d <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"), selected_groups = c("A", "B", "C"))
    all_pairs <- da2_generate_contrasts(d, "all_pairwise")
    expect_true(isTRUE(all_pairs$valid) && length(all_pairs$contrasts) == 3L, "All pairwise generation did not return K(K-1)/2 contrasts")
    expect_equal(vapply(all_pairs$contrasts, `[[`, character(1), "Label"), c("B - A", "C - A", "C - B"), "All pairwise direction/order changed")
    custom <- da2_generate_contrasts(d, "custom_weighted", custom_weights = c(A = -0.5, B = -0.5, C = 1))
    expect_true(isTRUE(custom$valid) && identical(custom$contrasts[[1]]$Kind, "custom_weighted_group"), "Valid weighted contrast was rejected")
    bad <- tryCatch(da2_generate_contrasts(d, "custom_weighted", custom_weights = c(A = 1, B = 1, C = 0)), error = function(e) e)
    expect_true(inherits(bad, "error") && grepl("positive", conditionMessage(bad), fixed = TRUE), "Invalid custom weights were accepted")
    reverse <- da2_generate_contrasts(d, "selected_pairwise", pairwise = list(c("B", "A"), c("A", "B")))
    expect_false(isTRUE(reverse$valid), "Reverse-equivalent contrasts were not rejected")
    expect_true(nrow(reverse$validation$duplicates) == 1L && reverse$validation$duplicates$Type[[1]] == "reverse_direction", "Reverse duplicate diagnostic was not retained")
  })

  record_test("non_imputed_input_and_scale_provenance", {
    raw <- y
    raw[1, 1] <- NA_real_
    raw[2, 2] <- NA_real_
    raw[3, ] <- NA_real_
    raw_input <- list(quantity = raw, missingness_matrix = is.na(raw), missingness_mode = "zero_is_value")
    prepared <- prepare_da_input(raw_input, meta, selected_sample_ids = meta$original_name, scale = "raw_linear", zero_mode = "zero_is_value", min_valid_fraction = 0)
    expect_true(anyNA(prepared$fit_input), "New DA input path imputed missing values")
    expect_true(!"P3" %in% prepared$eligible_proteins, "All-missing protein was not excluded")
    expect_equal(prepared$provenance$transform, "log2(x + 1)", "Raw-linear transform provenance changed")
    expect_true(all.equal(prepared$fit_input["P1", "S2"], log2(raw["P1", "S2"] + 1)) == TRUE, "Raw-linear transform was not applied to observed values")
  })

  record_test("result_selector_and_overall_separation", {
    d <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"), selected_groups = c("A", "B", "C"))
    specs <- make_all_pairwise_contrasts(d)
    result <- fit_da_limma(da_input, d, specs, run_id = "DA2_TEST")
    expect_true(inherits(result, "DAResult"), "T4 result was not returned as DAResult")
    expect_equal(length(unique(result$results$ContrastID)), 3L, "Multi-contrast result is missing requested contrasts")
    before <- da2_result_for_contrast(result, "C001")
    after <- da2_result_for_contrast(result, "C002")
    expect_true(nrow(before) == nrow(after) && !identical(before$ContrastID, after$ContrastID), "Contrast selector does not select one result table")
    expect_true(nrow(result$overall) == nrow(y), "Overall result was not retained separately")
    expect_true(all(is.na(result$overall$Effect)) && all(is.na(result$overall$Regulation)), "Overall result contains directional fields")
    expect_equal(unique(result$overall$AdjustmentScope), "proteins_overall", "Overall BH scope is not separate")
    p <- da2_volcano_plot(result, "C001", "adj_p", 1, 0.05, 0.05)
    expect_true(inherits(p, "ggplot"), "Selected standardized contrast did not produce a volcano plot")
    d2 <- build_group_design(meta[groups != "C", , drop = FALSE], meta$original_name[groups != "C"], group_order = c("A", "B"), selected_groups = c("A", "B"))
    two_group <- fit_da_limma(list(fit_input = y[, groups != "C", drop = FALSE], meta = da_input$meta, eligible_proteins = rownames(y), scale = "already_log2", provenance = list(input_scale = "already_log2")), d2, make_reference_contrasts(d2, "A"), run_id = "DA2_TWO")
    expect_true(!nrow(two_group$overall), "K=2 new-model run incorrectly exposed an overall test")
    y_missing <- y
    y_missing[1, groups == "C"] <- NA_real_
    missing_result <- fit_da_limma(list(fit_input = y_missing, meta = da_input$meta, eligible_proteins = rownames(y), scale = "already_log2", provenance = list(input_scale = "already_log2")), d, make_reference_contrasts(d, "A"), run_id = "DA2_NA")
    missing_row <- missing_result$results[missing_result$results$ProteinID == "P1" & missing_result$results$ContrastID == "C002", , drop = FALSE]
    expect_true(nrow(missing_row) == 1L && identical(missing_row$Status[[1]], "NotTestable") && nzchar(missing_row$Reason[[1]]), "Protein-specific NotTestable status/reason was not retained")
  })

  record_test("subject_fixed_effect_control_contract", {
    absent <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"), selected_groups = c("A", "B", "C"), subject_mode = TRUE)
    expect_false(isTRUE(absent$valid), "Subject-adjusted design was accepted without Subject metadata")
    expect_true(any(absent$issues$Check == "Subject"), "Missing Subject diagnostic was not exposed")
    subject_meta <- meta
    subject_meta$Subject <- rep(paste0("S", 1:4), times = 3)
    valid <- build_group_design(subject_meta, subject_meta$original_name, group_order = c("A", "B", "C"), selected_groups = c("A", "B", "C"), subject_mode = TRUE)
    expect_true(isTRUE(valid$valid) && length(valid$subject_order) == 4L, "Valid Subject fixed-effect design was rejected")
    expect_true(!grepl("paired t-test|random effect|mixed model", paste(valid$issues$Reason, collapse = " "), ignore.case = TRUE), "Subject fixed-effect diagnostics used prohibited terminology")
  })

  record_test("snapshot_stale_state_invariants", {
    d <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"), selected_groups = c("A", "B", "C"))
    specs <- make_reference_contrasts(d, "A")
    s1 <- da2_snapshot_state("dataset-1", list(quantity = y, missingness_mode = "zero_is_value"), meta, c("A", "B", "C"), "A", specs, FALSE, "raw_linear", 0)
    s2 <- da2_snapshot_state("dataset-1", list(quantity = y, missingness_mode = "zero_is_value"), meta, c("A", "B", "C"), "A", specs, FALSE, "already_log2", 0)
    s3 <- da2_snapshot_state("dataset-1", list(quantity = y, missingness_mode = "zero_is_value"), meta, c("A", "B"), "A", specs[1], FALSE, "raw_linear", 0)
    expect_true(da2_snapshot_matches(s1, s1), "Unchanged DA snapshot was not recognized")
    expect_false(da2_snapshot_matches(s1, s2), "Scale change did not invalidate DA snapshot")
    expect_false(da2_snapshot_matches(s1, s3), "Group change did not invalidate DA snapshot")
  })

  record_test("safe_run_exports_and_overall_export", {
    d <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"), selected_groups = c("A", "B", "C"))
    result <- fit_da_limma(da_input, d, make_reference_contrasts(d, "A"), run_id = "DA2_EXPORT")
    out <- file.path(ctx$outputs, "da2_t5_export")
    files <- da2_write_result_exports(result, out, "C001", export_csv = TRUE, include_overall = TRUE)
    expect_file_nonempty(files$pdf, "Selected DA 2.0 volcano PDF was not exported")
    expect_file_nonempty(files$provenance, "DA 2.0 provenance was not exported")
    expect_true(file.exists(file.path(out, "da2_C001_results.csv")) && file.exists(file.path(out, "da2_C002_results.csv")), "Contrast-specific result CSVs were not exported")
    expect_true(file.exists(file.path(out, "da2_overall_results.csv")), "Overall result CSV was not exported")
    expect_columns_include(data.table::fread(file.path(out, "da2_C001_results.csv"), data.table = FALSE), c("AnalysisID", "ProteinID", "Status"), "Contrast export row identity")
    expect_columns_include(data.table::fread(file.path(out, "da2_overall_results.csv"), data.table = FALSE), c("AnalysisID", "F", "P.Value", "DF2"), "Overall export schema")
    expect_false(any(grepl("C - A", basename(c(files$pdf, files$csv)), fixed = TRUE)), "Raw contrast label leaked into an export filename")
  })

  record_test("gui_progressive_and_legacy_boundaries", {
    app_text <- paste(readLines(file.path(ctx$package_root, "app", "app.R"), warn = FALSE), collapse = "\n")
    expect_true(grepl("Differential Analysis 2.0", app_text, fixed = TRUE), "DA 2.0 card is missing")
    expect_true(grepl("Adjust for Subject (fixed effects)", app_text, fixed = TRUE), "Subject fixed-effect wording is missing")
    expect_true(grepl("run_da2", app_text, fixed = TRUE) && grepl("fit_da_limma", app_text, fixed = TRUE), "DA 2.0 GUI is not connected to the T4 limma core")
    expect_true(grepl("run_volcano(data_for_analysis()$quantity", app_text, fixed = TRUE), "Legacy volcano entry point was not preserved")
    expect_true(grepl("selectInput(\"da2_engine\"", app_text, fixed = TRUE), "DA 2.0 engine selector is missing")
    expect_true(grepl("selected = \"limma\"", app_text, fixed = TRUE), "DA 2.0 limma default is missing")
    expect_true(grepl("Multi-contrast summary", app_text, fixed = TRUE), "Multi-contrast summary card was not retained after GUI cleanup")
  })
  TRUE
}
