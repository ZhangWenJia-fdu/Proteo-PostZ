# T7 multi-contrast summaries, effect matrix/heatmap, exports, and downstream contract.

test_differential_multicontrast <- function(ctx) {
  ids <- paste0("P", 1:5)
  specs <- list(
    list(ContrastID = "C001", Label = "B - A", Kind = "pairwise"),
    list(ContrastID = "C002", Label = "Very long comparison label with punctuation: C - A / control", Kind = "pairwise"),
    list(ContrastID = "C003", Label = "All-not-testable contrast", Kind = "pairwise")
  )
  effects <- c(2, -2, 0, NA, 0.5, 1.2, 0, -0.7, NA, 0.9, NA, NA, NA, NA, NA)
  regulation <- c("Up", "Down", "NotSig", "NotTestable", "NotSig",
                  "Up", "NotSig", "Down", "NotTestable", "NotSig",
                  rep("NotTestable", 5))
  status <- ifelse(regulation == "NotTestable", "NotTestable", "OK")
  p <- ifelse(status == "OK", c(.001, .2, .5, NA, .8, .002, .4, .01, NA, .7, rep(NA, 5)), NA)
  q <- ifelse(status == "OK", c(.005, .3, .6, NA, .8, .01, .5, .02, NA, .7, rep(NA, 5)), NA)
  rows <- data.frame(
    AnalysisID = rep(ids, 3), ProteinID = rep(ids, 3),
    ContrastID = rep(c("C001", "C002", "C003"), each = length(ids)),
    Contrast = rep(vapply(specs, `[[`, character(1), "Label"), each = length(ids)),
    RunID = "T7_FIXTURE", Method = "limma", EffectType = "modeled_log2_difference", EffectScale = "log2",
    Effect = effects, Statistic = ifelse(is.na(effects), NA, effects / .2), StatisticType = "limma_moderated_t",
    P.Value = p, adj.P.Val = q, AdjustmentScope = "proteins_within_contrast", Status = status,
    Reason = ifelse(status == "OK", NA, "fixture_not_testable"), Regulation = regulation,
    stringsAsFactors = FALSE
  )
  meta <- data.frame(AnalysisID = ids, Gene = c("Gdup", "Gdup", "G3", NA, "G5"),
                     Accession = paste0("ACC", ids), ProteinName = paste0("Protein ", ids), stringsAsFactors = FALSE)
  make_result <- function(method = "limma") {
    x <- rows
    x$Method <- method
    x$EffectType <- if (method == "proDA") "modeled_log2_difference" else x$EffectType
    x$StatisticType <- if (method == "proDA") "proDA_Wald_t" else x$StatisticType
    x$EffectScale <- "log2"
    x <- merge(x, meta, by = "AnalysisID", all.x = TRUE, sort = FALSE)
    x <- x[match(seq_len(nrow(rows)), match(x$AnalysisID, rows$AnalysisID) + (match(x$ContrastID, c("C001", "C002", "C003")) - 1L) * length(ids)), , drop = FALSE]
    structure(list(run = list(RunID = "T7_FIXTURE", Engine = method, Method = method),
                   features = list(eligible = ids, excluded = data.frame()), contrasts = specs,
                   results = x, overall = data.frame(), native = list(contrast = data.frame(), overall = data.frame()),
                   design = list(sample_table = data.frame()), input_provenance = list(input_scale = "already_log2"), files = list()),
              class = c("DAResult", "list"))
  }
  limma_result <- make_result("limma")
  proda_result <- make_result("proDA")

  record_test("count_summary_exhaustive_and_not_testable", {
    counts <- da2_t7_count_summary(limma_result)
    expect_equal(counts$ContrastID, c("C001", "C002", "C003"), "T7 contrast order changed")
    expect_equal(counts[1, c("UpN", "DownN", "NotSigN", "NotTestableN", "EligibleN", "TestedN")],
                 data.frame(UpN = 1L, DownN = 1L, NotSigN = 2L, NotTestableN = 1L, EligibleN = 5L, TestedN = 4L),
                 "C001 count summary is not exhaustive")
    expect_true(all(counts$CountInvariant), "Count partition invariant failed")
    expect_equal(counts[counts$ContrastID == "C003", c("TestedN", "NotTestableN")], data.frame(TestedN = 0L, NotTestableN = 5L), "All-NotTestable contrast was not preserved")
    expect_true(all(counts$BHScope == "BH within each contrast"), "T7 did not expose per-contrast BH scope")
  })

  record_test("same_helpers_for_limma_and_proda_standardized_rows", {
    limma_counts <- da2_t7_count_summary(limma_result)
    proda_counts <- da2_t7_count_summary(proda_result)
    expect_equal(limma_counts[, c("ContrastID", "EligibleN", "TestedN", "UpN", "DownN", "NotSigN", "NotTestableN")],
                 proda_counts[, c("ContrastID", "EligibleN", "TestedN", "UpN", "DownN", "NotSigN", "NotTestableN")],
                 "Limma and proDA did not use the same T7 count helper")
    expect_equal(da2_t7_downstream_result(limma_result)$method, "limma", "Limma downstream method provenance missing")
    expect_equal(da2_t7_downstream_result(proda_result)$method, "proDA", "proDA downstream method provenance missing")
  })

  record_test("effect_matrix_uses_analysis_id_and_na_cells", {
    matrix_obj <- da2_t7_effect_matrix(limma_result, c("C001", "C002", "C003"))
    expect_equal(rownames(matrix_obj$effects), ids, "Effect matrix did not preserve AnalysisID universe/order")
    expect_true(is.na(matrix_obj$effects["P4", "C001"]), "NotTestable effect cell was not NA")
    expect_true(is.na(matrix_obj$effects["P1", "C003"]) && is.na(matrix_obj$effects["P5", "C003"]), "All-NotTestable contrast was not unavailable")
    expect_equal(matrix_obj$effects["P3", "C001"], 0, "Finite zero Effect was incorrectly changed")
    expect_equal(nrow(matrix_obj$annotations), length(ids), "Duplicate Gene labels incorrectly changed annotation row identity")
    missing_row_result <- limma_result
    missing_row_result$results <- limma_result$results[!(limma_result$results$ContrastID == "C002" & limma_result$results$AnalysisID == "P5"), , drop = FALSE]
    missing_counts <- da2_t7_count_summary(missing_row_result, "C002")
    expect_equal(missing_counts$NotTestableN, 2L, "Missing standardized contrast/protein row was not exposed as unavailable")
    missing_matrix <- da2_t7_effect_matrix(missing_row_result, "C002")
    expect_true(is.na(missing_matrix$effects["P5", "C002"]), "Missing contrast/protein cell was not kept unavailable")
    bad <- limma_result
    bad$results$EffectScale[bad$results$ContrastID == "C002"] <- "log10"
    expect_true(inherits(try(da2_t7_effect_matrix(bad, c("C001", "C002")), silent = TRUE), "try-error"), "Incompatible effect scales were silently combined")
  })

  record_test("selection_uses_stored_regulation_and_handles_empty_union", {
    selected <- da2_t7_select_analysis_ids(limma_result, c("C001", "C002"), "significant_union", top_n = NULL)
    expect_set_equal(selected$analysis_ids, c("P1", "P2", "P3"), "Significant union did not use stored Regulation")
    empty <- da2_t7_select_analysis_ids(limma_result, "C003", "significant_union", top_n = 50)
    expect_true(length(empty$analysis_ids) == 0L && nzchar(empty$empty_reason), "Empty significant union did not produce a clear state")
    one <- da2_t7_prepare_heatmap(limma_result, "C001", "all_eligible", top_n = NULL)
    expect_true(ncol(one$ordered_values) == 1L && inherits(da2_t7_effect_heatmap_plot(one), "ggplot"), "One-contrast heatmap state failed")
  })

  record_test("heatmap_clustering_never_imputes_na", {
    h <- da2_t7_prepare_heatmap(limma_result, c("C001", "C002"), "all_eligible", top_n = NULL, row_cluster = TRUE, col_cluster = TRUE)
    expect_true(anyNA(h$ordered_values), "Heatmap preparation imputed unavailable effect cells")
    expect_true(grepl("complete-effect|unavailable|Clustering", h$clustering_note, ignore.case = TRUE), "Heatmap clustering provenance was not retained")
    no_rows <- da2_t7_prepare_heatmap(limma_result, "C003", "significant_union", top_n = 50)
    expect_true(isTRUE(no_rows$empty) && inherits(da2_t7_effect_heatmap_plot(no_rows), "ggplot"), "No-valid-row heatmap state failed")
  })

  record_test("standardized_exports_and_downstream_interface", {
    out <- file.path(ctx$outputs, "t7_exports")
    exports <- da2_t7_write_exports(limma_result, out, c("C001", "C002"), "all_eligible", top_n = NULL, export_csv = TRUE)
    expect_true(length(exports$pdf) == 2L && all(file.exists(exports$pdf)), "T7 PDFs were not exported")
    expect_file_nonempty(exports$provenance, "T7 provenance export is missing")
    expect_true(all(file.exists(exports$csv)), "T7 CSV export set is incomplete")
    effect_csv <- data.table::fread(file.path(out, "da2_t7_effect_matrix.csv"), data.table = FALSE, na.strings = "NA")
    expect_columns_include(effect_csv, c("AnalysisID", "C001", "C002"), "T7 effect matrix schema is incomplete")
    expect_true(is.na(effect_csv$C001[effect_csv$AnalysisID == "P4"]), "Exported NA effect cell was not preserved")
    expect_false(any(grepl("Very long comparison label|control", basename(c(exports$pdf, exports$csv)), fixed = FALSE)), "Raw contrast label leaked into T7 filenames")
    downstream <- da2_t7_downstream_result(limma_result, c("C002", "C001"), c("P2", "P1"))
    expect_equal(downstream$contrast_ids, c("C002", "C001"), "Downstream contrast selection/reorder changed")
    expect_equal(downstream$analysis_ids, c("P2", "P1"), "Downstream AnalysisID selection changed")
    expect_true(identical(downstream$adjustment_scope, "BH within each contrast") && is.matrix(downstream$regulation_matrix), "Downstream interface lacks standardized provenance/matrices")
  })

  record_test("gui_boundary_and_state_wording", {
    app_text <- paste(readLines(file.path(ctx$package_root, "app", "app.R"), warn = FALSE), collapse = "\n")
    expect_true(grepl("da2_t7_export", app_text, fixed = TRUE) && grepl("BH within each contrast", app_text, fixed = TRUE), "T7 GUI/export boundary is missing")
    expect_true(grepl("rv\\$da2_stale", app_text) && grepl("Multi-contrast summary is stale", app_text, fixed = TRUE), "Multi-contrast stale-state messaging is missing")
    expect_true(grepl("run_volcano(data_for_analysis()$quantity", app_text, fixed = TRUE) && grepl("Protein Explorer", app_text, fixed = TRUE), "Legacy Volcano or Protein Explorer boundary changed")
  })
  TRUE
}
