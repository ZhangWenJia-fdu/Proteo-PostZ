# T3 Protein Explorer integration tests. Synthetic data only.

test_protein_explorer_presentation <- function(ctx) {
  samples <- paste0("S", 1:6)
  sample_meta <- data.frame(
    original_name = samples, display_name = paste0("Shown", 1:6),
    group_suffix = c("A", "A", "A", "B", "B", "B"),
    group = c("GroupA", "GroupA", "GroupA", "GroupB", "GroupB", "GroupB"),
    Subject = c("Sub1", "Sub2", "Sub3", "Sub1", "Sub2", "Sub3"), stringsAsFactors = FALSE
  )
  ids <- paste0("P", sprintf("%02d", 1:13))
  meta <- data.frame(AnalysisID = ids, ProteinName = paste("Long protein label", ids), GeneName = paste0("G", ids),
    Accession = paste0("ACC", ids), SourceProteinGroup = paste0("PG", ids), FeatureID = paste0("F", ids), stringsAsFactors = FALSE)
  mat <- matrix(rep(seq_len(6), length(ids)), nrow = length(ids), byrow = TRUE, dimnames = list(ids, samples))
  mat[2, 5] <- NA_real_
  mat[3, ] <- 4
  mat[4, 1] <- 0
  source_data <- list(quantity = mat, meta = meta, samples = samples, sample_metadata = sample_meta, input_source = "diann", software = "DIANN")
  long <- protein_explorer_long_data(source_data, ids, sample_meta, display_scale = "log2p1")
  group_order <- c("GroupA", "GroupB")

  record_test("subject_lines_complete_and_missing", {
    lines <- protein_explorer_subject_line_data(long[long$AnalysisID %in% c("P01", "P02"), , drop = FALSE], group_order)
    expect_equal(nrow(lines[lines$AnalysisID == "P01", , drop = FALSE]), 6L, "Complete Subject pairs did not produce one adjacent edge per subject")
    expect_equal(nrow(lines[lines$AnalysisID == "P02", , drop = FALSE]), 4L, "Protein-level missing observation incorrectly generated a line")
    report <- protein_explorer_subject_pair_report(long[long$AnalysisID %in% c("P01", "P02"), , drop = FALSE], group_order)
    p2 <- report$summary[report$summary$AnalysisID == "P02", , drop = FALSE]
    expect_equal(p2$StructuralCompleteN, 3L, "Structural complete-pair count is wrong")
    expect_equal(p2$CompleteObservedPairN, 2L, "Protein-level complete observed-pair count is wrong")
    expect_equal(p2$IncompleteObservedPairN, 1L, "Protein-level incomplete-pair count is wrong")
  })

  record_test("subject_duplicate_and_intermediate_break", {
    duplicate_meta <- rbind(sample_meta, data.frame(original_name = "S7", display_name = "Shown7", group_suffix = "A", group = "GroupA", Subject = "Sub1", stringsAsFactors = FALSE))
    duplicate_mat <- cbind(mat[1, , drop = FALSE], P01_extra = 7)
    colnames(duplicate_mat)[7] <- "S7"
    duplicate_long <- protein_explorer_long_data(list(quantity = duplicate_mat, meta = meta[1, , drop = FALSE], samples = duplicate_meta$original_name, sample_metadata = duplicate_meta, input_source = "diann", software = "DIANN"), "P01", duplicate_meta)
    duplicate_report <- protein_explorer_subject_pair_report(duplicate_long, group_order)
    expect_true(any(duplicate_report$summary$InvalidDuplicateN > 0), "Duplicate Subject x Group was not reported as invalid")
    three_meta <- data.frame(original_name = paste0("T", 1:3), display_name = paste0("T", 1:3), group_suffix = c("1", "2", "3"), group = paste0("Group", 1:3), Subject = "SubX", stringsAsFactors = FALSE)
    three_mat <- matrix(c(1, NA, 3), nrow = 1, dimnames = list("P01", three_meta$original_name))
    three_long <- protein_explorer_long_data(list(quantity = three_mat, meta = meta[1, , drop = FALSE], samples = three_meta$original_name, sample_metadata = three_meta, input_source = "diann", software = "DIANN"), "P01", three_meta)
    three_lines <- protein_explorer_subject_line_data(three_long, c("Group1", "Group2", "Group3"))
    expect_equal(nrow(three_lines), 0L, "A line crossed an unobserved intermediate group")
  })

  record_test("panel_order_pagination_adaptive_facets_and_zscore", {
    pages <- protein_explorer_panel_page_ids(ids, 12L)
    expect_equal(length(pages), 2L, "13 selected proteins did not paginate into two pages")
    expect_equal(pages[[1L]], ids[1:12], "Panel pagination changed selection order")
    expect_equal(pages[[2L]], ids[13], "Final partial panel page is incorrect")
    expect_equal(vapply(1:4, protein_explorer_adaptive_columns, integer(1)), c(1L, 2L, 2L, 2L), "One-to-four protein facet columns are not adaptive")
    expect_equal(protein_explorer_adaptive_dimensions(1)$rows, 1L, "One-protein panel did not use one row")
    expect_equal(protein_explorer_adaptive_dimensions(2)$rows, 1L, "Two-protein panel did not use one row")
    expect_equal(protein_explorer_adaptive_dimensions(3)$rows, 2L, "Three-protein panel did not use a 2 + 1 layout")
    expect_equal(protein_explorer_adaptive_dimensions(4)$rows, 2L, "Four-protein panel did not use a 2 x 2 layout")
    for (n in 1:4) {
      p <- protein_explorer_panel_plot(long, ids[seq_len(n)], columns = 4, y_scale = "free", subject_lines = TRUE)
      expect_true(inherits(p, "ggplot"), paste("Adaptive panel failed for", n, "proteins"))
      expect_equal(p$facet$params$ncol, protein_explorer_adaptive_columns(n), paste("Adaptive facet columns failed for", n, "proteins"))
    }
    z <- protein_explorer_panel_plot(long, "P03", y_scale = "zscore")
    expect_true(any(grepl("z-score unavailable", attr(z, "protein_explorer_panel_notes"), fixed = TRUE)), "Constant row did not report unavailable display z-score")
    expect_true(inherits(protein_explorer_panel_plot(long, "P01", y_scale = "common"), "ggplot"), "Common-y panel failed")
  })

  record_test("export_toggle_and_snapshot_state", {
    out <- file.path(ctx$outputs, "explorer_t3_export")
    dir.create(out, recursive = TRUE, showWarnings = FALSE)
    index <- build_protein_explorer_index(source_data)
    resolution <- resolve_protein_explorer_lookup(index, "P01", "AnalysisID")$resolution
    report <- protein_explorer_subject_pair_report(long, group_order)
    stats <- data.frame(AnalysisID = ids[1:2], GroupA = "GroupA", GroupB = "GroupB", P.Value = c(0.01, 0.04), Status = "ok", stringsAsFactors = FALSE)
    paths <- protein_explorer_export_tables(long, resolution, out, exploratory_statistics = stats, export_csv = TRUE, pair_report = report)
    expect_true(length(paths) >= 8L, "T3 export did not create the required tables")
    expect_file_nonempty(file.path(out, "protein_explorer_observations_long.csv"))
    expect_file_nonempty(file.path(out, "protein_explorer_subject_pair_detail.csv"))
    expect_file_nonempty(file.path(out, "protein_explorer_exploratory_statistics.csv"))
    protein_explorer_export_tables(long, resolution, out, exploratory_statistics = NULL, export_csv = FALSE, pair_report = report)
    expect_false(file.exists(file.path(out, "protein_explorer_observations_long.csv")), "CSV-disabled run left a current stale observations export")
    settings <- list(display_scale = "log2p1", plot_mode = "boxplot_points")
    state <- protein_explorer_snapshot_state(source_data, sample_meta, ids[1:2], settings)
    snap <- list(state = state)
    expect_true(protein_explorer_snapshot_matches(snap, state), "Unchanged Explorer snapshot was marked stale")
    changed <- state; changed$sample_metadata$Subject[[1L]] <- "ChangedSubject"
    expect_false(protein_explorer_snapshot_matches(snap, changed), "Subject edit did not invalidate Explorer snapshot")
  })

  record_test("panel_bh_label_is_exploratory", {
    tests <- data.frame(AnalysisID = ids[1:3], GroupA = "GroupA", GroupB = "GroupB", P.Value = c(0.01, 0.02, NA_real_), Status = c("ok", "ok", "not_testable"), stringsAsFactors = FALSE)
    out <- protein_explorer_panel_bh(tests, ids[1:3], "GroupA", "GroupB")
    expect_equal(out$AdjustmentScope[[1L]], "selected_proteins_within_comparison", "Existing panel BH scope contract changed")
    expect_equal(out$AdjustmentLabel[[1L]], "BH within selected protein panel", "Exploratory BH label is not explicit")
    expect_equal(out$TestedN[[1L]], 2L, "Panel BH included a not-testable protein")
  })
  TRUE
}
