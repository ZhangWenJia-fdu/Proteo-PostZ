test_gui_preview_and_exports <- function(ctx) {
  record_test("preview_invalid_path_guard", {
    invalid <- list(NULL, list("not-a-path"), NA_character_, character(), "")
    expect_true(all(vapply(invalid, function(x) is.null(preview_file_or_null(x)), logical(1))), "Invalid preview path state was not converted to NULL")
    missing <- file.path(ctx$outputs, "preview-does-not-exist.png")
    expect_true(is.null(preview_file_or_null(missing)), "Missing preview path was not converted to NULL")
    valid <- file.path(ctx$outputs, "valid-preview.png")
    writeBin(charToRaw("preview"), valid)
    expect_equal(preview_file_or_null(valid), valid, "Existing scalar preview file was rejected")
  })
  record_test("ml_union_only_rf", {
    rf <- paste0("RF", 1:3)
    expect_equal(select_ml_feature_ids("union", list(rf = rf, l1 = NULL, rfl1 = NULL), 50), rf, "Union changed the only available RF result")
  })
  record_test("ml_union_only_l1", {
    l1 <- paste0("L1", 1:3)
    expect_equal(select_ml_feature_ids("union", list(rf = NULL, l1 = l1, rfl1 = NULL), 50), l1, "Union changed the only available L1 result")
  })
  record_test("ml_union_only_rfl1", {
    rfl1 <- paste0("RFL1", 1:3)
    expect_equal(select_ml_feature_ids("union", list(rf = NULL, l1 = NULL, rfl1 = rfl1), 50), rfl1, "Union changed the only available RF+L1 result")
  })
  record_test("ml_union_multiple_sources", {
    rf <- c("A", "B"); l1 <- c("B", "C"); rfl1 <- c("C", "D")
    expect_equal(select_ml_feature_ids("union", list(rf = rf, l1 = l1, rfl1 = rfl1), 50), c("A", "B", "C", "D"), "Union did not use deterministic set-union order")
  })
  ids <- paste0("P", sprintf("%03d", 1:12))
  sets <- list(GroupA = c(ids[1:8], ids[9]), GroupB = c(ids[1:8], ids[10]), GroupC = c(ids[1:8], ids[11:12]))
  record_test("upset_three_group_heavy_overlap", {
    d <- file.path(ctx$outputs, "upset_preview"); dir.create(d, recursive = TRUE)
    m <- make_set_membership(sets)
    expect_equal(sum(m$GroupA == 1 & m$GroupB == 1 & m$GroupC == 1), 8L, "Unexpected three-group intersection")
    expect_equal(setequal(names(sets), colnames(m)[-1]), TRUE, "UpSet group columns changed")
    plot_venn_upset(sets, d, width = 4, height = 4)
    expect_file_nonempty(file.path(d, "upset.pdf")); expect_file_nonempty(file.path(d, "venn.pdf"))
  })
  record_test("upset_intersection_count_labels", {
    m <- make_set_membership(sets)
    plotted <- upset_intersection_data(m)
    expect_true(length(plotted$values) > 0, "UpSet intersection data is empty")
    expect_equal(sum(plotted$values), nrow(m), "Plotted intersection counts do not cover the membership table")
    expect_equal(length(plotted$labels), length(plotted$values), "UpSet labels and bars are not one-to-one")
    triple <- match("111", plotted$labels)
    expect_true(!is.na(triple), "Triple intersection bar is missing")
    expect_equal(plotted$values[[triple]], 8L, "Triple intersection count label differs from bar count")
  })
  ann <- data.frame(Accession = ids[1:10], GRAVY = seq(-1, 1, length.out = 10), TM_helices = 0:9, MW = 50:59, pI = 6:15, Length = 100:109, Subcellular_class = rep(c("Cytosol", "Membrane"), 5))
  af <- file.path(ctx$fixtures, "annotation_preview.csv"); data.table::fwrite(ann, af)
  record_test("annotation_three_group_preservation", {
    d <- file.path(ctx$outputs, "annotation_preview"); dir.create(d, recursive = TRUE)
    result <- run_physicochemical(sets, af, d, width = 3, height = 3)
    expect_set_equal(unique(result$data$Group), names(sets), "Annotation group labels were not preserved")
    cov <- data.table::fread(file.path(d, "annotation_mapping_coverage.csv"), data.table = FALSE)
    expect_columns_include(cov, c("Group", "Queried_Proteins", "Matched_Proteins", "Unmatched_Proteins", "Match_Percent"))
    expect_equal(cov$Matched_Proteins, c(9L, 9L, 8L), "Annotation coverage counts differ")
  })
  record_test("annotation_low_match_coverage", {
    d <- file.path(ctx$outputs, "annotation_low"); dir.create(d, recursive = TRUE)
    result <- withCallingHandlers(
      run_physicochemical(lapply(sets, function(x) c(x[1], "UNMATCHED")), af, d, width = 3, height = 3),
      warning = function(w) stop(conditionMessage(w), call. = FALSE))
    for (prop in c("GRAVY", "MW", "pI", "Length"))
      expect_file_nonempty(file.path(d, paste0(prop, "_distribution.pdf")))
    # 同一批蛋白的不同属性可有不同的稀疏组。
    mix <- data.frame(Group = c("A", "B", "B", "C", "C"), MW = c(10, 20, 20, 30, 40), pI = 5:9)
    mw <- ggplot2::ggplot_build(physicochemical_distribution_plot(mix, "MW", "npg"))$data
    expect_equal(unique(as.numeric(mw[[1]]$x)), 3, "Only group C should have MW density")
    transformed <- ggplot2::ggplot_build(physicochemical_distribution_plot(mix, "MW", "npg", sqrt_axis = TRUE))$data
    expect_equal(transformed[[1]]$density, mw[[1]]$density, "Axis spacing changed MW density")
    expect_equal(transformed[[2]]$middle, mw[[2]]$middle, "Axis spacing changed MW median")
    expect_equal(mw[[3]]$y, c(10, 20), "Singleton and constant MW groups must retain their values")
    pi_layers <- ggplot2::ggplot_build(physicochemical_distribution_plot(mix, "pI", "npg"))$data
    expect_equal(pi_layers[[3]]$y, 5, "Only group A should have a single pI value")
    expect_true(all(result$coverage$Match_Percent < 100), "Partial annotation mismatch was not reported")
    expect_set_equal(unique(result$data$Group), names(sets), "Low-coverage annotation changed group labels")
  })
  record_test("annotation_zero_match_no_fake_group", {
    d <- file.path(ctx$outputs, "annotation_zero"); dir.create(d, recursive = TRUE)
    err <- tryCatch({ run_physicochemical(lapply(sets, function(x) "NO_MATCH"), af, d); NULL }, error = identity)
    expect_true(!is.null(err) && grepl("No proteins could be matched", conditionMessage(err), fixed = TRUE), "Zero-match annotation did not return a clear message")
    cov <- data.table::fread(file.path(d, "annotation_mapping_coverage.csv"), data.table = FALSE)
    expect_equal(sum(cov$Matched_Proteins), 0L, "Zero-match coverage was not exact")
    expect_false(any(grepl("Group1", cov$Group, fixed = TRUE)), "Zero-match path fabricated Group1")
  })
  record_test("v22_gui_preview_and_table_boundaries", {
    app_text <- paste(readLines(file.path(ctx$package_root, "app", "app.R"), warn = FALSE), collapse = "\n")
    helper_text <- paste(readLines(file.path(ctx$package_root, "app", "R", "ui_helpers.R"), warn = FALSE), collapse = "\n")
    expect_true(grepl("preview_file_or_null(rv$preview[[.id]])", app_text, fixed = TRUE), "Shared preview output does not validate its path before rendering")
    expect_true(grepl("uiOutput(paste0(id, \"_preview_ui\"))", helper_text, fixed = TRUE) && grepl("req(p)", app_text, fixed = TRUE), "Empty previews remain bound to renderImage without a conditional UI guard")
    expect_true(grepl("empty_preview <- function", helper_text, fixed = TRUE) && grepl("preview-wrap.preview-empty", app_text, fixed = TRUE) && grepl("empty_preview(rv$status[[\"da2\"]]", app_text, fixed = TRUE), "DA/Explorer empty previews do not use the shared centered empty-preview styling")
    expect_true(grepl("input-overview-tables", app_text, fixed = TRUE) && grepl("input-counts-table", app_text, fixed = TRUE) && grepl("display: flow-root", app_text, fixed = TRUE), "Input overview tables lack a scoped normal-flow boundary for DataTable controls")
    expect_true(grepl("input-overview-metrics", app_text, fixed = TRUE) && grepl("repeat(auto-fit, minmax(150px, 1fr))", app_text, fixed = TRUE) && grepl("font-size: 16px", app_text, fixed = TRUE), "Input overview metrics lack a compact responsive normal-flow layout")
    expect_true(grepl("outputOptions(output, paste0(.id, \"_preview\"), suspendWhenHidden = TRUE)", app_text, fixed = TRUE), "Shared previews are not explicitly suspended when hidden")
    expect_true(grepl("server = TRUE", app_text, fixed = TRUE) && grepl("deferRender = TRUE", app_text, fixed = TRUE), "Large GUI tables lack explicit server-side/deferred rendering")
    expect_false(grepl("DTOutput(\"da2_overall_table\")", app_text, fixed = TRUE), "Redundant overall DA table remains in the default GUI")
    expect_false(grepl("output$da2_diagnostic_table", app_text, fixed = TRUE) || grepl("output$da2_contrast_review", app_text, fixed = TRUE), "Technical DA audit tables remain registered")
    expect_true(grepl("da2_design_summary", app_text, fixed = TRUE) && grepl("da2_contrast_summary", app_text, fixed = TRUE), "Compact DA run/design summary is missing")
    expect_true(grepl("Export selected contrast volcano PDF", app_text, fixed = TRUE) && grepl("Export multi-contrast tables and PDFs", app_text, fixed = TRUE), "Existing DA export controls were removed")
    expect_true(grepl("paste0(x$Label, \" (\", x$ContrastID, \")\")", app_text, fixed = TRUE), "User-facing contrast selector does not lead with biological meaning")
    expect_true(grepl("da2_result_for_contrast", app_text, fixed = TRUE), "Contrast switching is not using stored standardized results")
    # 在独立进程中渲染，避免应用加载改变其余测试的工作目录和全局状态。
    markup <- callr::r(function() {
      Sys.setenv(R_USER_CACHE_DIR = tempdir())
      source("app.R", encoding = "UTF-8")
      as.character(htmltools::renderTags(ui)$html)
    }, wd = file.path(ctx$package_root, "app"))
    page <- xml2::read_html(markup)
    unique_node <- function(parent, xpath) {
      nodes <- xml2::xml_find_all(parent, xpath)
      expect_equal(length(nodes), 1L, paste("Expected exactly one GUI element:", xpath))
      nodes[[1L]]
    }
    defaults <- c(qc_subset = "all", cv_subset = "all", cor_subset = "all", cor_missing = "pairwise",
                  qc_box_scope = "all", cv_input_scale = "linear", cv_scope = "common", cv_rule = "both", cv_min_percent = "50", cv_range = "full")
    for (id in names(defaults)) {
      unique_node(page, sprintf("//select[@id='%s']/option[@value='%s' and @selected]", id, defaults[[id]]))
    }
    unique_node(page, "//input[@id='cv_both_count' and @value='3']")
    unique_node(page, "//input[@id='cv_both_percent' and @value='75']")
    expect_equal(length(xml2::xml_find_all(page, "//*[starts-with(@id,'cv_common_')]")), 0L, "Common must be fixed")
    unique_node(page, "//input[@id='cor_min_shared' and @value='3']")
    unique_node(page, "//input[@id='phys_sqrt_axis' and not(@checked)]")
    unique_node(page, "//select[@id='cor_style']/option[@value='clean' and @selected]")
    unique_node(page, "//select[@id='cor_style']/option[@value='classic']")
    unique_node(page, "//input[@id='cor_numbers' and @checked]")
    da <- unique_node(page, "//div[@data-value='plot-da2']")
    plots <- c("Volcano" = "da2_volcano_plot", "Multi-contrast regulation summary" = "da2_t7_count_plot",
               "Effect heatmap" = "da2_t7_heatmap")
    for (label in names(plots)) {
      panel <- unique_node(da, sprintf(".//div[@data-value='%s']", label))
      unique_node(da, sprintf(".//a[normalize-space(.)='%s' and @href='#%s']", label, xml2::xml_attr(panel, "id")))
      unique_node(panel, sprintf(".//*[@id='%s' and contains(@class,'shiny-plot-output')]", plots[[label]]))
    }
    expect_true(grepl("output_summary_box", helper_text, fixed = TRUE) && grepl("output_summary_content", helper_text, fixed = TRUE) && grepl("No output generated yet.", helper_text, fixed = TRUE), "Shared Output summary helper or empty state is missing")
    for (id in c("idbar", "qc", "da2")) {
      panel <- unique_node(page, sprintf("//div[@data-value='plot-%s']", id))
      unique_node(panel, sprintf(".//details[summary='Output files']//*[@id='%s_output_summary' and contains(@class,'shiny-html-output')]", id))
    }
    expect_true(grepl("output$qc_output_summary <- renderUI", app_text, fixed = TRUE) &&
                grepl("output$da2_output_summary <- renderUI", app_text, fixed = TRUE),
                "QC and DA 2.0 output summary renderers are missing")
    expect_true(grepl("output_summary_files", app_text, fixed = TRUE) && grepl("output_dir = output_dir", app_text, fixed = TRUE), "Output summaries are not derived from runtime output objects")
    expect_false(grepl("verbatimTextOutput", helper_text, fixed = TRUE), "Legacy monospaced status output remains in the shared analysis-card component")
    expect_false(grepl("DTOutput(\"da2_result_table\")", app_text, fixed = TRUE) || grepl("DTOutput(\"da2_t7_count_table\")", app_text, fixed = TRUE), "Removed DA tables remain in the default GUI")
    expect_true(grepl("AnalysisIDs to include in heatmap", app_text, fixed = TRUE) && grepl("input.da2_t7_selection_mode == 'selected_ids'", app_text, fixed = TRUE), "Explicit heatmap AnalysisID input is not conditional")
    expect_true(grepl("table-pane", app_text, fixed = TRUE) && grepl("dataTables_scroll", app_text, fixed = TRUE), "Explorer table containment CSS/wrappers are missing")
    expect_true(grepl("output_summary_content(rv$output_summary[[.id]])", app_text, fixed = TRUE) && grepl("pdf_label = \"PDF panel\"", app_text, fixed = TRUE), "Explorer output summary is missing")
    expect_true(grepl("explorer-control-grid", app_text, fixed = TRUE) && grepl("@media (max-width: 1100px)", app_text, fixed = TRUE), "Explorer responsive two-column layout is missing")
    explorer_text <- paste(readLines(file.path(ctx$package_root, "app", "R", "protein_explorer.R"), warn = FALSE), collapse = "\n")
    expect_true(grepl("protein_explorer_adaptive_columns", explorer_text, fixed = TRUE) && grepl("label_wrap_gen", explorer_text, fixed = TRUE), "Explorer adaptive facet or wrapping logic is missing")
    expect_true(grepl("da2_t7_contrast_map", app_text, fixed = TRUE) && grepl("da2_t7_count_plot", app_text, fixed = TRUE), "Existing Multi-contrast result path was removed")
    expect_false(grepl("Physicochemical property distributions.*nav_panel", app_text, perl = TRUE), "Physicochemical property pagination was changed in this task")
    expect_false(grepl("Slingshot pseudotime.*nav_panel", app_text, perl = TRUE), "Slingshot pagination was changed in this task")
    expect_false(grepl("Differential Analysis 2.0 /", app_text, fixed = TRUE) || grepl("Protein Explorer /", app_text, fixed = TRUE) || grepl("T7 Multi-contrast summary", app_text, fixed = TRUE) || grepl("E01", app_text, fixed = TRUE), "Internal/bilingual V2.2 GUI wording remains")
    expect_false(grepl("Vector PDF uses points: 250 pt", app_text, fixed = TRUE), "Vector-PDF implementation note remains in app GUI")
    expect_true(grepl("uiOutput(\"explorer_resolution_status\")", app_text, fixed = TRUE) && grepl("uiOutput(\"explorer_missingness_table_ui\")", app_text, fixed = TRUE), "Explorer empty states are still full DataTables")
  })
  rank_mat <- matrix(c(99, 0, NA, 10, 5, 0, 1, NA, 0, 20, 2, 3), nrow = 4, dimnames = list(paste0("R", 1:4), paste0("S", 1:3)))
  rank_groups <- make_group_info(colnames(rank_mat), c("A", "A", "B"))
  record_test("rank_abundance_na_exclusion", {
    d <- file.path(ctx$outputs, "rank_na"); dir.create(d, recursive = TRUE)
    x <- plot_rank_abundance(rank_mat, rank_groups, file.path(d, "rank.pdf"), file.path(d, "rank.csv"), width = 3, height = 3, transform = "log10")
    expect_true(!any(is.na(x$Raw_Abundance)), "NA abundance entered rank data"); expect_equal(nrow(x), sum(!is.na(rank_mat)), "NA values were not excluded")
  })
  record_test("rank_abundance_zero_valid", {
    d <- file.path(ctx$outputs, "rank_zero"); dir.create(d, recursive = TRUE)
    x <- plot_rank_abundance(rank_mat, rank_groups, file.path(d, "rank.pdf"), file.path(d, "rank.csv"), width = 3, height = 3, transform = "log2")
    expect_true(any(x$Raw_Abundance == 0), "Valid zero was removed"); expect_true(all(abs(x$Transformed_Abundance[x$Raw_Abundance == 0]) <= 1e-12), "Valid zero did not transform to zero")
  })
  record_test("rank_abundance_log2_log10_parity", {
    d <- file.path(ctx$outputs, "rank_transforms"); dir.create(d, recursive = TRUE)
    x2 <- plot_rank_abundance(rank_mat, rank_groups, file.path(d, "log2.pdf"), file.path(d, "log2.csv"), width = 3, height = 3, transform = "log2")
    x10 <- plot_rank_abundance(rank_mat, rank_groups, file.path(d, "log10.pdf"), file.path(d, "log10.csv"), width = 3, height = 3, transform = "log10")
    expect_equal(x2$ProteinID, x10$ProteinID, "Transform changed rank ordering"); expect_equal(x2$Rank, x10$Rank, "Transform changed ranks"); expect_near(x10$Transformed_Abundance[x10$Raw_Abundance == 99], 2, message = "log10(+1) sanity check failed")
    expect_file_nonempty(file.path(d, "log2.pdf")); expect_file_nonempty(file.path(d, "log10.pdf"))
  })
}
