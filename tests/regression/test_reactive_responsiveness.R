# Reactive responsiveness guards. These are structural checks: navigation must
# not refit analyses, and the dataset-invariant Explorer index must have one
# cached preparation boundary rather than one build per output.

test_reactive_responsiveness <- function(ctx) {
  app_text <- paste(readLines(file.path(ctx$package_root, "app", "app.R"), warn = FALSE), collapse = "\n")
  record_test("explorer_index_cached_per_dataset", {
    expect_true(grepl("explorer_index_cache <- reactiveVal(NULL)", app_text, fixed = TRUE), "Explorer cache state is missing")
    expect_true(grepl("explorer_index <- reactive({", app_text, fixed = TRUE), "Explorer cache reactive is missing")
    expect_true(grepl("cached <- build_protein_explorer_index(rv$data)", app_text, fixed = TRUE), "Explorer cache does not build from canonical imported data")
    expect_false(grepl("build_protein_explorer_index(data_for_analysis())", app_text, fixed = TRUE), "Explorer index is still rebuilt from the metadata-derived reactive")
    expect_false(grepl("index <- tryCatch(explorer_index()", app_text, fixed = TRUE), "Explorer shell still builds the index merely to render lookup controls")
  })
  record_test("analysis_fitting_remains_action_driven", {
    expect_true(grepl("observeEvent(input$run_qc", app_text, fixed = TRUE), "QC is not action-driven")
    expect_true(grepl("observeEvent(input$run_pca", app_text, fixed = TRUE), "PCA is not action-driven")
    expect_true(grepl("observeEvent(input$run_explorer", app_text, fixed = TRUE), "Explorer generation is not action-driven")
    expect_true(grepl("observeEvent(input$run_da2", app_text, fixed = TRUE), "DA 2.0 fitting is not action-driven")
  })
}
