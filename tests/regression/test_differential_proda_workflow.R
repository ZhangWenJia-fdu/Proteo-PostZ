test_differential_proda_workflow <- function(ctx) {
  app_text <- paste(readLines(file.path(ctx$package_root, "app", "app.R"), warn = FALSE), collapse = "\n")
  make_fixture <- function() {
    ids <- paste0("S", seq_len(12))
    groups <- rep(c("A", "B", "C"), times = 4)
    subjects <- rep(paste0("Sub", seq_len(4)), each = 3)
    meta <- data.frame(original_name = ids, display_name = ids, group_suffix = groups,
                       group = groups, Subject = subjects, stringsAsFactors = FALSE)
    set.seed(20260920)
    y <- matrix(rnorm(9 * length(ids), mean = 6, sd = 0.25), nrow = 9, ncol = length(ids),
                dimnames = list(paste0("P", seq_len(9)), ids))
    y[1:3, groups == "B"] <- y[1:3, groups == "B"] + 2
    y[4:6, groups == "C"] <- y[4:6, groups == "C"] - 2
    list(ids = ids, groups = groups, meta = meta, quantity = y)
  }
  expect_error_code <- function(expr, code, message) {
    caught <- tryCatch({ force(expr); NULL }, error = function(e) e)
    expect_true(inherits(caught, "proda_e01_rejection") && identical(caught$reason_code, code), message)
  }
  fixture <- make_fixture()
  payload <- list(quantity = fixture$quantity, missingness_matrix = is.na(fixture$quantity),
                  missingness_mode = "zero_is_value", meta = data.frame(
                    AnalysisID = rownames(fixture$quantity),
                    Gene = paste0("G", seq_len(nrow(fixture$quantity))),
                    stringsAsFactors = FALSE
                  ))

  record_test("engine_selector_and_limma_default", {
    expect_true(grepl("selectInput(\"da2_engine\"", app_text, fixed = TRUE), "DA 2.0 engine selector is missing")
    expect_true(grepl("choices = c(\"limma\" = \"limma\", \"proDA\" = \"proDA\")", app_text, fixed = TRUE), "Engine choices are incomplete")
    expect_true(grepl("selected = \"limma\"", app_text, fixed = TRUE), "limma is not the default engine")
    expect_true(grepl("fit_da_limma", app_text, fixed = TRUE) && grepl("fit_da_proda", app_text, fixed = TRUE), "Engine dispatch is incomplete")
    expect_true(grepl("run_volcano(data_for_analysis()$quantity", app_text, fixed = TRUE), "Legacy Volcano route was altered")
    expect_false(any(grepl("run_volcano.*proDA", strsplit(app_text, "\\n", fixed = FALSE)[[1L]], ignore.case = TRUE)), "proDA leaked into the legacy Volcano route")
  })

  record_test("runtime_availability_and_no_fallback", {
    status <- proda_validated_runtime_status()
    expect_true(isTRUE(status$available) && isTRUE(status$compatible), "Validated portable proDA runtime is not available")
    mismatch <- proda_validated_runtime_status(expected_proda = "0.0.0")
    expect_true(isTRUE(mismatch$available) && !isTRUE(mismatch$compatible) && grepl("Unsupported proDA runtime", mismatch$message, fixed = TRUE), "Unsupported proDA runtime was not represented explicitly")
    expect_true(grepl("if (!isTRUE(runtime_status$available) || !isTRUE(runtime_status$compatible)) stop", app_text, fixed = TRUE), "GUI lacks the proDA runtime hard-stop")
    expect_true(grepl("else {\n        fit_da_limma", app_text, fixed = TRUE), "Unavailable proDA path does not have an explicit non-fallback boundary")
  })

  record_test("proda_controls_and_scale_copy", {
    expect_true(grepl("da2_proda_median_normalization", app_text, fixed = TRUE), "proDA normalization control is missing")
    expect_true(grepl("proDA::median_normalization()", app_text, fixed = TRUE), "Native normalization help is missing")
    expect_true(grepl("Missing values are ignored", app_text, fixed = TRUE), "Normalization missing-value wording is missing")
    expect_true(grepl("majority of protein rows do not systematically change", app_text, fixed = TRUE), "Normalization assumption wording is missing")
    expect_true(grepl("Raw linear abundance -> log2(x)", app_text, fixed = TRUE), "proDA raw-linear scale wording is missing")
    expect_false(grepl("da2_engine.*log2(x + 1)", app_text, ignore.case = TRUE), "proDA scale control advertises log2(x+1)")
    expect_true(grepl("normalization = da2_proda_normalization()", app_text, fixed = TRUE), "Normalization is not part of DA snapshot state")
  })

  record_test("input_errors_surface_through_da_input", {
    raw_zero <- payload; raw_zero$quantity[1, 1] <- 0; raw_zero$missingness_matrix <- is.na(raw_zero$quantity)
    expect_error_code(proda_prepare_da_input(raw_zero, fixture$meta, fixture$ids, scale = "raw_linear", zero_mode = "zero_is_value"), "PRODA_RAW_ZERO_INVALID", "GUI proDA raw zero did not use the E01 rejection")
    raw_one <- payload; raw_one$quantity[1, 1] <- 1; raw_one$missingness_matrix <- is.na(raw_one$quantity)
    expect_error_code(proda_prepare_da_input(raw_one, fixture$meta, fixture$ids, scale = "raw_linear", zero_mode = "zero_is_value"), "PRODA_LOG2_ZERO_UNSUPPORTED", "GUI proDA raw=1 did not surface the post-log2 zero rejection")
    logged_zero <- payload; logged_zero$quantity[1, 1] <- 0; logged_zero$missingness_matrix <- is.na(logged_zero$quantity)
    expect_error_code(proda_prepare_da_input(logged_zero, fixture$meta, fixture$ids, scale = "already_log2", zero_mode = "zero_is_value"), "PRODA_LOG2_ZERO_UNSUPPORTED", "GUI proDA already-log2 zero did not use the E01 rejection")
    imputed <- payload; imputed$provenance <- list(imputation_status = "unknown")
    expect_error_message <- function(expr, pattern, message) {
      got <- tryCatch({ force(expr); "" }, error = function(e) conditionMessage(e))
      expect_true(nzchar(got) && grepl(pattern, got, fixed = TRUE), message)
    }
    expect_error_message(proda_prepare_da_input(imputed, fixture$meta, fixture$ids, scale = "already_log2", zero_mode = "zero_is_value"), "explicitly confirm", "GUI proDA unknown imputation provenance was not blocked")
  })

  record_test("proda_run_viewer_and_overall", {
    design <- build_group_design(fixture$meta, fixture$ids, group_order = c("A", "B", "C"), subject_mode = TRUE)
    input_snapshot <- proda_prepare_da_input(payload, fixture$meta, fixture$ids, scale = "already_log2", zero_mode = "zero_is_value")
    expect_equal(input_snapshot$provenance$normalization$method, "none", "proDA normalization default is not OFF")
    set.seed(123)
    result <- fit_da_proda(input_snapshot, design,
                           list(da_pair_contrast(design, "B", "A", "C001"),
                                make_custom_group_contrast(design, c(A = -0.5, B = -0.5, C = 1), "C - mean(A,B)", "C002")),
                           run_id = "PRODA_WORKFLOW")
    result$run$Engine <- "proDA"
    expect_equal(da2_result_engine(result), "proDA", "Standardized viewer did not identify proDA")
    expect_equal(unique(result$results$Method), "proDA", "Directed result method was not proDA")
    expect_equal(unique(result$results$StatisticType), "proDA_Wald_t", "Directed result statistic type was not native proDA")
    expect_true(nrow(result$overall) == length(input_snapshot$eligible_proteins), "proDA overall result identity changed")
    expect_true(all(is.na(result$overall$Effect)) && all(is.na(result$overall$Regulation)), "proDA overall became directional")
    expect_equal(unique(result$overall$StatisticType), "proDA_nested_F", "proDA overall statistic type was not preserved")
    plot <- da2_volcano_plot(result, "C001")
    expect_true(inherits(plot, "ggplot"), "Standardized proDA result did not reach the volcano viewer")
    before <- da2_result_for_contrast(result, "C001")
    after <- da2_result_for_contrast(result, "C002")
    expect_equal(before$P.Value, da2_result_for_contrast(result, "C001")$P.Value, "Contrast switching changed stored proDA P-values")
    expect_true(!identical(before$ContrastID, after$ContrastID), "Contrast viewer did not switch contrast identity")
    expect_true(grepl("Status.*==.*OK", paste(deparse(body(da2_volcano_plot)), collapse = " "), fixed = FALSE), "Volcano does not filter by standardized OK status")
    expect_true(grepl("NotTestable", paste(deparse(body(da2_volcano_plot)), collapse = " "), fixed = TRUE), "Volcano does not retain NotTestable display semantics")
  })

  record_test("normalization_stale_state_and_export", {
    design <- build_group_design(fixture$meta, fixture$ids, group_order = c("A", "B", "C"), subject_mode = FALSE)
    specs <- make_reference_contrasts(design, "A")
    s_limma <- da2_snapshot_state("proda_workflow", payload, fixture$meta, c("A", "B", "C"), "A", specs, FALSE, "already_log2", 0, method = "limma", normalization = "none")
    s_proda <- da2_snapshot_state("proda_workflow", payload, fixture$meta, c("A", "B", "C"), "A", specs, FALSE, "already_log2", 0, method = "proDA", normalization = "none")
    s_norm <- da2_snapshot_state("proda_workflow", payload, fixture$meta, c("A", "B", "C"), "A", specs, FALSE, "already_log2", 0, method = "proDA", normalization = "proDA_median_normalization")
    expect_false(da2_snapshot_matches(s_limma, s_proda), "Engine change did not stale DA state")
    expect_false(da2_snapshot_matches(s_proda, s_norm), "proDA normalization change did not stale DA state")
    input_snapshot <- proda_prepare_da_input(payload, fixture$meta, fixture$ids, scale = "already_log2", zero_mode = "zero_is_value")
    set.seed(123)
    result <- fit_da_proda(input_snapshot, design, list(da_pair_contrast(design, "B", "A", "C001")), run_id = "PRODA_EXPORT")
    result$run$Engine <- "proDA"
    out <- file.path(ctx$outputs, "da2_proda_workflow")
    files <- da2_write_result_exports(result, out, "C001", export_csv = TRUE, include_overall = TRUE)
    expect_true(grepl("da2_proDA_C001_volcano.pdf$", files$pdf), "proDA export filename did not identify the engine")
    expect_true(file.exists(file.path(out, "da2_proDA_C001_results.csv")), "proDA contrast export is missing")
    expect_true(file.exists(file.path(out, "da2_proDA_overall_results.csv")), "proDA overall export is missing")
    expect_file_nonempty(files$provenance, "proDA provenance export is missing")
    provenance_text <- paste(readLines(files$provenance, warn = FALSE), collapse = " ")
    expect_true(grepl("Method", provenance_text, fixed = TRUE), "proDA export provenance lacks method metadata")
    expect_false(grepl("portable/Rlibs|[A-Za-z]:[/\\\\]", provenance_text), "Normal proDA provenance export leaked an absolute package path")
  })

  record_test("multicontrast_boundary", {
    expect_true(grepl("Multi-contrast summary", app_text, fixed = TRUE) && grepl("da2_t7_export", app_text, fixed = TRUE), "Multi-contrast interface is missing after GUI cleanup")
    expect_false(grepl("enrichment integration|GO/KEGG|GSEA", app_text, ignore.case = TRUE), "T7 added an enrichment engine")
  })
  TRUE
}
