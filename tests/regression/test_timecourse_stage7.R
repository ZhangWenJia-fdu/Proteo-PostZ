test_timecourse_stage7 <- function(ctx) {
  tmp_root <- file.path(ctx$outputs, "stage7_tests")
  dir.create(tmp_root, recursive = TRUE, showWarnings = FALSE)

  # 1. Stage 7B: Safe local ORA ZIP & directory bundle import + discovery + adversarial guards
  bnd_root <- file.path(tmp_root, "ora_bundles")
  dir.create(bnd_root, recursive = TRUE, showWarnings = FALSE)
  good_dir <- file.path(bnd_root, "go-test-9606-bp")
  dir.create(good_dir, recursive = TRUE, showWarnings = FALSE)

  t2g <- data.frame(
    TermID = c("GO:0000001", "GO:0000001", "GO:0000002", "GO:0000002", "GO:0000010", "GO:0000010"),
    EntityID = c("P1", "P4", "P1", "P4", "P10", "P11"),
    stringsAsFactors = FALSE
  )
  t2n <- data.frame(
    TermID = c("GO:0000001", "GO:0000002", "GO:0000010"),
    TermName = c("root process", "parent process", "zero hit process"),
    stringsAsFactors = FALSE
  )
  map_df <- data.frame(
    Accession = c("P1", "P1-2", "P4", "P10", "P11"),
    EntityID = c("P1", "P1", "P4", "P10", "P11"),
    TaxonomyID = "9606",
    Namespace = "UniProt accession",
    stringsAsFactors = FALSE
  )
  f_t2g <- file.path(good_dir, "term2gene.tsv")
  f_t2n <- file.path(good_dir, "term2name.tsv")
  f_map <- file.path(good_dir, "mapping.tsv")
  f_man <- file.path(good_dir, "manifest.json")
  utils::write.table(t2g, f_t2g, sep = "\t", row.names = FALSE, col.names = TRUE, quote = TRUE)
  utils::write.table(t2n, f_t2n, sep = "\t", row.names = FALSE, col.names = TRUE, quote = TRUE)
  utils::write.table(map_df, f_map, sep = "\t", row.names = FALSE, col.names = TRUE, quote = TRUE)
  man <- list(
    SchemaVersion = "1.0",
    ResourceID = "go-test-9606-bp",
    Database = "Gene Ontology (Biological Process)",
    Release = "2026-08-05",
    Species = "Homo sapiens",
    TaxonomyID = "9606",
    Namespace = "UniProt accession",
    Source = "https://release.geneontology.org/2026-08-05/annotations/gaf/HUMAN-uniprot.gaf.gz",
    AcquiredOn = "2026-12-18",
    EvidencePolicy = "UniProtKB protein rows; NOT and ND excluded",
    HierarchyPolicy = "Within-namespace is_a and part_of propagation only",
    License = "CC-BY-4.0",
    Citation = "GO Consortium",
    AssociationSemantics = "positive_as_supplied",
    SHA256 = list(
      associations = ora_sha256(f_t2g),
      names = ora_sha256(f_t2n),
      mapping = ora_sha256(f_map)
    )
  )
  writeLines(jsonlite::toJSON(man, auto_unbox = TRUE), f_man, useBytes = TRUE)

  # Build valid ZIP bundle via PowerShell .NET ZipFile (no external zip binary needed)
  make_zip <- function(src_files, entry_names, zip_out) {
    if (file.exists(zip_out)) unlink(zip_out)
    ps <- tempfile(fileext = ".ps1")
    on.exit(unlink(ps), add = TRUE)
    lines <- c(
      "Add-Type -AssemblyName System.IO.Compression",
      "Add-Type -AssemblyName System.IO.Compression.FileSystem",
      sprintf('$z = [System.IO.Compression.ZipFile]::Open("%s", [System.IO.Compression.ZipArchiveMode]::Create)', gsub("/", "\\\\", zip_out)),
      "try {"
    )
    for (k in seq_along(src_files)) {
      lines <- c(lines, sprintf(
        '  [System.IO.Compression.ZipFileExtensions]::CreateEntryFromFile($z, "%s", "%s", [System.IO.Compression.CompressionLevel]::Optimal) | Out-Null',
        gsub("/", "\\\\", src_files[[k]]), entry_names[[k]]
      ))
    }
    lines <- c(lines, "} finally { $z.Dispose() }")
    writeLines(lines, ps, useBytes = TRUE)
    out <- system2("powershell", c("-NoProfile", "-ExecutionPolicy", "Bypass", "-File", ps), stdout = TRUE, stderr = TRUE)
    st <- attr(out, "status")
    if (!is.null(st) && st != 0L) stop("Zip creation failed: ", paste(out, collapse = "\n"))
  }

  good_zip <- file.path(bnd_root, "go-test-9606-bp.zip")
  make_zip(c(f_man, f_t2g, f_t2n, f_map), c("manifest.json", "term2gene.tsv", "term2name.tsv", "mapping.tsv"), good_zip)

  # Test dir & zip loading + discovery
  disc <- ora_discover_local_bundles(bnd_root)
  expect_true(nrow(disc) >= 2L && any(disc$Kind == "zip") && any(disc$Kind == "dir"),
              "ora_discover_local_bundles must discover both folder and ZIP bundles")
  res_zip <- ora_load_bundle_path(good_zip)
  res_dir <- ora_load_bundle_path(good_dir)
  expect_equal(res_zip$manifest$ResourceID, "go-test-9606-bp", "ZIP bundle ResourceID mismatch")
  expect_equal(res_zip$entities, res_dir$entities, "ZIP vs folder bundle entity sets must match")

  # Isoform mapping dedup + custom GMT still works
  ora_res <- run_ora(
    list(Q = c("P1", "P1-2", "P4")),
    c("P1", "P1-2", "P4", "P10", "P11"),
    data.frame(AnalysisID = c("P1", "P1-2", "P4", "P10", "P11"),
               Accession = c("P1", "P1-2", "P4", "P10", "P11"), stringsAsFactors = FALSE),
    res_zip,
    list(min_size = 2L, max_size = 500L)
  )
  expect_equal(ora_res$term_statistics$n[1L], 2L, "Canonical + isoform query entries must deduplicate cleanly to 2 unique entities")
  expect_true("GO:0000010" %in% ora_res$term_statistics$TermID &&
                ora_res$term_statistics$k[ora_res$term_statistics$TermID == "GO:0000010"] == 0L,
              "Zero-hit eligible GO term must stay in BH universe")

  # Adversarial path traversal, ZIP bomb size guard, and hash mismatch guard
  expect_true(
    tryCatch({ ora_safe_bundle_entries(data.frame(Name = c("manifest.json", "../../evil.tsv"), Length = c(100, 100))); FALSE },
             error = function(e) grepl("Unsafe archive entry", conditionMessage(e), fixed = TRUE)),
    "Path traversal ../ entry must be rejected"
  )
  expect_true(
    tryCatch({ ora_safe_bundle_entries(data.frame(Name = c("manifest.json", "term2gene.tsv"), Length = c(100, 300 * 1024^2))); FALSE },
             error = function(e) grepl("size exceeds", conditionMessage(e), fixed = TRUE)),
    "Oversized uncompressed ZIP entry must be rejected"
  )
  bad_man <- f_man
  tamper_t2g <- file.path(bnd_root, "tamper.tsv")
  utils::write.table(rbind(t2g, data.frame(TermID = "GO:0000001", EntityID = "P99")), tamper_t2g, sep = "\t", row.names = FALSE, quote = TRUE)
  bad_zip <- file.path(bnd_root, "tamper.zip")
  make_zip(c(bad_man, tamper_t2g, f_t2n, f_map), c("manifest.json", "term2gene.tsv", "term2name.tsv", "mapping.tsv"), bad_zip)
  expect_true(
    tryCatch({ read_ora_bundle_zip(bad_zip); FALSE },
             error = function(e) grepl("SHA-256 mismatch", conditionMessage(e), fixed = TRUE)),
    "Tampered bundle ZIP must fail SHA-256 verification"
  )
  # Custom local GMT remains supported alongside bundles
  custom_dir <- file.path(tmp_root, "custom_gmt")
  dir.create(custom_dir, recursive = TRUE, showWarnings = FALSE)
  c_gmt <- file.path(custom_dir, "kegg_user.gmt")
  writeLines("PATH:001\tUser custom pathway\tP1\tP4", c_gmt, useBytes = TRUE)
  c_map <- file.path(custom_dir, "mapping.tsv")
  utils::write.table(map_df, c_map, sep = "\t", row.names = FALSE, quote = TRUE)
  c_man <- file.path(custom_dir, "manifest.json")
  c_m <- man
  c_m$ResourceID <- "user-custom-kegg"
  c_m$Database <- "KEGG Custom User"
  c_m$License <- "User supplied"
  c_m$SHA256 <- list(associations = ora_sha256(c_gmt), mapping = ora_sha256(c_map))
  writeLines(jsonlite::toJSON(c_m, auto_unbox = TRUE), c_man, useBytes = TRUE)
  custom_res <- read_ora_resource(c_man, c(associations = c_gmt, mapping = c_map), c("kegg_user.gmt", "mapping.tsv"))
  expect_equal(custom_res$manifest$Database, "KEGG Custom User", "Custom GMT resource must remain supported")

  # 2. Stage 7C: Single-source dev version & no Load fixture in production app
  vinfo <- proteopostz_version_info()
  expect_equal(vinfo$display_version, "V2.3.1", "Release display version must be V2.3.1")
  expect_equal(vinfo$manifest_version, "2.3.1", "Manifest version must be 2.3.1")
  app_src <- paste(readLines(file.path(ctx$package_root, "app", "app.R"), warn = FALSE), collapse = "\n")
  tc_ui_src <- paste(readLines(file.path(ctx$package_root, "app", "R", "timecourse_ui.R"), warn = FALSE), collapse = "\n")
  expect_false(grepl("Load fixture", paste(app_src, tc_ui_src), fixed = TRUE),
               "Production UI must not contain Load fixture test shortcuts")
  ui_env <- new.env(parent = globalenv())
  source(file.path(ctx$package_root, "app", "R", "timecourse_ui.R"), encoding = "UTF-8", local = ui_env)
  rendered_tc_ui <- htmltools::renderTags(ui_env$timecourse_ui("tc_smoke"))
  expect_true(nzchar(paste(rendered_tc_ui$html, collapse = "")) &&
                grepl("tc-cancel-button", paste(rendered_tc_ui$html, collapse = ""), fixed = TRUE),
              "Time-course production UI must render cleanly without CSS/tag errors")

  # 3. Stage 7C: Isolated processx background worker, cancel, timeout, multi-session & longitudinal guard
  set.seed(703L)
  y_w <- matrix(rnorm(40 * 12, mean = 20, sd = 0.4), nrow = 40L, ncol = 12L)
  snames <- paste0("W", seq_len(12L))
  rownames(y_w) <- paste0("Prot", sprintf("%02d", seq_len(40L)))
  colnames(y_w) <- snames
  w_data <- list(
    quantity = y_w,
    meta = data.frame(AnalysisID = rownames(y_w), Accession = rownames(y_w), ProteinName = rownames(y_w), stringsAsFactors = FALSE),
    input_source = "standard_matrix", input_family = "standard_matrix"
  )
  w_meta <- data.frame(
    SampleID = snames, Condition = "Treat", Time = rep(c(0, 2, 6), each = 4L),
    BiologicalReplicate = paste0("R", seq_len(12L)), Include = TRUE, stringsAsFactors = FALSE
  )
  w_design <- validate_timecourse_design(w_data, w_meta, list(axis = "time", design = "independent", single_condition = "Treat", baseline = "0", time_unit = "h"))
  expect_true(w_design$valid && w_design$ready_for_stage2, "Stage 7 worker fixture design must be valid")

  # Longitudinal worker block check
  w_rep_meta <- w_meta
  w_rep_meta$Subject <- paste0("Sub", rep(1:4, times = 3L))
  w_rep_design <- validate_timecourse_design(w_data, w_rep_meta, list(axis = "time", design = "repeated", single_condition = "Treat", baseline = "0", time_unit = "h"))
  expect_true(
    tryCatch({
      tc_worker_submit("statistics", list(data = w_data, design = w_rep_design, scale_spec = list(input_scale = "log2"), run_id = "blocked"), session_token = "s1")
      FALSE
    }, error = function(e) grepl("Longitudinal inference is disabled", conditionMessage(e), fixed = TRUE)),
    "Background worker must refuse repeated-measures longitudinal execution"
  )

  # Real statistics + patterns + export through processx child OS processes
  h_stat <- tc_worker_submit("statistics", list(
    data = w_data, design = w_design, scale_spec = list(input_scale = "log2"),
    run_id = "tc-stage7-worker-stat", alpha = 0.05, confidence_level = 0.95, is_longitudinal = FALSE
  ), session_token = "sessA", timeout_sec = 60)
  expect_true(is.finite(h_stat$pid) && h_stat$pid != Sys.getpid(), "Worker must run in a distinct OS process")
  poll_stat <- tc_worker_poll(h_stat)
  while (identical(poll_stat$status, "running")) {
    Sys.sleep(0.1)
    poll_stat <- tc_worker_poll(h_stat)
  }
  expect_equal(poll_stat$status, "done", paste("Statistics worker failed:", poll_stat$message %||% ""))
  w_fit <- poll_stat$value$run
  expect_equal(w_fit$AnalysisRunID, "tc-stage7-worker-stat", "Worker result RunID mismatch")
  expect_false(dir.exists(h_stat$job_dir), "Completed worker job directory must be cleaned up")

  h_pat <- tc_worker_submit("patterns", list(result = w_fit, spec = list(), is_longitudinal = FALSE), session_token = "sessA", timeout_sec = 60)
  poll_pat <- tc_worker_poll(h_pat)
  while (identical(poll_pat$status, "running")) { Sys.sleep(0.1); poll_pat <- tc_worker_poll(h_pat) }
  expect_equal(poll_pat$status, "done", paste("Patterns worker failed:", poll_pat$message %||% ""))
  w_pat <- poll_pat$value

  # Real OS kill_tree cancellation + multi-session isolation (cancelling sessA leaves sessB alive)
  h_cancel <- tc_worker_submit("export", list(
    root = tmp_root, ids = list(AnalysisRunID = w_fit$AnalysisRunID),
    tables = tc_export_tables(w_fit, "statistics"), figures = list(),
    details = list(), scope = "full", is_longitudinal = FALSE
  ), session_token = "sessCancel", timeout_sec = 60)
  h_sessB <- tc_worker_submit("patterns", list(result = w_fit, spec = list(), is_longitudinal = FALSE),
                              session_token = "sessB", timeout_sec = 60)
  tc_worker_cleanup_session("sessCancel")
  Sys.sleep(0.1)
  expect_false(h_cancel$process$is_alive(), "Cancelled worker OS process tree must terminate")
  expect_false(dir.exists(h_cancel$job_dir), "Cancelled worker temp staging directory must be removed")
  poll_b <- tc_worker_poll(h_sessB)
  while (identical(poll_b$status, "running")) { Sys.sleep(0.1); poll_b <- tc_worker_poll(h_sessB) }
  expect_equal(poll_b$status, "done", "Multi-session cleanup of sessCancel must not disrupt sessB worker")

  # Real timeout enforcement
  h_to <- tc_worker_submit("statistics", list(
    data = w_data, design = w_design, scale_spec = list(input_scale = "log2"),
    run_id = "tc-stage7-timeout", is_longitudinal = FALSE
  ), session_token = "sessTimeout", timeout_sec = 0.01)
  Sys.sleep(0.05)
  poll_to <- tc_worker_poll(h_to)
  expect_equal(poll_to$status, "timeout", "Worker exceeding timeout_sec must return timeout")
  expect_false(h_to$process$is_alive(), "Timed-out worker OS process must be killed")
  expect_false(dir.exists(h_to$job_dir), "Timed-out worker temp directory must be removed")

  # 4. Stage 7C: All 4 export scopes, Unicode path, and error staging cleanup
  full_tbl <- tc_export_tables(w_fit, "statistics")
  sum_tbl <- tc_select_export_tables(full_tbl, "summary")
  sel_tbl <- tc_select_export_tables(full_tbl, "selection", selected_ids = head(rownames(y_w), 5L))
  cust_tbl <- tc_select_export_tables(full_tbl, "custom", custom_tables = c("overall", "target_definitions"))
  expect_true(all(c("overall", "target_definitions") %in% names(sum_tbl)) &&
                !("contrast_statistics" %in% names(sum_tbl)),
              "Summary scope must omit full contrast_statistics")
  expect_equal(nrow(sel_tbl$contrast_statistics) > 0L && all(sel_tbl$contrast_statistics$AnalysisID %in% head(rownames(y_w), 5L)), TRUE,
               "Selection scope must filter to requested AnalysisIDs")
  expect_equal(sort(names(cust_tbl)), c("overall", "target_definitions"), "Custom scope must export exact selected tables")

  uni_dir <- file.path(tmp_root, "\u4e2d\u6587_\u65e5\u672c\u8a9e export path")
  dir.create(uni_dir, recursive = TRUE, showWarnings = FALSE)
  h_exp <- tc_worker_submit("export", list(
    root = uni_dir, ids = list(AnalysisRunID = w_fit$AnalysisRunID),
    tables = sum_tbl, figures = list(tc_stat_plot(w_fit, "Coverage", "Treat")),
    details = list(Note = "unicode-summary"), scope = "summary", width = 8, height = 5, is_longitudinal = FALSE
  ), session_token = "sessExp", timeout_sec = 60)
  poll_exp <- tc_worker_poll(h_exp)
  while (identical(poll_exp$status, "running")) { Sys.sleep(0.1); poll_exp <- tc_worker_poll(h_exp) }
  expect_equal(poll_exp$status, "done", paste("Unicode summary export worker failed:", poll_exp$message %||% ""))
  exp_target <- poll_exp$value
  expect_true(dir.exists(exp_target), "Unicode worker export target directory must exist")
  exp_man <- jsonlite::read_json(file.path(exp_target, "manifest.json"), simplifyVector = TRUE)
  expect_equal(exp_man$ApplicationVersion, "2.3.1", "Export manifest version must match V2.3.1 source of truth")
  expect_equal(exp_man$Scope, "summary", "Summary scope must be labeled as summary, never full")
  expect_equal(pdftools::pdf_info(file.path(exp_target, "figures.pdf"))$pages, 1L, "Exported Unicode PDF must reopen cleanly")

  # Verify tc_table list-column fast serializer matches raw jsonlite::toJSON character-for-character on pattern_classification
  pat_raw <- w_pat$classification
  pat_fast <- tc_table(pat_raw)
  for (f in names(pat_raw)[vapply(pat_raw, is.list, logical(1L))]) {
    ref_v <- vapply(pat_raw[[f]], function(v) as.character(jsonlite::toJSON(v, auto_unbox = FALSE, na = "null", digits = NA, null = "null")), "")
    expect_equal(pat_fast[[f]], ref_v, paste("Fast tc_table list-column serializer diverged on:", f))
  }

  # Failed export cleans up .partial-* staging folder cleanly
  bad_exp_parent <- file.path(tmp_root, "bad_exp", "timecourse", "run-bad")
  expect_true(
    tryCatch({ export_timecourse_run(file.path(tmp_root, "bad_exp"), list(AnalysisRunID = "run-bad"),
                                     list(good = data.frame(a = 1), bad_table = stop("boom")), list(), list()); FALSE },
             error = function(e) grepl("boom", conditionMessage(e), fixed = TRUE)),
    "Failing export must surface error cleanly"
  )
  partial_left <- if (dir.exists(bad_exp_parent)) list.files(bad_exp_parent, pattern = "^\\.partial-", all.files = TRUE) else character()
  expect_equal(length(partial_left), 0L, "Failed export must not leave .partial-* staging leftovers")

  invisible(TRUE)
}

