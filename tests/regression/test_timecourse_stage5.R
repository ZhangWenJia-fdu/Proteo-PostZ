stage5_resource_fixture <- function(dir, format = "tsv") {
  dir.create(dir, recursive = TRUE, showWarnings = FALSE)
  paths <- setNames(file.path(dir, c(paste0("assoc.", format), "names.csv", "map.tsv")), c("associations", "names", "mapping"))
  terms <- data.frame(TermID = rep(c("Hit", "Zero", "All", "One"), c(4, 2, 6, 1)),
    EntityID = paste0("G", c(1, 1, 2, 3, 4, 5, 1:6, 6)))
  names <- data.frame(TermID = c("Hit", "Zero", "All", "One"), TermName = c("Three genes", "Two genes", "Combined", "One gene"))
  mapping <- data.frame(Accession = paste0("A", c(1:7, 8, 8, "1-2")),
    EntityID = paste0("G", c(1:7, 1, 2, 1)), TaxonomyID = "9606", Namespace = "Fixture gene")
  if (format == "gmt") writeLines(c("Hit\tThree genes\tG1\tG1\tG2\tG3", "Zero\tTwo genes\tG4\tG5",
    "All\tCombined\tG1\tG2\tG3\tG4\tG5\tG6", "One\tOne gene\tG6"), paths[["associations"]]) else
    utils::write.table(terms, paths[["associations"]], row.names = FALSE, sep = if (format == "csv") "," else "\t")
  utils::write.csv(names, paths[["names"]], row.names = FALSE)
  utils::write.table(mapping, paths[["mapping"]], sep = "\t", row.names = FALSE)
  manifest <- list(SchemaVersion = "1.0", ResourceID = "synthetic-v1", Database = "Fixture", Release = "locked-1",
    Species = "Fixture organism", TaxonomyID = "9606", Namespace = "Fixture gene", Source = "synthetic",
    AcquiredOn = "2026-12-18", EvidencePolicy = "positive fixture", HierarchyPolicy = "as supplied",
    License = "synthetic", Citation = "Stage 5", AssociationSemantics = "positive_as_supplied",
    SHA256 = as.list(vapply(paths, ora_sha256, "")))
  manifest_path <- file.path(dir, "manifest.json")
  jsonlite::write_json(manifest, manifest_path, auto_unbox = TRUE)
  list(manifest = manifest, path = manifest_path, files = paths,
       id_map = data.frame(AnalysisID = paste0("P", c(1:9, 10, 10, 11, 11, 12)),
         Accession = paste0("A", c(1:6, "1-2", 8, 7, 1, 3, 1, 20, 15))))
}

test_timecourse_stage5 <- function(ctx) {
  root <- tempfile("stage5")
  f <- stage5_resource_fixture(root)
  resource <- read_ora_resource(f$path, f$files)
  error_contains <- function(expr, fragment) {
    err <- tryCatch({ force(expr); NULL }, error = identity)
    expect_true(inherits(err, "error") && grepl(fragment, conditionMessage(err), fixed = TRUE), fragment)
  }
  record_test("tc_e1_hand_hypergeometric_fisher_and_complete_bh", {
    out <- run_ora(list(Peak = c("P1", "P2", "P7", "P1"), Cluster = c("P3", "P7")),
      paste0("P", 1:12), f$id_map, resource, list(min_size = 1, max_size = 6))
    a <- out$term_statistics[out$term_statistics$Query == "Peak", ]
    a <- a[match(c("Hit", "Zero", "All", "One"), a$TermID), ]
    expect_equal(a$N, rep(6L, 4))
    expect_equal(a$K, c(3L, 2L, 6L, 1L))
    expect_equal(a$n, rep(2L, 4))
    expect_equal(a$k, c(2L, 0L, 2L, 0L))
    pv <- stats::fisher.test(matrix(c(2, 1, 0, 3), 2), alternative = "greater")$p.value
    expect_near(a$PValue, c(1/5, 1, 1, 1))
    expect_near(a$PValue[1], pv)
    expect_near(a$FDR, c(4/5, 1, 1, 1))
    expect_near(a$ExpectedHits, c(1, 2/3, 2, 1/3))
    expect_near(a$EntityRatio, c(1, 0, 1, 0))
    expect_near(a$BackgroundRatio, c(1/2, 1/3, 1, 1/6))
    expect_near(a$FoldEnrichment, c(2, 0, 1, 0))
    expect_equal(out$families$AdjustmentN, c(4L, 4L))
    expect_near(tc_ora_top(out, "Peak", 1)$FDR, .8)
    expect_true(any(out$query_entities$SharedAcrossQueries & out$query_entities$EntityID == "G1"), "Cross-query gene overlap")
    expect_equal(sort(unique(out$term_hits$Accession[out$term_hits$Query == "Peak"])), c("A1", "A1-2", "A2"))
    expect_equal(out$id_audit$MappingStatus[match(paste0("P", 8:12), out$id_audit$AnalysisID)],
      c("Ambiguous", "Unannotated", "Ambiguous", "PartiallyMapped", "Unmapped"))
  })
  record_test("tc_e1_background_definitions_and_empty_cases", {
    calc <- function(ids, bg) run_ora(list(Test = ids), bg, f$id_map, resource, list(min_size = 1, max_size = 6))
    selected <- calc(c("P1", "P2"), paste0("P", 1:4))
    v <- selected$term_statistics[selected$term_statistics$TermID == "Hit", ]
    expect_equal(v$N, 4L)
    expect_near(v$PValue, 1/2)
    custom <- calc(c("P1", "P2"), c("P1", "P2", "P4", "P5", "P6", "P9"))
    v <- custom$term_statistics[custom$term_statistics$TermID == "Hit", ]
    expect_equal(v$N, 5L)
    expect_near(v$PValue, 1/10)
    expect_equal(calc(character(), "P1")$families$Status, "EmptyQuery")
    expect_equal(calc("P12", "P12")$families$Status, "NoCoveredBackground")
    expect_equal(calc("P12", c("P1", "P12"))$families$Status, "NoCoveredQuery")
    error_contains(calc(character(), character()), "Background")
    error_contains(calc("P7", "P1"), "outside the background")
    expect_equal(run_ora(list(Test = "P1"), "P1", f$id_map, resource)$families$Status, "NoEligibleTerms")
  })
  record_test("tc_e1_resource_formats_checksums_and_positive_contract", {
    for (fmt in c("csv", "gmt")) {
      x <- stage5_resource_fixture(file.path(root, fmt), fmt)
      y <- read_ora_resource(x$path, x$files)
      expect_equal(y$terms, resource$terms)
      expect_equal(y$duplicate_associations, 1L)
    }
    x <- stage5_resource_fixture(file.path(root, "tamper"))
    cat("\n", file = x$files[["mapping"]], append = TRUE)
    error_contains(read_ora_resource(x$path, x$files), "SHA-256 mismatch")
    x$files[["mapping"]] <- file.path(root, "missing")
    error_contains(read_ora_resource(x$path, x$files), "missing")
    x <- stage5_resource_fixture(file.path(root, "policies"))
    map <- ora_read_table(x$files[["mapping"]])
    map$TaxonomyID[1] <- "10090"
    map$Namespace[2] <- "other"
    utils::write.table(map, x$files[["mapping"]], sep = "\t", row.names = FALSE)
    update <- function(role) {
      x$manifest$SHA256[[role]] <<- ora_sha256(x$files[[role]])
      jsonlite::write_json(x$manifest, x$path, auto_unbox = TRUE)
    }
    update("mapping")
    error_contains(read_ora_resource(x$path, x$files), "taxonomy or namespace")
    x$manifest$SchemaVersion <- "4"
    jsonlite::write_json(x$manifest, x$path, auto_unbox = TRUE)
    error_contains(read_ora_resource(x$path, x$files), "Invalid resource manifest")
    x <- stage5_resource_fixture(file.path(root, "go_qualifier"))
    writeLines(c("TermID\tEntityID\tQualifier", "GO:0070000\tG1\tNOT|enables"), x$files[["associations"]])
    update("associations")
    error_contains(read_ora_resource(x$path, x$files), "positive-only")
    writeLines(c("TermID\tEntityID\tRelation", "GO:0070000\tG1\thas_part"), x$files[["associations"]])
    update("associations")
    error_contains(read_ora_resource(x$path, x$files), "positive-only")
  })
  record_test("tc_stage5_real_fit_visual_keys_and_pdf", {
    f <- timecourse_cluster_fixture()$fixture
    f$data$quantity[1, f$metadata$Time == 4 & f$metadata$Condition == "A"] <- NA_real_
    r <- timecourse_pattern_fit(f, "axes-stage5")
    p <- classify_temporal_profiles(r)
    h <- cluster_temporal_profiles(r, list(method = "hierarchical"))
    ids <- h$membership$AnalysisID
    expect_true(setequal(ids, h$tree$labels) && setequal(ids, h$population_ids$assigned), "Assigned IDs and tree agree")
    d <- tc_profile_data(r, "P001", f$data$quantity)
    a <- d$means[d$means$Condition == "A", ]
    expect_equal(a$X, c(0, 1, 4, 11, 22, 36))
    drawn <- tc_segments(a, "Y", "Condition")
    expect_true(!4 %in% drawn$X && drawn$Segment[drawn$X == 1] != drawn$Segment[drawn$X == 11], "Line breaks at absent time")
    built <- ggplot2::ggplot_build(tc_profile_plot(r, "P001"))
    expect_true(any(vapply(built$data, function(layer) all(c("ymin", "ymax") %in% names(layer)), logical(1))),
      "pointwise CIs rendered")
    figs <- list(tc_profile_plot(r, "P001"), tc_pattern_plot(p, "Heatmap", unique(p$classification$Pattern), c("A", "B")),
      tc_cluster_plot(h, "Profiles", "1"), tc_cluster_plot(h, "Dendrogram"))
    tbl <- list(profile = a, populations = tc_set_rows(h$population_ids))
    out <- export_timecourse_run(root, list(AnalysisRunID = r$AnalysisRunID), tbl, figs, list())
    again <- export_timecourse_run(root, list(AnalysisRunID = r$AnalysisRunID), tbl, list(), list())
    expect_true(out != again, "Exports never overwrite")
    expect_equal(pdftools::pdf_info(file.path(out, "figures.pdf"))$pages, 4L)
    expect_true(any(grepl("P001", pdftools::pdf_text(file.path(out, "figures.pdf"))[1], fixed = TRUE)), "PDF has expected text")
    bitmap <- pdftools::pdf_render_page(file.path(out, "figures.pdf"), page = 2L, dpi = 36)
    expect_true(length(unique(as.vector(bitmap))) > 20L, "Heatmap rasterizes to nonblank output")
    man <- jsonlite::read_json(file.path(out, "manifest.json"), simplifyVector = TRUE)
    expect_equal(unname(vapply(file.path(out, man$Files$Name), ora_sha256, "")), man$Files$SHA256)
    error_contains(export_timecourse_run(root, list(AnalysisRunID = "../invalid"), tbl, list(), list()), "Invalid export")
    localized <- file.path(root, "\u65f6\u95f4")
    dir.create(localized)
    term <- "\u6d3b\u6027"
    one <- list(terms = data.frame(TermName = term))
    unicode_plot <- tc_plot_empty(term) + ggplot2::theme(text = ggplot2::element_text(family = "Microsoft YaHei"))
    utf <- export_timecourse_run(localized, list(AnalysisRunID = r$AnalysisRunID), one, list(unicode_plot), list())
    expect_equal(ora_read_table(file.path(utf, "terms.csv"))$TermName, term)
    expect_true(grepl(term, pdftools::pdf_text(file.path(utf, "figures.pdf")), fixed = TRUE), "Unicode text opens from a Chinese path")
    error_contains(export_timecourse_run(root, list(AnalysisRunID = r$AnalysisRunID), one,
      list(function() stop("fixture render failure")), list()), "fixture render failure")
    expect_true(!any(startsWith(list.files(dirname(out), all.files = TRUE, no.. = TRUE), ".partial-")),
      "Failed export is removed after partial writes")
  })
}


# 模拟当前编辑器上传与应用，核对实际生效的文件，避免误用空模板或上一份数据。
tc_apply_test_metadata <- function(session, file, metadata_upload_id, metadata_epoch, draft, applied) {
  do.call(session$setInputs, setNames(list(file), metadata_upload_id()))
  expect_equal(draft()$source$file$datapath, file$datapath, "Metadata upload did not populate the draft")
  session$setInputs(commit_metadata = list(epoch = metadata_epoch(), revision = 1L,
    values = lapply(draft()$data, as.list)))
  expect_equal(applied()$provenance$SHA256, ora_sha256(file$datapath), "Applied metadata fingerprint mismatch")
}

test_timecourse_stage5_shiny <- function(ctx) {
  source(file.path(ctx$package_root, "app", "R", "timecourse_ui.R"), local = TRUE)
  run_session <- function(mode) {
    source <- timecourse_cluster_fixture()$fixture
    group <- if (mode == "multi") rep(TRUE, nrow(source$metadata)) else source$metadata$Condition == "A"
    source$data$quantity <- source$data$quantity[, group, drop = FALSE]
    source$data$samples <- source$data$samples[group]
    source$metadata <- source$metadata[group, , drop = FALSE]
    if (mode == "stage") {
      source$metadata$StageOrder <- match(source$metadata$Time, sort(unique(source$metadata$Time)))
      source$metadata$Stage <- paste("Stage", source$metadata$StageOrder)
    }
    d <- tempfile("stage5-module")
    dir.create(d)
    write_upload <- function(x, name) {
      p <- file.path(d, name)
      utils::write.csv(x, p, row.names = FALSE, na = "")
      list(name = name, datapath = p)
    }
    fixture_upload <- function(p) list(name = basename(p), datapath = unname(p))
    meta <- write_upload(source$metadata, "metadata.csv")
    f <- stage5_resource_fixture(file.path(d, "resource"))
    keys <- paste0("A", (seq_len(nrow(source$data$meta)) - 1L) %% 6L + 1L)
    if (mode == "accession") {
      ids <- sprintf("P%05d", seq_along(keys))
      ids[1:3] <- c("P04637-2", "A0A024RBG1", "TP53")
      path <- write_upload(data.frame(Accession = ids, source$data$quantity, check.names = FALSE), "matrix.csv")$datapath
      plain <- load_input_dataset(path, "standard_matrix", standard_zero_mode = "zero_is_value")
      source$data <- load_input_dataset(path, "standard_matrix", standard_zero_mode = "zero_is_value", standard_accessions = TRUE)
      stopifnot(identical(plain$quantity, source$data$quantity), identical(plain$meta, source$data$meta),
        !nrow(tc_analysis_accessions(plain$meta)), source$data$accession_format_exceptions == 1L)
      # 让两种映射在相同合成注释下指向相同实体。
      mp <- f$files[["mapping"]]
      tab <- read.delim(mp)
      extra <- tab[match(keys, tab$Accession), ]
      extra$Accession <- ids
      write.table(rbind(tab, extra), mp, sep = "\t", row.names = FALSE)
      f$manifest$SHA256$mapping <- ora_sha256(mp)
      jsonlite::write_json(f$manifest, f$path, auto_unbox = TRUE)
    }
    if (mode == "stage") source$data$meta$SourceAccessions <- keys
    mapping <- write_upload(data.frame(AnalysisID = source$data$meta$AnalysisID, Accession = keys), "id_map.csv")
    version <- shiny::reactiveVal(1L)
    shiny::testServer(timecourse_server, args = list(dataset = function() source$data, dataset_token = version,
      input_provenance = function() list(Source = "fixture"), export_root = function() d), {
      session$setInputs(axis = if (mode == "stage") "stage" else "time", design = "independent",
        reference = "A", norm = "Unknown", scale = "logged", batch = TRUE, fraction = 0, alpha = .05, ci = .95,
        fit = 0L, patterns = 0L, cluster = 0L, ora_preview = 0L, ora = 0L, export = 0L,
        pa = log2(1.5), ptau = .2, pq = .05, prep = "model_estimated", pselect = timecourse_pattern_labels(),
        ccondition = "A", method = "kmeans", algorithm = "Hartigan-Wong", k = 4L, starts = 50L,
        iterations = 100L, seed = 123L, cselect = "all_eligible", cq = .05, ca = log2(1.5), cthresholds = TRUE,
        silhouette = TRUE, ocondition = "A", osource = "cluster", bg = "assigned", olabels = c("1", "2"),
        oq = .05, oa = log2(1.5), minsize = 1L, maxsize = 6L, ofdr = .05, opass = TRUE,
        resource_mode = "custom", page = "enrichment", scope = "full",
        query = "Cluster 1", top = 10L, term_filter = "all", width = 8, height = 5)
      if (mode == "stage") {
        session$setInputs(fit = 8L, patterns = 8L, cluster = 8L, ora_preview = 8L, ora = 8L)
        for (key in pages) expect_true(grepl("Apply metadata", output[[paste0(key, "_status")]]), key)
        expect_true(is.null(fit()) && is.null(enr()), "Missing metadata blocks analysis")
      }
      tc_apply_test_metadata(session, meta, metadata_upload_id, metadata_epoch, draft, applied)
      if (mode == "stage") {
        session$setInputs(metadata_dirty = TRUE, fit = 9L)
        expect_true(is.null(fit()) && grepl("Unapplied", output$statistics_status), "Unapplied edits")
        session$setInputs(metadata_dirty = FALSE, patterns = 9L)
        expect_true(grepl("Statistics", output$patterns_status), "Missing Statistics")
      }
      files <- list(fixture_upload(f$path), fixture_upload(f$files[["associations"]]), fixture_upload(f$files[["names"]]),
        fixture_upload(f$files[["mapping"]]), mapping)
      attach_files <- function() {
        names(files) <- c(vapply(c("manifest", "assoc", "names", "map"), upload_id, ""), study_id())
        do.call(session$setInputs, files)
      }
      attach_files()
      expect_true(is.list(resource()), "Custom resource loaded")
      session$setInputs(resource_mode = "zip")
      expect_true(inherits(try(resource(), silent = TRUE), "try-error"), "ZIP cannot reuse custom files")
      session$setInputs(resource_mode = "custom")
      expect_true(inherits(try(import_spec(), silent = TRUE), "try-error"), "Returning requires fresh files")
      attach_files()
      session$setInputs(fit = 1L)
      expect_true(!is.null(fit()), paste(mode, messages$statistics))
      id <- fit()$run$AnalysisRunID
      if (mode == "time") expect_equal(fit()$run$axis$Time, c(0, 1, 4, 11, 22, 36))
      if (mode == "stage") expect_true(all(is.na(fit()$run$axis$Time)), "Stage is categorical")
      if (mode == "multi") expect_true(all(c("overall_time", "difference_in_differences", "overall_interaction") %in%
        fit()$run$target_definitions$Type), "Overall, DID and interaction are specified")
      session$setInputs(cluster = 1L)
      expect_true(!is.null(clu()), paste("Clustering without Patterns", messages$clustering))
      session$setInputs(patterns = 1L)
      expect_true(!is.null(pat()), messages$patterns)
      if (mode == "stage") {
        session$setInputs(clear_idmap = 1L)
        expect_true(is.null(study_file()) && startsWith(output$study_map_hint, "Automatic"), "Restore importer accessions")
      }
      session$setInputs(ora_preview = 1L, ora = 1L)
      expect_true(!is.null(enr()) && all(enr()$families$Status == "Success"), messages$enrichment)
      if (mode == "accession") {
        manual_terms <- enr()$term_statistics
        stopifnot(startsWith(output$study_map_hint, "Uploaded"), identical(o_input()$map$Accession, keys))
        session$setInputs(clear_idmap = 1L)
        stopifnot(is.null(enr()), identical(o_input()$map$Accession, ids),
          grepl("Standard matrix column 1", output$study_map_hint))
        session$setInputs(ora_preview = 2L, ora = 2L)
        stopifnot(!is.null(enr()), grepl("user-declared", enr()$provenance$AccessionSource$Source))
        expect_equal(enr()$term_statistics, manual_terms, "Equivalent mappings preserve enrichment")
      }
      expect_equal(enr()$provenance$AnalysisRunID, id)
      expect_equal(enr()$provenance$ClusterRunID, clu()$ClusterRunID)
      session$setInputs(export = 1L)
      expect_true(!is.null(export_location()) && file.exists(file.path(export_location(), "figures.pdf")), messages$export)
      pdf_pages <- function() pdftools::pdf_text(file.path(export_location(), "figures.pdf"))
      full_pages <- pdf_pages()
      queries <- as.character(enr()$families$Query)
      expect_equal(length(queries), 2L)
      expect_equal(length(full_pages), 4L)
      stopifnot(all(mapply(function(q, text) grepl(q, text, fixed = TRUE), rep(queries, each = 2L), full_pages)))
      if (mode == "accession") {
        terms_path <- function() file.path(export_location(), "term_statistics.csv")
        terms_hash <- ora_sha256(terms_path())
        stopifnot(setequal(read.csv(terms_path())$Query, queries))
        session$setInputs(query = queries[2L], bars = "Bar", scope = "selection", export = 11L)
        selected <- pdf_pages()
        expect_equal(length(selected), 1L)
        expect_equal(selected, full_pages[4L], "Current selection preserves the second query bar plot")
        session$setInputs(scope = "full", export = 12L)
        expect_equal(pdf_pages(), full_pages, "Full export is independent of Display query")
        expect_equal(ora_sha256(terms_path()), terms_hash)
        session$setInputs(scope = "summary", export = 13L)
        expect_equal(pdf_pages(), full_pages[3:4])
        session$setInputs(scope = "custom", custom_tables = "families", custom_plots = TRUE, export = 14L)
        expect_equal(pdf_pages(), full_pages[3:4])
        session$setInputs(scope = "full", term_filter = "significant", export = 15L)
        empty <- pdf_pages()
        stopifnot(length(empty) == 4L, all(grepl("No terms with hits", empty)),
          all(mapply(function(q, text) grepl(q, text, fixed = TRUE), rep(queries, each = 2L), empty)))
        expect_equal(ora_sha256(terms_path()), terms_hash)
        session$setInputs(term_filter = "all")
      }
      original <- list(pat()$classification, pat()$counts, clu()$population_ids, enr()$source_sets)
      label <- as.character(pat()$counts$Pattern[pat()$counts$Condition == "A"][1L])
      session$setInputs(top = 2L, pshow = label, pcondition = "A", pplot = "Counts", pprotein = "P002")
      shown <- view_plot("patterns")$data
      expect_true(nrow(shown) > 0 && all(shown$Condition == "A" & shown$Pattern == label), "Counts respect both filters")
      expect_equal(list(pat()$classification, pat()$counts, clu()$population_ids, enr()$source_sets),
        original, "Display edits preserve classification and downstream sets")
      expect_equal(fit()$run$AnalysisRunID, id)
      expect_true(!is.null(enr()), "Display edits do not invalidate ORA")
      session$setInputs(pa = .8)
      expect_true(is.null(pat()) && !is.null(clu()) && !is.null(enr()), "Independent derived runs")
      session$setInputs(bg = "eligible")
      expect_true(is.null(enr()) && !is.null(clu()), "Only ORA becomes stale")
      session$setInputs(k = 999L, cluster = 2L)
      expect_true(is.null(clu()) && !is.null(failed()), "Failed cluster remains diagnostic")
      session$setInputs(fraction = .1)
      expect_true(is.null(fit()) && is.null(clu()), "Parent settings invalidate downstream results")
      session$setInputs(export = 2L)
      expect_true(is.null(export_location()), "Stale export blocked")
      session$setInputs(fit = 2L)
      expect_true(!identical(fit()$run$AnalysisRunID, id), "New run identity")
      if (mode == "time") {
        session$setInputs(page = "clustering", k = 4L, ks = c(3L, 4L), z = "z", cview = "membership",
          member = "2", plot_member = "2", fcm_starts = 10L, fcm_iterations = 300L,
          m_mode = "manual", fuzzifier = 2, core_threshold = .6)
        for (method in c("kmeans", "hierarchical", "fcm")) {
          session$setInputs(method = method, cluster = input$cluster + 1L)
          result <- clu()
          expect_true(!is.null(result), messages$clustering)
          ids <- as.character(result$clusters$ClusterID)
          types <- tc_cluster_plot_choices(result)
          profile <- if (method == "fcm") "Membership profiles" else "Profiles"
          session$setInputs(cplot = profile, member = "2", plot_member = "2", scope = "full", export = input$export + 1L)
          pages_full <- pdf_pages()
          expect_equal(length(pages_full), 2L * length(ids) + length(types) - 2L)
          for (j in seq_along(ids)) {
            stopifnot(all(grepl(paste("Cluster", ids[j]), pages_full[c(2*j-1, 2*j)], fixed = TRUE)),
              grepl("Heatmap", pages_full[2*j], fixed = TRUE))
          }
          membership_file <- function() file.path(export_location(), "membership.csv")
          stopifnot(setequal(read.csv(membership_file())$ClusterID, result$membership$ClusterID))
          hash <- ora_sha256(membership_file())
          session$setInputs(scope = "selection", export = input$export + 1L)
          expect_equal(pdf_pages(), pages_full[3L], "Only the displayed profile is selected")
          session$setInputs(scope = "full", plot_member = "1", member = "all", export = input$export + 1L)
          expect_equal(pdf_pages(), pages_full, "Full PDF ignores cluster selectors")
          expect_equal(ora_sha256(membership_file()), hash)
          expect_equal(clu()$ClusterRunID, result$ClusterRunID)
        }
      }
      version(2L)
      session$flushReact()
      expect_true(is.null(fit()), "Imported dataset change invalidates parent")
      expect_true(is.null(study_file()), "Study mapping cannot carry over to another dataset")
    })
  }
  for (mode in c("time", "multi", "stage", "accession")) local({
    variant <- mode
    record_test(paste0("tc_stage5_shiny_session_", variant), run_session(variant))
  })
}

