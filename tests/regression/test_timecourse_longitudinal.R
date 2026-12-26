longitudinal_fixture <- function(n = c(A = 8L, B = 10L), times = 0:4, proteins = 48L, batch = FALSE) {
  m <- do.call(rbind, lapply(names(n), function(group) {
    d <- expand.grid(Person = seq_len(n[[group]]), Time = times)
    d$Condition <- group
    d$Subject <- sprintf("%s-%03d", group, d$Person)
    d
  }))
  ids <- sprintf("P%05d", seq_len(proteins))
  m$SampleID <- sprintf("S%04d", seq_len(nrow(m)))
  m$TimeUnit <- "day"
  if (batch) m$Batch <- ifelse((m$Person + match(m$Time, times) + floor(m$Person / 3)) %% 3 == 0, "B2", "B1")
  subjects <- unique(m$Subject)
  y <- matrix(rnorm(proteins * nrow(m), sd = .25), proteins, dimnames = list(ids, m$SampleID))
  y <- y + matrix(rnorm(proteins * length(subjects), 15, 2), proteins)[, match(m$Subject, subjects)]
  y <- sweep(y, 2, 2 * (m$Condition == "B") + if (batch) .4 * (m$Batch == "B2") else 0, "+")
  data <- list(quantity = y, samples = m$SampleID, meta = data.frame(AnalysisID = ids, Accession = ids))
  list(data = data, metadata = m,
       spec = list(design = "repeated", adjust_batch = batch, reference_condition = names(n)[1L]))
}

longitudinal_input <- function(f) {
  d <- validate_timecourse_design(f$data, f$metadata, f$spec)
  if (!d$valid) stop(paste(d$issues$Code, d$issues$Message, collapse = "; "))
  prepare_timecourse_longitudinal_input(f$data, d, list(input_scale = "log2"))
}

longitudinal_shapes <- function() {
  f <- longitudinal_fixture(c(A = 12L, B = 12L), times = 0:5, proteins = 72L)
  truth <- rbind(Increasing = c(0, .40, .80, 1.20, 1.60, 2),
    Decreasing = c(0, -.40, -.80, -1.20, -1.60, -2),
    Peak = c(0, .02, 1.6, .02, 0, 0), Valley = c(0, -.02, -1.6, -.02, 0, 0),
    StepUp = c(0, 0, 0, 1.6, 1.6, 1.6), StepDown = c(0, 0, 0, -1.6, -1.6, -1.6))
  m <- f$metadata
  offsets <- matrix(rnorm(72 * length(unique(m$Subject)), 15, 2), 72)
  profile <- truth[rep(seq_len(nrow(truth)), each = 12), m$Time + 1L]
  f$data$quantity[,] <- offsets[, match(m$Subject, unique(m$Subject))] +
    sweep(profile, 2L, ifelse(m$Condition == "B", -1, 1), "*") +
    matrix(rnorm(length(profile), sd = .12), nrow(profile))
  f$truth <- setNames(rep(rownames(truth), each = 12), rownames(f$data$quantity))
  f
}

longitudinal_technical_fixture <- function(f) {
  f$metadata$ObservationID <- f$metadata$SampleID
  f$metadata$TechnicalReplicate <- "R1"
  f$metadata$RunID <- f$metadata$SampleID
  second <- f$metadata
  second$SampleID <- second$RunID <- paste0(second$SampleID, "-2")
  second$TechnicalReplicate <- "R2"
  other <- f$data$quantity - .04
  colnames(other) <- second$SampleID
  f$data$quantity <- cbind(f$data$quantity + .04, other)
  f$data$samples <- colnames(f$data$quantity)
  f$metadata <- rbind(f$metadata, second)
  f$spec$aggregate_technical <- TRUE
  f$spec$technical_confirmed <- TRUE
  f
}

test_timecourse_longitudinal <- function(ctx) {
  record_test("tc_bt_paired_difference_covariance_moderation", {
    set.seed(6101)
    f <- longitudinal_fixture(c(A = 8L), c(0, 3))
    input <- longitudinal_input(f)
    out <- fit_timecourse_longitudinal(input, "paired")
    s <- out$contrast_statistics[out$contrast_statistics$ContrastID == "T0002", ]
    m <- f$metadata
    delta <- f$data$quantity[, m$Time == 3] - f$data$quantity[, m$Time == 0]
    native <- limma::eBayes(limma::lmFit(delta, matrix(1, 8, 1)), trend = FALSE, robust = FALSE)
    se <- sqrt(native$s2.post / 8)
    expect_near(s$Effect, rowMeans(delta))
    expect_near(s$ResidualDF, rep(7, nrow(s)))
    expect_near(s$UnmoderatedStatistic, rowMeans(delta) / sqrt(apply(delta, 1, var) / 8))
    expect_near(s$ModeratedT, c(native$t))
    expect_near(s$SE, se)
    expect_near(s$PValue, c(native$p.value))
    expect_near(s$FDR, p.adjust(c(native$p.value), "BH"))
    expect_near(s$CILower, s$Effect - qt(.975, native$df.total) * se)
    expect_near(out$protein_diagnostics$PosteriorVariance, native$s2.post / 2)
    expect_near(out$protein_diagnostics$PriorVariance, rep_len(native$s2.prior / 2, nrow(s)))
    expect_near(out$protein_diagnostics$TotalDF, native$df.total)
    expect_near(out$moderation$PooledResidualDF, 7 * nrow(s))
    expect_true(all(out$protein_diagnostics$PriorDF == native$df.prior))
    expect_near(timecourse_target_covariance(out, s$AnalysisID[1], s$ContrastID[1])$unscaled, matrix(2 / 8))
    expect_near(out$omnibus_statistics$ModeratedF, s$ModeratedT^2)
    expect_true(all(is.na(out$model_estimated_profiles$BaselineCenteredSE[out$model_estimated_profiles$IsBaseline])))
  })

  record_test("tc_bt_full_basis_batch_missing_and_native_reference", {
    set.seed(6102)
    f <- longitudinal_fixture(batch = TRUE)
    m <- f$metadata
    f$data$quantity[1:10, m$Condition == "B" & m$Time == 4] <-
      f$data$quantity[1:10, m$Condition == "B" & m$Time == 4] + 1
    for (i in 2:20) f$data$quantity[i, c(i, i + 35)] <- NA_real_
    input <- longitudinal_input(f)
    out <- fit_timecourse_longitudinal(input, "interaction")
    id <- out$target_definitions$TargetID[out$target_definitions$Type == "overall_interaction"]
    l <- out$target_matrices[[id]]
    x <- out$design_matrix
    direct <- limma::contrastAsCoef(x, t(l))
    native <- limma::eBayes(limma::lmFit(input$quantity, direct$design), trend = FALSE, robust = FALSE)
    test <- out$omnibus_statistics[out$omnibus_statistics$TargetID == id, ]
    reduced_basis <- qr.Q(qr(t(l)), complete = TRUE)[, -seq_len(nrow(l)), drop = FALSE]
    for (i in seq_len(nrow(test))) {
      keep <- input$observed_mask[i, ]
      design <- x[keep, ]
      y <- input$quantity[i, keep]
      ref <- lm.fit(design, y)
      v <- l %*% solve(crossprod(design), t(l))
      beta <- l %*% ref$coefficients
      rss <- sum(ref$residuals^2)
      nested <- (sum(lm.fit(design %*% reduced_basis, y)$residuals^2) - rss) /
        nrow(l) / (rss / ref$df.residual)
      expect_near(test$ResidualDF[i], ref$df.residual)
      expect_near(timecourse_target_covariance(out, test$AnalysisID[i], id)$unscaled, v)
      expect_near(beta, matrix(native$coefficients[i, direct$coef]))
      expect_near(test$UnmoderatedStatistic[i], nested)
      expect_near(test$ModeratedF[i], drop(crossprod(beta, solve(v, beta))) / nrow(l) / native$s2.post[i])
    }
    expect_near(test$FDR, p.adjust(test$PValue, "BH"))
    absolute <- subset(out$target_definitions, Type == "condition_at_time")
    unavailable <- subset(out$contrast_statistics, TargetID %in% absolute$TargetID)
    expect_true(all(is.na(unavailable$Effect) & is.na(unavailable$PValue) &
      unavailable$Reason == "condition_level_absorbed_by_subject"))
    expect_true(is.null(timecourse_target_covariance(out, test$AnalysisID[1], absolute$TargetID[1])))
    f$spec$baseline <- 2
    f$spec$reference_condition <- "B"
    subject_ids <- unique(f$metadata$Subject)
    f$metadata$Subject <- rev(subject_ids)[match(f$metadata$Subject, subject_ids)]
    f$metadata <- f$metadata[rev(seq_len(nrow(f$metadata))), ]
    f$data$quantity <- f$data$quantity[, rev(seq_len(ncol(f$data$quantity)))]
    changed <- fit_timecourse_longitudinal(longitudinal_input(f), "new-reference")
    interaction <- subset(changed$omnibus_statistics, TargetID %in%
      subset(changed$target_definitions, Type == "overall_interaction")$TargetID)
    expect_near(test$LogPValue, interaction$LogPValue)
  })

  record_test("tc_bt_local_visit_connectivity_and_target_eligibility", {
    set.seed(6103)
    f <- longitudinal_fixture(c(A = 9L), 0:3)
    m <- f$metadata
    f$data$quantity[1, (m$Time <= 1 & m$Person >= 5) | (m$Time >= 2 & m$Person <= 4)] <- NA_real_
    f$data$quantity[2, m$Time == 0] <- NA_real_
    f$data$quantity[3, m$Time > 0 & m$Person > 2] <- NA_real_
    f$data$quantity[4, (m$Time < 2 & m$Person > 5) | (m$Time == 3 & m$Person < 5)] <- NA_real_
    f$data$quantity[5, ] <- 17
    f$data$quantity[6, m$Time == 0 & m$Person > 1 | m$Time == 1 & m$Person > 1 | m$Time >= 2] <- NA_real_
    f$data$quantity[7, ] <- NA_real_
    custom <- list(pairwise = data.frame(ContrastID = "late", Condition = "A",
      AxisID = "Axis004", ReferenceAxisID = "Axis003"))
    out <- fit_timecourse_longitudinal(longitudinal_input(f), "missing", custom)
    o <- out$omnibus_statistics
    expect_true(all(is.na(o$PValue[c(1:3, 6:7)])))
    expect_true(o$LocalEstimableDF[1] == 2 && o$DF1[1] == 3)
    expect_true(o$Reason[3] == "fewer_than_three_informative_subjects_per_target_condition")
    expect_true(o$Reason[6] == "no_local_residual_degrees_of_freedom")
    expect_true(out$protein_diagnostics$SingletonSubjectN[3] == 7L)
    expect_true(out$protein_diagnostics$ResidualVariance[5] == 0)
    expect_true(is.finite(o$PValue[4]))
    late <- subset(out$contrast_statistics, ContrastID == "late")
    expect_true(all(is.finite(late$PValue[1:2])))
    p <- subset(out$model_estimated_profiles, AnalysisID == "P00002")
    expect_true(all(is.na(p$BaselineCenteredEstimate)) && all(p$Reason == "missing_protein_baseline_visit"))
    p <- subset(out$model_estimated_profiles, AnalysisID == "P00001")
    expect_equal(length(unique(p$VisitComponent)), 2L)
  })

  record_test("tc_bt_common_axis_and_confounded_batch", {
    set.seed(6104)
    f <- longitudinal_fixture(times = 0:3, batch = TRUE)
    f$metadata$Batch <- ifelse(f$metadata$Time == 3, "Late", "Early")
    full <- fit_timecourse_longitudinal(longitudinal_input(f), "confounded", list(common_interaction =
      list(test_id = "early_axis", axis_ids = c("Axis001", "Axis002", "Axis003"), baseline_axis_id = "Axis001")))
    interaction <- subset(full$omnibus_statistics, TargetID %in%
      subset(full$target_definitions, Type == "overall_interaction")$TargetID)
    # The shared late-visit Batch cancels in the DID. It still aliases each cohort's own late change.
    expect_true(all(is.finite(interaction$PValue)))
    late <- subset(full$target_definitions, Type == "baseline_contrast" & AxisID == "Axis004")
    expect_true(all(!late$StructuralEstimable))
    expect_true(all(full$protein_diagnostics$LocalBatchRankIncrement == 0))
    expect_true(all(is.finite(subset(full$omnibus_statistics, TestID == "early_axis")$PValue)))
    keep <- with(f$metadata, !(Condition == "B" & Time == 3))
    f$metadata <- f$metadata[keep, ]
    f$data$quantity <- f$data$quantity[, keep]
    f$data$samples <- colnames(f$data$quantity)
    incomplete <- fit_timecourse_longitudinal(longitudinal_input(f), "missing-cell", list(common_interaction =
      list(test_id = "early_axis", axis_ids = c("Axis001", "Axis002", "Axis003"), baseline_axis_id = "Axis001")))
    s <- subset(incomplete$omnibus_statistics, TargetID %in%
      subset(incomplete$target_definitions, Type == "overall_interaction")$TargetID)
    expect_true(all(s$Reason == "missing_design_cell" & is.na(s$PValue) & s$DF1 == 3L))
    expect_true(all(is.finite(subset(incomplete$omnibus_statistics, TestID == "early_axis")$PValue)))
  })

  record_test("tc_bt_scales_technical_runs_and_ordered_stage", {
    set.seed(6105)
    f <- longitudinal_fixture(c(A = 8L), 0:2)
    f$metadata$StageOrder <- as.integer(f$metadata$Time + 1L)
    f$metadata$Stage <- c("Z", "A", "M")[f$metadata$StageOrder]
    f$spec$axis <- "stage"
    a <- fit_timecourse_longitudinal(longitudinal_input(f), "stages")
    f <- longitudinal_technical_fixture(f)
    f$data$quantity[1, 1] <- NA_real_
    f$data$quantity <- 2^f$data$quantity
    d <- validate_timecourse_design(f$data, f$metadata, f$spec)
    input <- prepare_timecourse_longitudinal_input(f$data, d, list(input_scale = "raw"))
    b <- fit_timecourse_longitudinal(input, "stages-technical")
    expect_equal(a$axis$Stage, c("Z", "A", "M"))
    expect_true(all(is.na(a$axis$Time)))
    expect_true(all(b$effective_run_n[2, ] == 2L) && sum(b$effective_run_n[1, ] == 1L) == 1L)
    expect_true(all(b$protein_diagnostics$SubjectN == 8L))
    expect_true(!"P00001" %in% b$moderation$EligibleAnalysisIDs)
    s <- subset(b$contrast_statistics, AnalysisID == "P00001")
    expect_true(all(is.na(s$PValue) & is.na(s$Effect) & s$Reason == "unequal_effective_technical_run_counts"))
    expect_near(subset(a$contrast_statistics, AnalysisID != "P00001")$Effect,
      subset(b$contrast_statistics, AnalysisID != "P00001")$Effect)
  })

  record_test("tc_bt_longitudinal_patterns_clustering_ora_and_exports", {
    set.seed(6106)
    f <- longitudinal_shapes()
    f$data$quantity[1, f$metadata$Time == 0] <- NA_real_
    out <- fit_timecourse_longitudinal(longitudinal_input(f), "derived-longitudinal")
    before <- out$multiple_testing_scope
    p <- classify_temporal_profiles(out)
    expect_equal(p$pattern_specification$profile, "baseline_centered")
    expect_true(nrow(p$condition_comparison$interactions) == 72L)
    expect_true(all(!subset(p$classification, AnalysisID == "P00001")$PatternEligible))
    f$spec$baseline <- 2
    rebase <- fit_timecourse_longitudinal(longitudinal_input(f), "new-baseline")
    other <- classify_temporal_profiles(rebase)
    keep <- p$classification$AnalysisID != "P00001"
    expect_equal(p$classification$Pattern[keep], other$classification$Pattern[keep])
    for (method in c("kmeans", "hierarchical")) {
      cl <- cluster_temporal_profiles(out, list(condition = "A", method = method, k = 6L, selection = "all_eligible"))
      expect_true(cl$status == "Success")
      expect_true(all(cl$model_estimated_profiles[, "Axis001"] == 0))
      expect_true(!"P00001" %in% cl$population_ids$eligible)
    }
    checked <- cluster_temporal_profiles(out, list(condition = "A", k = 2L, selection = "patterns",
      pattern_labels = c("Peak", "Valley")), p)
    expect_true(checked$status == "Success")
    options <- list(condition = "A", q = .05, amplitude = log2(1.5), source = "dynamic",
      background = "eligible", union = FALSE)
    fixture <- stage5_resource_fixture(tempfile("long-ora-"))
    resource <- read_ora_resource(fixture$path, fixture$files)
    map <- data.frame(AnalysisID = rownames(f$data$quantity), Accession = rep(paste0("A", 1:6), length.out = 72))
    sets <- tc_ora_sets(out, p, cl, options)
    enrichment <- run_ora(sets$query_sets, sets$universe, map, resource, list(min_size = 1L, max_size = 6L))
    expect_true(enrichment$status == "Success" && !"P00001" %in% enrichment$universe)
    expect_equal(sets$provenance$AnalysisRunID, out$AnalysisRunID)
    options$source <- "cluster"
    options$labels <- 1L
    expect_equal(tc_ora_sets(out, p, cl, options)$provenance$ClusterRunID, cl$ClusterRunID)
    options$source <- "pattern"
    options$labels <- "Peak"
    expect_equal(tc_ora_sets(out, p, cl, options)$provenance$PatternRunID, p$PatternRunID)
    expect_equal(out$multiple_testing_scope, before)
    figures <- list(tc_profile_plot(out, "P00002"),
      tc_subject_plot(out, "P00002"), tc_subject_plot(out, "P00001", coverage = TRUE))
    export <- export_timecourse_run(tempdir(), list(AnalysisRunID = out$AnalysisRunID, Stage = "statistics"),
      tc_export_tables(out, "statistics"), figures, out$run_specification)
    expect_equal(pdftools::pdf_info(file.path(export, "figures.pdf"))$pages, 3L)
    profile <- read.csv(file.path(export, "model_estimated_profiles.csv"))
    expect_true(all(c("BaselineCenteredEstimate", "RepeatedSubjectN", "VisitComponent") %in% names(profile)))
    expect_true(!"Estimate" %in% names(profile) && file.exists(file.path(export, "subject_visit_n.csv")))
  })

  record_test("tc_bt_shiny_gate_and_subject_counts", {
    source("app/R/timecourse_ui.R", local = TRUE)
    set.seed(6107)
    f <- longitudinal_fixture()
    path <- tempfile(fileext = ".csv")
    write.csv(f$metadata, path, row.names = FALSE)
    shiny::testServer(timecourse_server, args = list(dataset = function() f$data,
      dataset_token = function() 1L, input_provenance = function() list(Source = "fixture"),
      export_root = tempdir), {
      session$setInputs(axis = "time", design = "repeated", reference = "A", norm = "Unknown",
        scale = "logged", batch = FALSE, fraction = 0, alpha = .05, ci = .95,
        fit = 0L)
      tc_apply_test_metadata(session, list(name = "metadata.csv", datapath = path),
        metadata_upload_id, metadata_epoch, draft, applied)
      expect_true(grepl("18 Subjects and 90 biological observations", output$design_status), output$design_status)
      expect_true(grepl("Abs.*Condition", output$preflight), output$preflight)
      session$setInputs(fit = 1L)
      expect_true(is.null(fit()) && grepl("disabled", messages$statistics), "Repeated inference must remain disabled")
    })
  })

  record_test("tc_bt_production_isolation_guards", {
    source("app/R/timecourse_ui.R", local = TRUE)
    set.seed(6108)
    f <- longitudinal_fixture()
    design_rep <- validate_timecourse_design(f$data, f$metadata, f$spec)
    expect_true(design_rep$valid && !design_rep$ready_for_stage2, "Repeated design must be valid preflight but not ready_for_stage2")
    expect_true(all(design_rep$targets$Availability[is.na(design_rep$targets$Reason)] == "DeferredLongitudinal"),
      "Repeated eligible targets must stay DeferredLongitudinal")
    err_prep <- tryCatch(prepare_timecourse_input(f$data, design_rep, list(input_scale = "log2")), error = identity)
    expect_true(inherits(err_prep, "error"), "prepare_timecourse_input must reject repeated design")
    err_tgt <- tryCatch(build_timecourse_targets(design_rep, longitudinal = FALSE), error = identity)
    expect_true(inherits(err_tgt, "error"), "build_timecourse_targets must reject repeated design when longitudinal=FALSE")
    indep_rejected <- validate_timecourse_design(f$data, f$metadata, list(design = "independent", reference_condition = "A"))
    expect_true(!indep_rejected$valid && "dependent_observations" %in% indep_rejected$issues$Code,
      "Independent design must reject repeated Subject observations")
    err_ind_fit <- tryCatch(prepare_timecourse_input(f$data, indep_rejected, list(input_scale = "log2")), error = identity)
    expect_true(inherits(err_ind_fit, "error"), "prepare_timecourse_input must reject invalid independent repeated design")
    out <- fit_timecourse_longitudinal(longitudinal_input(f), "guard-check")
    expect_true(isTRUE(out$experimental) && grepl("DEFERRED", out$run_specification$formal_support, fixed = TRUE),
      "Experimental longitudinal result must carry explicit DEFERRED flag")
    exp_dir <- export_timecourse_run(tempdir(), list(AnalysisRunID = out$AnalysisRunID, Stage = "statistics"),
      tc_export_tables(out, "statistics"), list(), out$run_specification)
    man <- jsonlite::read_json(file.path(exp_dir, "manifest.json"), simplifyVector = TRUE)
    expect_equal(man$SupportStatus, "EXPERIMENTAL_DEFERRED_NOT_FORMALLY_SUPPORTED",
      "Longitudinal manifest must carry experimental deferred SupportStatus")
    indep_meta <- f$metadata[f$metadata$Time %in% c(0, 1) & f$metadata$Person <= 4L, ]
    indep_meta$Subject <- NA_character_
    indep_data <- list(quantity = f$data$quantity[, indep_meta$SampleID, drop = FALSE],
      samples = indep_meta$SampleID, meta = f$data$meta)
    indep_path <- tempfile(fileext = ".csv")
    rep_path <- tempfile(fileext = ".csv")
    write.csv(indep_meta, indep_path, row.names = FALSE, na = "")
    write.csv(f$metadata, rep_path, row.names = FALSE, na = "")
    exp_root <- tempfile("guard-export")
    dir.create(exp_root)
    design_mode <- shiny::reactiveVal("independent")
    shiny::testServer(timecourse_server, args = list(dataset = function() if (identical(design_mode(), "independent")) indep_data else f$data,
      dataset_token = function() if (identical(design_mode(), "independent")) 1L else 2L,
      input_provenance = function() list(Source = "fixture"), export_root = function() exp_root), {
      session$setInputs(axis = "time", design = "independent", reference = "A", norm = "Unknown",
        scale = "logged", batch = FALSE, fraction = 0, alpha = .05, ci = .95,
        page = "statistics", scope = "selection", width = 8, height = 5, fit = 0L, export = 0L)
      tc_apply_test_metadata(session, list(name = "indep.csv", datapath = indep_path),
        metadata_upload_id, metadata_epoch, draft, applied)
      session$setInputs(fit = 1L)
      expect_true(!is.null(fit()), paste("Independent fit failed:", messages$statistics))
      design_mode("repeated")
      session$setInputs(design = "repeated")
      tc_apply_test_metadata(session, list(name = "rep.csv", datapath = rep_path),
        metadata_upload_id, metadata_epoch, draft, applied)
      expect_true(is.null(fit()), "Switching to repeated must stale previous independent fit")
      session$setInputs(fit = 2L)
      expect_true(is.null(fit()) && grepl("disabled", messages$statistics),
        paste("Expected disabled message, got:", messages$statistics))
      session$setInputs(export = 1L)
      expect_true(is.null(export_location()) && grepl("No current successful result", messages$export),
        paste("Expected stale export block, got:", messages$export))
      session$setInputs(page = "design", scope = "full", export = 2L)
      expect_true(!is.null(export_location()), paste("Design preflight export failed:", messages$export))
      d_man <- jsonlite::read_json(file.path(export_location(), "manifest.json"), simplifyVector = TRUE)
      expect_equal(d_man$Details$ResultStatus, "PreflightOnly_LongitudinalDisabled",
        "Repeated Study Design export must record PreflightOnly_LongitudinalDisabled")
      expect_equal(d_man$SupportStatus, "EXPERIMENTAL_DEFERRED_NOT_FORMALLY_SUPPORTED",
        "Repeated Study Design manifest must record experimental deferred SupportStatus")
    })
  })
}
