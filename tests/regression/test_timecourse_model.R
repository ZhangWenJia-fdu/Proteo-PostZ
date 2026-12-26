timecourse_engine_fixture <- function(conditions = c("A", "B"), times = c(0, 2, 7), n = 5L,
                                       proteins = 24L, batch = FALSE) {
  f <- timecourse_test_fixture(conditions, times, n)
  m <- f$metadata
  ids <- sprintf("Protein%03d", seq_len(proteins))
  if (batch) m$Batch <- ifelse(m$Replicate %% 2 == 0, "B2", "B1")
  set.seed(28015)
  y <- matrix(15 + rnorm(proteins * nrow(m), sd = .25), proteins, dimnames = list(ids, m$SampleID))
  if (batch) y <- sweep(y, 2, ifelse(m$Batch == "B2", .8, 0), "+")
  f$metadata <- m
  f$data$quantity <- y
  f$data$meta <- data.frame(AnalysisID = ids, Name = rev(ids))
  f
}

test_timecourse_model <- function(ctx) {
  validate <- function(f) validate_timecourse_design(f$data, f$metadata, f$spec)
  prepare <- function(f, design = validate(f), options = list(input_scale = "log2")) {
    prepare_timecourse_input(f$data, design, options)
  }
  fit <- function(f, targets = list()) fit_timecourse_limma(prepare(f), "fixture", targets)
  fails <- function(expr, pattern) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    expect_true(inherits(error, "error") && grepl(pattern, conditionMessage(error), fixed = TRUE), pattern)
  }
  record_test("tc_s1_shapes_means_and_condition_interaction", {
    f <- timecourse_engine_fixture(c("A", "B", "C"), c(-3, 0, 1, 7, 12, 18))
    shape <- rbind(rep(0, 6), 0:5, 0:-5, c(0, 2, 4, 2, 1, 0), c(0, -2, -4, -2, -1, 0),
                   c(0, 2, -1, 0, 4, 1))
    for (i in seq_len(nrow(f$data$quantity))) {
      avg <- shape[(i - 1) %% 6 + 1, match(f$metadata$Time, sort(unique(f$metadata$Time)))]
      f$data$quantity[i, ] <- 15 + avg + c(A = 0, B = 1, C = -2)[f$metadata$Condition] +
        c(-.4, -.1, 0, .1, .4)[f$metadata$Replicate] * (0.5 + i / 24)
    }
    out <- fit(f)
    profile <- out$model_estimated_profiles
    ref <- mapply(function(id, condition, time) mean(f$data$quantity[id, f$metadata$Condition == condition &
      f$metadata$Time == time]), profile$AnalysisID, profile$Condition, profile$Time)
    expect_near(profile$Estimate, ref)
    interaction_id <- with(out$target_definitions, TargetID[Type == "overall_interaction"])
    interaction <- subset(out$omnibus_statistics, TestID == interaction_id)
    expect_true(all(interaction$DF1 == 10L))
    expect_near(interaction$ModeratedF, rep(0, nrow(interaction)))
    expect_true(all(interaction$PValue > .999999))
    all_time <- subset(out$omnibus_statistics, TestID != interaction_id)
    expect_true(all(all_time$PValue[all_time$AnalysisID == "Protein001"] > .999999))
    expect_true(all(all_time$PValue[all_time$AnalysisID == "Protein004"] < 1e-5))
  })
  record_test("tc_s1_direction_basis_invariance_and_two_time_f", {
    f <- timecourse_engine_fixture(c("A", "B", "C"), c(0, 2, 9), batch = TRUE)
    f$data$quantity[1:8, f$metadata$Condition == "B" & f$metadata$Time == 9] <-
      f$data$quantity[1:8, f$metadata$Condition == "B" & f$metadata$Time == 9] + 1
    pair <- data.frame(ContrastID = c("forward", "reverse"), Condition = "B",
                       AxisID = c("Axis003", "Axis001"), ReferenceAxisID = c("Axis001", "Axis003"))
    a <- fit(f, list(pairwise = pair))
    p <- subset(a$contrast_statistics, ContrastID == "forward")
    r <- subset(a$contrast_statistics, ContrastID == "reverse")
    expect_near(p$Effect, -r$Effect)
    expect_near(p$ModeratedT, -r$ModeratedT)
    expect_near(p$PValue, r$PValue)
    expect_near(p$FDR, r$FDR)
    expect_near(p$CILower, -r$CIUpper)
    expect_near(p$CIUpper, -r$CILower)
    expect_near(p$Effect[1], mean(f$data$quantity[1, f$metadata$Condition == "B" & f$metadata$Time == 9]) -
      mean(f$data$quantity[1, f$metadata$Condition == "B" & f$metadata$Time == 0]))
    f$spec <- list(reference_condition = "C", baseline = 2)
    f$data$quantity <- f$data$quantity[, rev(seq_len(ncol(f$data$quantity)))]
    b <- fit(f)
    interaction <- function(res) res$omnibus_statistics[res$omnibus_statistics$TargetID %in%
      res$target_definitions$TargetID[res$target_definitions$Type == "overall_interaction"], ]
    expect_near(interaction(a)$ModeratedF, interaction(b)$ModeratedF)
    expect_near(interaction(a)$LogPValue, interaction(b)$LogPValue)
    expect_true(interaction(a)$PValue[1] < .01)
    two <- fit(timecourse_engine_fixture("A", c(0, 3)))
    adj <- subset(two$contrast_statistics, ContrastID == two$target_definitions$TargetID[2])
    expect_near(two$omnibus_statistics$ModeratedF, adj$ModeratedT^2)
    expect_near(two$omnibus_statistics$PValue, adj$PValue)
  })
  record_test("tc_s1_native_limma_direct_coefficients_with_nonorthogonal_missing", {
    f <- timecourse_engine_fixture(c("A", "B"), c(0, 2, 7, 9, 17), batch = TRUE)
    f$data$quantity <- 15 + (f$data$quantity - 15) * seq(.3, 3, length.out = nrow(f$data$quantity))
    f$metadata$Include <- f$metadata$SampleID != f$metadata$SampleID[1]
    f$metadata$ExclusionReason <- ifelse(f$metadata$Include, NA_character_, "QC")
    for (i in 1:12) f$data$quantity[i, 3 + i] <- NA_real_
    for (i in 4:8) f$data$quantity[i, 22 + i] <- NA_real_
    input <- prepare(f)
    out <- fit_timecourse_limma(input, "limma-reference")
    interaction_id <- with(out$target_definitions, TargetID[Type == "overall_interaction"])
    l <- out$target_matrices[[interaction_id]]
    x <- out$design_matrix
    direct <- limma::contrastAsCoef(x, t(l))
    native <- limma::eBayes(limma::lmFit(input$quantity, direct$design), trend = FALSE, robust = FALSE)
    omnibus <- subset(out$omnibus_statistics, TestID == interaction_id)
    # Per-protein joint covariance comes from the actual direct-coefficient design.
    for (i in seq_len(nrow(input$quantity))) {
      keep <- input$observed_mask[i, ]
      y <- input$quantity[i, keep]
      z <- x[keep, ]
      lm_reference <- lm.fit(z, y)
      cov <- l %*% solve(crossprod(z), t(l))
      expect_near(timecourse_target_covariance(out, rownames(input$quantity)[i], interaction_id)$unscaled, cov)
      direct_cov <- solve(crossprod(direct$design[keep, ]))[direct$coef, direct$coef]
      expect_near(direct_cov, cov)
      ref_beta <- native$coefficients[i, direct$coef]
      expect_near(l %*% lm_reference$coefficients, ref_beta)
      q <- nrow(l)
      f_ref <- drop(crossprod(ref_beta, solve(direct_cov, ref_beta))) / q / native$s2.post[i]
      reduced <- z %*% qr.Q(qr(t(l)), complete = TRUE)[, -seq_len(q), drop = FALSE]
      rss <- sum(lm_reference$residuals^2)
      nested <- (sum(lm.fit(reduced, y)$residuals^2) - rss) / q / (rss / lm_reference$df.residual)
      expect_near(omnibus$UnmoderatedStatistic[i], nested)
      expect_near(omnibus$ModeratedF[i], f_ref)
      expect_near(omnibus$PValue[i], pf(f_ref, q, native$df.total[i], lower.tail = FALSE))
      expect_near(omnibus$LogPValue[i], pf(f_ref, q, native$df.total[i], lower.tail = FALSE, log.p = TRUE))
      profile <- out$model_estimated_profiles[out$model_estimated_profiles$AnalysisID == rownames(input$quantity)[i], ]
      expect_near(profile$Estimate, lm_reference$coefficients[out$cells$CellID])
      expect_true(all(profile$BatchReference == "B1"))
    }
    diag <- out$protein_diagnostics
    expect_near(diag$ResidualVariance, native$sigma^2)
    expect_equal(diag$PriorDF, rep(native$df.prior, length.out = nrow(diag)), tolerance = 1e-7)
    expect_near(diag$PosteriorVariance, native$s2.post)
    expect_equal(diag$TotalDF, native$df.total, tolerance = 1e-7)
    expect_true(all(is.finite(diag$PriorDF)))
    expect_true(length(unique(diag$ResidualDF)) >= 3L)
    id <- with(out$target_definitions, TargetID[Type == "difference_in_differences"][1])
    one <- limma::contrastAsCoef(x, t(out$target_matrices[[id]]))
    native_one <- limma::eBayes(limma::lmFit(input$quantity, one$design))
    actual <- subset(out$contrast_statistics, ContrastID == id)
    k <- one$coef
    expected_se <- native_one$stdev.unscaled[, k] * sqrt(native_one$s2.post)
    expect_near(actual$Effect, native_one$coefficients[, k])
    expect_near(actual$SE, expected_se)
    expect_near(actual$ModeratedT, native_one$t[, k])
    expect_near(actual$PValue, native_one$p.value[, k])
    expect_near(actual$FDR, p.adjust(native_one$p.value[, k], "BH"))
    expect_near(actual$CIUpper, actual$Effect + qt(.975, native_one$df.total) * expected_se)
    expect_near(actual$CILower, actual$Effect - qt(.975, native_one$df.total) * expected_se)
  })
  record_test("tc_s1_infinite_prior_pooled_cap_and_native_complete_f", {
    f <- timecourse_engine_fixture("A", c(0, 2, 7))
    f$data$quantity[] <- rep(12 + rep(c(0, .25, .5), each = 5) + rep(c(-.2, -.1, 0, .1, .2), 3),
                             each = nrow(f$data$quantity))
    out <- fit(f)
    l <- out$target_matrices[[out$omnibus_statistics$TargetID[1]]]
    direct <- limma::contrastAsCoef(out$design_matrix, t(l))
    native <- limma::eBayes(limma::lmFit(f$data$quantity, direct$design))
    native_f <- limma::classifyTestsF(native[, direct$coef], fstat.only = TRUE)
    expect_true(all(is.infinite(out$protein_diagnostics$PriorDF)))
    expect_true(all(out$protein_diagnostics$TotalDF == out$moderation$PooledResidualDF))
    expect_near(out$omnibus_statistics$ModeratedF, native_f)
    expect_near(out$omnibus_statistics$PValue, pf(native_f, nrow(l), native$df.total, lower.tail = FALSE))
    expect_true(is.infinite(attr(native_f, "df2")[1]))
    expect_true(any(abs(out$omnibus_statistics$PValue -
      pf(native_f, nrow(l), attr(native_f, "df2"), lower.tail = FALSE)) > 1e-8))
  })
  record_test("tc_s2_local_rank_batch_confounding_support_and_missingness", {
    f <- timecourse_engine_fixture(batch = TRUE)
    f$data$quantity[1, f$metadata$Condition == "B" & f$metadata$Time == 7] <- NA_real_
    f$data$quantity[2, f$metadata$Batch == "B2"] <- NA_real_
    f$data$quantity[3, ] <- NA_real_
    f$data$quantity[4, f$metadata$Replicate != 1] <- NA_real_
    f$data$quantity[5, f$metadata$Time == 7 & f$metadata$Replicate != 1] <- NA_real_
    # Each cell has only one batch for this protein; Batch and the last time level are aliased.
    f$data$quantity[6, (f$metadata$Time == 7) != (f$metadata$Batch == "B2")] <- NA_real_
    input <- prepare(f)
    out <- fit_timecourse_limma(input, "local")
    overall <- subset(out$omnibus_statistics, TestID == out$target_definitions$TargetID[
      out$target_definitions$Type == "overall_interaction"])
    expect_equal(overall$Reason[c(1, 3, 4, 5)], c("missing_protein_target_cell", "all_observations_missing",
      "no_local_residual_degrees_of_freedom", "fewer_than_two_observed_biological_units_in_target_cell"))
    expect_true(all(is.na(overall$PValue[c(1, 3, 4, 5)])))
    expect_true(overall$LocalEstimableDF[1] == 1L && overall$DF1[1] == 2L)
    expect_true(out$protein_diagnostics$LocalRank[2] < ncol(out$design_matrix))
    expect_true(is.finite(overall$PValue[2]) && is.finite(overall$PValue[6]))
    target <- out$target_definitions
    late <- target$TargetID[target$Type == "baseline_contrast" & target$AxisID == "Axis003"]
    late6 <- subset(out$contrast_statistics, AnalysisID == "Protein006" & TargetID %in% late)
    expect_true(all(late6$Reason == "locally_nonestimable_complete_target"))
    profile <- subset(out$model_estimated_profiles, AnalysisID == "Protein001" & Condition == "B")
    expect_true(all(profile$Coverage == "Partial") && !profile$Estimable[3] && is.na(profile$Estimate[3]))
    for (family in unique(out$contrast_statistics$ContrastID)) {
      rows <- subset(out$contrast_statistics, ContrastID == family)
      tested <- is.finite(rows$PValue)
      scope <- subset(out$multiple_testing_scope, TargetID == family)
      expect_equal(scope$AdjustmentAnalysisIDs[[1]], rows$AnalysisID[tested])
      expect_equal(scope$AdjustmentN, sum(tested))
      expect_near(rows$FDR[tested], p.adjust(rows$PValue[tested], "BH"))
    }
    filtered <- fit_timecourse_limma(prepare(f, options = list(input_scale = "log2", minimum_observed_fraction = .9)), "filter")
    expect_true(any(filtered$contrast_statistics$Status == "Filtered"))
    expect_true(!"Protein001" %in% filtered$moderation$EligibleAnalysisIDs)
  })
  record_test("tc_s2_explicit_common_axis_stage_labels_and_longitudinal_guard", {
    f <- timecourse_engine_fixture()
    f$metadata$Stage <- c("Zygote", "Larva", "Adult")[match(f$metadata$Time, c(0, 2, 7))]
    f$metadata$StageOrder <- match(f$metadata$Stage, c("Zygote", "Larva", "Adult"))
    f$spec$axis <- "stage"
    f$metadata$Include <- !(f$metadata$Time == 7 & f$metadata$Condition == "B")
    f$metadata$ExclusionReason <- ifelse(f$metadata$Include, NA_character_, "QC")
    out <- fit(f, list(common_interaction = list(test_id = "predeclared-shared",
      axis_ids = c("Axis001", "Axis002"), baseline_axis_id = "Axis001")))
    id <- with(out$target_definitions, TargetID[Type == "overall_interaction"])
    original <- subset(out$omnibus_statistics, TestID == id)
    shared <- subset(out$omnibus_statistics, TestID == "predeclared-shared")
    expect_true(all(original$Status == "UnsupportedTarget" & original$DF1 == 2 & is.na(original$PValue)))
    expect_true(all(shared$DF1 == 1 & is.finite(shared$PValue)))
    expect_equal(unique(out$model_estimated_profiles$Stage), c("Zygote", "Larva", "Adult"))
    expect_true(all(is.na(out$model_estimated_profiles$Time)))
    expect_true(all(is.na(subset(out$model_estimated_profiles, Condition == "B" & Stage == "Adult")$Estimate)))
    f$spec$design <- "repeated"
    f$metadata$Subject <- paste(f$metadata$Condition, f$metadata$Replicate)
    d <- validate(f)
    expect_true(d$valid)
    fails(prepare(f, d), "validated independent")
  })
  record_test("tc_s3_real_importer_zeros_scale_mapping_and_immutability", {
    path <- file.path(ctx$fixtures, "tc_scale.csv")
    writeLines(c("Protein,S01,S02,S03,S04", "P1,0,4,8,16", "P2,4,NA,32,64", "P3,5,8,16,32"), path)
    load <- function(zero) load_input_dataset(path, "standard_matrix", "standard_matrix", standard_zero_mode = zero)
    data <- load("zero_is_value")
    m <- data.frame(SampleID = colnames(data$quantity), Condition = "A", Time = c(0, 0, 5, 5), TimeUnit = "h")
    f <- list(data = data, metadata = m, spec = list())
    fails(prepare(f, options = list(input_scale = "raw")), "true zero")
    converted <- prepare(f, options = list(input_scale = "raw", transform = "log2p1"))
    expect_near(converted$quantity[!is.na(data$quantity)], log2(1 + data$quantity[!is.na(data$quantity)]))
    expect_equal(converted$input_spec$effect_interpretation, "difference of log2(x+1)")
    observed_log2 <- prepare(f)
    expect_equal(observed_log2$quantity[1, 1], 0)
    f$data <- load("zero_is_missing")
    f$data$meta <- f$data$meta[3:1, , drop = FALSE]
    before <- f$data
    raw <- prepare(f, options = list(input_scale = "raw"))
    expect_equal(raw$quantity, log2(before$quantity))
    expect_true(!raw$original_missing_mask[1, 1] && raw$importer_missing_mask[1, 1] && !raw$observed_mask[1, 1])
    expect_equal(raw$analysis_metadata$AnalysisID, rownames(f$data$quantity))
    expect_true(identical(f$data, before))
    f$data$quantity <- log2(f$data$quantity)
    expect_equal(prepare(f)$quantity, raw$quantity)
    f$data$quantity[1, 1] <- -1
    fails(prepare(f, options = list(input_scale = "raw")), "cannot be negative")
    f$data$quantity[1, 1] <- Inf
    fails(prepare(f), "finite")
    f$data$quantity[1, 1] <- NaN
    fails(prepare(f), "finite")
    f$data$quantity[1, 1] <- 1
    f$data$imputed <- TRUE
    fails(prepare(f), "Known imputed")
  })
  record_test("tc_s3_technical_means_precision_restriction_and_no_independent_df_inflation", {
    f <- timecourse_engine_fixture("A", c(0, 3), n = 6)
    f$metadata$ObservationID <- paste0("O", rep(seq_len(nrow(f$metadata) / 2), each = 2))
    f$metadata$TechnicalReplicate <- rep(c("1", "2"), nrow(f$metadata) / 2)
    f$spec <- c(f$spec, list(aggregate_technical = TRUE, technical_confirmed = TRUE))
    f$data$quantity <- 2^f$data$quantity
    f$data$quantity[1, 1] <- NA
    f$data$quantity[2, 1:2] <- NA
    f$data$quantity[3, ] <- NA
    input <- prepare(f, options = list(input_scale = "raw"))
    out <- fit_timecourse_limma(input, "tech")
    expect_near(input$quantity[1, 1], log2(f$data$quantity[1, 2]))
    expect_near(input$quantity[4, 1], log2(sqrt(prod(f$data$quantity[4, 1:2]))))
    expect_equal(input$effective_run_n[1:4, 1], c(1L, 0L, 0L, 2L))
    expect_true(is.na(input$quantity[2, 1]) && is.na(input$quantity[3, 1]))
    stats <- out$omnibus_statistics
    expect_equal(stats$Reason[1], "unequal_effective_technical_run_counts")
    expect_true(is.na(stats$PValue[1]) && is.finite(stats$PValue[2]))
    expect_equal(out$protein_diagnostics$ResidualDF[1:4], c(4, 3, 0, 4))
    expect_equal(out$sample_to_observation$ObservationID, f$metadata$ObservationID)
    f$data$quantity[,] <- 1
    zero <- fit_timecourse_limma(prepare(f, options = list(input_scale = "raw")), "zero-variance")
    expect_true(all(zero$omnibus_statistics$Status == "ModelFailure" & is.na(zero$omnibus_statistics$PValue)))
    constant <- timecourse_engine_fixture("A", c(0, 3), batch = TRUE)
    constant$data$quantity[,] <- 15
    constant <- fit(constant)
    expect_true(all(constant$protein_diagnostics$ResidualVariance == 0))
    expect_true(all(constant$omnibus_statistics$Status == "ModelFailure"))
    f$data$quantity[,] <- NA_real_
    blank <- fit_timecourse_limma(prepare(f, options = list(input_scale = "raw")), "all-missing")
    expect_true(all(blank$omnibus_statistics$Reason == "all_observations_missing"))
  })
}
