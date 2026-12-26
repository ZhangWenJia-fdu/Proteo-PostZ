# Expected labels are fixed from explicit profiles before classifier execution.
timecourse_pattern_fixtures <- function() {
  a <- log2(1.5)
  list(
    strict = list(c(0, .4, .8), "Monotonic increase", "Strict"),
    approximate = list(c(0, .4, .3, .8, .79), "Monotonic increase", "Approximate"),
    accumulated = list(seq(0, .75, .15), "Monotonic increase", "Approximate"),
    accumulated_plan = list(seq(0, .64, .16), "Monotonic increase", "Approximate"),
    early = list(c(0, 1, 1.01), "Early increase", NA),
    late = list(c(0, .01, .01, .01, 1), "Late increase", NA),
    internal = list(c(0, .01, 1, 1.01), "Internal Step increase", NA),
    plateau_drift = list(c(0, .11, .22, 1.22, 1.22), "Monotonic increase", "Approximate"),
    peak = list(c(0, 1, 0), "Peak", NA),
    peak_no_return = list(c(0, .5, 1.4, .8, .7), "Peak", NA),
    peak_plateau = list(c(0, .5, 1.4, 1.36, 1.38, .5, .1), "Peak", NA),
    micro_noise = list(c(0, .35, .70, .699999999, 1.1, 1.3), "Monotonic increase", "Approximate"),
    multiple = list(c(0, 1.4, .55, 1.39, 0), "Complex", NA),
    many_reversals = list(c(0, .9, 0, .9, 0, .9, 0, .9), "Complex", NA),
    accumulated_reversals = list(c(0, .2, .4, .6, .4, .2, 0, .6), "Complex", NA),
    competing_apices = list(c(0, 1, .75, .99, 0), "Ambiguous", NA),
    one_small_flank = list(c(0, .35, 1, .85, .7), "Unclassified", NA),
    flat = list(rep(0, 5), "LowAmplitude", NA),
    low = list(c(0, .55, .2, .1, .01), "LowAmplitude", NA),
    exact_a = list(c(0, a, a + .20), "Early increase", NA),
    within_eps = list(c(0, a - 5e-9, a - 5e-9), "Early increase", NA),
    below_eps = list(c(0, a - 2e-8, a - 2e-8), "LowAmplitude", NA),
    exact_tau = list(c(0, 1, .8, 1.8, 2), "Monotonic increase", "Approximate"),
    above_tau = list(c(0, 1, .8 - 2e-8, 1.8, 2), "Unclassified", NA)
  )
}

timecourse_pattern_mirror <- function(label) {
  if (label == "Peak") return("Valley")
  if (label == "Valley") return("Peak")
  if (grepl("increase$", label)) return(sub("increase$", "decrease", label))
  if (grepl("decrease$", label)) return(sub("decrease$", "increase", label))
  label
}


timecourse_pattern_fit <- function(f, run = "pattern-fixture", input = list(input_scale = "log2")) {
  d <- validate_timecourse_design(f$data, f$metadata, f$spec)
  fit_timecourse_limma(prepare_timecourse_input(f$data, d, input), run)
}

test_timecourse_patterns <- function(ctx) {
  fails <- function(expr, pattern) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    expect_true(inherits(error, "error") && grepl(pattern, conditionMessage(error), fixed = TRUE), pattern)
  }
  fitted_fixture <- function() {
    f <- timecourse_engine_fixture(c("Control", "Treatment"), c(0, 2, 7, 15, 29), n = 8L)
    # Batch composition changes with time, with enough overlap for adjustment.
    m <- f$metadata
    position <- match(m$Time, sort(unique(m$Time)))
    m$Batch <- ifelse(m$Replicate <= c(1, 5, 7, 3, 2)[position], "B2", "B1")
    f$metadata <- m
    residual <- c(-.036, .024, -.011, .012, -.01, .025, -.009, .005)
    f$data$quantity <- matrix(rep(15 + residual[m$Replicate] + 3 * (m$Batch == "B2"), each = 24L),
      24L, dimnames = dimnames(f$data$quantity))
    f$data$quantity[1, ] <- f$data$quantity[1, ] + ifelse(m$Condition == "Control",
      c(0, .36, .72, 1.08, 1.44)[position], c(0, 1.3, 1.29, 1.31, 1.3)[position])
    f$data$quantity[2, ] <- f$data$quantity[2, ] + c(0, .45, 1.45, .72, .61)[position]
    f$data$quantity[3, m$Condition == "Control" & m$Time == 7] <- NA_real_
    f$data$quantity[4, m$Condition == "Control" & m$Time == 7 & m$Replicate != 1L] <- NA_real_
    f
  }

  record_test("tc_p1_locked_shapes_and_mirrors", {
    for (key in names(timecourse_pattern_fixtures())) {
      a <- timecourse_pattern_fixtures()[[key]]
      for (sign in c(1, -1)) {
        expected <- if (sign == 1) a[[2L]] else timecourse_pattern_mirror(a[[2L]])
        shape <- timecourse_pattern_shape(sign * a[[1L]], log2(1.5), .2, 1e-8)
        expect_equal(shape$pattern, expected, paste(key, sign))
        expect_equal(shape$subtype, as.character(a[[3L]]), key)
        expect_true(nzchar(shape$reason) && length(shape$margins) == 10L, key)
        shifted <- timecourse_pattern_shape(23 + sign * a[[1L]], log2(1.5), .2, 1e-8)
        expect_equal(shifted$pattern, shape$pattern, key)
        expect_near(shifted$adjacent, shape$adjacent)
      }
    }
  })
  record_test("tc_p1_intervals_margins_and_priority", {
    shape <- function(x) timecourse_pattern_shape(x, log2(1.5), .2, 1e-8)
    step <- shape(c(0, .01, 1, 1.01))
    expect_equal(step$transition, 2:3)
    expect_true(all(c("Internal Step increase", "Monotonic increase") %in% step$candidates))
    expect_near(step$platform_pre, c(0, .01, 1))
    expect_near(step$platform_post, c(1, .01, 0))
    expect_near(step$match_margin, .19)
    peak <- shape(c(0, 1.45, 1.40, .65, .62))
    expect_equal(peak$extremum, 2:3)
    ambiguous <- shape(c(0, 1, .75, .99, 0))
    expect_equal(unname(ambiguous$competing[[1L]]), list(2L, 4L))
    expect_equal(unname(ambiguous$failed["Peak"]), "disconnected_near_extrema")
    expect_true(shape(c(0, 1, .8, 1.8, 2))$boundary)
    expect_true(shape(c(0, log2(1.5), log2(1.5)))$boundary)
  })
  record_test("tc_p1_adjusted_profiles_and_separate_evidence", {
    f <- fitted_fixture()
    parent <- timecourse_pattern_fit(f)
    snapshot <- serialize(parent, NULL)
    out <- classify_temporal_profiles(parent)
    c <- out$classification
    expect_equal(c$Pattern[c$AnalysisID == "Protein001"], c("Monotonic increase", "Early increase"))
    expect_true(all(c$SelectionPass[c$AnalysisID == "Protein001"]))
    m <- f$metadata
    by_time <- tapply(f$data$quantity[1, m$Condition == "Control"], m$Time[m$Condition == "Control"], mean)
    expect_true(timecourse_pattern_shape(by_time, log2(1.5), .2, 1e-8)$pattern != "Monotonic increase")
    stat <- parent$omnibus_statistics
    at <- match(paste(c$AnalysisID, c$OverallTestID), paste(stat$AnalysisID, stat$TestID))
    expect_equal(c$OverallFDR, stat$FDR[at])
    expect_equal(c$OverallP, stat$PValue[at])
    expect_equal(c$OverallTestID, stat$TestID[at])
    expect_true(all(c$Pattern[c$AnalysisID == "Protein002"] == "Peak"))
    expect_true(all(!c$ReturnsToInitialWithinTolerance[c$AnalysisID == "Protein002"]))
    i <- which(c$AnalysisID == "Protein001" & c$Condition == "Treatment")
    expect_equal(c$TransitionInterval[[i]]$Time, c(0, 2))
    expect_equal(c$TransitionInterval[[i]]$TimeUnit, rep("h", 2))
    interactions <- out$condition_comparison$interactions
    ir <- stat$TestID %in% interactions$InteractionTestID
    j <- match(interactions$AnalysisID, stat$AnalysisID[ir])
    expect_equal(interactions$InteractionFDR, stat$FDR[ir][j])
    subset <- classify_temporal_profiles(parent, list(selected_patterns = "Peak", fdr_threshold = 0))
    expect_equal(subset$classification$Pattern, c$Pattern)
    expect_equal(subset$classification$OverallFDR, c$OverallFDR)
    expect_true(c$PatternEligible[1L] && !subset$classification$SelectionPass[1L])
    expect_true(identical(snapshot, serialize(parent, NULL)))
    # Increase only the residual component, keeping the independently specified fitted shape.
    residual_noise <- qr.resid(qr(parent$design_matrix), c(-4, -3, -2, -1, 1, 2, 3, 4)[m$Replicate])
    f$data$quantity[1, ] <- f$data$quantity[1, ] + 2 * residual_noise
    descriptive <- classify_temporal_profiles(timecourse_pattern_fit(f, "weak-evidence"))$classification
    expect_equal(descriptive$Pattern[1L], "Monotonic increase")
    expect_equal(descriptive$Evidence[1L], "OverallFDRNotMet")
    expect_true(descriptive$PatternEligible[1L] && !descriptive$SelectionPass[1L])
  })
  record_test("tc_p1_reordering_translation_baseline_and_reproduction", {
    f <- fitted_fixture()
    parent <- timecourse_pattern_fit(f)
    out <- classify_temporal_profiles(parent)
    expect_true(identical(out, classify_temporal_profiles(parent)))
    ordered <- parent
    set.seed(938)
    for (field in c("axis", "cells", "model_estimated_profiles", "analysis_metadata", "omnibus_statistics",
                    "protein_diagnostics", "target_definitions")) {
      frame <- ordered[[field]]
      ordered[[field]] <- frame[sample.int(nrow(frame)), , drop = FALSE]
    }
    expect_true(identical(out, classify_temporal_profiles(ordered)))
    f$spec$baseline <- 15
    f$spec$reference_condition <- "Treatment"
    f$data$quantity <- f$data$quantity + 9
    shifted <- timecourse_pattern_fit(f, "other-baseline")
    classified <- classify_temporal_profiles(shifted)$classification
    centered <- classify_temporal_profiles(shifted, list(profile = "baseline_centered"))$classification
    expect_equal(classified$Pattern, out$classification$Pattern)
    expect_equal(centered$Pattern, classified$Pattern)
    expect_near(centered$Amplitude[centered$ProfileComplete], classified$Amplitude[classified$ProfileComplete])
    expect_true(all(centered$InitialAxisID == "Axis001" & centered$BaselineAxisID == "Axis004" &
                      centered$FinalAxisID == "Axis005"))
    i <- which(centered$AnalysisID == "Protein001" & centered$Condition == "Treatment")
    expect_true(centered$ReturnsToBaselineWithinTolerance[i] && !centered$ReturnsToInitialWithinTolerance[i])
  })
  record_test("tc_p1_missing_nonestimable_filtered_and_two_point_status", {
    f <- fitted_fixture()
    parent <- timecourse_pattern_fit(f, input = list(input_scale = "log2", minimum_observed_fraction = .8))
    c <- classify_temporal_profiles(parent)$classification
    missing <- c[c$AnalysisID == "Protein003" & c$Condition == "Control", ]
    few <- c[c$AnalysisID == "Protein004" & c$Condition == "Control", ]
    expect_true(!missing$ProfileComplete && !missing$PatternEligible && !missing$SelectionPass)
    expect_equal(missing$Pattern, "NotTestable")
    expect_equal(missing$OverallReason, "missing_protein_target_cell")
    expect_true(few$ProfileComplete && !few$PatternEligible)
    expect_equal(few$Reason, "fewer_than_two_observed_biological_units_in_target_cell")
    aliased <- timecourse_engine_fixture("A", c(0, 2, 7))
    aliased$metadata$Batch <- ifelse(aliased$metadata$Time == 2, "B2", "B1")
    alias_parent <- timecourse_pattern_fit(aliased)
    alias <- classify_temporal_profiles(alias_parent)
    profiles <- alias$profiles
    expect_true(any(profiles$ObservationN > 0 & !profiles$Estimable &
      profiles$Reason %in% "aliased_at_batch_reference"), "Observed but aliased batch-reference cell")
    expect_true(all(!alias$classification$ProfileComplete & !alias$classification$SelectionPass),
      "Non-estimable batch-reference profile must be rejected")
    filtered <- timecourse_pattern_fit(f, input = list(input_scale = "log2", minimum_observed_fraction = 1))
    expect_true(any(classify_temporal_profiles(filtered)$classification$OverallStatus == "Filtered"))
    f <- timecourse_engine_fixture("A", c(0, 5))
    f$data$quantity[1, f$metadata$Time == 5] <- f$data$quantity[1, f$metadata$Time == 5] + 2
    two <- classify_temporal_profiles(timecourse_pattern_fit(f))$classification
    expect_equal(two$Pattern[1L], "NotTestable")
    expect_equal(two$Reason[1L], "fewer_than_three_axis_points")
    expect_equal(two$NetDirection[1L], "Increase")
    expect_true(two$AmplitudePass[1L] && !two$SelectionPass[1L])
    z <- timecourse_engine_fixture("A", c(0, 5, 10))
    z$data$quantity[,] <- 15
    zero <- classify_temporal_profiles(timecourse_pattern_fit(z))$classification
    expect_true(all(zero$ProfileComplete & !zero$PatternEligible & zero$OverallStatus == "ModelFailure"))
  })
  record_test("tc_p1_technical_precision_and_scale_confirmation", {
    f <- timecourse_engine_fixture("A", c(0, 2, 7), n = 6L)
    f$metadata$ObservationID <- paste0("O", rep(seq_len(nrow(f$metadata) / 2), each = 2L))
    f$metadata$TechnicalReplicate <- rep(c("1", "2"), nrow(f$metadata) / 2)
    f$spec <- c(f$spec, list(aggregate_technical = TRUE, technical_confirmed = TRUE))
    f$data$quantity[1, f$metadata$Time > 0] <- f$data$quantity[1, f$metadata$Time > 0] + 1.4
    f$data$quantity[1, 1] <- NA_real_
    parent <- timecourse_pattern_fit(f)
    c <- classify_temporal_profiles(parent)$classification
    expect_true(c$ProfileComplete[1L] && c$AmplitudePass[1L] && !c$PatternEligible[1L])
    expect_equal(c$Reason[1L], "unequal_effective_technical_run_counts")
    expect_true(!"Protein001" %in% parent$moderation$EligibleAnalysisIDs)
    f$data$quantity <- 2^f$data$quantity
    p <- timecourse_pattern_fit(f, input = list(input_scale = "raw", transform = "log2p1"))
    fails(classify_temporal_profiles(p), "confirm_log2p1")
    out <- classify_temporal_profiles(p, list(confirm_log2p1 = TRUE))
    expect_equal(out$analysis_scale, "log2p1")
    expect_equal(out$effect_interpretation, "difference of log2(x+1)")
  })
  record_test("tc_p1_key_conflicts_and_parameter_validation", {
    parent <- timecourse_pattern_fit(fitted_fixture())
    d <- parent$model_estimated_profiles
    bad <- parent
    bad$model_estimated_profiles <- rbind(d[-1L, ], d[2L, ])
    fails(classify_temporal_profiles(bad), "duplicate or missing keys")
    bad$model_estimated_profiles <- d[-1L, ]
    fails(classify_temporal_profiles(bad), "duplicate or missing keys")
    bad$model_estimated_profiles <- d
    bad$model_estimated_profiles$AxisOrder[1L] <- -20
    fails(classify_temporal_profiles(bad), "axis metadata")
    bad$model_estimated_profiles <- d
    bad$model_estimated_profiles$AnalysisRunID <- "different-run"
    fails(classify_temporal_profiles(bad), "conflicting AnalysisRunID")
    bad$model_estimated_profiles <- d
    bad$omnibus_statistics$TestID[1] <- "unknown-test"
    fails(classify_temporal_profiles(bad), "unknown or missing keys")
    fails(classify_temporal_profiles(parent, list(tau = .6)), "0 <= tau < A")
    fails(classify_temporal_profiles(parent, list(A = NULL)), "0 <= tau < A")
    fails(classify_temporal_profiles(parent, list(A = .6, typo = 1)), "Unknown")
  })
  record_test("tc_p1_ordered_stage_labels_and_unsupported_target", {
    f <- timecourse_engine_fixture(c("A", "B"), c(0, 2, 7, 15))
    f$metadata$StageOrder <- match(f$metadata$Time, c(0, 2, 7, 15)) * 3L
    f$metadata$Stage <- c("Start", "Primed", "Active", "Recovery")[f$metadata$StageOrder / 3]
    f$data$quantity[1, f$metadata$Stage %in% c("Active", "Recovery")] <- 17 +
      rep(c(-.1, 0, .1, .02, -.02), length.out = sum(f$metadata$Stage %in% c("Active", "Recovery")))
    f$data$quantity[1, f$metadata$Stage %in% c("Start", "Primed")] <- 15 +
      rep(c(-.1, 0, .1, .02, -.02), length.out = sum(f$metadata$Stage %in% c("Start", "Primed")))
    remove <- f$metadata$Condition == "B" & f$metadata$Stage == "Active"
    f$metadata$Include <- !remove
    f$metadata$ExclusionReason <- ifelse(remove, "known missing design cell", NA_character_)
    f$spec$axis <- "stage"
    out <- classify_temporal_profiles(timecourse_pattern_fit(f))
    c <- out$classification
    expect_equal(c$Pattern[1], "Internal Step increase")
    expect_equal(c$TransitionInterval[[1]]$Stage, c("Primed", "Active"))
    expect_true(all(is.na(c$TransitionInterval[[1]]$Time)))
    expect_true(any(c$Condition == "B" & !c$PatternEligible & c$OverallStatus == "UnsupportedTarget"))
  })
}

