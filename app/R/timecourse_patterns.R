timecourse_pattern_labels <- function() {
  c("Early increase", "Early decrease", "Late increase", "Late decrease",
    "Internal Step increase", "Internal Step decrease", "Monotonic increase", "Monotonic decrease",
    "Peak", "Valley", "Complex")
}

# Sub-threshold reversals stay inside the current leg. Three qualifying legs imply two reversals.
timecourse_pattern_legs <- function(y, minimum) {
  low <- high <- extreme <- origin <- y[1L]
  direction <- 0L
  legs <- numeric()
  for (value in y[-1L]) {
    if (direction == 0L) {
      low <- min(low, value)
      high <- max(high, value)
      if (value - low >= minimum) direction <- 1L
      if (high - value >= minimum) direction <- -1L
      if (direction != 0L) {
        origin <- if (direction == 1L) low else high
        extreme <- value
      }
    } else {
      if (direction * (value - extreme) >= 0) {
        extreme <- value
      } else if (direction * (extreme - value) >= minimum) {
        legs <- c(legs, abs(extreme - origin))
        origin <- extreme
        direction <- -direction
        extreme <- value
      }
    }
  }
  if (direction == 0L) legs else c(legs, abs(extreme - origin))
}

timecourse_pattern_shape <- function(y, A, tau, epsilon) {
  labels <- timecourse_pattern_labels()
  k <- length(y)
  x <- y - y[1L]
  d <- diff(x)
  net <- x[k]
  prefix <- cummax(x) - cummin(x)
  suffix <- rev(cummax(rev(x)) - cummin(rev(x)))
  excursion <- prefix[k]
  down <- max(cummax(x) - x)
  up <- max(x - cummin(x))
  margins <- setNames(rep(NA_real_, 10L), labels[1:10])
  amplitude_margins <- tolerance_margins <- margins
  gaps <- seq_len(k - 1L)
  step_groups <- list(1L, k - 1L, which(gaps >= 2L & gaps <= k - 2L))
  platform_pre <- prefix[gaps]
  platform_post <- suffix[gaps + 1L]
  platform_margin <- tau - pmax(platform_pre, platform_post)
  steps <- integer(6L)
  for (g in seq_along(step_groups)) {
    at <- step_groups[[g]]
    if (!length(at)) next
    for (sign in c(1, -1)) {
      j <- 2L * g - as.integer(sign == 1)
      each <- pmin(sign * d[at] - A, platform_margin[at])
      best <- which.max(each)
      margins[j] <- each[best]
      amplitude_margins[j] <- sign * d[at[best]] - A
      tolerance_margins[j] <- platform_margin[at[best]]
      steps[j] <- at[best]
    }
  }
  amplitude_margins[7:8] <- c(net, -net) - A
  tolerance_margins[7:8] <- tau - c(down, up)
  margins[7:8] <- pmin(amplitude_margins[7:8], tolerance_margins[7:8])
  extrema <- ambiguous <- vector("list", 2L)
  blocked <- rep(NA_character_, 2L)
  boundary <- any(abs(c(excursion - A, excursion - tau, abs(d) - tau, abs(d) - A,
                        platform_margin, net - A, -net - A, tau - down, tau - up)) <= epsilon)
  for (sign in c(1, -1)) {
    j <- if (sign == 1) 1L else 2L
    z <- sign * x
    top <- max(z)
    gap <- top - z
    near <- which(gap <= tau + epsilon)
    first <- near[1L]
    last <- tail(near, 1L)
    extrema[[j]] <- near
    left <- z[seq_len(first)]
    right <- z[last:k]
    amplitude_margins[8L + j] <- min(top - z[1L], top - z[k]) - A
    tolerance_margins[8L + j] <- tau - max(cummax(left) - left, right - cummin(right))
    margins[8L + j] <- min(amplitude_margins[8L + j], tolerance_margins[8L + j])
    boundary <- boundary || any(abs(gap - tau) <= epsilon)
    if (first == 1L || last == k) {
      blocked[j] <- "extremum_touches_endpoint"
    } else if (length(near) != last - first + 1L) {
      blocked[j] <- "disconnected_near_extrema"
      if (margins[8L + j] >= -epsilon) {
        # Keep competing locations separate; disconnected intervals cannot form one plateau.
        regions <- split(near, cumsum(c(TRUE, diff(near) > 1L)))
        ambiguous[[j]] <- Filter(function(at) max(z[at]) - max(z[1L], z[k]) >= A - epsilon, regions)
      }
    }
  }

  satisfied <- which(!is.na(margins) & margins >= -epsilon)
  satisfied <- setdiff(satisfied, 8L + which(!is.na(blocked)))
  step_matches <- intersect(satisfied, 1:6)
  # Resolve the step versus monotonic overlap, retaining the original matches for audit.
  finalists <- if (length(step_matches)) setdiff(satisfied, 7:8) else satisfied
  legs <- timecourse_pattern_legs(x, A - epsilon)
  competing <- which(lengths(ambiguous) >= 2L)
  pattern <- "Unclassified"
  reason <- "no_predefined_rule_matched"
  chosen <- NA_integer_
  if (excursion < A - epsilon) {
    pattern <- "LowAmplitude"
    reason <- "profile_range_below_minimum"
  } else if (length(finalists) > 1L) {
    pattern <- "Ambiguous"
    reason <- "multiple_unresolved_rule_matches"
  } else if (length(finalists) == 1L) {
    chosen <- finalists
    pattern <- labels[chosen]
    reason <- "matched_predefined_rule"
  } else if (length(legs) >= 3L) {
    pattern <- "Complex"
    reason <- "multiple_minimum_amplitude_reversals"
  } else if (length(competing)) {
    pattern <- "Ambiguous"
    reason <- "competing_disconnected_extremum_intervals"
  }
  subtype <- NA_character_
  if (pattern %in% labels[7:8]) {
    signed_d <- if (chosen == 7L) d else -d
    subtype <- if (all(signed_d > tau + epsilon)) "Strict" else "Approximate"
  }
  failed <- setNames(rep(NA_character_, 10L), labels[1:10])
  for (j in setdiff(seq_len(10L), satisfied)) {
    failure <- c(if (is.na(margins[j])) "insufficient_platform_support",
                 if (isTRUE(amplitude_margins[j] < -epsilon)) "minimum_amplitude",
                 if (isTRUE(tolerance_margins[j] < -epsilon)) "platform_or_reversal_tolerance",
                 if (j > 8L) stats::na.omit(blocked[j - 8L]))
    failed[j] <- paste(failure, collapse = ";")
  }
  transition <- if (pattern %in% labels[1:6]) steps[chosen] + 0:1 else integer()
  extremum <- if (pattern %in% labels[9:10]) extrema[[chosen - 8L]] else integer()
  list(pattern = pattern, subtype = subtype, reason = reason,
       adjacent = d, cumulative = x, accumulated_increase = sum(pmax(d, 0)),
       accumulated_decrease = sum(pmax(-d, 0)), max_drawdown = down, max_drawup = up,
       minimum = which(abs(x - min(x)) <= epsilon), maximum = which(abs(x - max(x)) <= epsilon),
       transition = transition, extremum = extremum,
       platform_pre = platform_pre, platform_post = platform_post,
       candidates = c(labels[satisfied], if (pattern == "Ambiguous") labels[8L + competing]),
       competing = setNames(ambiguous, labels[9:10]),
       margins = margins, amplitude_margins = amplitude_margins, tolerance_margins = tolerance_margins,
       failed = failed, match_margin = unname(if (!is.na(chosen)) margins[chosen] else
         if (pattern == "Complex") min(legs) - A else if (pattern == "LowAmplitude") A - excursion else NA_real_),
       boundary = boundary || any(abs(margins) <= epsilon, na.rm = TRUE) || any(abs(legs - A) <= epsilon),
       legs = length(legs), leg_amplitudes = legs)
}

timecourse_pattern_index <- function(rows, keys, levels, label) {
  if (!is.data.frame(rows) || !all(keys %in% names(rows))) {
    stop(label, " has missing key columns.", call. = FALSE)
  }
  index <- rep(1, nrow(rows))
  stride <- 1
  for (j in seq_along(keys)) {
    at <- match(rows[[keys[j]]], levels[[j]])
    if (anyNA(at)) stop(label, " has unknown or missing keys.", call. = FALSE)
    index <- index + (at - 1) * stride
    stride <- stride * length(levels[[j]])
  }
  if (anyDuplicated(index) || length(index) != stride) {
    stop(label, " has duplicate or missing keys.", call. = FALSE)
  }
  order(index, method = "radix")
}

# Use parent model estimates and tests, aligned by the stable keys within that run.
classify_temporal_profiles <- function(result, pattern_spec = list()) {
  fail <- function(message) stop(message, call. = FALSE)
  valid_id <- function(x) is.character(x) && length(x) == 1L && !timecourse_blank(x)
  unique_keys <- function(x) is.character(x) && length(x) && !any(timecourse_blank(x)) && !anyDuplicated(x)
  longitudinal <- timecourse_uses_within_subject_change(result)
  if (!inherits(result, "TimeCourseResult") || !(identical(result$schemaVersion, "1.0") || longitudinal) ||
      !valid_id(result$AnalysisRunID)) fail("An identified TimeCourseResult with a supported profile schema is required.")
  labels <- timecourse_pattern_labels()
  spec <- list(A = log2(1.5), tau = .20, fdr_threshold = .05, profile = "model_estimated",
               confirm_log2p1 = FALSE, selected_patterns = labels)
  if (!is.list(pattern_spec) || anyDuplicated(names(pattern_spec)) ||
      (length(pattern_spec) && (is.null(names(pattern_spec)) || !all(names(pattern_spec) %in% names(spec))))) {
    fail("Unknown or repeated pattern_spec field.")
  }
  spec[names(pattern_spec)] <- pattern_spec
  if (longitudinal) {
    if ("profile" %in% names(pattern_spec) && !identical(spec$profile, "baseline_centered"))
      fail("Longitudinal classification requires the baseline-centered change profile.")
    spec$profile <- "baseline_centered"
  }
  scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!all(vapply(spec[c("A", "tau", "fdr_threshold")], scalar, logical(1))) ||
      spec$tau < 0 || spec$tau >= spec$A || spec$fdr_threshold < 0 || spec$fdr_threshold > 1) {
    fail("Require 0 <= tau < A and fdr_threshold in [0, 1].")
  }
  spec[c("A", "tau", "fdr_threshold")] <- lapply(spec[c("A", "tau", "fdr_threshold")], as.double)
  if (!valid_id(spec$profile) || !spec$profile %in% c("model_estimated", "baseline_centered") ||
      !is.character(spec$selected_patterns) || !all(spec$selected_patterns %in% labels) ||
      !is.logical(spec$confirm_log2p1) || length(spec$confirm_log2p1) != 1L || is.na(spec$confirm_log2p1)) {
    fail("Invalid profile, selected_patterns or confirm_log2p1.")
  }
  spec$selected_patterns <- labels[labels %in% spec$selected_patterns]
  spec$epsilon <- min(1e-8, spec$A * 1e-4)
  scale <- result$input_specification$analysis_scale
  if (!valid_id(scale) || !scale %in% c("log2", "log2p1")) fail("Unsupported analysis scale.")
  if (scale == "log2p1" && !spec$confirm_log2p1) {
    fail("Set confirm_log2p1 = TRUE to classify differences of log2(x+1).")
  }
  ids <- result$analysis_metadata$AnalysisID
  axis <- result$axis
  baseline <- result$run_specification$study$baseline_axis_id
  if (!unique_keys(ids) || !unique_keys(axis$AxisID) || !is.numeric(axis$AxisOrder) ||
      length(axis$AxisOrder) != nrow(axis) || any(!is.finite(axis$AxisOrder)) ||
      anyDuplicated(axis$AxisOrder) || !valid_id(baseline) || !baseline %in% axis$AxisID ||
      !identical(unname(axis$IsBaseline), unname(axis$AxisID == baseline))) {
    fail("Invalid AnalysisID, study axis or statistical baseline.")
  }
  ids <- sort(ids, method = "radix")
  axis <- axis[order(axis$AxisOrder), , drop = FALSE]
  rownames(axis) <- NULL
  axis_ids <- axis$AxisID
  baseline_at <- match(baseline, axis_ids)
  conditions <- sort(unique(result$cells$Condition), method = "radix", na.last = TRUE)
  if (!unique_keys(conditions)) fail("Invalid Condition keys.")
  if (!unique_keys(result$cells$CellID)) fail("Invalid CellID keys.")
  timecourse_pattern_index(result$cells, c("AxisID", "Condition"), list(axis_ids, conditions), "Cells")
  defs <- result$target_definitions
  if (!unique_keys(defs$TargetID) || !is.logical(defs$IsOmnibus) || anyNA(defs$IsOmnibus)) {
    fail("Invalid target definitions.")
  }
  overall <- defs[defs$Type %in% "overall_time", , drop = FALSE]
  overall <- overall[timecourse_pattern_index(overall, "Condition", list(conditions), "Overall targets"), , drop = FALSE]
  cell_sets <- split(result$cells$CellID, result$cells$Condition)
  valid_cells <- vapply(seq_len(nrow(overall)), function(i) {
    setequal(overall$CellIDs[[i]], cell_sets[[overall$Condition[i]]])
  }, logical(1))
  if (!all(valid_cells) || !all(overall$TargetID %in% defs$TargetID[defs$IsOmnibus]) ||
      !all(vapply(overall$AxisIDs, setequal, logical(1), axis_ids))) fail("Overall target does not cover the study axis.")
  test_ids <- sort(defs$TargetID[defs$IsOmnibus], method = "radix")
  stats <- result$omnibus_statistics
  stats <- stats[timecourse_pattern_index(stats, c("AnalysisID", "TestID"), list(ids, test_ids), "Omnibus statistics"), , drop = FALSE]
  diagnostic <- result$protein_diagnostics
  diagnostic <- diagnostic[timecourse_pattern_index(diagnostic, "AnalysisID", list(ids), "Protein diagnostics"), , drop = FALSE]
  if (!is.logical(diagnostic$UnequalEffectiveRunN) || anyNA(diagnostic$UnequalEffectiveRunN)) {
    fail("Invalid protein precision diagnostics.")
  }
  n <- length(ids)
  k <- length(axis_ids)
  g <- length(conditions)
  profile <- result$model_estimated_profiles
  profile <- profile[timecourse_pattern_index(profile, c("AxisID", "AnalysisID", "Condition"),
                                             list(axis_ids, ids, conditions), "Model profiles"), , drop = FALSE]
  axis_at <- match(profile$AxisID, axis_ids)
  equal_axis <- vapply(c("AxisOrder", "Time", "TimeUnit", "Stage"), function(field) {
    !is.null(profile[[field]]) && identical(unname(profile[[field]]), unname(axis[[field]][axis_at]))
  }, logical(1))
  if (!all(equal_axis) || !identical(unname(profile$TestID), rep(overall$TargetID, each = n * k))) {
    fail("Model profile axis metadata or Overall TestID conflicts with the parent design.")
  }
  if ("AnalysisRunID" %in% names(profile) && !isTRUE(all(profile$AnalysisRunID == result$AnalysisRunID))) {
    fail("Model profiles contain a conflicting AnalysisRunID.")
  }
  profile$AnalysisRunID <- result$AnalysisRunID
  rownames(profile) <- NULL

  summary <- data.frame(AnalysisRunID = result$AnalysisRunID, AnalysisID = rep(ids, g),
                        Condition = rep(conditions, each = n), stringsAsFactors = FALSE)
  group_test <- function(test) {
    at <- match(test, test_ids)
    stats[as.vector(outer(seq_len(n), (at - 1L) * n, "+")), , drop = FALSE]
  }
  stat <- group_test(overall$TargetID)
  status <- stat$Status
  tested <- status %in% c("Significant", "NotSig")
  valid_p <- function(x) is.numeric(x) && length(x) == length(tested) &&
    all(is.finite(x[tested]) & x[tested] >= 0 & x[tested] <= 1) && all(is.na(x[!tested]))
  if (!all(status %in% c("Significant", "NotSig", "NotTestable", "Filtered", "ModelFailure", "UnsupportedTarget")) ||
      !valid_p(stat$PValue) || !valid_p(stat$FDR)) fail("Invalid overall inferential status or P/FDR.")
  unequal <- rep(diagnostic$UnequalEffectiveRunN, g)
  filter_reason <- rep(diagnostic$FilterReason, g)
  if (any(tested & (unequal | !is.na(filter_reason)))) fail("Inconsistent formal inference eligibility.")
  estimated <- function(value, flag) {
    if (!is.numeric(value) || !is.logical(flag) || length(value) != nrow(profile) ||
        length(flag) != nrow(profile) || anyNA(flag) || !all(is.finite(value) == flag) ||
        any(is.infinite(value) | is.nan(value))) fail("Inconsistent profile estimates and estimability.")
    matrix(value, nrow = k)
  }
  centered <- estimated(profile$BaselineCenteredEstimate, profile$BaselineCenteredEstimable)
  primary <- if (longitudinal) centered else estimated(profile$Estimate, profile$Estimable)
  complete <- colSums(is.finite(primary)) == k
  expected_coverage <- ifelse(complete, "Complete", ifelse(colSums(is.finite(primary)) > 0, "Partial", "None"))
  if (!identical(profile$Coverage, rep(expected_coverage, each = k)) ||
      !is.numeric(profile$ObservationN) || any(!is.finite(profile$ObservationN) |
        profile$ObservationN < 0 | profile$ObservationN != floor(profile$ObservationN))) {
    fail("Inconsistent profile coverage or observation counts.")
  }
  if (any(complete)) {
    delta <- sweep(primary[, complete, drop = FALSE], 2L, primary[baseline_at, complete], "-")
    err <- abs(delta - centered[, complete, drop = FALSE])
    if (any(!is.finite(err) | err > 1e-8)) fail("Baseline-centered profile conflicts with model estimates.")
  }
  values <- if (spec$profile == "model_estimated") primary else centered
  values[, !complete] <- NA_real_
  eligible <- complete & k >= 3L & tested
  qualifying <- which(eligible)
  amplitude <- rep(NA_real_, n * g)
  minimum <- maximum <- net <- amplitude
  for (i in which(complete)) {
    minimum[i] <- min(values[, i])
    maximum[i] <- max(values[, i])
    amplitude[i] <- maximum[i] - minimum[i]
    net[i] <- values[k, i] - values[1L, i]
  }
  shape <- lapply(qualifying, function(i) timecourse_pattern_shape(values[, i], spec$A, spec$tau, spec$epsilon))
  amp_pass <- ifelse(complete, amplitude >= spec$A - spec$epsilon, NA)
  evidence_pass <- tested & stat$FDR <= spec$fdr_threshold
  reason <- ifelse(!complete, "incomplete_profile", "overall_time_not_testable")
  reason[!tested & !is.na(stat$Reason)] <- stat$Reason[!tested & !is.na(stat$Reason)]
  reason[complete & tested & k < 3L] <- "fewer_than_three_axis_points"
  pattern <- rep("NotTestable", n * g)
  subtype <- rep(NA_character_, n * g)
  pattern[qualifying] <- vapply(shape, "[[", "", "pattern")
  subtype[qualifying] <- vapply(shape, "[[", "", "subtype")
  reason[qualifying] <- vapply(shape, "[[", "", "reason")
  summary$Pattern <- pattern
  summary$PatternSubtype <- subtype
  summary$Amplitude <- amplitude
  summary$AmplitudePass <- amp_pass
  summary$WithinPlateauTolerance <- amplitude <= spec$tau + spec$epsilon
  summary$Minimum <- minimum
  summary$Maximum <- maximum
  summary$NetChange <- net
  summary$NetDirection <- ifelse(net > spec$epsilon, "Increase", ifelse(net < -spec$epsilon, "Decrease", "Flat"))
  summary$InitialAxisID <- axis_ids[1L]
  summary$BaselineAxisID <- baseline
  summary$FinalAxisID <- axis_ids[k]
  summary$ReturnsToInitialWithinTolerance <- abs(net) <= spec$tau + spec$epsilon
  summary$ReturnsToBaselineWithinTolerance <- abs(values[k, ] - values[baseline_at, ]) <= spec$tau + spec$epsilon
  summary$ProfileComplete <- complete
  summary$ProfileCoverage <- expected_coverage
  summary$PatternEligible <- eligible
  summary$OverallTestID <- stat$TestID
  summary$OverallP <- stat$PValue
  summary$OverallFDR <- stat$FDR
  summary$OverallStatus <- status
  summary$OverallReason <- stat$Reason
  summary$Evidence <- ifelse(tested, ifelse(evidence_pass, "OverallFDRPass", "OverallFDRNotMet"), "OverallNotTestable")
  summary$SelectionPass <- eligible & evidence_pass & amp_pass & pattern %in% spec$selected_patterns
  summary$Reason <- reason
  summary$MatchMargin <- NA_real_
  summary$MatchMargin[qualifying] <- vapply(shape, "[[", 0, "match_margin")
  summary$NearThreshold <- abs(amplitude - spec$A) <= spec$epsilon | abs(amplitude - spec$tau) <= spec$epsilon
  summary$NearThreshold[qualifying] <- summary$NearThreshold[qualifying] | vapply(shape, "[[", TRUE, "boundary")

  axis_details <- function(at) axis[at, c("AxisID", "AxisOrder", "Time", "TimeUnit", "Stage"), drop = FALSE]
  diagnostic_columns <- c(AdjacentChange = "adjacent", CumulativeChange = "cumulative",
    AccumulatedIncrease = "accumulated_increase", AccumulatedDecrease = "accumulated_decrease",
    MaximumDrawdown = "max_drawdown", MaximumDrawup = "max_drawup",
    PlatformBeforeRange = "platform_pre", PlatformAfterRange = "platform_post",
    Candidates = "candidates", RuleMargins = "margins", AmplitudeMargins = "amplitude_margins",
    ToleranceMargins = "tolerance_margins", FailedConditions = "failed", AmplitudeLegs = "legs",
    LegAmplitudes = "leg_amplitudes")
  for (field in names(diagnostic_columns)) {
    column <- vector("list", n * g)
    column[qualifying] <- lapply(shape, "[[", diagnostic_columns[[field]])
    summary[[field]] <- I(column)
  }
  interval_columns <- c(MinimumAxisIDs = "minimum", MaximumAxisIDs = "maximum",
                  TransitionInterval = "transition", ExtremumInterval = "extremum")
  for (field in names(interval_columns)) {
    column <- vector("list", n * g)
    key <- interval_columns[[field]]
    column[qualifying] <- lapply(shape, function(s) {
      at <- s[[key]]
      if (!length(at)) return(NULL)
      if (key %in% c("minimum", "maximum")) return(axis_ids[at])
      axis_details(at)
    })
    summary[[field]] <- I(column)
  }
  competing <- vector("list", n * g)
  competing[qualifying] <- lapply(shape, function(s) lapply(s$competing, function(regions) lapply(regions, axis_details)))
  summary$CompetingExtremumIntervals <- I(competing)

  interactions <- defs$TargetID[defs$Type %in% c("overall_interaction", "common_axis_interaction")]
  comparison <- NULL
  if (g > 1L) {
    fields <- c("AnalysisRunID", "AnalysisID", "Condition", "Pattern", "OverallTestID", "OverallFDR", "Evidence", "SelectionPass")
    comparison <- list(by_condition = summary[, fields], interactions = do.call(rbind, lapply(sort(interactions), function(id) {
      s <- group_test(id)
      data.frame(AnalysisRunID = result$AnalysisRunID, AnalysisID = s$AnalysisID, InteractionTestID = s$TestID,
                 Type = defs$Type[match(id, defs$TargetID)], InteractionP = s$PValue,
                 InteractionFDR = s$FDR, Status = s$Status, Reason = s$Reason)
    })))
  }
  counts <- as.data.frame(with(summary, table(Condition, Pattern, SelectionPass)), stringsAsFactors = FALSE)
  counts <- counts[counts$Freq > 0, , drop = FALSE]
  metadata <- result$analysis_metadata[match(ids, result$analysis_metadata$AnalysisID), , drop = FALSE]
  rownames(metadata) <- NULL
  rule_version <- "1.0.0"
  # Derive identity from the immutable parent run, rule version and normalized parameters.
  signature_file <- tempfile("temporal-pattern-")
  on.exit(unlink(signature_file), add = TRUE)
  writeBin(serialize(list(result$AnalysisRunID, rule_version, spec), NULL, version = 2L), signature_file)
  structure(list(schemaVersion = "1.0", PatternRuleVersion = rule_version,
    AnalysisRunID = result$AnalysisRunID, ParentSchemaVersion = result$schemaVersion,
    PatternRunID = paste0("pattern-", unname(tools::md5sum(signature_file))),
    analysis_scale = scale, effect_interpretation = result$input_specification$effect_interpretation,
    pattern_specification = spec, axis = axis, analysis_metadata = metadata,
    profiles = profile, classification = summary,
    condition_comparison = comparison, counts = counts,
    selection_summary = data.frame(Profiles = nrow(summary), Complete = sum(complete), Eligible = sum(eligible),
      OverallFDRPass = sum(evidence_pass), AmplitudePass = sum(amp_pass, na.rm = TRUE),
      Selected = sum(summary$SelectionPass))),
    class = "TemporalPatternResult")
}

