timecourse_cluster_hash <- function(value) {
  path <- tempfile("timecourse-cluster-")
  on.exit(unlink(path), add = TRUE)
  writeBin(serialize(value, NULL, version = 2L), path)
  unname(tools::md5sum(path))
}

# Read keyed columns for one condition without materializing the full profile table.
timecourse_cluster_input <- function(result, condition) {
  fail <- function(message) stop(message, call. = FALSE)
  keys <- function(x) is.character(x) && length(x) && !any(timecourse_blank(x)) && !anyDuplicated(x)
  longitudinal <- timecourse_uses_within_subject_change(result)
  if (!inherits(result, "TimeCourseResult") || !(identical(result$schemaVersion, "1.0") || longitudinal) ||
      length(result$AnalysisRunID) != 1L || !keys(result$AnalysisRunID)) {
    fail("An identified TimeCourseResult with a supported profile schema is required.")
  }
  ids <- result$analysis_metadata$AnalysisID
  axis <- result$axis
  cells <- result$cells
  conditions <- sort(unique(cells$Condition), method = "radix", na.last = TRUE)
  if (!keys(ids) || !keys(conditions) || !keys(cells$CellID) || !keys(axis$AxisID) ||
      !all(c("Time", "TimeUnit", "Stage", "AxisOrder") %in% names(axis)) ||
      !is.numeric(axis$AxisOrder) || any(!is.finite(axis$AxisOrder)) || anyDuplicated(axis$AxisOrder)) {
    fail("Invalid study axis, Condition, CellID or AnalysisID keys.")
  }
  study <- result$run_specification$study
  if (is.null(condition)) condition <- study$reference_condition
  if (!is.character(condition) || length(condition) != 1L || !condition %in% conditions) {
    fail("Specify one Condition from the parent study.")
  }
  ids <- sort(ids, method = "radix")
  axis <- axis[order(axis$AxisOrder), , drop = FALSE]
  rownames(axis) <- NULL
  axis_ids <- axis$AxisID
  timecourse_pattern_index(cells, c("AxisID", "Condition"), list(axis_ids, conditions), "Cells")

  defs <- result$target_definitions
  overall <- defs[defs$Type %in% "overall_time", , drop = FALSE]
  cov <- timecourse_pattern_index(overall, "Condition", list(conditions), "Overall targets")
  overall <- overall[cov, , drop = FALSE]
  if (!keys(defs$TargetID) || !is.logical(defs$IsOmnibus) || anyNA(defs$IsOmnibus) ||
      !all(overall$TargetID %in% defs$TargetID[defs$IsOmnibus])) fail("Invalid overall target definitions.")
  target <- overall[overall$Condition == condition, , drop = FALSE]
  if (!setequal(target$AxisIDs[[1L]], axis_ids) ||
      !setequal(target$CellIDs[[1L]], cells$CellID[cells$Condition == condition])) {
    fail("Overall target does not cover the requested condition and study axis.")
  }
  test_ids <- sort(defs$TargetID[defs$IsOmnibus], method = "radix")
  stats <- result$omnibus_statistics
  n <- length(ids)
  k <- length(axis_ids)
  stat_order <- timecourse_pattern_index(stats, c("AnalysisID", "TestID"), list(ids, test_ids), "Omnibus statistics")
  stat <- stats[stat_order[(match(target$TargetID, test_ids) - 1L) * n + seq_len(n)], , drop = FALSE]
  tested <- stat$Status %in% c("Significant", "NotSig")
  valid_p <- function(x) is.numeric(x) && length(x) == n &&
    all(is.finite(x[tested]) & x[tested] >= 0 & x[tested] <= 1) &&
    all(is.na(x[!tested]) & !is.nan(x[!tested]))
  if (!all(stat$Status %in% c("Significant", "NotSig", "NotTestable", "Filtered", "ModelFailure", "UnsupportedTarget")) ||
      !valid_p(stat$PValue) || !valid_p(stat$FDR) || !is.character(stat$Reason)) {
    fail("Invalid overall inferential status or P/FDR.")
  }
  diagnostics <- result$protein_diagnostics
  diag_order <- timecourse_pattern_index(diagnostics, "AnalysisID", list(ids), "Protein diagnostics")
  unequal <- diagnostics$UnequalEffectiveRunN[diag_order]
  filtered <- diagnostics$FilterReason[diag_order]
  if (!is.logical(unequal) || length(unequal) != n || anyNA(unequal) ||
      !is.character(filtered) || any(tested & (unequal | !is.na(filtered)))) {
    fail("Inconsistent formal inference eligibility.")
  }

  profile <- result$model_estimated_profiles
  pp <- timecourse_pattern_index(profile, c("AxisID", "AnalysisID", "Condition"),
                                  list(axis_ids, ids, conditions), "Model profiles")
  at <- pp[(match(condition, conditions) - 1L) * n * k + seq_len(n * k)]
  if ("AnalysisRunID" %in% names(profile) && !isTRUE(all(profile$AnalysisRunID == result$AnalysisRunID))) {
    fail("Model profiles contain a conflicting AnalysisRunID.")
  }
  axis_at <- rep(seq_len(k), n)
  same_axis <- vapply(c("AxisOrder", "Time", "TimeUnit", "Stage"), function(field) {
    identical(unname(profile[[field]][at]), unname(axis[[field]][axis_at]))
  }, logical(1))
  if (!all(same_axis) || !isTRUE(all(profile$TestID[at] == target$TargetID)) ||
      length(profile$TestID) != nrow(profile)) {
    fail("Profile axis metadata or OverallTestID conflicts with the parent study.")
  }
  value <- profile[[if (longitudinal) "BaselineCenteredEstimate" else "Estimate"]][at]
  estimable <- profile[[if (longitudinal) "BaselineCenteredEstimable" else "Estimable"]][at]
  obs <- profile$ObservationN[at]
  if (!is.numeric(value) || !is.logical(estimable) || anyNA(estimable) ||
      any(is.infinite(value) | is.nan(value)) || !identical(is.finite(value), estimable) ||
      !is.numeric(obs) || any(!is.finite(obs) | obs < 0 | obs != floor(obs))) {
    fail("Invalid profile estimates, estimability or ObservationN.")
  }
  mx <- function(x) matrix(x, nrow = n, ncol = k, byrow = TRUE, dimnames = list(ids, axis_ids))
  observed <- mx(obs)
  complete <- rowSums(mx(estimable)) == k
  coverage <- ifelse(complete, "Complete", ifelse(rowSums(mx(estimable)) > 0, "Partial", "None"))
  if (!identical(unname(profile$Coverage[at]), unname(rep(coverage, each = k)))) fail("Inconsistent profile coverage.")
  scale <- result$input_specification$analysis_scale
  if (length(scale) != 1L || !scale %in% c("log2", "log2p1")) fail("Unsupported parent analysis scale.")
  audit <- data.frame(AnalysisID = ids, ProfileComplete = complete, Coverage = coverage,
    ObservedTimepoints = rowSums(observed > 0), EstimableTimepoints = rowSums(mx(estimable)),
    MinimumObservationN = Reduce(pmin, asplit(observed, 2L)),
    FormallyTestable = tested, UnequalEffectiveRunN = unequal, FilterReason = filtered,
    OverallTestID = stat$TestID, OverallP = stat$PValue, OverallFDR = stat$FDR,
    OverallStatus = stat$Status, OverallReason = stat$Reason, stringsAsFactors = FALSE)
  list(axis = axis, condition = condition, conditions = conditions, audit = audit,
       estimates = mx(value), observations = observed, scale = scale)
}

timecourse_cluster_patterns <- function(pattern_result, parent, input) {
  allowed <- c(timecourse_pattern_labels(), "LowAmplitude", "Unclassified", "Ambiguous", "NotTestable")
  p <- pattern_result
  s <- p$pattern_specification
  if (!inherits(p, "TemporalPatternResult") || !identical(p$schemaVersion, "1.0") ||
      !identical(p$PatternRuleVersion, "1.0.0") || !identical(p$AnalysisRunID, parent$AnalysisRunID) ||
      !identical(p$ParentSchemaVersion, parent$schemaVersion) || !identical(p$analysis_scale, input$scale) ||
      !is.list(s) || length(s$profile) != 1L || !s$profile %in% c("model_estimated", "baseline_centered") ||
      !identical(p$PatternRunID, paste0("pattern-", timecourse_cluster_hash(
        list(parent$AnalysisRunID, p$PatternRuleVersion, s))))) {
    stop("Pattern result has incompatible parent identity, rule version or source parameters.", call. = FALSE)
  }
  ids <- input$audit$AnalysisID
  axis_ids <- input$axis$AxisID
  axis_order <- timecourse_pattern_index(p$axis, "AxisID", list(axis_ids), "Pattern axis")
  derived_axis <- p$axis[axis_order, , drop = FALSE]
  rownames(derived_axis) <- NULL
  if (!identical(derived_axis, input$axis)) stop("Pattern study axis differs from the parent.", call. = FALSE)
  cc <- p$classification
  ci <- timecourse_pattern_index(cc, c("AnalysisID", "Condition"), list(ids, input$conditions), "Pattern classifications")
  group <- match(input$condition, input$conditions) - 1L
  ci <- ci[group * length(ids) + seq_along(ids)]
  pp <- p$profiles
  pi <- timecourse_pattern_index(pp, c("AxisID", "AnalysisID", "Condition"),
                                  list(axis_ids, ids, input$conditions), "Pattern profiles")
  cell_count <- length(ids) * length(axis_ids)
  pi <- pi[group * cell_count + seq_len(cell_count)]
  spread <- rep(seq_along(ids), each = length(axis_ids))
  axis_at <- rep(seq_along(axis_ids), length(ids))
  same_axis <- vapply(c("AxisOrder", "Time", "TimeUnit", "Stage"), function(field) {
    identical(unname(pp[[field]][pi]), unname(input$axis[[field]][axis_at]))
  }, logical(1))
  matches <- function(a, b) identical(unname(a), unname(b))
  profile_field <- if (timecourse_uses_within_subject_change(parent)) "BaselineCenteredEstimate" else "Estimate"
  if (!all(same_axis) || !isTRUE(all(cc$AnalysisRunID == parent$AnalysisRunID)) || length(cc$AnalysisRunID) != nrow(cc) ||
      !isTRUE(all(pp$AnalysisRunID == parent$AnalysisRunID)) || length(pp$AnalysisRunID) != nrow(pp) ||
      !matches(cc$OverallTestID[ci], input$audit$OverallTestID) ||
      !matches(cc$OverallFDR[ci], input$audit$OverallFDR) || !matches(cc$OverallP[ci], input$audit$OverallP) ||
      !matches(cc$ProfileComplete[ci], input$audit$ProfileComplete) ||
      !matches(cc$PatternEligible[ci], input$audit$ProfileComplete & input$audit$FormallyTestable & length(axis_ids) >= 3L) ||
      !matches(pp$TestID[pi], input$audit$OverallTestID[spread]) ||
      !matches(pp[[profile_field]][pi], as.vector(t(input$estimates))) ||
      !matches(pp$ObservationN[pi], as.vector(t(input$observations))) ||
      !all(cc$Pattern[ci] %in% allowed) || !is.logical(cc$SelectionPass) || anyNA(cc$SelectionPass)) {
    stop("Pattern classifications or source estimates conflict with the parent profiles.", call. = FALSE)
  }
  if (s$profile == "baseline_centered") {
    at <- match(parent$run_specification$study$baseline_axis_id, axis_ids)
    complete <- input$audit$ProfileComplete
    estimated <- t(input$estimates[complete, , drop = FALSE] - input$estimates[complete, at])
    received <- matrix(pp$BaselineCenteredEstimate[pi], nrow = length(axis_ids))[, complete, drop = FALSE]
    if (any(!is.finite(received) | abs(estimated - received) > 1e-8)) {
      stop("Pattern baseline-centered estimates conflict with the parent profiles.", call. = FALSE)
    }
  }
  cc[ci, c("Pattern", "SelectionPass"), drop = FALSE]
}

timecourse_cluster_scale <- function(values) {
  # Anchoring means and variance to the first observation avoids cancellation under large offsets.
  k <- ncol(values)
  shifted <- values - values[, 1L]
  centered <- shifted - rowMeans(shifted)
  deviation <- sqrt(rowSums(centered^2) / (k - 1L))
  list(centered = centered, deviation = deviation,
       range = Reduce(pmax, asplit(shifted, 2L)) - Reduce(pmin, asplit(shifted, 2L)),
       net = shifted[, k])
}

# Count exact distinct rows, then verify enough mutually separated representatives.
timecourse_cluster_distinct <- function(z, k, epsilon) {
  unique_rows <- unique(z, MARGIN = 1L)
  exact <- nrow(unique_rows)
  if (exact < k) return(list(exact = exact, checked = NA_integer_, enough = FALSE))
  separated <- 0L
  for (i in seq_len(k)) {
    if (!nrow(unique_rows)) break
    separated <- separated + 1L
    outside <- rowSums(abs(sweep(unique_rows, 2L, unique_rows[1L, ], "-")) > epsilon) > 0L
    unique_rows <- unique_rows[outside, , drop = FALSE]
  }
  list(exact = exact, checked = separated, enough = separated >= k)
}

timecourse_fcm_m <- function(n, dimensions) {
  # Schwämmle 和 Jensen（2010）公式 6。N 和 D 取实际拟合矩阵的维度。
  estimate <- 1 + (1418 / n + 22.05) / dimensions^2 +
    (12.33 / n + 0.243) * exp((-0.0406 * log(n) - 0.1134) * log(dimensions))
  if (n < 100L || dimensions < 3L || !is.finite(estimate) || estimate <= 1 || estimate > 5)
    stop("Automatic m is outside the supported range for this selection. Choose a manual fuzzifier greater than 1.", call. = FALSE)
  estimate
}

timecourse_fcm_fit <- function(z, spec) {
  distinct <- unique(z, MARGIN = 1L)
  best <- NULL
  starts <- vector("list", spec$nstart)
  for (i in seq_len(spec$nstart)) {
    at <- sample.int(nrow(distinct), spec$k)
    warnings <- character()
    fit <- tryCatch(withCallingHandlers(e1071::cmeans(z, centers = distinct[at, , drop = FALSE],
      iter.max = spec$iter.max, dist = "euclidean", method = "cmeans", m = spec$m_effective,
      control = list(reltol = spec$reltol)), warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }), error = identity)
    reason <- if (inherits(fit, "error")) conditionMessage(fit) else if (
      length(warnings) || !is.finite(fit$withinerror) || any(!is.finite(fit$centers)) ||
      any(!is.finite(fit$membership) | fit$membership < 0 | fit$membership > 1) ||
      any(abs(rowSums(fit$membership) - 1) > 1e-12) || any(colSums(fit$membership^spec$m_effective) <= 0))
      "Invalid numerical fit; try a different manual m." else if (
      fit$iter >= spec$iter.max) "Iteration limit reached." else if (
      min(stats::dist(fit$centers)) <= spec$z_tolerance) "Fuzzy centers collapsed." else NA_character_
    starts[[i]] <- data.frame(Start = i, Iterations = fit$iter %||% NA_integer_,
      Objective = fit$withinerror %||% NA_real_, Converged = is.na(reason), Reason = reason,
      InitialAnalysisIDs = I(list(rownames(distinct)[at])), Warnings = I(list(warnings)))
    if (is.na(reason) && (is.null(best) || fit$withinerror < best$withinerror)) {
      best <- fit
      best_start <- i
    }
  }
  starts <- do.call(rbind, starts)
  starts$Selected <- FALSE
  if (!is.null(best)) starts$Selected[best_start] <- TRUE
  list(fuzzy = best, starts = starts, iterations = best$iter %||% NA_integer_, ifault = NA_integer_,
    initialization = "RandomDistinctRows", warnings = unique(unlist(starts$Warnings)),
    error = if (is.null(best)) paste("No usable FCM initialization.", paste(unique(starts$Reason), collapse = " ")))
}

timecourse_fcm_partition <- function(z, fit, m) {
  order <- do.call(order, c(unname(asplit(fit$centers, 2L)), list(method = "radix")))
  centers <- fit$centers[order, , drop = FALSE]
  u <- fit$membership[, order, drop = FALSE]
  rownames(centers) <- colnames(u) <- as.character(seq_len(ncol(u)))
  labels <- max.col(u, ties.method = "first")
  d2 <- vapply(seq_len(ncol(u)), function(i) rowSums(sweep(z, 2L, centers[i, ], "-")^2), numeric(nrow(z)))
  weights <- u^m
  list(cluster = labels, centers = centers, size = tabulate(labels, ncol(u)),
    assigned = sqrt(d2[cbind(seq_len(nrow(z)), labels)]), within = colMeans(weights * d2),
    fuzzy_membership = u, weights = weights, objective = fit$withinerror, dmin = min(stats::dist(centers)))
}

timecourse_cluster_fit <- function(z, spec, distances = NULL) {
  k <- spec$k
  if (spec$method == "hierarchical") {
    tree <- stats::hclust(distances, method = "complete")
    tree$call <- NULL
    return(list(labels = unname(stats::cutree(tree, k)), tree = tree, warnings = character(),
                error = NULL, iterations = NA_integer_, ifault = NA_integer_, initialization = "None"))
  }
  if (spec$method == "kmeans" && k == nrow(z)) {
    return(list(labels = seq_len(k), tree = NULL, warnings = character(), error = NULL,
                iterations = 0L, ifault = 0L, initialization = "ExactSingletonPartition"))
  }
  rng <- RNGkind()
  saved <- get0(".Random.seed", envir = .GlobalEnv, inherits = FALSE)
  on.exit({
    do.call(RNGkind, as.list(rng))
    if (!is.null(saved)) {
      assign(".Random.seed", saved, .GlobalEnv)
    } else if (exists(".Random.seed", envir = .GlobalEnv, inherits = FALSE)) {
      rm(".Random.seed", envir = .GlobalEnv)
    }
  }, add = TRUE)
  set.seed(spec$seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  if (spec$method == "fcm") return(timecourse_fcm_fit(z, spec))
  warnings <- character()
  fit <- tryCatch(withCallingHandlers(stats::kmeans(z, centers = k, iter.max = spec$iter.max,
    nstart = spec$nstart, algorithm = spec$algorithm), warning = function(w) {
      warnings <<- c(warnings, conditionMessage(w))
      invokeRestart("muffleWarning")
    }), error = identity)
  if (inherits(fit, "error")) {
    return(list(labels = integer(), tree = NULL, warnings = warnings, error = conditionMessage(fit),
                iterations = NA_integer_, ifault = NA_integer_, initialization = "RandomDistinctRows"))
  }
  ifault <- if (is.null(fit$ifault)) NA_integer_ else fit$ifault
  error <- NULL
  if (length(warnings) || (!is.na(ifault) && ifault != 0L) ||
      length(fit$size) != k || any(fit$size <= 0) || fit$iter > spec$iter.max) {
    error <- "K-means reported a convergence or empty-cluster problem."
  }
  list(labels = fit$cluster, tree = NULL, warnings = warnings, error = error, iterations = fit$iter,
       ifault = ifault, initialization = "RandomDistinctRows")
}

timecourse_cluster_partition <- function(z, labels) {
  counts <- tabulate(labels)
  centers <- rowsum(z, labels, reorder = TRUE) / counts
  first <- match(seq_len(nrow(centers)), labels)
  # Lexicographic centroids, then the first canonical member, resolve cluster numbering.
  canonical <- do.call(order, c(unname(asplit(centers, 2L)), list(first, method = "radix")))
  cluster <- match(labels, canonical)
  centers <- centers[canonical, , drop = FALSE]
  rownames(centers) <- as.character(seq_along(canonical))
  assigned <- sqrt(rowSums((z - centers[cluster, , drop = FALSE])^2))
  list(cluster = cluster, centers = centers, size = counts[canonical], assigned = assigned,
       within = as.vector(rowsum(assigned^2, cluster)),
       total = sum(sweep(z, 2L, colMeans(z), "-")^2))
}

timecourse_cluster_diagnostics <- function(z, part, distances, epsilon) {
  alternative <- rep(Inf, nrow(z))
  other <- rep(NA_integer_, nrow(z))
  for (i in seq_len(nrow(part$centers))) {
    d <- sqrt(rowSums(sweep(z, 2L, part$centers[i, ], "-")^2))
    take <- part$cluster != i & d < alternative
    alternative[take] <- d[take]
    other[take] <- i
  }
  silhouette <- rep(NA_real_, nrow(z))
  if (!is.null(distances)) {
    by_cluster <- rowsum(as.matrix(distances), part$cluster, reorder = TRUE)
    own_at <- cbind(part$cluster, seq_len(nrow(z)))
    a <- by_cluster[own_at] / pmax(1L, part$size[part$cluster] - 1L)
    mean_distances <- by_cluster / part$size
    mean_distances[own_at] <- Inf
    b <- Reduce(pmin, asplit(mean_distances, 1L))
    silhouette <- ifelse(part$size[part$cluster] == 1L | pmax(a, b) == 0, 0, (b - a) / pmax(a, b))
  }
  margin <- alternative - part$assigned
  data.frame(ClusterID = part$cluster, AssignedDistance = part$assigned,
             AlternativeClusterID = other, AlternativeDistance = alternative,
             AssignmentMargin = margin, DistanceTie = abs(margin) <= epsilon,
             Silhouette = silhouette)
}

cluster_temporal_profiles <- function(result, cluster_spec = list(), pattern_result = NULL) {
  spec <- list(condition = NULL, method = "kmeans", algorithm = "Hartigan-Wong", k = 4L,
    nstart = 50L, iter.max = 100L, seed = 123L, selection = "significant",
    fdr_threshold = .05, minimum_amplitude = log2(1.5), confirm_log2p1 = FALSE,
    pattern_labels = character(), pattern_require_thresholds = TRUE, pattern_require_selection_pass = FALSE,
    analysis_ids = character(), candidate_k = integer(), silhouette = TRUE, record_timing = FALSE)
  fuzzy <- is.list(cluster_spec) && identical(cluster_spec$method, "fcm")
  if (fuzzy) spec <- c(spec, list(m_mode = "manual", m = 2, core_threshold = .6))
  if (!is.list(cluster_spec) || anyDuplicated(names(cluster_spec)) ||
      (length(cluster_spec) && (is.null(names(cluster_spec)) || !all(names(cluster_spec) %in% names(spec))))) {
    stop("Unknown or repeated cluster_spec field.", call. = FALSE)
  }
  spec[names(cluster_spec)] <- cluster_spec
  count <- function(x, min) is.numeric(x) && length(x) == 1L && is.finite(x) &&
    x >= min && x <= .Machine$integer.max && x == floor(x)
  point <- function(x, max = Inf) is.numeric(x) && length(x) == 1L && is.finite(x) && x >= 0 && x <= max
  choice <- function(x, allowed) is.character(x) && length(x) == 1L && x %in% allowed
  flag <- function(x) is.logical(x) && length(x) == 1L && !is.na(x)
  if (!choice(spec$method, c("kmeans", "hierarchical", "fcm")) ||
      !choice(spec$algorithm, c("Hartigan-Wong", "Lloyd", "MacQueen")) ||
      !choice(spec$selection, c("significant", "all_eligible", "patterns", "custom")) ||
      !count(spec$k, 2) || !count(spec$seed, 0) || !count(spec$nstart, 1) || !count(spec$iter.max, 1) ||
      !point(spec$fdr_threshold, 1) || !point(spec$minimum_amplitude) ||
      !all(vapply(spec[c("confirm_log2p1", "pattern_require_thresholds", "pattern_require_selection_pass",
                         "silhouette", "record_timing")], flag, logical(1))) ||
      !is.numeric(spec$candidate_k) || !all(spec$candidate_k %in% 2:8)) {
    stop("Invalid clustering parameters. Require integer k >= 2, valid RNG, selection and algorithm settings.", call. = FALSE)
  }
  if (fuzzy && (!choice(spec$m_mode, c("manual", "auto")) ||
      (spec$m_mode == "manual" && (!point(spec$m) || spec$m <= 1)) ||
      !point(spec$core_threshold, 1) || spec$core_threshold == 0))
    stop("Choose a valid fuzzifier greater than 1 or Automatic m, and a core threshold in (0, 1].", call. = FALSE)
  allowed_patterns <- c(timecourse_pattern_labels(), "LowAmplitude", "Unclassified", "Ambiguous")
  if (!is.character(spec$pattern_labels) || !all(spec$pattern_labels %in% allowed_patterns) ||
      !is.character(spec$analysis_ids) || any(timecourse_blank(spec$analysis_ids)) ||
      (spec$selection == "patterns" && (!length(spec$pattern_labels) || is.null(pattern_result)))) {
    stop("Specify valid AnalysisID values or provide a Pattern result and requested pattern labels.", call. = FALSE)
  }
  int <- c("k", "seed", "nstart", "iter.max")
  spec[int] <- lapply(spec[int], as.integer)
  spec$candidate_k <- sort(unique(as.integer(spec$candidate_k)))
  spec$pattern_labels <- allowed_patterns[allowed_patterns %in% spec$pattern_labels]
  spec$scaling <- "Row-wise Z-score (sample SD)"
  spec$distance <- "Euclidean (equal weight per observed axis point)"
  spec$near_constant_sd <- 1e-8
  spec$z_tolerance <- 1e-8
  spec$hierarchical_limit <- 2000L
  spec$silhouette_limit <- 2000L
  spec$linkage <- if (spec$method == "hierarchical") "complete" else NA_character_
  spec$rng <- if (spec$method != "hierarchical") c("Mersenne-Twister", "Inversion", "Rejection") else NULL
  clock <- function() proc.time()[["elapsed"]]
  started <- clock()
  input <- timecourse_cluster_input(result, spec$condition)
  spec$condition <- input$condition
  pattern <- if (!is.null(pattern_result)) timecourse_cluster_patterns(pattern_result, result, input)
  threshold <- spec$selection == "significant" || (spec$selection == "patterns" && spec$pattern_require_thresholds)
  if (threshold && input$scale == "log2p1" && !spec$confirm_log2p1) {
    stop("Set confirm_log2p1 = TRUE to apply an amplitude threshold to differences of log2(x+1).", call. = FALSE)
  }

  audited <- input$audit
  ids <- audited$AnalysisID
  known <- match(spec$analysis_ids, ids)
  requested <- data.frame(AnalysisID = spec$analysis_ids, DuplicateRequest = duplicated(spec$analysis_ids),
                          Found = !is.na(known), stringsAsFactors = FALSE)
  spec$analysis_ids <- sort(unique(spec$analysis_ids), method = "radix")
  validated <- clock()
  complete <- which(audited$ProfileComplete)
  raw <- input$estimates[complete, , drop = FALSE]
  scaled <- timecourse_cluster_scale(raw)
  audited$Range <- audited$NetChange <- audited$ProfileSD <- rep(NA_real_, nrow(audited))
  audited$Range[complete] <- scaled$range
  audited$NetChange[complete] <- scaled$net
  audited$ProfileSD[complete] <- scaled$deviation
  audited$Standardizable <- is.finite(audited$ProfileSD) & audited$ProfileSD > spec$near_constant_sd
  audited$Eligible <- ncol(raw) >= 3L & audited$FormallyTestable & audited$ProfileComplete & audited$Standardizable
  audited$EligibilityReason <- ifelse(!audited$ProfileComplete,
    ifelse(audited$ObservedTimepoints < ncol(raw), "missing_timepoint", "nonestimable_profile"),
    ifelse(!audited$Standardizable, "constant_near_constant_or_invalid_sd", NA_character_))
  audited$EligibilityReason[!audited$FormallyTestable] <- ifelse(
    is.na(audited$OverallReason[!audited$FormallyTestable]), "overall_time_not_testable",
    audited$OverallReason[!audited$FormallyTestable])
  if (ncol(raw) < 3L) audited$EligibilityReason[] <- "fewer_than_three_axis_points"
  audited$FDRPass <- audited$FormallyTestable & audited$OverallFDR <= spec$fdr_threshold
  audited$AmplitudePass <- audited$ProfileComplete & audited$Range >= spec$minimum_amplitude
  audited$Pattern <- if (is.null(pattern)) rep(NA_character_, length(ids)) else pattern$Pattern
  audited$PatternSelectionPass <- if (is.null(pattern)) rep(NA, length(ids)) else pattern$SelectionPass
  selected <- audited$Eligible
  if (threshold) selected <- selected & audited$FDRPass & audited$AmplitudePass
  if (spec$selection == "patterns") {
    selected <- selected & audited$Pattern %in% spec$pattern_labels
    if (spec$pattern_require_selection_pass) selected <- selected & pattern$SelectionPass
  }
  if (spec$selection == "custom") selected <- selected & ids %in% spec$analysis_ids
  audited$Selected <- selected
  audited$SelectionReason <- rep("selected", length(ids))
  if (spec$selection == "custom") audited$SelectionReason[!ids %in% spec$analysis_ids] <- "not_requested"
  if (spec$selection == "patterns") {
    audited$SelectionReason[!audited$Pattern %in% spec$pattern_labels] <- "pattern_not_requested"
    if (spec$pattern_require_selection_pass) audited$SelectionReason[!pattern$SelectionPass] <- "pattern_selection_not_met"
  }
  if (threshold) {
    audited$SelectionReason[!audited$AmplitudePass] <- "minimum_amplitude_not_met"
    audited$SelectionReason[!audited$FDRPass] <- "overall_fdr_not_met"
  }
  audited$SelectionReason[!audited$Eligible] <- audited$EligibilityReason[!audited$Eligible]
  requested$Eligible <- audited$Eligible[known]
  requested$Selected <- selected[known]
  requested$Reason <- ifelse(is.na(known), "unknown_analysis_id", audited$SelectionReason[known])

  at <- which(selected)
  scaled_at <- which(selected[complete])
  z <- scaled$centered[scaled_at, , drop = FALSE] / scaled$deviation[scaled_at]
  original <- raw[scaled_at, , drop = FALSE]
  rm(raw, scaled)
  standardized <- clock()
  n <- nrow(z)
  if (fuzzy) {
    version_e1071 <- utils::packageDescription("e1071", fields = "Version")
    spec$algorithm <- "Fuzzy C-means (FCM)"
    spec$implementation <- "e1071::cmeans"
    spec$package_version <- version_e1071
    spec$proxy_version <- utils::packageDescription("proxy", fields = "Version")
    spec$fit_method <- "cmeans"
    spec$observation_weights <- "Equal protein weights normalized to sum to 1"
    spec$reltol <- sqrt(.Machine$double.eps)
    spec$m_effective <- if (spec$m_mode == "auto") timecourse_fcm_m(n, ncol(z)) else spec$m
    if (spec$m_mode == "auto") {
      spec$m <- NULL
      spec$m_reference <- "10.1093/bioinformatics/btq534, Eq. 6"
    }
  }
  # The pairwise distances are transient and shared across hierarchy, silhouette and candidate k.
  distance_allowed <- !fuzzy && n <= spec$silhouette_limit && isTRUE(spec$silhouette)
  distance_needed <- distance_allowed || spec$method == "hierarchical"
  candidates <- sort(unique(c(spec$k, spec$candidate_k)))
  fit <- part <- diag <- distances <- NULL
  evaluations <- starts <- vector("list", length(candidates))
  failure <- NULL
  cluster_seconds <- diagnostic_seconds <- 0
  for (j in seq_along(candidates)) {
    started_fit <- clock()
    ck <- candidates[j]
    current <- spec
    current$k <- ck
    reason <- NULL
    distinct <- list(exact = NA_integer_, checked = NA_integer_)
    trial <- partition <- NULL
    if (ncol(z) < 3L) {
      reason <- "At least three study axis points are required."
    } else if (!n) {
      reason <- "No proteins meet the requested eligibility and selection criteria."
    } else if (spec$method == "hierarchical" && n > spec$hierarchical_limit) {
      reason <- "Hierarchical clustering supports at most 2000 trajectories; narrow selection or request K-means."
    } else if (ck > n) {
      reason <- "k exceeds the number of selected trajectories."
    } else {
      distinct <- timecourse_cluster_distinct(z, ck, spec$z_tolerance)
      if (!distinct$enough) reason <- "k exceeds the verified distinct or numerically separated trajectories."
    }
    if (is.null(reason)) {
      if (distance_needed && is.null(distances)) distances <- stats::dist(z)
      trial <- timecourse_cluster_fit(z, current, distances)
      reason <- trial$error
    }
    cluster_seconds <- cluster_seconds + clock() - started_fit
    started_diagnostics <- clock()
    if (is.null(reason)) partition <- if (fuzzy) timecourse_fcm_partition(z, trial$fuzzy, spec$m_effective) else
      timecourse_cluster_partition(z, trial$labels)
    if (ck == spec$k) {
      fit <- trial
      part <- partition
      failure <- reason
      if (!is.null(part)) diag <- timecourse_cluster_diagnostics(z, part,
        if (distance_allowed) distances else NULL, spec$z_tolerance)
    }
    wss <- if (is.null(partition)) NA_real_ else sum(partition$within)
    evaluations[[j]] <- data.frame(k = ck, Success = is.null(reason),
      Reason = if (is.null(reason)) NA_character_ else reason,
      ExactDistinct = distinct$exact, SeparatedVerified = distinct$checked, WSS = wss,
      BetweenSS = if (is.null(partition) || fuzzy) NA_real_ else partition$total - wss,
      Size = I(list(partition$size)), Warnings = I(list(trial$warnings)),
      Ifault = if (is.null(trial)) NA_integer_ else trial$ifault)
    if (fuzzy) {
      evaluations[[j]]$Dmin <- partition$dmin %||% NA_real_
      evaluations[[j]]$Objective <- partition$objective %||% NA_real_
      if (!is.null(trial$starts)) starts[[j]] <- cbind(k = ck, trial$starts)
    }
    diagnostic_seconds <- diagnostic_seconds + clock() - started_diagnostics
  }
  audit_finished <- clock()
  audited$Assigned <- FALSE
  membership_fields <- c("AnalysisID", "OverallTestID", "OverallP", "OverallFDR", "Range", "NetChange", "Pattern")
  membership <- cbind(audited[FALSE, membership_fields], data.frame(ClusterID = integer(),
    AssignedDistance = numeric(), AlternativeClusterID = integer(), AlternativeDistance = numeric(),
    AssignmentMargin = numeric(), DistanceTie = logical(), Silhouette = numeric()))
  cluster_summary <- data.frame()
  centroids <- NULL
  if (!is.null(part)) {
    audited$Assigned[at] <- TRUE
    membership <- cbind(audited[at, membership_fields], diag)
    rownames(membership) <- NULL
    split_at <- split(seq_len(n), factor(part$cluster, levels = seq_along(part$size)))
    cluster_summary <- data.frame(ClusterID = seq_along(part$size), Size = part$size,
      Singleton = part$size == 1L, WSS = part$within,
      MedianRange = vapply(split_at, function(i) stats::median(audited$Range[at[i]]), 0),
      MedianNetChange = vapply(split_at, function(i) stats::median(audited$NetChange[at[i]]), 0),
      MeanSilhouette = if (distance_allowed) vapply(split_at, function(i) mean(diag$Silhouette[i]), 0) else NA_real_)
    raw_centers <- if (fuzzy) crossprod(part$weights, original) / colSums(part$weights) else
      rowsum(original, part$cluster) / part$size
    centroids <- list(standardized = part$centers, model_estimated = raw_centers)
  }
  requested$Assigned <- audited$Assigned[known]
  scale_note <- if (input$scale == "log2") "log2 abundance difference" else "log2(x+1) abundance difference"
  notes <- c(if (!threshold) "Shape scaling can amplify noise in low-amplitude trajectories.",
             if (!distance_allowed) "Exact silhouette unavailable for this request or selected set size.",
             if (spec$method == "hierarchical") "Tied merge distances follow canonical AnalysisID input order.")
  version <- if (fuzzy) "1.1.0" else "1.0.0"
  identity_spec <- spec
  identity_spec$record_timing <- NULL
  pattern_id <- if (!is.null(pattern)) pattern_result$PatternRunID
  run_id <- paste0("cluster-", timecourse_cluster_hash(list(result$AnalysisRunID, pattern_id, version, identity_spec, requested$AnalysisID)))
  output <- structure(list(schemaVersion = "1.0", ClusterAlgorithmVersion = version, ClusterRunID = run_id,
    AnalysisRunID = result$AnalysisRunID, ParentSchemaVersion = result$schemaVersion,
    PatternRunID = pattern_id, pattern_specification = if (!is.null(pattern)) pattern_result$pattern_specification,
    Condition = spec$condition, axis = input$axis, analysis_scale = input$scale,
    amplitude_interpretation = scale_note, cluster_specification = spec,
    status = if (is.null(failure)) "Success" else if (is.null(fit)) "NotRun" else "Failed",
    failure = failure, diagnostics = list(warnings = fit$warnings, ifault = fit$ifault,
      iterations = fit$iterations, initialization = fit$initialization, notes = notes,
      k_evaluation = do.call(rbind, evaluations)),
    eligibility = audited, custom_requests = requested,
    population_counts = data.frame(Candidates = length(ids), FormallyTestable = sum(audited$FormallyTestable),
      ProfileComplete = length(complete), Eligible = sum(audited$Eligible), Selected = n, Assigned = nrow(membership)),
    population_ids = list(eligible = ids[audited$Eligible], selected = ids[at], assigned = ids[audited$Assigned]),
    membership = membership, standardized_profiles = z, model_estimated_profiles = original,
    observation_counts = input$observations[at, , drop = FALSE], centroids = centroids,
    clusters = cluster_summary, tree = fit$tree), class = "TemporalClusterResult")
  if (fuzzy) {
    output$diagnostics$initializations <- do.call(rbind, starts)
    output$diagnostics$k_evaluation$WSS <- output$diagnostics$k_evaluation$BetweenSS <- NULL
    output$diagnostics$notes <- c(notes, "Membership expresses relative affinity to fitted centers.",
      "Dmin is a descriptive separation diagnostic. Inspect trajectories and biological stability.")
    if (!is.null(part)) {
      u <- part$fuzzy_membership
      core <- u >= spec$core_threshold
      index <- which(core, arr.ind = TRUE)
      overlap <- rowSums(core)
      output$membership_matrix <- u
      output$membership$MaximumMembership <- u[cbind(seq_len(n), part$cluster)]
      output$membership$MembershipTie <- rowSums(u == output$membership$MaximumMembership) > 1L
      output$membership$CoreClusterCount <- overlap
      output$core_members <- data.frame(AnalysisID = rownames(u)[index[, 1L]], ClusterID = index[, 2L],
        Condition = rep(spec$condition, nrow(index)), Membership = u[index], Overlapping = overlap[index[, 1L]] > 1L)
      output$clusters$CoreMembers <- colSums(core)
      output$clusters$OverlappingCoreMembers <- colSums(core & overlap > 1L)
      output$clusters$ObjectiveContribution <- output$clusters$WSS
      output$clusters$WSS <- NULL
    }
  }
  if (spec$record_timing) output$timings <- c(validation = validated - started,
    standardization_selection = standardized - validated, clustering = cluster_seconds,
    diagnostics = diagnostic_seconds, assembly = clock() - audit_finished)
  output
}
