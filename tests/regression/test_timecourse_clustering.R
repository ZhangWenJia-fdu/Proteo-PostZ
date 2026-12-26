# Labels and means are specified independently of the clustering algorithms.
timecourse_cluster_fixture <- function(seed = 341001L, tier = "strong", technical = FALSE) {
  strong <- rbind(Rise = c(0, .27, .63, 1.05, 1.60, 2.1),
    Fall = c(0, -.30, -.67, -1.10, -1.75, -2.2),
    Peak = c(0, .4, 1.65, 1.85, .65, .17), Valley = c(0, -.4, -1.53, -1.80, -.55, -.12))
  close <- rbind(Rise = c(0, .27, .63, 1.05, 1.60, 2.1),
    Fall = c(0, -.30, -.67, -1.10, -1.75, -2.2),
    Peak = c(0, .34, .79, 1.35, 2.1, 1.30), Valley = c(0, -.36, -.81, -1.41, -2.1, -1.20))
  times <- c(0, 1, 4, 11, 22, 36)
  means <- if (tier %in% c("moderate", "weak")) close else strong
  scale <- switch(tier, moderate = .65, weak = .40, 1)
  noise <- switch(tier, moderate = .28, weak = .40, gradient = .25, .14)
  if (tier == "three_point") {
    means <- means[, c(1, 4, 6), drop = FALSE]
    times <- times[c(1, 4, 6)]
  }
  f <- timecourse_test_fixture(c("A", "B"), times, 8L)
  m <- f$metadata
  t <- match(m$Time, times)
  m$Batch <- ifelse(m$Replicate <= c(2, 5, 3, 6, 4, 2)[t], "B2", "B1")
  truth <- rep(rownames(means), each = 18L)
  ids <- sprintf("P%03d", seq_len(length(truth) + 18L))
  prototypes <- means[truth, , drop = FALSE] * scale
  ramp <- seq(0, 1, length.out = length(times))
  gradient <- outer(seq(.36, .70, length.out = 18L), ramp)
  if (tier == "gradient") {
    blend <- seq(0, 1, length.out = length(ids))
    prototypes <- outer(blend, means["Rise", ]) + outer(1 - blend, means["Peak", ])
    truth <- rep("Gradient", length(ids))
  } else {
    prototypes <- rbind(prototypes, gradient)
    truth <- c(truth, rep("AmplitudeGradient", 18L))
  }
  set.seed(seed)
  y <- prototypes[, t, drop = FALSE] * rep(1, length(ids))
  y <- sweep(y, 2L, ifelse(m$Condition == "A", 1, -1), "*")
  y <- sweep(y, 2L, 16 + .8 * (m$Batch == "B2") + .35 * (m$Condition == "B"), "+")
  y <- y + matrix(rnorm(length(y), sd = noise), nrow = length(ids))
  dimnames(y) <- list(ids, m$SampleID)
  if (technical) {
    at <- rep(seq_len(nrow(m)), each = 2)
    m <- m[at, , drop = FALSE]
    m$ObservationID <- sprintf("Observation%03d", at)
    m$TechnicalReplicate <- rep(c("1", "2"), length.out = nrow(m))
    m$SampleID <- sprintf("Run%03d", seq_len(nrow(m)))
    y <- y[, at, drop = FALSE] + matrix(rnorm(nrow(y) * nrow(m), sd = .06), nrow(y))
    colnames(y) <- m$SampleID
    f$spec <- c(f$spec, list(aggregate_technical = TRUE, technical_confirmed = TRUE))
  }
  f$metadata <- m
  f$data <- list(quantity = y, samples = m$SampleID, meta = data.frame(AnalysisID = ids))
  list(fixture = f, truth = setNames(truth, ids), prototypes = setNames(asplit(prototypes, 1L), ids), seed = seed)
}

timecourse_cluster_ari <- function(x, y) {
  if (length(x) < 2L) return(NA_real_)
  counts <- table(x, y)
  pairs <- function(n) sum(n * (n - 1) / 2)
  both <- pairs(counts)
  first <- pairs(rowSums(counts))
  second <- pairs(colSums(counts))
  expected <- first * second / pairs(length(x))
  potential <- (first + second) / 2
  if (potential == expected) return(as.numeric(both == potential))
  (both - expected) / (potential - expected)
}

test_timecourse_clustering <- function(ctx) {
  fixture <- timecourse_cluster_fixture()
  result <- timecourse_pattern_fit(fixture$fixture, "c1-regression")
  pattern <- classify_temporal_profiles(result)
  fails <- function(expr, message) {
    error <- tryCatch({ force(expr); NULL }, error = identity)
    expect_true(inherits(error, "error") && grepl(message, conditionMessage(error), fixed = TRUE), message)
  }

  record_test("tc_c1_models_zscore_wss_and_ground_truth", {
    for (method in c("kmeans", "hierarchical")) {
      out <- cluster_temporal_profiles(result, list(method = method))
      expect_equal(out$status, "Success", method)
      ids <- out$membership$AnalysisID
      truth <- fixture$truth[ids]
      strong <- truth != "AmplitudeGradient"
      expect_true(sum(strong) == 72L, "All high-separation proteins were selected")
      ari <- timecourse_cluster_ari(truth[strong], out$membership$ClusterID[strong])
      expect_true(ari >= .90, paste(method, ari))
      raw <- out$model_estimated_profiles
      p <- result$model_estimated_profiles
      p <- p[p$Condition == "A", ]
      reference <- p$Estimate[match(as.vector(outer(rownames(raw), colnames(raw), paste)),
                                      paste(p$AnalysisID, p$AxisID))]
      expect_near(as.vector(raw), reference)
      z <- t(apply(raw, 1L, function(x) (x - mean(x)) / stats::sd(x)))
      expect_near(as.vector(out$standardized_profiles), as.vector(z))
      label <- out$membership$ClusterID
      cent <- t(vapply(sort(unique(label)), function(j) colMeans(z[label == j, , drop = FALSE]), numeric(ncol(z))))
      expect_near(as.vector(cent), as.vector(out$centroids$standardized))
      sq <- vapply(seq_len(nrow(z)), function(i) sum((z[i, ] - cent[label[i], ])^2), 0)
      expect_near(sqrt(sq), out$membership$AssignedDistance)
      expect_near(sum(sq), sum(out$clusters$WSS))
      expect_equal(tabulate(label), out$clusters$Size, "Membership counts")
      expect_true(all(abs(out$membership$Silhouette) <= 1), "Exact silhouette is bounded")
      if (method == "hierarchical") expect_true(nrow(out$tree$merge) == length(ids) - 1L, "Full hierarchy")
    }
  })
  record_test("tc_c1_batch_source_axis_and_independent_conditions", {
    f <- fixture$fixture
    m <- f$metadata
    a <- cluster_temporal_profiles(result)
    b <- cluster_temporal_profiles(result, list(condition = "B"))
    expect_equal(a$Condition, "A", "Reference condition default")
    expect_equal(b$Condition, "B", "Requested condition")
    expect_equal(a$axis$Time, c(0, 1, 4, 11, 22, 36), "Retain true time spacing")
    expect_equal(a$axis$TimeUnit, rep("h", 6), "Time units retained")
    id <- a$membership$AnalysisID[1L]
    raw_cells <- tapply(f$data$quantity[id, m$Condition == "A"], m$Time[m$Condition == "A"], mean)
    expect_true(max(abs(diff(raw_cells) - diff(a$model_estimated_profiles[id, ]))) > .1, "Adjusted fit differs from raw means")
    expect_true(max(abs(a$standardized_profiles[id, ] + b$standardized_profiles[id, ])) < .4, "Mirrored condition-specific data")
    expect_true(!identical(a$ClusterRunID, b$ClusterRunID), "Separate cluster run identities")
    three <- timecourse_cluster_fixture(341005L, "three_point")$fixture
    three$metadata$StageOrder <- match(three$metadata$Time, sort(unique(three$metadata$Time))) * 2L
    three$metadata$Stage <- c("Start", "Active", "Recovery")[three$metadata$StageOrder / 2L]
    three$spec$axis <- "stage"
    stage <- cluster_temporal_profiles(timecourse_pattern_fit(three, "ordered-stage"))
    expect_equal(stage$status, "Success", "Three stage values eligible")
    expect_equal(stage$axis$Stage, c("Start", "Active", "Recovery"), "Ordered original stages")
    expect_true(all(is.na(stage$axis$Time)), "Stage axis does not acquire physical units")
  })
  record_test("tc_c1_patterns_optional_and_explicit_selection", {
    f <- fixture$fixture
    m <- f$metadata
    at <- match(m$Time, sort(unique(m$Time)))
    offsets <- qr.resid(qr(result$design_matrix), rnorm(nrow(m), sd = .015))
    f$data$quantity[1, ] <- 15 + c(0, 1, .72, .99, .08, 0)[at] + offsets
    f$data$quantity[2, ] <- 15 + c(0, .35, 1, .85, .72, .71)[at] + offsets
    modified <- timecourse_pattern_fit(f, "nonmatching-eligible-patterns")
    p <- classify_temporal_profiles(modified)
    no_pattern <- cluster_temporal_profiles(modified)
    annotated <- cluster_temporal_profiles(modified, pattern_result = p)
    expect_equal(no_pattern$population_ids, annotated$population_ids, "Annotation does not change selection")
    expect_equal(annotated$eligibility$Pattern[1:2], c("Ambiguous", "Unclassified"), "Independent rule fixture")
    expect_true(all(annotated$eligibility$Selected[1:2]), "Default includes eligible unmatched patterns")
    filtered <- cluster_temporal_profiles(modified, list(selection = "patterns",
      pattern_labels = c("Ambiguous", "Unclassified"), k = 2L), p)
    expect_true(all(c("P001", "P002") %in% filtered$population_ids$selected), "Explicit pattern subset")
    none <- cluster_temporal_profiles(modified, list(selection = "patterns", pattern_labels = "Ambiguous",
      pattern_require_selection_pass = TRUE), p)
    expect_equal(none$population_counts$Selected, 0L, "Optional Stage 3 filter uses recorded SelectionPass")
    fails(cluster_temporal_profiles(result, pattern_result = p), "incompatible parent identity")
    fails(cluster_temporal_profiles(result, list(selection = "patterns", pattern_labels = "Peak")), "provide a Pattern")
    bad <- pattern
    bad$classification$OverallFDR[1L] <- 1
    fails(cluster_temporal_profiles(result, pattern_result = bad), "conflict with the parent")
    bad <- pattern
    bad$pattern_specification$profile <- "baseline_centered"
    fails(cluster_temporal_profiles(result, pattern_result = bad), "source parameters")
    centered <- classify_temporal_profiles(result, list(profile = "baseline_centered"))
    expect_equal(cluster_temporal_profiles(result, pattern_result = centered)$status, "Success", "Centered rule provenance")
  })
  record_test("tc_c1_near_constant_missing_and_technical_audit", {
    f <- timecourse_cluster_fixture(341006L, technical = TRUE)$fixture
    m <- f$metadata
    f$data$quantity[1, 1] <- NA_real_
    f$data$quantity[2, m$Condition == "A" & m$Time == 4] <- NA_real_
    stage <- timecourse_pattern_fit(f, "technical")
    out <- cluster_temporal_profiles(stage, list(selection = "custom", k = 2L,
      analysis_ids = c("P001", "P002", "P020", "P040", "P040", "absent")))
    expect_equal(out$population_ids$selected, c("P020", "P040"), "Custom uses eligible stable IDs")
    expect_true(!out$eligibility$Eligible[1] && !out$eligibility$Eligible[2], "Missing/unequal run counts excluded")
    expect_true(out$eligibility$UnequalEffectiveRunN[1] && !out$eligibility$ProfileComplete[2], "Specific exclusions recorded")
    expect_equal(out$custom_requests$DuplicateRequest, c(FALSE, FALSE, FALSE, FALSE, TRUE, FALSE), "Duplicate request audit")
    expect_equal(out$custom_requests$Reason[6], "unknown_analysis_id", "Unknown request audit")
    f <- fixture$fixture
    m <- f$metadata
    residual <- qr.resid(qr(result$design_matrix), rnorm(nrow(m), sd = .14))
    f$data$quantity[1, ] <- 15 + residual
    f$data$quantity[2, ] <- 15 + residual + 1e-9 * match(m$Time, sort(unique(m$Time)))
    almost <- cluster_temporal_profiles(timecourse_pattern_fit(f, "near-constant"), list(selection = "all_eligible"))
    expect_true(all(almost$eligibility$FormallyTestable[1:2]) && !any(almost$eligibility$Eligible[1:2]),
                "Constant and near constant profiles are initially estimable but cannot be scaled")
    aliased <- timecourse_engine_fixture("A", c(0, 2, 7))
    aliased$metadata$Batch <- ifelse(aliased$metadata$Time == 2, "B2", "B1")
    nonestimable <- cluster_temporal_profiles(timecourse_pattern_fit(aliased))
    expect_true(all(!nonestimable$eligibility$ProfileComplete & !nonestimable$eligibility$Eligible) &&
      nonestimable$population_counts$Selected == 0L, "Observed but aliased profiles are excluded")
  })
  record_test("tc_c1_distinct_k_empty_singleton_and_near_ties", {
    fails(cluster_temporal_profiles(result, list(k = 1)), "integer k")
    small <- list(selection = "custom", analysis_ids = c("P001", "P020"))
    empty <- cluster_temporal_profiles(result, list(selection = "custom"))
    expect_equal(empty$status, "NotRun", "Empty candidate list")
    expect_true(grepl("No proteins", empty$failure), "Empty diagnosis")
    invalid <- cluster_temporal_profiles(result, c(small, list(k = 3)))
    expect_true(grepl("exceeds", invalid$failure), "k above selected count")
    trivial <- cluster_temporal_profiles(result, c(small, list(k = 2)))
    expect_equal(trivial$diagnostics$initialization, "ExactSingletonPartition", "k=n exact optimum")
    expect_true(all(trivial$clusters$Singleton) && all(trivial$membership$Silhouette == 0), "Singleton diagnostics")
    f <- fixture$fixture
    f$data$quantity[2, ] <- f$data$quantity[1, ] + 2
    f$data$quantity[3, ] <- f$data$quantity[1, ] + 2 + seq_len(ncol(f$data$quantity))*1e-14
    repeated <- timecourse_pattern_fit(f, "near-identical")
    bad <- cluster_temporal_profiles(repeated, list(selection = "custom", analysis_ids = c("P001", "P002", "P003"), k = 2))
    expect_true(grepl("distinct", bad$failure), "Numerically indistinct normalized rows")
    f <- timecourse_engine_fixture("A", c(0, 2))
    short <- cluster_temporal_profiles(timecourse_pattern_fit(f))
    expect_true(grepl("three", short$failure), "Too few axis points")
    z <- rbind(c(-1, 1), c(1, -1), c(0, 0))
    d <- timecourse_cluster_diagnostics(z,
      list(cluster = c(1, 2, 1), size = c(2, 1), centers = z[1:2, ], assigned = c(0, 0, sqrt(2))), NULL, 1e-8)
    expect_true(d$DistanceTie[3] && d$AssignmentMargin[3] == 0, "Center ties are explicit")
  })
  record_test("tc_c1_reordering_rng_invariance_and_k_evaluation", {
    original <- serialize(result, NULL)
    p_before <- serialize(pattern, NULL)
    saved_rng <- RNGkind()
    saved_seed <- .Random.seed
    set.seed(1203L, "L'Ecuyer-CMRG", "Inversion", "Rejection")
    on.exit({ do.call(RNGkind, as.list(saved_rng)); assign(".Random.seed", saved_seed, .GlobalEnv) }, add = TRUE)
    before <- .Random.seed
    kind <- RNGkind()
    cfg <- list(selection = "all_eligible", k = 4L, candidate_k = c(2, 4, 5))
    out <- cluster_temporal_profiles(result, cfg, pattern)
    expect_true(identical(before, .Random.seed) && identical(kind, RNGkind()), "Cluster RNG is isolated")
    reordered <- result
    for (field in c("analysis_metadata", "axis", "cells", "target_definitions", "model_estimated_profiles",
                    "omnibus_statistics", "protein_diagnostics")) {
      table <- reordered[[field]]
      reordered[[field]] <- table[sample.int(nrow(table)), , drop = FALSE]
    }
    expect_true(identical(out, cluster_temporal_profiles(reordered, cfg, pattern)), "Stable reorder and annotations")
    expect_true(identical(original, serialize(result, NULL)) && identical(p_before, serialize(pattern, NULL)),
                "Parent objects, scopes and P/FDR unchanged")
    expect_equal(out$diagnostics$k_evaluation$k, c(2L, 4L, 5L), "Candidate k audit")
    expect_equal(length(unique(out$membership$ClusterID)), 4L, "Candidate evaluation does not change final k")
    shifted <- fixture$fixture
    shifted$data$quantity <- shifted$data$quantity * seq(1, 2, length.out = nrow(shifted$data$quantity)) + 20
    a <- cluster_temporal_profiles(result, list(selection = "all_eligible"))
    b <- cluster_temporal_profiles(timecourse_pattern_fit(shifted, "translated"), list(selection = "all_eligible"))
    expect_near(as.vector(a$standardized_profiles), as.vector(b$standardized_profiles))
    expect_true(timecourse_cluster_ari(a$membership$ClusterID, b$membership$ClusterID) >= .99, "Positive scaling and translation")
  })
  record_test("tc_c1_invalid_keys_and_quantified_diagnostics", {
    bad <- result
    bad$model_estimated_profiles$AnalysisRunID <- "elsewhere"
    fails(cluster_temporal_profiles(bad), "conflicting AnalysisRunID")
    bad <- result
    bad$model_estimated_profiles$AxisID[1L] <- bad$model_estimated_profiles$AxisID[nrow(bad$analysis_metadata) + 1L]
    fails(cluster_temporal_profiles(bad), "duplicate or missing keys")
    bad <- result
    bad$model_estimated_profiles$Time[1L] <- 999
    fails(cluster_temporal_profiles(bad), "axis metadata")
    bad <- result
    bad$omnibus_statistics$TestID[1L] <- "missingTest"
    fails(cluster_temporal_profiles(bad), "unknown or missing keys")
    reference <- cluster_temporal_profiles(result, list(method = "hierarchical", selection = "all_eligible"))
    i <- 2L
    m <- reference$membership
    z <- reference$standardized_profiles
    x <- sqrt(rowSums(sweep(z, 2L, z[i, ], "-")^2))
    a <- mean(x[m$ClusterID == m$ClusterID[i] & seq_along(x) != i])
    b <- min(tapply(x, m$ClusterID, mean)[-m$ClusterID[i]])
    expect_near(m$Silhouette[i], (b - a) / max(a, b))
    ctr <- reference$centroids$standardized
    d <- sqrt(rowSums(sweep(ctr, 2L, z[i, ], "-")^2))
    alt <- min(d[-m$ClusterID[i]])
    expect_near(m$AlternativeDistance[i], alt)
    expect_near(m$AssignmentMargin[i], alt - d[m$ClusterID[i]])
  })
}
