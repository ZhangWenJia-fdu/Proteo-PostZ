# Exact OLS from repeated rows of X. Counts are sufficient for the coefficient
# covariance; within-row sums of squares restore the original observation-level RSS.
timecourse_local_basis <- function(x) {
  dec <- svd(x)
  keep <- which(dec$d > 1e-10 * max(dec$d))
  list(left = dec$u[, keep, drop = FALSE], right = dec$v[, keep, drop = FALSE],
       inverse_d = 1 / dec$d[keep], rank = length(keep))
}

timecourse_local_fit <- function(input, targets, profile_weights, longitudinal = FALSE) {
  x <- input$design$design$matrix
  y <- input$quantity
  n <- nrow(y)
  target_weights <- targets$matrices
  q <- vapply(target_weights, nrow, integer(1))
  target_rows <- split(seq_len(sum(q)), rep(seq_along(q), q))
  singles <- which(q == 1L)
  single_rows <- unlist(target_rows[singles], use.names = FALSE)
  joints <- which(q > 1L)
  l <- rbind(do.call(rbind, unname(target_weights)), profile_weights)
  if (longitudinal) {
    visits <- input$design$observations
    subjects <- input$design$subject_support
    subject_count <- nrow(subjects)
    subject_at <- match(visits$Subject, subjects$Subject)
    cell_at <- match(visits$CellID, input$design$cells$CellID)
    nuisance <- seq_len(subject_count)
    stopifnot(all(l[, nuisance, drop = FALSE] == 0))
    l <- l[, -nuisance, drop = FALSE]
    x <- x[, -nuisance, drop = FALSE]
    informative_cell_n <- cell_component <- matrix(0L, n, nrow(input$design$cells),
      dimnames = dimnames(input$cell_n))
    longitudinal_n <- matrix(0L, n, length(q))
    condition_at <- match(subjects$Condition, input$design$conditions$Condition)
    condition_rows <- lapply(seq_along(target_rows), function(j) {
      weights <- targets$cell_weights[[j]]
      cells <- input$design$cells
      lapply(seq_len(nrow(weights)), function(k) {
        match(unique(cells$Condition[weights[k, ] != 0]), input$design$conditions$Condition)
      })
    })
    visit_n <- input$observed_mask %*% timecourse_indicator(subject_at, subjects$Subject)
  } else {
    intercept_weight <- rowSums(l[, seq_len(nrow(input$design$cells)), drop = FALSE])
  }
  m <- nrow(l)
  mean_estimate <- unscaled <- matrix(NA_real_, n, m)
  estimable <- matrix(FALSE, n, m)
  wald <- matrix(NA_real_, n, length(q))
  local_df1 <- matrix(0L, n, length(q))
  rank <- residual_df <- integer(n)
  variance <- rep(NA_real_, n)

  # Subject projection depends on exactly which observations are present.
  within_rss <- numeric(n)
  if (longitudinal) {
    xr <- x
    count <- 1L * input$observed_mask
    center <- y
  } else {
    row_key <- do.call(paste, as.data.frame(x))
    xr <- x[!duplicated(row_key), , drop = FALSE]
    samples <- split(seq_len(nrow(x)), match(row_key, unique(row_key)))
    count <- center <- matrix(0, n, nrow(xr))
    for (j in seq_along(samples)) {
      values <- y[, samples[[j]], drop = FALSE]
      observed <- !is.na(values)
      count[, j] <- rowSums(observed)
      center[, j] <- rowMeans(values, na.rm = TRUE)
      center[count[, j] == 0, j] <- 0
      delta <- values - center[, j]
      delta[!observed] <- 0
      within_rss <- within_rss + rowSums(delta^2)
    }
  }
  usable <- which(rowSums(count) > 0)
  # Identical masks, and masks with identical counts per unique design row, share a factorization.
  key <- do.call(paste, as.data.frame(count[usable, , drop = FALSE]))
  groups <- split(usable, key)
  for (i in groups) {
    count_i <- count[i[1L], ]
    keep <- count_i > 0
    root_n <- sqrt(count_i[keep])
    dx <- xr[keep, , drop = FALSE]
    means <- center[i, keep, drop = FALSE]
    subject_rank <- 0L
    if (longitudinal) {
      subject <- subject_at[keep]
      visit_count <- visit_n[i[1L], ]
      informative <- visit_count[subject] > 1L
      info <- timecourse_visit_graph(subject[informative], cell_at[keep][informative],
                                    nrow(input$design$cells), cell_at[keep])
      informative_cell_n[i, ] <- rep(info$count, each = length(i))
      cell_component[i, ] <- rep(info$component, each = length(i))
      subject_rank <- sum(visit_count > 0)
      dx <- timecourse_within_subject(dx, subject, visit_count)
      z <- timecourse_within_subject(t(means), subject, visit_count)
    } else {
      # Center by a fitted intercept before projection to avoid roundoff RSS on constant input.
      offset <- means[, 1L]
      z <- t(means - offset) * root_n
      dx <- dx * root_n
    }
    local <- timecourse_local_basis(dx)
    uz <- crossprod(local$left, z)
    rank[i] <- subject_rank + local$rank
    df <- sum(count_i) - rank[i[1L]]
    residual_df[i] <- df
    if (df > 0) {
      rss <- within_rss[i]
      if (local$rank < nrow(z)) rss <- rss + colSums((z - local$left %*% uz)^2)
      variance[i] <- rss / df
    }

    lv <- l %*% local$right
    r <- l - tcrossprod(lv, local$right)
    r[abs(r) <= 1e-9] <- 0
    supported <- rowSums(abs(r)) == 0
    loading <- if (local$rank) sweep(lv, 2L, local$inverse_d, "*") else lv
    estimates <- loading %*% uz
    if (longitudinal) {
      # Zero rows denote prohibited targets or the reference profile point.
      supported[seq_len(sum(q))] <- supported[seq_len(sum(q))] & rowSums(abs(l[seq_len(sum(q)), , drop = FALSE])) > 0
      influences <- abs(loading[seq_len(sum(q)), , drop = FALSE] %*% t(local$left)) > 1e-9
      for (j in seq_along(q)) {
        rows <- target_rows[[j]]
        if (!all(supported[rows])) next
        by_row <- vapply(seq_along(rows), function(k) {
          participants <- unique(subject[influences[rows[k], ] & informative])
          min(tabulate(condition_at[participants], nrow(input$design$conditions))[condition_rows[[j]][[k]]])
        }, integer(1))
        longitudinal_n[i, j] <- min(by_row)
      }
    } else {
      estimates <- estimates + tcrossprod(intercept_weight, offset)
    }
    estimable[i, ] <- rep(supported, each = length(i))
    mean_estimate[i, supported] <- t(estimates[supported, , drop = FALSE])
    unscaled[i, supported] <- rep(rowSums(loading[supported, , drop = FALSE]^2), each = length(i))

    valid_singles <- supported[single_rows]
    local_df1[i, singles] <- rep(as.integer(valid_singles), each = length(i))
    if (any(valid_singles)) {
      rows <- single_rows[valid_singles]
      wald[i, singles[valid_singles]] <- t(sweep(estimates[rows, , drop = FALSE]^2, 1L,
                                                  rowSums(loading[rows, , drop = FALSE]^2), "/"))
    }
    for (j in joints) {
      rows <- target_rows[[j]]
      if (all(supported[rows])) {
        local_df1[i, j] <- qr(t(loading[rows, , drop = FALSE]), tol = 1e-10)$rank
        if (local_df1[i[1L], j] != q[j]) next
        covariance <- tcrossprod(loading[rows, , drop = FALSE])
        white <- forwardsolve(t(chol(covariance)), estimates[rows, , drop = FALSE])
        wald[i, j] <- colSums(white^2)
      } else {
        local_df1[i, j] <- q[j] - qr(t(r[rows, , drop = FALSE]), tol = 1e-10)$rank
      }
    }
  }
  support <- if (longitudinal) list(informative_cell_n = informative_cell_n, component = cell_component,
    longitudinal_n = longitudinal_n, subject_visit_n = visit_n) else NULL
  list(support = support, estimate = mean_estimate, unscaled = unscaled, estimable = estimable, wald = wald,
       local_df1 = local_df1, target_rows = target_rows, rank = rank,
       residual_df = residual_df, variance = variance, factorization_n = length(groups))
}

timecourse_moderate <- function(local, eligible) {
  n <- length(eligible)
  answer <- list(posterior = rep(NA_real_, n), prior_variance = rep(NA_real_, n),
                 prior_df = rep(NA_real_, n), total_df = rep(NA_real_, n),
                 pooled_df = sum(local$residual_df[eligible]), eligible = eligible)
  if (!any(eligible) || !any(local$variance[eligible] > 0)) return(answer)
  prior <- limma::squeezeVar(local$variance[eligible], local$residual_df[eligible], robust = FALSE)
  answer$posterior[eligible] <- prior$var.post
  answer$prior_variance[eligible] <- prior$var.prior
  answer$prior_df[eligible] <- prior$df.prior
  # Use limma's capped df.total for both tails, so a 1-df joint test agrees with t^2.
  # classifyTestsF() defaults to uncapped df and a shared coefficient correlation.
  answer$total_df[eligible] <- pmin(local$residual_df[eligible] + prior$df.prior, answer$pooled_df)
  answer
}

fit_timecourse_limma <- function(input, analysis_run_id, estimands = list(), alpha = 0.05,
                                confidence_level = 0.95) {
  timecourse_fit(input, analysis_run_id, estimands, alpha, confidence_level, longitudinal = FALSE)
}

timecourse_fit <- function(input, analysis_run_id, estimands, alpha, confidence_level, longitudinal) {
  if (!is.character(analysis_run_id) || length(analysis_run_id) != 1L || timecourse_blank(analysis_run_id)) {
    stop("Supply a nonblank analysis_run_id.", call. = FALSE)
  }
  for (p in list(alpha, confidence_level)) {
    if (!is.numeric(p) || length(p) != 1L || !is.finite(p) || p <= 0 || p >= 1) {
      stop("alpha and confidence_level must be in (0, 1).", call. = FALSE)
    }
  }
  design <- input$design
  targets <- build_timecourse_targets(design, estimands, longitudinal)
  definitions <- targets$definitions
  cells <- design$cells
  x <- design$design$matrix
  ids <- rownames(input$quantity)
  n <- length(ids)
  cell_n <- nrow(cells)
  cell_weights <- matrix(0, cell_n, ncol(x))
  mapped <- match(cells$CellID, colnames(x))
  present <- which(!is.na(mapped))
  cell_weights[cbind(present, mapped[present])] <- 1
  baseline <- match(cells$Condition, cells$Condition[cells$AxisID == design$spec$baseline_axis_id])
  baseline <- which(cells$AxisID == design$spec$baseline_axis_id)[baseline]
  centered_weights <- cell_weights - cell_weights[baseline, , drop = FALSE]

  profile_weights <- if (longitudinal) centered_weights else rbind(cell_weights, centered_weights)
  local <- timecourse_local_fit(input, targets, profile_weights, longitudinal)
  prefit <- is.na(input$filter_reason) & !input$unequal_effective_run_n
  if (longitudinal) {
    min_repeated <- vapply(definitions$CellIDs, function(cells) {
      Reduce(pmin, lapply(cells, function(cell) local$support$informative_cell_n[, cell]))
    }, numeric(n))
    min_repeated <- matrix(min_repeated, nrow = n)
    supported_target <- sweep(local$support$longitudinal_n >= 3L & min_repeated >= 2L,
      2L, definitions$Availability == "EligibleForStage6", "&")
    prefit <- prefit & rowSums(supported_target) > 0L
  }
  prior <- timecourse_moderate(local, prefit & local$residual_df > 0 & is.finite(local$variance))
  variance_ok <- is.finite(prior$posterior) & prior$posterior > 0 & is.finite(prior$total_df)
  multiplier <- rep(NA_real_, n)
  multiplier[variance_ok] <- stats::qt((1 - confidence_level) / 2, prior$total_df[variance_ok], lower.tail = FALSE)
  prior_ids <- ids[prior$eligible]

  statistics <- scopes <- vector("list", nrow(definitions))
  for (j in seq_len(nrow(definitions))) {
    target <- definitions[j, , drop = FALSE]
    q <- target$BasisDF
    rows <- local$target_rows[[j]]
    observed <- input$cell_n[, target$CellIDs[[1L]], drop = FALSE]
    min_n <- do.call(pmin, unname(as.list(as.data.frame(observed))))
    available <- target$Availability == if (longitudinal) "EligibleForStage6" else "EligibleForStage2"
    reason <- rep(NA_character_, n)
    status <- rep("NotTestable", n)
    unsupported <- !available & is.na(input$filter_reason)
    status[unsupported] <- "UnsupportedTarget"
    reason[unsupported] <- target$Reason
    filtered <- !is.na(input$filter_reason) & input$filter_reason != "all_observations_missing"
    status[filtered] <- "Filtered"
    reason[!is.na(input$filter_reason)] <- input$filter_reason[!is.na(input$filter_reason)]
    reason[is.na(reason) & input$unequal_effective_run_n] <- "unequal_effective_technical_run_counts"
    reason[is.na(reason) & local$residual_df <= 0] <- "no_local_residual_degrees_of_freedom"
    reason[is.na(reason) & min_n == 0] <- "missing_protein_target_cell"
    reason[is.na(reason) & local$local_df1[, j] != q] <- "locally_nonestimable_complete_target"
    reason[is.na(reason) & min_n < 2] <- "fewer_than_two_observed_biological_units_in_target_cell"
    if (longitudinal) {
      min_informative <- min_repeated[, j]
      min_subjects <- local$support$longitudinal_n[, j]
      reason[is.na(reason) & min_informative < 2] <- "fewer_than_two_repeated_subjects_in_target_visit"
      reason[is.na(reason) & min_subjects < 3] <- "fewer_than_three_informative_subjects_per_target_condition"
    }
    eligible <- is.na(reason)
    fit_problem <- eligible & (!variance_ok | !is.finite(local$wald[, j]))
    status[fit_problem] <- "ModelFailure"
    reason[fit_problem] <- "invalid_posterior_variance_or_wald_statistic"
    tested <- eligible & !fit_problem

    effect <- se <- tstat <- fstat <- pvalue <- logp <- lower <- upper <- raw_stat <- df2 <- rep(NA_real_, n)
    df2[tested] <- prior$total_df[tested]
    unmoderated <- tested & local$variance > 0
    if (target$IsOmnibus) {
      fstat[tested] <- local$wald[tested, j] / q / prior$posterior[tested]
      logp[tested] <- stats::pf(fstat[tested], q, df2[tested], lower.tail = FALSE, log.p = TRUE)
      pvalue[tested] <- stats::pf(fstat[tested], q, df2[tested], lower.tail = FALSE)
      raw_stat[unmoderated] <- local$wald[unmoderated, j] / q / local$variance[unmoderated]
    } else {
      effect[tested] <- local$estimate[tested, rows]
      se[tested] <- sqrt(local$unscaled[tested, rows] * prior$posterior[tested])
      tstat[tested] <- effect[tested] / se[tested]
      logp[tested] <- log(2) + stats::pt(-abs(tstat[tested]), df2[tested], log.p = TRUE)
      pvalue[tested] <- 2 * stats::pt(-abs(tstat[tested]), df2[tested])
      lower[tested] <- effect[tested] - multiplier[tested] * se[tested]
      upper[tested] <- effect[tested] + multiplier[tested] * se[tested]
      raw_stat[unmoderated] <- effect[unmoderated] / sqrt(local$unscaled[unmoderated, rows] * local$variance[unmoderated])
    }
    fdr <- rep(NA_real_, n)
    fdr[tested] <- stats::p.adjust(pvalue[tested], method = "BH")
    status[tested] <- ifelse(fdr[tested] <= alpha, "Significant", "NotSig")
    statistics[[j]] <- data.frame(
      AnalysisID = ids, TargetID = target$TargetID, Effect = effect, SE = se, ModeratedT = tstat,
      ModeratedF = fstat, DF1 = q, LocalEstimableDF = local$local_df1[, j],
      ResidualDF = local$residual_df, DF2 = df2, MinCellN = min_n,
      PValue = pvalue, LogPValue = logp, FDR = fdr, CILower = lower, CIUpper = upper,
      UnmoderatedStatistic = raw_stat, Status = status, Reason = reason)
    if (longitudinal) {
      statistics[[j]]$MinRepeatedSubjectNInVisit <- min_informative
      statistics[[j]]$MinInformativeSubjectN <- min_subjects
    }
    scopes[[j]] <- data.frame(TargetID = target$TargetID, Method = "BH",
      EligibleN = sum(eligible), TestedN = sum(tested), AdjustmentN = sum(tested),
      AdjustmentAnalysisIDs = I(list(ids[tested])))
  }

  profile_cols <- sum(definitions$BasisDF) + seq_len(cell_n)
  profiles <- if (longitudinal) {
    timecourse_longitudinal_profiles(input, definitions, local, profile_cols, multiplier, prior)
  } else {
    estimate <- local$estimate[, profile_cols, drop = FALSE]
    centered <- local$estimate[, profile_cols + cell_n, drop = FALSE]
    profile_se <- sqrt(local$unscaled[, profile_cols, drop = FALSE] * prior$posterior)
    centered_se <- sqrt(local$unscaled[, profile_cols + cell_n, drop = FALSE] * prior$posterior)
    coverage <- matrix("Partial", n, cell_n)
    for (condition in design$conditions$Condition) {
      ix <- which(cells$Condition == condition)
      coverage[, ix] <- ifelse(rowSums(!is.na(estimate[, ix, drop = FALSE])) == length(ix), "Complete", "Partial")
      coverage[rowSums(!is.na(estimate[, ix, drop = FALSE])) == 0, ix] <- "None"
    }
    ax <- design$axis[match(cells$AxisID, design$axis$AxisID), ]
    overall <- definitions[definitions$Type == "overall_time", ]
    profiles <- data.frame(
      AnalysisID = rep(ids, cell_n), Condition = rep(cells$Condition, each = n),
      AxisID = rep(cells$AxisID, each = n), AxisOrder = rep(ax$AxisOrder, each = n),
      Time = rep(ax$Time, each = n), TimeUnit = rep(ax$TimeUnit, each = n), Stage = rep(ax$Stage, each = n),
      Estimate = c(estimate), BaselineCenteredEstimate = c(centered), ObservationN = c(input$cell_n),
      SE = c(profile_se), CILower = c(estimate - multiplier * profile_se),
      CIUpper = c(estimate + multiplier * profile_se), BaselineCenteredSE = c(centered_se),
      BaselineCenteredCILower = c(centered - multiplier * centered_se),
      BaselineCenteredCIUpper = c(centered + multiplier * centered_se),
      Estimable = c(local$estimable[, profile_cols, drop = FALSE]),
      BaselineCenteredEstimable = c(local$estimable[, profile_cols + cell_n, drop = FALSE]),
      Coverage = c(coverage),
      Reason = ifelse(is.na(c(estimate)), ifelse(c(input$cell_n) == 0, "no_observed_cell", "aliased_at_batch_reference"), NA_character_),
      BatchReference = design$design$batch_reference,
      Source = if (isTRUE(design$spec$batch_adjusted)) "additive_cell_mean_at_common_batch_reference" else "cell_mean",
      TestID = rep(overall$TargetID[match(cells$Condition, overall$Condition)], each = n)
    )
    # A zero baseline contrast is only defined for an estimable reference cell.
    absent_baseline <- rep(ax$IsBaseline, each = n) & !profiles$Estimable
    profiles[absent_baseline, c("BaselineCenteredEstimate", "BaselineCenteredSE",
                                "BaselineCenteredCILower", "BaselineCenteredCIUpper")] <- NA_real_
    profiles$BaselineCenteredEstimable[absent_baseline] <- FALSE
    profiles
  }

  combine <- function(parts, keep, id) {
    if (!any(keep)) return(NULL)
    out <- do.call(rbind, parts[keep])
    out[[id]] <- out$TargetID
    out
  }
  issues <- design$issues
  issues <- rbind(issues, data.frame(Code = "observed_data_missingness_limit", Severity = "information",
    Field = "quantity", Message = input$input_spec$missingness_limit,
    Action = "Review coverage by cell and the plausibility of noninformative missingness.", Keys = I(list(character()))))
  if (any(input$unequal_effective_run_n)) issues <- rbind(issues, data.frame(
    Code = "unequal_effective_technical_run_counts", Severity = "warning", Field = "TechnicalReplicate",
    Message = "Equal-weight means with unequal effective run counts can have unequal precision.",
    Action = "Review retained descriptive estimates or supply appropriately comparable upstream observations.",
    Keys = I(list(ids[input$unequal_effective_run_n]))))
  result <- structure(list(
    schemaVersion = "1.0", AnalysisRunID = analysis_run_id,
    run_specification = list(study = design$spec, estimands = estimands, alpha = alpha,
      confidence_level = confidence_level, confidence_interval = "pointwise", model = "~ 0 + cell + Batch (if adjusted)",
      trend = FALSE, robust = FALSE, limma_version = as.character(utils::packageVersion("limma")),
      R_version = as.character(getRversion()), prior_population = "prefit eligible proteins with finite variance and positive residual df"),
    input_specification = input$input_spec, sample_to_observation = design$sample_to_observation,
    analysis_metadata = input$analysis_metadata, analysis_mapping = input$analysis_mapping,
    axis = design$axis, cells = cells, observations = design$observations,
    design_matrix = x, target_definitions = definitions, target_matrices = targets$matrices,
    omnibus_statistics = combine(statistics, definitions$IsOmnibus, "TestID"),
    contrast_statistics = combine(statistics, !definitions$IsOmnibus, "ContrastID"),
    model_estimated_profiles = profiles,
    protein_diagnostics = data.frame(AnalysisID = ids, ObservedN = rowSums(input$observed_mask),
      LocalRank = local$rank, ResidualDF = local$residual_df, ResidualVariance = local$variance,
      PosteriorVariance = prior$posterior, PriorVariance = prior$prior_variance,
      PriorDF = prior$prior_df, TotalDF = prior$total_df, FilterReason = input$filter_reason,
      UnequalEffectiveRunN = input$unequal_effective_run_n),
    moderation = list(PooledResidualDF = prior$pooled_df, EligibleAnalysisIDs = prior_ids),
    multiple_testing_scope = do.call(rbind, scopes), validation_issues = issues,
    original_missing_mask = input$original_missing_mask, importer_missing_mask = input$importer_missing_mask,
    observed_mask = input$observed_mask, effective_run_n = input$effective_run_n, cell_n = input$cell_n,
    local_factorization_n = local$factorization_n
  ), class = "TimeCourseResult")
  if (longitudinal) result <- timecourse_longitudinal_result(result, input, local)
  result
}

# Returns covariance in the declared target basis, on the exact observed design.
timecourse_target_covariance <- function(result, analysis_id, target_id) {
  i <- match(analysis_id, result$protein_diagnostics$AnalysisID)
  l <- result$target_matrices[[target_id]]
  if (length(i) != 1L || is.na(i) || is.null(l)) stop("Unknown AnalysisID or target ID.", call. = FALSE)
  observed <- result$observed_mask[i, ]
  if (!any(observed)) return(NULL)
  basis <- timecourse_local_basis(result$design_matrix[observed, , drop = FALSE])
  if (identical(result$schemaVersion, "2.0") && any(rowSums(abs(l)) == 0)) return(NULL)
  lv <- l %*% basis$right
  if (any(abs(l - tcrossprod(lv, basis$right)) > 1e-9)) return(NULL)
  unscaled <- tcrossprod(sweep(lv, 2L, basis$inverse_d, "*"))
  list(unscaled = unscaled, residual = unscaled * result$protein_diagnostics$ResidualVariance[i],
       moderated = unscaled * result$protein_diagnostics$PosteriorVariance[i])
}
