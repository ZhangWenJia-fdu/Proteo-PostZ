# Internal validation entry point. The production Shiny gate stays closed.
fit_timecourse_longitudinal <- function(input, analysis_run_id, estimands = list(),
                                        alpha = 0.05, confidence_level = 0.95) {
  timecourse_fit(input, analysis_run_id, estimands, alpha, confidence_level, longitudinal = TRUE)
}

timecourse_uses_within_subject_change <- function(result) {
  identical(result$schemaVersion, "2.0") &&
    identical(result$run_specification$study$design, "repeated") &&
    identical(result$run_specification$model_type, "subject_fixed_effects") &&
    identical(result$run_specification$profile_representation, "baseline_centered_change")
}

# Remove Subject intercepts using the observed visits. Anchor each block first
# to avoid cancellation when Subject levels are large relative to the changes.
timecourse_within_subject <- function(values, subject, visit_count) {
  ids <- unique(subject)
  at <- match(subject, ids)
  shifted <- values - values[match(ids, subject)[at], , drop = FALSE]
  averages <- rowsum(shifted, at, reorder = FALSE) / visit_count[ids]
  shifted - averages[at, , drop = FALSE]
}

# Components are named by the smallest cell index. An unobserved cell has ID 0.
timecourse_visit_graph <- function(subject, cell, cell_n, observed_cells) {
  component <- seq_len(cell_n)
  for (visits in split(cell, subject)) {
    joined <- unique(component[visits])
    if (length(joined) > 1L) component[component %in% joined] <- min(joined)
  }
  component[!seq_len(cell_n) %in% observed_cells] <- 0L
  list(count = tabulate(cell, cell_n), component = component)
}

timecourse_longitudinal_profiles <- function(input, definitions, local, columns, multiplier, prior) {
  design <- input$design
  cells <- design$cells
  ids <- rownames(input$quantity)
  n <- length(ids)
  axis <- design$axis[match(cells$AxisID, design$axis$AxisID), , drop = FALSE]
  baseline <- axis$IsBaseline
  estimate <- local$estimate[, columns, drop = FALSE]
  estimable <- local$estimable[, columns, drop = FALSE]
  coverage <- matrix("None", n, nrow(cells))
  for (condition in design$conditions$Condition) {
    ix <- which(cells$Condition == condition)
    baseline_at <- ix[baseline[ix]]
    reference_observed <- input$cell_n[, baseline_at] > 0
    estimate[!reference_observed, ix] <- NA_real_
    estimable[!reference_observed, ix] <- FALSE
    count <- rowSums(estimable[, ix, drop = FALSE])
    coverage[, ix] <- ifelse(count == length(ix), "Complete", ifelse(count > 0L, "Partial", "None"))
  }
  se <- sqrt(local$unscaled[, columns, drop = FALSE] * prior$posterior)
  se[!estimable] <- NA_real_
  se[, baseline] <- NA_real_
  reasons <- matrix(NA_character_, n, nrow(cells))
  reasons[!estimable] <- "nonestimable_baseline_relative_change"
  reasons[input$cell_n == 0] <- "missing_protein_target_visit"
  for (condition in design$conditions$Condition) {
    ix <- which(cells$Condition == condition)
    reasons[input$cell_n[, ix[baseline[ix]]] == 0, ix] <- "missing_protein_baseline_visit"
  }
  overall <- definitions[definitions$Type == "overall_time", ]
  data.frame(AnalysisID = rep(ids, nrow(cells)), Condition = rep(cells$Condition, each = n),
    AxisID = rep(cells$AxisID, each = n), AxisOrder = rep(axis$AxisOrder, each = n),
    Time = rep(axis$Time, each = n), TimeUnit = rep(axis$TimeUnit, each = n), Stage = rep(axis$Stage, each = n),
    BaselineCenteredEstimate = c(estimate), BaselineCenteredSE = c(se),
    BaselineCenteredCILower = c(estimate - multiplier * se),
    BaselineCenteredCIUpper = c(estimate + multiplier * se),
    BaselineCenteredEstimable = c(estimable), IsBaseline = rep(baseline, each = n),
    ObservationN = c(input$cell_n), SubjectN = c(input$cell_n),
    RepeatedSubjectN = c(local$support$informative_cell_n), VisitComponent = c(local$support$component),
    Coverage = c(coverage), Reason = c(reasons), Source = "subject_fixed_effect_baseline_change",
    TestID = rep(overall$TargetID[match(cells$Condition, overall$Condition)], each = n))
}

timecourse_longitudinal_result <- function(result, input, local) {
  visits <- local$support$subject_visit_n
  result$schemaVersion <- "2.0"
  result$experimental <- TRUE
  result$run_specification$experimental <- TRUE
  result$run_specification$formal_support <- "FAIL / DEFERRED - experimental internal validation only; disabled in production GUI"
  result$run_specification$model <- "~ 0 + Subject + condition-specific Time/Stage deviations + Batch (if adjusted)"
  result$run_specification$model_type <- "subject_fixed_effects"
  result$run_specification$profile_representation <- "baseline_centered_change"
  result$run_specification$inference_method <- "equal-weight local OLS; limma empirical Bayes; BH per target"
  result$run_specification$prior_population <- "proteins with comparable effective technical run counts, eligible longitudinal replication, finite variance and positive local residual df"
  result$run_specification$limitations <- c(
    absolute_condition = "Condition intercepts are absorbed by the fixed Subject intercepts.",
    residual = "Formal inference assumes independent homoscedastic residuals conditional on Subject and model terms.",
    subject_response = "Subject-specific responses and serial correlation can invalidate standard errors.",
    missingness = "Informative dropout and abundance-related missingness can bias estimates.",
    precision = "Equal weighting requires comparable precision. Unequal effective run counts are excluded.")
  result$subject_support <- input$design$subject_support
  dimnames(visits) <- list(rownames(input$quantity), result$subject_support$Subject)
  result$subject_visit_n <- visits
  result$observation_quantity <- input$quantity
  result$protein_diagnostics$SubjectN <- rowSums(visits > 0L)
  result$protein_diagnostics$RepeatedSubjectN <- rowSums(visits > 1L)
  result$protein_diagnostics$SingletonSubjectN <- rowSums(visits == 1L)
  components <- local$support$component
  time_rank <- rowSums(components != 0L)
  for (j in seq_len(ncol(components))) time_rank <- time_rank - (components[, j] == j)
  result$protein_diagnostics$LocalBatchRankIncrement <- local$rank - rowSums(visits > 0L) - time_rank
  profile <- result$model_estimated_profiles
  status <- rep("Reference", nrow(profile))
  reason <- profile$Reason
  status[profile$IsBaseline & !profile$BaselineCenteredEstimable] <- "NotTestable"
  target <- subset(result$target_definitions, Type == "baseline_contrast")
  for (j in seq_len(nrow(target))) {
    i <- which(profile$Condition == target$Condition[j] & profile$AxisID == target$AxisID[j])
    stats <- result$contrast_statistics[result$contrast_statistics$ContrastID == target$TargetID[j], ]
    stats <- stats[match(profile$AnalysisID[i], stats$AnalysisID), ]
    status[i] <- stats$Status
    reason[i] <- ifelse(is.na(reason[i]), stats$Reason, reason[i])
  }
  profile$InferenceStatus <- status
  profile$Reason <- reason
  profile[!status %in% c("Significant", "NotSig"),
    c("BaselineCenteredSE", "BaselineCenteredCILower", "BaselineCenteredCIUpper")] <- NA_real_
  result$model_estimated_profiles <- profile
  result
}

