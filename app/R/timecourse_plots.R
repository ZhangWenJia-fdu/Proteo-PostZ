tc_plot_empty <- function(message) {
  ggplot2::ggplot() + ggplot2::annotate("text", x = 0, y = 0, label = message) + ggplot2::theme_void()
}

tc_axis_data <- function(rows, axis) {
  at <- match(rows$AxisID, axis$AxisID)
  rows$X <- if (all(is.na(axis$Time))) axis$AxisOrder[at] else axis$Time[at]
  rows
}

tc_axis_scale <- function(axis) {
  if (all(is.na(axis$Time))) {
    ggplot2::scale_x_continuous("Ordered stage", breaks = axis$AxisOrder, labels = axis$Stage)
  } else {
    ggplot2::scale_x_continuous(paste0("Time (", axis$TimeUnit[1L], ")"), breaks = axis$Time)
  }
}

tc_abundance_label <- function(scale) if (scale == "log2p1") "log2(x+1) abundance" else "log2 abundance"

tc_segments <- function(rows, value, keys) {
  rows <- rows[order(rows$AxisOrder), , drop = FALSE]
  group <- do.call(interaction, c(unname(as.list(rows[keys])), list(drop = TRUE)))
  gap <- ave(seq_len(nrow(rows)), group, FUN = function(i) cumsum(!is.finite(rows[[value]][i])))
  rows$Segment <- interaction(group, gap, drop = TRUE)
  rows[is.finite(rows[[value]]), , drop = FALSE]
}

tc_profile_data <- function(result, id, observed = NULL, centered = FALSE) {
  centered <- centered || timecourse_uses_within_subject_change(result)
  tab <- result$model_estimated_profiles
  rows <- tab[tab$AnalysisID == id, , drop = FALSE]
  fields <- if (centered) c("BaselineCenteredEstimate", "BaselineCenteredCILower", "BaselineCenteredCIUpper") else
    c("Estimate", "CILower", "CIUpper")
  rows[c("Y", "Lower", "Upper")] <- rows[fields]
  rows <- tc_axis_data(rows, result$axis)
  if (!is.null(observed) && !centered && id %in% rownames(observed)) {
    obs <- result$observations
    obs$Y <- observed[id, match(obs$ObservationID, colnames(observed))]
    obs <- tc_axis_data(obs[is.finite(obs$Y), , drop = FALSE], result$axis)
  } else obs <- NULL
  list(means = rows, observations = obs)
}

tc_profile_plot <- function(result, id, observed = NULL, centered = FALSE) {
  if (length(id) != 1L) return(tc_plot_empty("Choose an AnalysisID."))
  longitudinal <- timecourse_uses_within_subject_change(result)
  centered <- centered || longitudinal
  data <- tc_profile_data(result, id, observed, centered)
  rows <- tc_segments(data$means, "Y", "Condition")
  if (!nrow(rows)) return(tc_plot_empty("No estimable time points for this protein."))
  intervals <- rows[is.finite(rows$Lower) & is.finite(rows$Upper), , drop = FALSE]
  lines <- rows[duplicated(rows$Segment) | duplicated(rows$Segment, fromLast = TRUE), , drop = FALSE]
  adjusted <- isTRUE(result$run_specification$study$batch_adjusted)
  model <- if (longitudinal) "Subject-adjusted change from baseline" else if (centered) "Model difference from baseline" else
    if (adjusted) "Model mean at common batch reference" else "Model mean"
  p <- ggplot2::ggplot(rows, ggplot2::aes(X, Y, color = Condition))
  if (!is.null(data$observations) && nrow(data$observations)) p <- p + ggplot2::geom_point(data = data$observations,
    ggplot2::aes(shape = "Observed biological unit"), alpha = .5, size = 1.6)
  p + ggplot2::geom_line(data = lines, ggplot2::aes(group = Segment), linewidth = .5) +
    ggplot2::geom_errorbar(data = intervals, ggplot2::aes(ymin = Lower, ymax = Upper), width = 0) +
    ggplot2::geom_point(ggplot2::aes(shape = .env$model), size = 2) +
    tc_axis_scale(result$axis) + theme_sci() +
    ggplot2::labs(title = id, shape = NULL,
      y = if (longitudinal) paste("Model-estimated change in", tc_abundance_label(result$input_specification$analysis_scale)) else
        paste(if (centered) "Baseline-centered" else "", tc_abundance_label(result$input_specification$analysis_scale)),
      subtitle = paste0(round(100 * result$run_specification$confidence_level, 2), "% pointwise confidence intervals"),
      caption = if (!is.null(data$observations) && adjusted)
        "Observed biological units are unadjusted values on the analysis scale; model means use a common batch reference.")
}

tc_subject_plot <- function(result, id, coverage = FALSE) {
  if (!timecourse_uses_within_subject_change(result)) stop("A longitudinal result is required.", call. = FALSE)
  if (length(id) != 1L || !id %in% rownames(result$observation_quantity))
    return(tc_plot_empty("Choose an AnalysisID."))
  tab <- result$observations
  tab$Y <- c(result$observation_quantity[id, match(tab$ObservationID, colnames(result$observation_quantity))])
  # Build the full common axis so an absent visit breaks the Subject line.
  grid <- merge(result$subject_support[, c("Subject", "Condition")], result$axis[, c("AxisID", "AxisOrder")])
  grid <- merge(grid, tab[, c("Subject", "Condition", "AxisID", "ObservationID", "Y")],
                by = c("Subject", "Condition", "AxisID"), all.x = TRUE, sort = FALSE)
  grid <- tc_axis_data(grid, result$axis)
  if (coverage) {
    grid$Visit <- ifelse(is.na(grid$ObservationID), "No study observation",
      ifelse(is.na(grid$Y), "Protein missing", "Observed"))
    return(ggplot2::ggplot(grid, ggplot2::aes(X, Subject, color = Visit)) +
      ggplot2::geom_point(size = 2) + ggplot2::facet_wrap(~Condition, scales = "free_y") +
      tc_axis_scale(result$axis) + theme_sci() + ggplot2::labs(title = id, y = "Subject"))
  }
  rows <- tc_segments(grid, "Y", "Subject")
  if (!nrow(rows)) return(tc_plot_empty("No finite Subject observations for this protein."))
  lines <- rows[duplicated(rows$Segment) | duplicated(rows$Segment, fromLast = TRUE), , drop = FALSE]
  ggplot2::ggplot(rows, ggplot2::aes(X, Y, color = Condition)) +
    ggplot2::geom_line(data = lines, ggplot2::aes(group = Segment), alpha = .45) +
    ggplot2::geom_point(size = 1.3) + tc_axis_scale(result$axis) + theme_sci() +
    ggplot2::labs(title = id, y = tc_abundance_label(result$input_specification$analysis_scale),
                  caption = "Unadjusted Subject observations on the analysis scale.")
}

tc_fdr_score <- function(x) -log10(pmax(x, .Machine$double.xmin))

tc_stat_plot <- function(result, type, key = NULL) {
  if (type == "Coverage") {
    d <- tc_axis_data(result$cells, result$axis)
    return(ggplot2::ggplot(d, ggplot2::aes(X, ObservationN, color = Condition)) + ggplot2::geom_point() +
      tc_axis_scale(result$axis) + theme_sci() + ggplot2::labs(y = "Biological observations"))
  }
  if (type == "Residual diagnostics") {
    d <- result$protein_diagnostics
    d <- d[is.finite(d$ResidualVariance), , drop = FALSE]
    if (!nrow(d)) return(tc_plot_empty("No finite residual variances."))
    return(ggplot2::ggplot(d, ggplot2::aes(ObservedN, ResidualVariance)) +
      ggplot2::geom_point(alpha = .3) + theme_sci() +
      ggplot2::labs(x = "Observed biological units", y = "Residual variance",
                    caption = "Descriptive diagnostic. Variance assumptions require independent evaluation."))
  }
  if (type == "Contrast volcano") {
    d <- result$contrast_statistics
    d <- d[d$ContrastID %in% key & is.finite(d$Effect) & is.finite(d$FDR), , drop = FALSE]
    if (!nrow(d)) return(tc_plot_empty("No estimable results for this contrast."))
    d$Score <- tc_fdr_score(d$FDR)
    return(ggplot2::ggplot(d, ggplot2::aes(Effect, Score, color = Status)) +
      ggplot2::geom_point(alpha = .45) + theme_sci() +
      ggplot2::labs(title = key, x = result$input_specification$effect_interpretation, y = "-log10(FDR)"))
  }
  d <- tc_model_population(result, key)
  d <- d[is.finite(d$OverallFDR) & is.finite(d$Range), , drop = FALSE]
  if (!nrow(d)) return(tc_plot_empty("No formally testable, complete profiles."))
  d$Score <- tc_fdr_score(d$OverallFDR)
  ggplot2::ggplot(d, ggplot2::aes(Range, Score)) + ggplot2::geom_point(alpha = .45) + theme_sci() +
    ggplot2::labs(x = paste("Model profile amplitude on", result$input_specification$analysis_scale, "scale"),
      y = "-log10(overall FDR)", title = key)
}

tc_model_population <- function(result, condition) {
  source <- timecourse_cluster_input(result, condition)
  rows <- source$audit
  rows$Range <- rep(NA_real_, nrow(rows))
  complete <- rows$ProfileComplete
  rows$Range[complete] <- timecourse_cluster_scale(source$estimates[complete, , drop = FALSE])$range
  rows
}

tc_preview_ids <- function(ids, limit) {
  ids <- sort(unique(ids), method = "radix")
  if (length(ids) <= limit) ids else ids[unique(round(seq(1, length(ids), length.out = limit)))]
}

tc_heatmap <- function(rows, axis, label, caption) {
  rows$Visit <- factor(rows$AxisID, levels = axis$AxisID,
    labels = if (all(is.na(axis$Time))) axis$Stage else format(axis$Time, trim = TRUE))
  ggplot2::ggplot(rows, ggplot2::aes(Visit, AnalysisID, fill = Y)) + ggplot2::geom_tile() +
    ggplot2::facet_wrap(~Condition, scales = "free_y") + ggplot2::scale_fill_viridis_c(name = label, na.value = "grey85") +
    theme_sci() + ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank()) +
    ggplot2::labs(x = if (all(is.na(axis$Time))) "Ordered stage" else paste0("Time (", axis$TimeUnit[1L], ")"),
                  y = "AnalysisID", caption = caption)
}

tc_pattern_limit <- 100L

tc_pattern_plot <- function(pattern, type, labels, condition, limit = tc_pattern_limit) {
  if (type == "Counts") {
    counts <- pattern$counts
    counts <- counts[counts$Pattern %in% labels & counts$Condition %in% condition, , drop = FALSE]
    if (!nrow(counts)) return(tc_plot_empty("No proteins match the displayed pattern and condition."))
    return(ggplot2::ggplot(counts, ggplot2::aes(Pattern, Freq, fill = SelectionPass)) +
    ggplot2::geom_col() + ggplot2::facet_wrap(~Condition) + ggplot2::coord_flip() + theme_sci() +
    ggplot2::scale_fill_manual(values = c("FALSE" = "#F8766D", "TRUE" = "#00BFC4")) +
    ggplot2::labs(y = "Proteins", fill = "Selection passed"))
  }
  classes <- pattern$classification
  classes <- classes[classes$Pattern %in% labels & classes$Condition %in% condition, , drop = FALSE]
  ids <- tc_preview_ids(classes$AnalysisID, limit)
  if (!length(ids)) return(tc_plot_empty("No proteins match the displayed pattern and condition."))
  rows <- pattern$profiles
  cases <- classes[classes$AnalysisID %in% ids, c("AnalysisID", "Condition")]
  rows <- merge(rows[rows$AnalysisID %in% ids, , drop = FALSE], cases, by = c("AnalysisID", "Condition"))
  centered <- pattern$pattern_specification$profile == "baseline_centered"
  rows$Y <- if (centered) rows$BaselineCenteredEstimate else rows$Estimate
  label <- paste(if (identical(pattern$ParentSchemaVersion, "2.0")) "Model-estimated change in" else
    if (centered) "Baseline-centered" else "Model-estimated", tc_abundance_label(pattern$analysis_scale))
  caption <- sprintf("Showing %d of %d matching proteins. Missing values are shown in grey in heatmaps.",
                     length(ids), length(unique(classes$AnalysisID)))
  if (type == "Heatmap") return(tc_heatmap(rows, pattern$axis, label, caption))
  rows <- tc_segments(tc_axis_data(rows, pattern$axis), "Y", c("AnalysisID", "Condition"))
  if (!nrow(rows)) return(tc_plot_empty("The selected profiles have no estimable values."))
  lines <- rows[duplicated(rows$Segment) | duplicated(rows$Segment, fromLast = TRUE), , drop = FALSE]
  ggplot2::ggplot(rows, ggplot2::aes(X, Y, color = Condition)) +
    ggplot2::geom_line(data = lines, ggplot2::aes(group = Segment), alpha = .4) + ggplot2::geom_point(size = .7, alpha = .45) +
    tc_axis_scale(pattern$axis) + theme_sci() + ggplot2::labs(y = label, caption = caption)
}

tc_matrix_rows <- function(matrix, condition) {
  data.frame(AnalysisID = rep(rownames(matrix), times = ncol(matrix)),
    AxisID = rep(colnames(matrix), each = nrow(matrix)), Condition = rep(condition, length(matrix)), Y = c(matrix))
}

tc_cluster_plot_choices <- function(run) {
  d <- run$diagnostics$k_evaluation
  ok <- identical(run$status, "Success")
  if (identical(run$cluster_specification$method, "fcm"))
    return(c(if (ok) c("Membership profiles", "Cluster centroids", "Heatmap", "Membership heatmap", "Core members", "Sizes"),
      if (any(is.finite(d$Dmin) & d$Success)) "Dmin"))
  c(if (ok) c("Profiles", "Heatmap", "Sizes", "Amplitude"),
    if (any(is.finite(d$WSS))) "Candidate k",
    if (ok && !is.null(run$tree) && length(run$tree$labels) <= 100L) "Dendrogram")
}

tc_cluster_plot <- function(cluster, type, member = NULL, standardized = TRUE, limit = 100L) {
  if (type == "Dmin") {
    d <- cluster$diagnostics$k_evaluation
    d <- d[d$Success, , drop = FALSE]
    if (!nrow(d)) return(tc_plot_empty("No successful FCM fits. See cluster diagnostics."))
    return(ggplot2::ggplot(d, ggplot2::aes(k, Dmin)) + ggplot2::geom_point() +
      ggplot2::scale_x_continuous(breaks = d$k) + theme_sci() +
      ggplot2::labs(x = "Cluster number k", y = "Minimum Euclidean centroid distance", title = "Dmin",
        caption = "Descriptive separation in row-wise Z-score space."))
  }
  if (type == "Candidate k") {
    d <- cluster$diagnostics$k_evaluation
    d <- d[is.finite(d$WSS), , drop = FALSE]
    if (!nrow(d)) return(tc_plot_empty("No successful candidate partitions. See cluster diagnostics."))
    return(ggplot2::ggplot(d, ggplot2::aes(k, WSS)) + ggplot2::geom_point() + theme_sci() +
      ggplot2::labs(y = "Within-cluster sum of squares", title = "Descriptive candidate k diagnostics"))
  }
  if (cluster$status != "Success") return(tc_plot_empty("Clustering produced no membership. See diagnostics."))
  if (type == "Core members") return(ggplot2::ggplot(cluster$clusters, ggplot2::aes(factor(ClusterID), CoreMembers)) +
    ggplot2::geom_col(fill = "#155F83") + ggplot2::geom_col(ggplot2::aes(y = OverlappingCoreMembers), fill = "#E79A3B") +
    theme_sci() + ggplot2::labs(x = "Cluster", y = "Core proteins",
      subtitle = paste("Membership ≥", cluster$cluster_specification$core_threshold),
      caption = "Orange marks proteins meeting the threshold in multiple clusters."))
  fuzzy <- !is.null(cluster$membership_matrix)
  centers <- cluster$centroids[[if (standardized) "standardized" else "model_estimated"]]
  if (fuzzy && type == "Cluster centroids") {
    rows <- tc_axis_data(tc_matrix_rows(centers, cluster$Condition), cluster$axis)
    return(ggplot2::ggplot(rows, ggplot2::aes(X, Y, group = AnalysisID, colour = AnalysisID)) +
      ggplot2::geom_line() + ggplot2::geom_point() + tc_axis_scale(cluster$axis) + theme_sci() +
      ggplot2::labs(y = if (standardized) "Row-wise Z-score" else tc_abundance_label(cluster$analysis_scale),
        colour = "Cluster", title = paste("Fuzzy centroids", cluster$Condition, sep = " · ")))
  }
  if (fuzzy && type == "Membership heatmap") {
    u <- cluster$membership_matrix
    shown <- tc_preview_ids(rownames(u), limit)
    a <- cluster$membership[match(shown, cluster$membership$AnalysisID), ]
    ids <- a$AnalysisID[order(a$ClusterID, -a$MaximumMembership, a$AnalysisID, method = "radix")]
    rows <- tc_matrix_rows(u[shown, , drop = FALSE], cluster$Condition)
    rows$AxisID <- factor(rows$AxisID, levels = colnames(u))
    rows$AnalysisID <- factor(rows$AnalysisID, levels = rev(ids))
    return(ggplot2::ggplot(rows, ggplot2::aes(AxisID, AnalysisID, fill = Y)) + ggplot2::geom_tile() +
      ggplot2::scale_fill_viridis_c(limits = c(0, 1), name = "Membership") + theme_sci() +
      ggplot2::theme(axis.text.y = ggplot2::element_blank(), axis.ticks.y = ggplot2::element_blank()) +
      ggplot2::labs(x = "Cluster", y = "Proteins", caption = sprintf(
        "Showing %d of %d proteins, ordered by assigned cluster and decreasing maximum membership.", length(shown), nrow(u))))
  }
  if (type == "Sizes") return(ggplot2::ggplot(cluster$clusters, ggplot2::aes(factor(ClusterID), Size)) +
    ggplot2::geom_col() + theme_sci() + ggplot2::labs(x = "Cluster", y = "Proteins"))
  if (type == "Amplitude") return(ggplot2::ggplot(cluster$membership, ggplot2::aes(factor(ClusterID), Range)) +
    ggplot2::geom_boxplot() + theme_sci() + ggplot2::labs(x = "Cluster", y = paste("Model profile amplitude", cluster$analysis_scale)))
  if (type == "Dendrogram") {
    tree <- cluster$tree
    if (is.null(tree) || length(tree$labels) > 100L) return(tc_plot_empty("Dendrogram preview requires a hierarchy with at most 100 leaves."))
    return(function() graphics::plot(tree, main = "Complete linkage", sub = "Leaves are AnalysisIDs", xlab = "",
                                      cex = .55, hang = -1))
  }
  ids <- cluster$membership$AnalysisID[as.character(cluster$membership$ClusterID) %in% member]
  if (fuzzy && type == "Membership profiles" && length(member) == 1L)
    ids <- union(ids, cluster$core_members$AnalysisID[as.character(cluster$core_members$ClusterID) == member])
  shown <- tc_preview_ids(ids, limit)
  if (!length(shown)) return(tc_plot_empty("Choose a cluster."))
  mx <- if (standardized) cluster$standardized_profiles else cluster$model_estimated_profiles
  rows <- tc_matrix_rows(mx[shown, , drop = FALSE], cluster$Condition)
  label <- if (standardized) "Row-wise Z-score" else if (identical(cluster$ParentSchemaVersion, "2.0"))
    paste("Model-estimated change in", tc_abundance_label(cluster$analysis_scale)) else tc_abundance_label(cluster$analysis_scale)
  caption <- paste0("Showing ", length(shown), " of ", length(ids), " members. ",
    if (standardized) "\nSimilar shapes may have different amplitudes.")
  if (type == "Heatmap") return(tc_heatmap(rows, cluster$axis, label, caption))
  center <- tc_axis_data(tc_matrix_rows(centers[member, , drop = FALSE], cluster$Condition), cluster$axis)
  if (fuzzy && type == "Membership profiles") {
    rows$Membership <- cluster$membership_matrix[rows$AnalysisID, member]
    return(ggplot2::ggplot(tc_axis_data(rows, cluster$axis), ggplot2::aes(X, Y, group = AnalysisID)) +
      ggplot2::geom_line(ggplot2::aes(colour = Membership), alpha = .75) +
      ggplot2::scale_colour_viridis_c(limits = c(0, 1)) +
      ggplot2::geom_line(data = center, colour = "black", linewidth = 1.05) +
      tc_axis_scale(cluster$axis) + theme_sci() + ggplot2::labs(y = label,
        title = paste("Cluster", member, "·", cluster$Condition),
        subtitle = "Assigned and core members. Black line shows the centroid.", caption = caption))
  }
  ggplot2::ggplot(tc_axis_data(rows, cluster$axis), ggplot2::aes(X, Y, group = AnalysisID)) +
    ggplot2::geom_line(color = "grey55", alpha = .35) +
    ggplot2::geom_line(data = center, color = "#155F83", linewidth = 1.05) +
    ggplot2::geom_point(data = center, color = "#155F83") +
    tc_axis_scale(cluster$axis) + theme_sci() + ggplot2::labs(y = label,
      title = paste("Cluster", member, "-", cluster$Condition), subtitle = "Blue line: centroid of all members", caption = caption)
}

tc_ora_top <- function(result, query, top, significant_only = FALSE) {
  tab <- result$term_statistics
  if (is.null(tab)) return(NULL)
  rows <- tab[tab$Query %in% query & tab$k > 0 & (!significant_only | tab$Significant), , drop = FALSE]
  head(rows[order(rows$FDR, rows$PValue, rows$TermID, method = "radix"), , drop = FALSE], top)
}

tc_ora_labels_wrapped <- function(rows) {
  if (!NROW(rows)) return(character())
  vapply(paste0(rows$TermName, " [", rows$TermID, "]"),
    function(z) paste(strwrap(z, width = 40), collapse = "\n"), "", USE.NAMES = FALSE)
}

tc_ora_plot <- function(result, query, top, bars = FALSE, significant_only = FALSE) {
  rows <- tc_ora_top(result, query, top, significant_only)
  if (!nrow(rows %||% data.frame())) return(tc_plot_empty("No terms with hits match this display."))
  labels <- tc_ora_labels_wrapped(rows)
  rows$Term <- factor(labels, levels = rev(labels))
  rows$Score <- tc_fdr_score(rows$FDR)
  p <- ggplot2::ggplot(rows, ggplot2::aes(FoldEnrichment, Term))
  p <- if (bars) p + ggplot2::geom_col(ggplot2::aes(fill = Score)) + ggplot2::scale_fill_viridis_c(name = "-log10(FDR)") else
    p + ggplot2::geom_point(ggplot2::aes(size = ObservedHits, color = Score)) +
      ggplot2::scale_colour_viridis_c(name = "-log10(FDR)") + ggplot2::scale_size_continuous(name = "Observed hits")
  p + theme_sci() + ggplot2::labs(title = query,
    subtitle = sprintf("%d shown of %d tested terms | query n=%d, background N=%d",
                       nrow(rows), sum(result$term_statistics$Query == query), rows$n[1L], rows$N[1L]),
    x = "Fold enrichment", y = NULL,
    caption = "BH includes eligible terms with zero hits.")
}

tc_draw <- function(plot) if (is.function(plot)) plot() else print(plot)

