# Differential analysis and Volcano plotting
run_volcano <- function(mat, group_info, group_a, group_b, out_pdf, out_csv, log2fc_cutoff = 1, adj_p_cutoff = 0.05, raw_p_cutoff = 0.05, fc_method = c("log2_then_diff", "ratio_then_log2"), test_method = c("limma", "ttest"), sig_metric = c("adj_p", "raw_p"), width = 3.3, height = 3.3, abundance_mode = "log2p1", include_scales = FALSE) {
  fc_method <- match.arg(fc_method)
  test_method <- match.arg(test_method)
  sig_metric <- match.arg(sig_metric)
  if (abundance_mode == "already_log2" && fc_method == "ratio_then_log2")
    stop("Raw mean ratio requires raw input. Choose mean difference for Already log2.")
  selected <- group_info$Sample[group_info$Group %in% c(group_a, group_b)]
  used_log2 <- transform_abundance(mat[, intersect(colnames(mat), selected), drop = FALSE], abundance_mode)
  a <- intersect(group_info$Sample[group_info$Group == group_a], colnames(used_log2)); b <- intersect(group_info$Sample[group_info$Group == group_b], colnames(used_log2))
  if (length(a) < 2 || length(b) < 2) stop("Volcano requires at least two samples in each selected group.")
  mean_a_log2 <- rowMeans(used_log2[, a, drop = FALSE], na.rm = TRUE)
  mean_b_log2 <- rowMeans(used_log2[, b, drop = FALSE], na.rm = TRUE)
  mean_a_raw <- rowMeans(mat[, a, drop = FALSE], na.rm = TRUE)
  mean_b_raw <- rowMeans(mat[, b, drop = FALSE], na.rm = TRUE)
  if (abundance_mode == "already_log2") mean_a_raw[] <- mean_b_raw[] <- NA_real_
  log2fc <- if (fc_method == "log2_then_diff") {
    mean_b_log2 - mean_a_log2
  } else {
    suppressWarnings(log2(mean_b_raw / mean_a_raw))
  }
  log2fc[!is.finite(log2fc)] <- NA_real_
  res <- data.frame(
    ProteinID = rownames(used_log2),
    MeanA_Log2 = mean_a_log2,
    MeanB_Log2 = mean_b_log2,
    MeanA_Raw = mean_a_raw,
    MeanB_Raw = mean_b_raw,
    log2FC = log2fc,
    stringsAsFactors = FALSE
  )
  if (test_method == "limma") {
    if (!requireNamespace("limma", quietly = TRUE)) {
      stop("Volcano plot with limma requires the limma package.")
    }
    sample_group <- factor(c(rep(group_a, length(a)), rep(group_b, length(b))), levels = c(group_a, group_b))
    design <- stats::model.matrix(~ 0 + sample_group)
    colnames(design) <- c(group_a, group_b)
    contrast <- limma::makeContrasts(contrasts = paste0("`", group_b, "`-`", group_a, "`"), levels = design)
    fit <- limma::lmFit(used_log2[, c(a, b), drop = FALSE], design)
    fit2 <- limma::contrasts.fit(fit, contrast)
    fit2 <- limma::eBayes(fit2)
    res$P.Value <- fit2$p.value[, 1]
    p_value_method <- "limma moderated p value"
  } else {
    res$P.Value <- apply(used_log2, 1, function(x) tryCatch(t.test(x[b], x[a])$p.value, error = function(e) NA_real_))
    p_value_method <- "two-sample t-test p value"
  }
  res$BH.Adjusted.P.Value <- p.adjust(res$P.Value, method = "BH")
  sig_values <- if (sig_metric == "adj_p") res$BH.Adjusted.P.Value else res$P.Value
  sig_cutoff <- if (sig_metric == "adj_p") adj_p_cutoff else raw_p_cutoff
  sig_label <- if (sig_metric == "adj_p") "BH-adjusted p value" else "p value"
  res$FCMethod <- fc_method
  res$TestMethod <- test_method
  res$PValueMethod <- p_value_method
  res$AdjustedPValueMethod <- "BH-adjusted p value"
  res$SignificanceMetric <- if (sig_metric == "adj_p") "BH-adjusted p value" else "p value"
  res$SignificanceValue <- sig_values
  res$Regulation <- dplyr::case_when(!is.na(sig_values) & sig_values < sig_cutoff & res$log2FC >= log2fc_cutoff ~ "Up", !is.na(sig_values) & sig_values < sig_cutoff & res$log2FC <= -log2fc_cutoff ~ "Down", TRUE ~ "NotSig")
  effect_label <- if (fc_method == "ratio_then_log2") "log2(raw mean ratio)" else
    if (abundance_mode == "log2p1") "Mean difference: log2(x + 1)" else "Mean difference: log2(x)"
  if (include_scales || abundance_mode != "log2p1") {
    res$TestScale <- abundance_labels[[abundance_mode]]
    res$EffectScale <- effect_label
  }
  data.table::fwrite(res, out_csv)
  plot_df <- res
  plot_df$NegLog10Significance <- -log10(plot_df$SignificanceValue)
  p <- ggplot2::ggplot(plot_df, ggplot2::aes(log2FC, NegLog10Significance, color = Regulation)) + ggplot2::geom_point(size = 1.2, alpha = 0.75, na.rm = TRUE) + ggplot2::geom_vline(xintercept = c(-log2fc_cutoff, log2fc_cutoff), linetype = "dashed") + ggplot2::geom_hline(yintercept = -log10(sig_cutoff), linetype = "dashed") + ggplot2::scale_color_manual(values = c(Up = "#B2182B", Down = "#2166AC", NotSig = "grey75")) + theme_sci() + ggplot2::labs(x = effect_label, y = paste0("-log10(", sig_label, ")"), caption = paste("Test scale:", abundance_labels[[abundance_mode]]))
  ggplot2::ggsave(out_pdf, p, width = width, height = height)
}

# T5 adapters and presentation helpers.  These functions consume the T4
# design/ContrastSpec/DAResult contracts; they do not fit models or calculate
# an alternative set of p-values.
da2_contrast_direction <- function(spec) {
  numerator <- as.character(spec$NumeratorGroup %||% NA_character_)
  denominator <- as.character(spec$DenominatorGroup %||% NA_character_)
  if (length(numerator) == 1L && length(denominator) == 1L &&
      !is.na(numerator) && !is.na(denominator) && nzchar(numerator) && nzchar(denominator)) {
    return(paste0(numerator, " - ", denominator, " (positive means ", numerator, " higher)"))
  }
  weights <- spec$GroupWeights %||% numeric()
  if (length(weights)) {
    positive <- names(weights)[is.finite(weights) & weights > 1e-10]
    negative <- names(weights)[is.finite(weights) & weights < -1e-10]
    if (length(positive) && length(negative)) return(paste0(paste(positive, collapse = " + "), " - ", paste(negative, collapse = " + ")))
  }
  as.character(spec$Label %||% "Custom contrast")
}

da2_contrast_review_table <- function(design, contrasts) {
  if (!length(contrasts)) return(data.frame())
  groups <- design$group_order
  rows <- lapply(contrasts, function(spec) {
    weights <- spec$GroupWeights %||% stats::setNames(numeric(length(groups)), groups)
    weights <- weights[groups]
    weights[is.na(weights)] <- 0
    row <- data.frame(
      ContrastID = as.character(spec$ContrastID), Label = as.character(spec$Label),
      Direction = da2_contrast_direction(spec), Kind = as.character(spec$Kind),
      stringsAsFactors = FALSE
    )
    for (g in groups) row[[paste0("Weight_", unname(design$group_key_map[[g]]))]] <- unname(weights[[g]])
    row
  })
  do.call(rbind, rows)
}

da2_generate_contrasts <- function(design, mode = c("reference_vs_others", "selected_pairwise", "all_pairwise", "custom_weighted"),
                                   reference_group = NULL, pairwise = NULL, custom_weights = NULL) {
  mode <- match.arg(mode)
  if (!isTRUE(design$valid)) stop("Cannot generate contrasts from an invalid design: ", design$failure_reason)
  reference_group <- as.character(reference_group %||% design$group_order[[1L]])[1L]
  contrasts <- switch(mode,
    reference_vs_others = make_reference_contrasts(design, reference_group),
    selected_pairwise = make_selected_pairwise_contrasts(design, pairwise %||% list()),
    all_pairwise = make_all_pairwise_contrasts(design),
    custom_weighted = list(make_custom_group_contrast(design, custom_weights %||% numeric(), contrast_id = "C001"))
  )
  validation <- validate_contrast_specs(design, contrasts)
  list(contrasts = contrasts, validation = validation, valid = isTRUE(validation$valid), review = da2_contrast_review_table(design, contrasts), mode = mode)
}

da2_snapshot_state <- function(dataset_token, data, sample_metadata, selected_groups, reference_group,
                               contrasts, subject_adjustment, scale, min_valid_fraction,
                               method = "limma", normalization = "none") {
  quantity <- if (is.list(data) && !is.null(data$quantity)) data$quantity else data
  if (!is.matrix(quantity)) quantity <- as.matrix(quantity)
  meta <- normalize_sample_metadata(sample_metadata)
  meta <- meta[order(match(meta$original_name, colnames(quantity))), c("original_name", "display_name", "group", "Subject"), drop = FALSE]
  contrast_state <- lapply(contrasts %||% list(), function(x) list(
    ContrastID = as.character(x$ContrastID), Label = as.character(x$Label), Kind = as.character(x$Kind),
    Weights = as.numeric(x$Weights), WeightNames = names(x$Weights), Active = isTRUE(x$Active)
  ))
  list(
    dataset_token = as.character(dataset_token),
    dataset_shape = dim(quantity), dataset_rows = rownames(quantity), dataset_samples = colnames(quantity),
    sample_metadata = meta, selected_groups = as.character(selected_groups),
    reference_group = as.character(reference_group %||% NA_character_), contrasts = contrast_state,
    subject_adjustment = isTRUE(subject_adjustment), scale = as.character(scale),
    min_valid_fraction = as.numeric(min_valid_fraction), method = as.character(method),
    normalization = as.character(normalization),
    zero_mode = if (is.list(data)) as.character(data$missingness_mode %||% "") else ""
  )
}

da2_snapshot_matches <- function(snapshot, current_state) isTRUE(identical(snapshot, current_state))

da2_result_for_contrast <- function(result, contrast_id) {
  if (is.null(result) || !inherits(result, "DAResult")) return(data.frame())
  result$results[result$results$ContrastID == as.character(contrast_id), , drop = FALSE]
}

da2_result_engine <- function(result) {
  if (is.null(result)) return(NA_character_)
  method <- result$run$Engine %||% result$run$Method
  if (length(method) != 1L || is.na(method) || !nzchar(as.character(method))) method <- "limma"
  as.character(method)
}

da2_result_export_prefix <- function(result) {
  if (identical(da2_result_engine(result), "proDA")) "da2_proDA_" else "da2_"
}

da2_strip_runtime_paths <- function(x) {
  if (!is.list(x)) return(x)
  out <- x
  out$library_paths <- NULL
  if (is.list(out$packages)) {
    out$packages <- lapply(out$packages, function(info) {
      if (is.list(info)) info$path <- NULL
      info
    })
  }
  out
}

da2_volcano_plot <- function(result, contrast_id, sig_metric = c("adj_p", "raw_p"),
                             effect_cutoff = 1, q_cutoff = 0.05, raw_p_cutoff = 0.05,
                             palette = "npg") {
  sig_metric <- match.arg(sig_metric)
  df <- da2_result_for_contrast(result, contrast_id)
  if (!nrow(df)) stop("The requested contrast is not present in the DA result.")
  sig <- if (sig_metric == "adj_p") df$adj.P.Val else df$P.Value
  sig_cutoff <- if (sig_metric == "adj_p") q_cutoff else raw_p_cutoff
  plot_ok <- as.character(df$Status) == "OK" & is.finite(df$Effect) & is.finite(sig)
  plot_df <- df[plot_ok, , drop = FALSE]
  plot_sig <- sig[plot_ok]
  if (nrow(plot_df)) plot_df$NegLog10Significance <- -log10(pmax(plot_sig, .Machine$double.xmin)) else plot_df$NegLog10Significance <- numeric()
  effect_label <- if (unique(df$EffectScale)[1L] == "log2") "Effect (log2 difference)" else "Effect (log2(x + 1) difference)"
  y_label <- if (sig_metric == "adj_p") "-log10(BH within-contrast q)" else "-log10(raw P)"
  colors <- c(Up = "#B2182B", Down = "#2166AC", NotSig = "grey75", NotTestable = "grey90")
  engine <- da2_result_engine(result)
  statistic_label <- if (identical(engine, "proDA")) "proDA Wald t" else "limma moderated t"
  ggplot2::ggplot(plot_df, ggplot2::aes(x = Effect, y = NegLog10Significance, color = Regulation)) +
    ggplot2::geom_point(size = 1.2, alpha = 0.75, na.rm = TRUE) +
    ggplot2::geom_vline(xintercept = c(-effect_cutoff, effect_cutoff), linetype = "dashed") +
    ggplot2::geom_hline(yintercept = -log10(sig_cutoff), linetype = "dashed") +
    ggplot2::scale_color_manual(values = colors, drop = FALSE) + theme_sci() +
    ggplot2::labs(x = effect_label, y = y_label,
                  title = paste0(as.character(df$Contrast[[1L]]), " [", as.character(df$ContrastID[[1L]]), "]"),
                  subtitle = paste0("Run ", as.character(df$RunID[[1L]]), "; ", engine,
                                    " (", statistic_label, "); model classification uses BH within contrast"))
}

da2_write_result_exports <- function(result, output_dir, selected_contrast_id, sig_metric = "adj_p",
                                     effect_cutoff = 1, q_cutoff = 0.05, raw_p_cutoff = 0.05,
                                     width = 3.3, height = 3.3, palette = "npg", export_csv = TRUE,
                                     include_overall = TRUE) {
  if (is.null(result) || !inherits(result, "DAResult")) stop("A valid DAResult is required for export.")
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  specs <- result$contrasts
  ids <- vapply(specs, function(x) as.character(x$ContrastID), character(1))
  if (!as.character(selected_contrast_id) %in% ids) selected_contrast_id <- ids[[1L]]
  prefix <- da2_result_export_prefix(result)
  plot_pdf <- file.path(output_dir, paste0(prefix, selected_contrast_id, "_volcano.pdf"))
  ggplot2::ggsave(plot_pdf, da2_volcano_plot(result, selected_contrast_id, sig_metric, effect_cutoff, q_cutoff, raw_p_cutoff, palette), width = width, height = height)
  csvs <- character()
  if (isTRUE(export_csv)) {
    write_csv <- function(x, name) { path <- file.path(output_dir, name); data.table::fwrite(x, path); csvs <<- c(csvs, path); path }
    write_csv(da2_contrast_review_table(result$design, specs), "da2_contrast_specifications.csv")
    write_csv(result$design$sample_table, "da2_design_samples.csv")
    excluded <- result$features$excluded %||% data.frame()
    if (!is.data.frame(excluded) || !ncol(excluded)) excluded <- data.frame(AnalysisID = character(), ExclusionReason = character(), stringsAsFactors = FALSE)
    write_csv(excluded, "da2_eligible_exclusions.csv")
    for (id in ids) {
      contrast_result <- da2_result_for_contrast(result, id)
      contrast_result$AnalysisID <- contrast_result$ProteinID
      contrast_result <- contrast_result[, c("AnalysisID", setdiff(colnames(contrast_result), "AnalysisID")), drop = FALSE]
      write_csv(contrast_result, paste0(prefix, id, "_results.csv"))
    }
    if (isTRUE(include_overall) && is.data.frame(result$overall) && nrow(result$overall)) {
      overall_result <- result$overall
      overall_result$AnalysisID <- overall_result$ProteinID
      if (!"F" %in% colnames(overall_result) && "Statistic" %in% colnames(overall_result)) overall_result$F <- overall_result$Statistic
      overall_result <- overall_result[, c("AnalysisID", setdiff(colnames(overall_result), "AnalysisID")), drop = FALSE]
      write_csv(overall_result, paste0(prefix, "overall_results.csv"))
    }
    if (is.data.frame(result$native$contrast)) write_csv(result$native$contrast, paste0(prefix, "native_contrast.csv"))
    if (is.data.frame(result$native$overall) && nrow(result$native$overall)) write_csv(result$native$overall, paste0(prefix, "native_overall.csv"))
  }
  provenance_path <- file.path(output_dir, "da2_run_provenance.json")
  export_input_provenance <- result$input_provenance
  if (is.list(export_input_provenance$runtime)) {
    export_input_provenance$runtime <- da2_strip_runtime_paths(export_input_provenance$runtime)
  }
  export_diagnostics <- result$diagnostics
  if (is.list(export_diagnostics$runtime)) {
    export_diagnostics$runtime <- da2_strip_runtime_paths(export_diagnostics$runtime)
  }
  metadata <- list(run = result$run, input_provenance = export_input_provenance, features = result$features,
                  design = list(groups = result$design$group_order, included_sample_ids = result$design$included_sample_ids,
                                excluded_sample_ids = result$design$excluded_sample_ids, design_rank = result$design$design_rank,
                                residual_df = result$design$residual_df, subject_mode = result$design$subject_mode),
                  contrasts = da2_contrast_review_table(result$design, specs), diagnostics = result$diagnostics,
                  display = list(selected_contrast_id = selected_contrast_id, significance_metric = sig_metric,
                                 effect_cutoff = effect_cutoff, q_cutoff = q_cutoff, raw_p_cutoff = raw_p_cutoff,
                                 adjustment_scope = "BH within each contrast"))
  metadata$diagnostics <- export_diagnostics
  if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::write_json(metadata, provenance_path, pretty = TRUE, auto_unbox = TRUE, na = "null")
  else writeLines(c("ProteoPostZ DA 2.0 provenance", capture.output(str(metadata))), provenance_path, useBytes = TRUE)
  list(pdf = plot_pdf, csv = csvs, provenance = provenance_path, selected_contrast_id = selected_contrast_id)
}
