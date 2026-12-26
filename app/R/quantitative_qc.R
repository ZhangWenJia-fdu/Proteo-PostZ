# ProteoPostZ V2.1.0 quantitative QC
# This module intentionally reads the importer-produced quantitative matrix
# directly. It must not call preprocess_expr() or modify the input matrix.

prepare_quantitative_qc <- function(mat, group_info, abundance_mode = "log2p1", box_scope = "all") {
  box_scope <- match.arg(box_scope, c("all", "common"))
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  if (nrow(mat) < 1L || ncol(mat) < 1L) stop("Quantitative QC requires at least one protein and one sample.")
  if (is.null(rownames(mat)) || any(!nzchar(trimws(rownames(mat))))) stop("Quantitative QC requires protein row names.")
  if (is.null(colnames(mat)) || any(!nzchar(trimws(colnames(mat))))) stop("Quantitative QC requires sample column names.")
  if (!all(c("Sample", "Group") %in% colnames(group_info))) stop("group_info must contain Sample and Group columns.")

  sample_order <- colnames(mat)
  groups <- as.character(group_info$Group[match(sample_order, group_info$Sample)])
  groups[is.na(groups) | !nzchar(trimws(groups))] <- "Unassigned"
  missing_matrix <- is.na(mat)
  log2_mat <- transform_abundance(mat, abundance_mode)
  observed_median <- function(x) {
    if (!any(is.finite(x))) NA_real_ else stats::median(x[is.finite(x)])
  }
  observed_mean <- function(x) {
    if (!any(is.finite(x))) NA_real_ else mean(x[is.finite(x)])
  }

  sample_summary <- data.frame(
    Sample = sample_order, Group = groups,
    Total_Proteins = nrow(mat),
    Quantified_Proteins = colSums(!missing_matrix),
    Missing_Values = colSums(missing_matrix),
    Missing_Percent = colMeans(missing_matrix) * 100,
    Median_Log2_Abundance = vapply(seq_len(ncol(log2_mat)), function(i) observed_median(log2_mat[, i]), numeric(1)),
    Mean_Log2_Abundance = vapply(seq_len(ncol(log2_mat)), function(i) observed_mean(log2_mat[, i]), numeric(1)),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  # 共同蛋白的限制只用于箱线图和相应汇总，不影响缺失率及全样本原有统计。
  common <- stats::complete.cases(mat)
  box_rows <- if (box_scope == "common") common else rep(TRUE, nrow(mat))
  if (!any(box_rows)) stop("No proteins are quantified across all selected samples. Use All quantified proteins or change the selection.")
  sample_summary$Common_Proteins <- sum(common)
  sample_summary$Box_Scope <- box_scope
  sample_summary$Box_Proteins <- colSums(!missing_matrix[box_rows, , drop = FALSE])
  sample_summary$Box_Median_Input <- vapply(seq_len(ncol(mat)), function(i) observed_median(mat[box_rows, i]), numeric(1))
  sample_summary$Box_Scale <- abundance_labels[[abundance_mode]]
  quartiles <- vapply(seq_len(ncol(mat)), function(i)
    stats::quantile(log2_mat[box_rows, i], c(.25, .5, .75), na.rm = TRUE, names = FALSE), numeric(3))
  sample_summary$Box_Q1 <- quartiles[1, ]
  sample_summary$Box_Median <- quartiles[2, ]
  sample_summary$Box_Q3 <- quartiles[3, ]
  # 先求各样本中位数，再以样本为单位汇总，不把蛋白当作重复。
  group_summary <- dplyr::bind_rows(lapply(unique(groups), function(g) {
    x <- sample_summary[groups == g, ]
    data.frame(Group = g, Samples = nrow(x), Valid_Samples = sum(is.finite(x$Box_Median)),
      Box_Scope = box_scope, Box_Scale = x$Box_Scale[1], Common_Proteins = sum(common),
      Mean_of_Input_Medians = observed_mean(x$Box_Median_Input), SD_of_Input_Medians = stats::sd(x$Box_Median_Input, na.rm = TRUE),
      Mean_of_Box_Medians = observed_mean(x$Box_Median), SD_of_Box_Medians = stats::sd(x$Box_Median, na.rm = TRUE))
  }))
  protein_missing <- rowSums(missing_matrix)
  protein_summary <- data.frame(
    ProteinID = rownames(mat), Total_Samples = ncol(mat),
    Quantified_Samples = rowSums(!missing_matrix), Missing_Samples = protein_missing,
    Missing_Percent = protein_missing / ncol(mat) * 100,
    Median_Log2_Abundance = vapply(seq_len(nrow(log2_mat)), function(i) observed_median(log2_mat[i, ]), numeric(1)),
    Mean_Log2_Abundance = vapply(seq_len(nrow(log2_mat)), function(i) observed_mean(log2_mat[i, ]), numeric(1)),
    stringsAsFactors = FALSE, check.names = FALSE
  )

  group_values <- unique(groups)
  group_keys <- make.names(group_values, unique = TRUE)
  group_column_map <- data.frame(Group = group_values, Column_Key = group_keys, stringsAsFactors = FALSE)
  for (i in seq_along(group_values)) {
    idx <- groups == group_values[i]
    key <- group_keys[i]
    qn <- rowSums(!missing_matrix[, idx, drop = FALSE])
    protein_summary[[paste0(key, "_Quantified_N")]] <- qn
    protein_summary[[paste0(key, "_Total_N")]] <- sum(idx)
    protein_summary[[paste0(key, "_Quantified_Percent")]] <- qn / sum(idx) * 100
  }

  missing_levels <- seq.int(0L, ncol(mat))
  counts <- tabulate(factor(protein_missing, levels = missing_levels), nbins = length(missing_levels))
  distribution <- data.frame(
    Missing_Samples = missing_levels,
    Missing_Percent = missing_levels / ncol(mat) * 100,
    Protein_Count = as.integer(counts), stringsAsFactors = FALSE
  )
  distribution$Axis_Label <- paste0(distribution$Missing_Samples, "\n(", format(round(distribution$Missing_Percent, 1), trim = TRUE, scientific = FALSE), "%)")
  list(abundance_label = abundance_labels[[abundance_mode]], mat = mat, log2_mat = log2_mat, missing_matrix = missing_matrix,
       sample_summary = sample_summary, protein_summary = protein_summary, box_rows = box_rows, group_summary = group_summary,
       protein_missingness_distribution = distribution, group_column_map = group_column_map)
}

qc_group_colors <- function(groups, palette = "npg") {
  groups <- unique(as.character(groups))
  stats::setNames(sci_palette(length(groups), palette), groups)
}

qc_sample_axis_settings <- function(n_samples) {
  if (n_samples <= 10) return(list(size = 8, angle = 45))
  if (n_samples <= 20) return(list(size = 7, angle = 45))
  if (n_samples <= 40) return(list(size = 6, angle = 60))
  list(size = 5, angle = 60)
}

qc_text_theme <- function() {
  theme_sci() + ggplot2::theme(
    axis.title = ggplot2::element_text(size = 10),
    axis.text.y = ggplot2::element_text(size = 8),
    legend.title = ggplot2::element_text(size = 8, face = "bold"),
    legend.text = ggplot2::element_text(size = 7),
    plot.title = ggplot2::element_text(size = 10, face = "bold")
  )
}

qc_missingness_axis_settings <- function(total_samples) {
  step <- if (total_samples <= 15) 1 else if (total_samples <= 30) 2 else if (total_samples <= 60) 5 else 10
  shown <- sort(unique(c(seq.int(0L, total_samples, by = step), total_samples)))
  size <- if (total_samples <= 15) 8 else if (total_samples <= 30) 7 else if (total_samples <= 60) 6 else 5
  list(shown = shown, size = size, angle = if (total_samples <= 15) 0 else 45)
}

qc_heatmap_font_settings <- function(n_samples, n_proteins) {
  list(
    fontsize_col = if (n_samples <= 15) 8 else if (n_samples <= 30) 7 else if (n_samples <= 50) 6 else 5,
    fontsize_row = if (n_proteins <= 50) 6 else if (n_proteins <= 100) 5 else 5,
    show_rownames = n_proteins <= 100
  )
}

plot_qc_sample_missingness <- function(qc, out_pdf, palette = "npg", width = 5, height = 4) {
  df <- qc$sample_summary
  df$Sample <- factor(df$Sample, levels = df$Sample)
  df$Group <- factor(df$Group, levels = unique(df$Group))
  axis <- qc_sample_axis_settings(nrow(df))
  p <- ggplot2::ggplot(df, ggplot2::aes(Sample, Missing_Percent, fill = Group)) +
    ggplot2::geom_col(width = .66, colour = "black", linewidth = .3) +
    ggplot2::scale_fill_manual(values = plot_tint(qc_group_colors(df$Group, palette), .72)) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20), expand = ggplot2::expansion(mult = c(0, .03))) +
    ggplot2::labs(x = NULL, y = "Missing values (%)", fill = "Group") + framed_plot_theme("right") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = axis$size, angle = axis$angle, hjust = 1, vjust = 1))
  ggplot2::ggsave(out_pdf, p, width = width, height = height)
  invisible(p)
}

plot_qc_protein_missingness_distribution <- function(qc, out_pdf, width = 5, height = 4) {
  df <- qc$protein_missingness_distribution
  df$Missing_Samples <- factor(df$Missing_Samples, levels = df$Missing_Samples)
  axis <- qc_missingness_axis_settings(ncol(qc$mat))
  labels <- ifelse(as.integer(levels(df$Missing_Samples)) %in% axis$shown, df$Axis_Label, "")
  p <- ggplot2::ggplot(df, ggplot2::aes(Missing_Samples, Protein_Count)) + ggplot2::geom_col(width = .66, fill = "#7799B9", colour = "black", linewidth = .3) +
    ggplot2::scale_x_discrete(labels = stats::setNames(labels, levels(df$Missing_Samples)), drop = FALSE) +
    ggplot2::scale_y_continuous(expand = ggplot2::expansion(mult = c(0, .05))) +
    ggplot2::labs(x = "Missing samples per protein\n(missing percentage)", y = "Number of proteins") + framed_plot_theme() +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = axis$size, angle = axis$angle, hjust = 1, vjust = 1))
  ggplot2::ggsave(out_pdf, p, width = width, height = height)
  invisible(p)
}

plot_qc_missingness_heatmap <- function(qc, out_pdf, heatmap_top_n = 200, palette = "npg", width = 6, height = 8) {
  ps <- qc$protein_summary
  eligible <- which(ps$Missing_Samples > 0 & ps$Quantified_Samples > 0)
  if (!length(eligible)) {
    p <- ggplot2::ggplot(data.frame(x = 0, y = 0), ggplot2::aes(x, y)) + ggplot2::geom_blank() +
      ggplot2::annotate("text", x = 0, y = 0, label = "No partially missing proteins were detected.\nAll proteins are either fully quantified or fully missing.") + ggplot2::theme_void()
    ggplot2::ggsave(out_pdf, p, width = width, height = height)
    return(invisible(NULL))
  }
  eligible <- eligible[order(-ps$Missing_Percent[eligible], ps$ProteinID[eligible])]
  selected <- head(eligible, max(1L, as.integer(heatmap_top_n)))
  binary <- 1 - qc$missing_matrix[selected, , drop = FALSE]
  rownames(binary) <- ps$ProteinID[selected]
  annotation_col <- data.frame(Group = qc$sample_summary$Group, row.names = qc$sample_summary$Sample, stringsAsFactors = FALSE)
  annotation_colors <- list(Group = qc_group_colors(annotation_col$Group, palette))
  fonts <- qc_heatmap_font_settings(ncol(binary), nrow(binary))
  pheatmap::pheatmap(binary, cluster_rows = FALSE, cluster_cols = FALSE, annotation_col = annotation_col,
    annotation_colors = annotation_colors, show_rownames = fonts$show_rownames, show_colnames = TRUE,
    fontsize = 7, fontsize_row = fonts$fontsize_row, fontsize_col = fonts$fontsize_col,
    fontsize_number = 7, border_color = NA, breaks = c(-.5, .5, 1.5), color = c("#D9D9D9", "#1A1A1A"), legend_breaks = c(0, 1),
    legend_labels = c("Missing", "Quantified"), main = paste0("Missingness heatmap (Top ", nrow(binary), " partially missing proteins)"),
    filename = out_pdf, width = width, height = height)
  invisible(binary)
}

plot_qc_missingness_vs_abundance <- function(qc, out_pdf, width = 4.5, height = 4) {
  df <- qc$protein_summary[is.finite(qc$protein_summary$Median_Log2_Abundance), , drop = FALSE]
  p <- ggplot2::ggplot(df, ggplot2::aes(Median_Log2_Abundance, Missing_Percent)) + ggplot2::geom_point(alpha = .45, size = 1.2) +
    ggplot2::scale_y_continuous(limits = c(0, 100), breaks = seq(0, 100, 20)) +
    ggplot2::labs(x = paste("Median", qc$abundance_label), y = "Missing values (%)") + qc_text_theme()
  ggplot2::ggsave(out_pdf, p, width = width, height = height)
  invisible(p)
}

plot_qc_sample_abundance_distribution <- function(qc, out_pdf, palette = "npg", width = 5, height = 4) {
  m <- qc$log2_mat[qc$box_rows, , drop = FALSE]
  df <- data.frame(ProteinID = rep(rownames(m), times = ncol(m)), Sample = rep(colnames(m), each = nrow(m)),
                   Log2_Abundance = as.vector(m), stringsAsFactors = FALSE)
  df <- df[is.finite(df$Log2_Abundance), , drop = FALSE]
  df$Group <- qc$sample_summary$Group[match(df$Sample, qc$sample_summary$Sample)]
  df$Sample <- factor(df$Sample, levels = qc$sample_summary$Sample)
  df$Group <- factor(df$Group, levels = unique(qc$sample_summary$Group))
  axis <- qc_sample_axis_settings(nrow(qc$sample_summary))
  # 保持原始样本顺序，在相邻分组交界处留白；空样本仍保留刻度。
  samples <- qc$sample_summary$Sample
  groups <- qc$sample_summary$Group
  change <- c(FALSE, head(groups, -1) != tail(groups, -1))
  pos <- seq_along(samples) + .45 * cumsum(change)
  boundaries <- which(change)
  df$x <- pos[as.integer(df$Sample)]
  p <- ggplot2::ggplot(df, ggplot2::aes(x, Log2_Abundance, fill = Group, group = Sample)) +
    ggplot2::geom_vline(xintercept = (pos[boundaries] + pos[boundaries - 1]) / 2,
                        colour = "grey78", linetype = "dashed", linewidth = .32) +
    ggplot2::geom_boxplot(width = .7, staplewidth = .46, linewidth = .35, median.linewidth = .55,
                          outlier.size = .32, outlier.stroke = 0, outlier.alpha = .45) +
    ggplot2::scale_x_continuous(breaks = pos, labels = samples, limits = range(pos) + c(-.56, .56), expand = c(0, 0)) +
    ggplot2::scale_fill_manual(values = plot_tint(qc_group_colors(groups, palette), .72)) +
    ggplot2::labs(x = NULL, y = qc$abundance_label, fill = "Group") + framed_plot_theme("right") +
    ggplot2::theme(axis.text.x = ggplot2::element_text(size = axis$size, angle = axis$angle, hjust = 1, vjust = 1))
  ggplot2::ggsave(out_pdf, p, width = width, height = height)
  invisible(p)
}

run_quantitative_qc <- function(mat, group_info, outdir, heatmap_top_n = 200, palette = "npg", width = 5, height = 4, heatmap_width = 6, heatmap_height = 8, abundance_mode = "log2p1", box_scope = "all") {
  dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
  qc <- prepare_quantitative_qc(mat, group_info, abundance_mode, box_scope)
  files <- c(
    sample_missingness = file.path(outdir, "quantitative_qc_sample_missingness.pdf"),
    protein_missingness_distribution = file.path(outdir, "quantitative_qc_protein_missingness_distribution.pdf"),
    missingness_heatmap = file.path(outdir, "quantitative_qc_missingness_heatmap.pdf"),
    missingness_vs_abundance = file.path(outdir, "quantitative_qc_missingness_vs_abundance.pdf"),
    sample_abundance_distribution = file.path(outdir, "quantitative_qc_sample_abundance_distribution.pdf"),
    sample_summary = file.path(outdir, "quantitative_qc_sample_summary.csv"),
    protein_summary = file.path(outdir, "quantitative_qc_protein_summary.csv"),
    group_summary = file.path(outdir, "quantitative_qc_group_summary.csv")
  )
  plot_qc_sample_missingness(qc, files[["sample_missingness"]], palette, width, height)
  plot_qc_protein_missingness_distribution(qc, files[["protein_missingness_distribution"]], width, height)
  plot_qc_missingness_heatmap(qc, files[["missingness_heatmap"]], heatmap_top_n, palette, heatmap_width, heatmap_height)
  plot_qc_missingness_vs_abundance(qc, files[["missingness_vs_abundance"]], width, height)
  plot_qc_sample_abundance_distribution(qc, files[["sample_abundance_distribution"]], palette, width, height)
  data.table::fwrite(qc$sample_summary, files[["sample_summary"]])
  data.table::fwrite(qc$protein_summary, files[["protein_summary"]])
  data.table::fwrite(qc$group_summary, files[["group_summary"]])
  invisible(list(qc = qc, files = unname(files)))
}
