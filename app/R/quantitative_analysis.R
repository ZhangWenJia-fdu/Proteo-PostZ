# Standard quantitative analysis
# 按原始样本键选列，输出顺序始终跟随输入矩阵。分组和样本同时指定时取交集。
quant_sample_indices <- function(meta, scope = "all", groups = NULL, samples = NULL) {
  scope <- match.arg(scope, c("all", "groups", "samples", "both"))
  if (anyDuplicated(meta$original_name) || anyDuplicated(meta$display_name)) stop("Sample names must be unique.")
  keep <- rep(TRUE, nrow(meta))
  if (scope %in% c("groups", "both")) {
    if (!length(groups) || !all(groups %in% meta$group)) stop("Select at least one valid group.")
    keep <- keep & meta$group %in% groups
  }
  if (scope %in% c("samples", "both")) {
    if (!length(samples) || !all(samples %in% meta$original_name)) stop("Select at least one valid sample.")
    keep <- keep & meta$original_name %in% samples
  }
  if (!any(keep)) stop("No samples match this selection. Check the group and sample filters.")
  which(keep)
}

correlation_data <- function(mat, method, abundance_mode, missing_mode, min_shared) {
  if (ncol(mat) < 2L) stop("Correlation heatmap requires at least two samples.")
  missing_mode <- match.arg(missing_mode, c("pairwise", "complete", "legacy"))
  if (missing_mode != "legacy" && (length(min_shared) != 1L || !is.finite(min_shared) ||
      min_shared < 3 || min_shared != floor(min_shared))) stop("Minimum shared proteins must be an integer of at least 3.")
  x <- transform_abundance(as.matrix(mat), abundance_mode)
  # 共同实测数始终在完整的所选输入中统计，和填补后或全齐筛选后的计算行数分开。
  shared <- crossprod(!is.na(x) * 1L)
  used <- switch(missing_mode,
    pairwise = x[rowSums(!is.na(x)) >= 2L, , drop = FALSE],
    complete = x[stats::complete.cases(x), , drop = FALSE],
    legacy = preprocess_expr(x, FALSE, .3))
  # 旧函数在筛选结果为空时可能丢失列维度；仅恢复空矩阵的样本键。
  if (!length(used)) used <- x[FALSE, , drop = FALSE]
  n <- crossprod(!is.na(used) * 1L)
  # 零交集时仍可输出共同数和原因，不能生成虚构的系数或聚类。
  r <- if (nrow(used)) suppressWarnings(stats::cor(used, method = method, use = "pairwise.complete.obs")) else
    matrix(NA_real_, ncol(x), ncol(x), dimnames = dimnames(shared))
  insufficient <- n < if (missing_mode == "legacy") 2L else min_shared
  reason <- matrix("", nrow(r), ncol(r), dimnames = dimnames(r))
  reason[!is.finite(r)] <- "Zero variance or undefined correlation"
  reason[insufficient] <- "Insufficient observations"
  r[reason != ""] <- NA_real_
  list(r = r, shared = shared, n = n, reason = reason, rows = nrow(used))
}

correlation_csv_paths <- function(path) {
  stem <- sub("_ordered_matrix$", "", tools::file_path_sans_ext(path))
  c(matrix = path, long = sub("[.]csv$", "_long.csv", path),
    shared = paste0(stem, "_pairwise_N.csv"), summary = paste0(stem, "_group_summary.csv"))
}

correlation_group_summary <- function(long, group_info) {
  # 仅取非自身的唯一配对。共享样本的样本对只做描述性汇总。
  pairs <- long[long$OrderedSample1 < long$OrderedSample2 & long$Group1 == long$Group2, , drop = FALSE]
  dplyr::bind_rows(lapply(levels(group_info$Group), function(g) {
    p <- pairs[pairs$Group1 == g, , drop = FALSE]
    r <- p$Correlation[is.finite(p$Correlation)]
    data.frame(Group = g, Samples = sum(group_info$Group == g), N_Pairs = nrow(p), N_Valid_Pairs = length(r),
      Mean_r = if (length(r)) mean(r) else NA_real_, Median_r = stats::median(r),
      Min_r = if (length(r)) min(r) else NA_real_, Max_r = if (length(r)) max(r) else NA_real_,
      Median_Shared_Observed = stats::median(p$Shared_Observed))
  }))
}

plot_correlation_heatmap <- function(mat, group_info, out_pdf, out_csv, method = "pearson", order_mode = "original", cluster_distance = "one_minus_correlation", cluster_linkage = "complete", cluster_k = NULL, digits = 2, fontsize_number = 8, color_scheme = "blue_white_red", min_cor = -1, max_cor = 1, width = 3.3, height = 3.3, abundance_mode = "log2p1", style = "clean", show_numbers = TRUE,
                                     missing_mode = "pairwise", min_shared = 3, return_details = FALSE) {
  if (anyDuplicated(group_info$Sample) || !setequal(group_info$Sample, colnames(mat))) stop("Sample metadata do not match the correlation matrix.")
  result <- correlation_data(mat, method, abundance_mode, missing_mode, min_shared)
  cor_mat <- result$r
  if (!is.finite(min_cor) || !is.finite(max_cor) || min_cor >= max_cor) {
    stop("Correlation legend min must be smaller than max.")
  }

  block_gaps <- function(labels) {
    if (length(labels) < 2) return(NULL)
    gaps <- which(labels[-1] != labels[-length(labels)])
    if (length(gaps) == 0) NULL else gaps
  }

  plot_mat <- cor_mat
  plot_cluster_rows <- FALSE
  plot_cluster_cols <- FALSE
  plot_gaps <- NULL
  if (order_mode == "group") {
    ord <- unlist(lapply(levels(group_info$Group), function(g) {
      smp <- group_info$Sample[group_info$Group == g]
      intersect(smp, colnames(cor_mat))
    }))
    cor_mat <- cor_mat[ord, ord, drop = FALSE]
    plot_mat <- cor_mat
    plot_gaps <- block_gaps(as.character(group_info$Group[match(colnames(cor_mat), group_info$Sample)]))
  } else if (order_mode == "hclust") {
    if (anyNA(cor_mat)) stop("Clustering requires finite correlations. Use Original or By group to inspect insufficient overlap or zero variance.")
    if (is.null(cluster_k)) cluster_k <- length(levels(group_info$Group))
    cluster_k <- as.integer(cluster_k)
    if (!is.finite(cluster_k) || cluster_k < 1 || cluster_k > ncol(cor_mat)) {
      stop("Hierarchical clustering k must be between 1 and the number of samples.")
    }
    if (cluster_distance == "one_minus_correlation") {
      distance_matrix <- 1 - cor_mat
      diag(distance_matrix) <- 0
      if (any(!is.finite(distance_matrix[upper.tri(distance_matrix)]))) {
        stop("Hierarchical clustering requires finite pairwise correlations. Check for samples with insufficient valid quantitative values.")
      }
      distance_object <- as.dist(pmax(distance_matrix, 0))
    } else if (cluster_distance == "correlation_euclidean") {
      if (any(!is.finite(cor_mat))) {
        stop("Hierarchical clustering requires finite correlations. Check for samples with insufficient valid quantitative values.")
      }
      distance_object <- stats::dist(cor_mat, method = "euclidean")
    } else {
      stop("Unsupported hierarchical clustering distance.")
    }
    hc <- stats::hclust(distance_object, method = cluster_linkage)
    cor_mat <- cor_mat[hc$order, hc$order, drop = FALSE]
    plot_cluster_rows <- hc
    plot_cluster_cols <- hc
    plot_gaps <- cluster_k
  }
  sample_group <- as.character(group_info$Group[match(colnames(cor_mat), group_info$Sample)])
  data.table::fwrite(data.frame(Sample = rownames(cor_mat), Group = sample_group, cor_mat, check.names = FALSE), out_csv)
  paths <- correlation_csv_paths(out_csv)
  long_df <- as.data.frame(cor_mat) |>
    tibble::rownames_to_column(".cor_row_sample") |>
    tidyr::pivot_longer(-.cor_row_sample, names_to = ".cor_col_sample", values_to = "Correlation") |>
    dplyr::mutate(
      Group1 = as.character(group_info$Group[match(.cor_row_sample, group_info$Sample)]),
      Group2 = as.character(group_info$Group[match(.cor_col_sample, group_info$Sample)]),
      Method = method,
      OrderedSample1 = match(.cor_row_sample, rownames(cor_mat)),
      OrderedSample2 = match(.cor_col_sample, colnames(cor_mat))
    ) |>
    dplyr::transmute(Method, Sample1 = .cor_row_sample, Group1, OrderedSample1, Sample2 = .cor_col_sample, Group2, OrderedSample2, Correlation)
  key <- cbind(long_df$Sample1, long_df$Sample2)
  long_df$Shared_Observed <- result$shared[key]
  long_df$N_Used <- result$n[key]
  long_df$Reason <- result$reason[key]
  long_df$Missing_Mode <- missing_mode
  data.table::fwrite(long_df, paths[["long"]])
  shared <- result$shared[rownames(cor_mat), colnames(cor_mat), drop = FALSE]
  write_matrix_csv(shared, paths[["shared"]], "Sample")
  summary <- correlation_group_summary(long_df, group_info)
  data.table::fwrite(summary, paths[["summary"]])
  output <- if (return_details) list(matrix = cor_mat, files = paths, rows = result$rows,
    undefined_pairs = sum(is.na(cor_mat[upper.tri(cor_mat)])), summary = summary) else cor_mat
  ann <- data.frame(Group = group_info$Group[match(colnames(plot_mat), group_info$Sample)])
  rownames(ann) <- colnames(plot_mat)
  cols <- if (color_scheme == "purple_white_orange") colorRampPalette(c("#5E3C99", "white", "#E66101"))(100) else colorRampPalette(c("#2166AC", "white", "#B2182B"))(100)
  breaks <- seq(min_cor, max_cor, length.out = 101)
  grDevices::pdf(out_pdf, width = width, height = height)
  on.exit(grDevices::dev.off(), add = TRUE)
  if (style == "clean") {
    # 直接按导出矩阵画图，聚类只计算一次；切树只用于定位分隔线。
    gaps <- plot_gaps
    if (order_mode == "hclust") gaps <- block_gaps(stats::cutree(hc, k = cluster_k)[hc$order])
    draw_clean_correlation(cor_mat, cols, breaks, method, gaps, plot_cluster_cols,
                           show_numbers, digits, fontsize_number)
    return(output)
  }
  nums <- if (show_numbers) matrix(sprintf(paste0("%.", digits, "f"), plot_mat),
                                    nrow(plot_mat), dimnames = dimnames(plot_mat)) else FALSE
  pheatmap::pheatmap(plot_mat, color = cols, breaks = breaks, cluster_rows = plot_cluster_rows, cluster_cols = plot_cluster_cols, cutree_rows = if (order_mode == "hclust") plot_gaps else NA, cutree_cols = if (order_mode == "hclust") plot_gaps else NA, gaps_row = if (order_mode == "group") plot_gaps else NULL, gaps_col = if (order_mode == "group") plot_gaps else NULL, annotation_col = ann, annotation_row = ann, display_numbers = nums, fontsize_number = fontsize_number, border_color = NA)
  output
}

draw_clean_correlation <- function(mat, cols, breaks, method, gaps, tree, show_numbers, digits, fontsize) {
  # 用设备物理尺寸排版，避免非正方形 PDF 拉伸矩阵。
  grid::grid.newpage()
  pt <- function(x) grid::unit(x / 72, "inches")
  w <- grDevices::dev.size("in")[1] * 72
  h <- grDevices::dev.size("in")[2] * 72
  n <- nrow(mat)
  samples <- colnames(mat)
  tree_h <- if (inherits(tree, "hclust")) min(32, .13 * h) else 0
  key_size <- min(9, .055 * min(w, h))
  key_title <- if (method == "spearman") "Spearman" else "Pearson r"
  ticks <- seq(min(breaks), max(breaks), length.out = 5)
  tick_labels <- format(ticks, trim = TRUE, digits = 3)
  text_width <- function(x, size) max(graphics::strwidth(x, units = "inches", cex = size / graphics::par("ps"))) * 72
  right <- 17 + max(text_width(key_title, key_size), 14 + text_width(tick_labels, key_size))
  # 长样本名按可用空间等比缩小，不截断或替换样本标识。
  axis_size <- min(10, .32 * min(w - right, h - tree_h) / max(1, text_width(samples, 10)) * 10)
  axis_size <- max(1, min(axis_size, .49 * min(w - right, h - tree_h) / n))
  label_w <- text_width(samples, axis_size)
  left <- label_w + 11
  bottom <- .71 * label_w + 13
  side <- min(w - left - right, h - bottom - tree_h - 8)
  if (side <= 0) stop("Increase the PDF size to fit the sample names and legend.")
  x0 <- left + (w - left - right - side) / 2
  y0 <- bottom + (h - bottom - tree_h - 8 - side) / 2
  cell <- side / n
  x <- x0 + (seq_len(n) - .5) * cell
  y <- y0 + side - (seq_len(n) - .5) * cell
  cx <- pt(rep(x, each = n))
  cy <- pt(rep(y, n))
  # 色标外饱和显示；不改变导出值及格内数字。缺失值单独显示。
  values <- as.vector(mat)
  fill <- cols[cut(pmin(max(breaks), pmax(min(breaks), values)), breaks, include.lowest = TRUE, labels = FALSE)]
  fill[is.na(values)] <- "#DDDDDD"
  grid::grid.rect(cx, cy, pt(cell), pt(cell), gp = grid::gpar(fill = fill, col = "#B9BDC2", lwd = min(.55, cell / 12)))
  if (length(gaps)) {
    pen <- grid::gpar(col = "#202328", lwd = min(1.9, cell / 3), lineend = "butt")
    gx <- pt(x0 + gaps * cell)
    gy <- pt(y0 + side - gaps * cell)
    grid::grid.segments(gx, pt(y0), gx, pt(y0 + side), gp = pen)
    grid::grid.segments(pt(x0), gy, pt(x0 + side), gy, gp = pen)
  }
  if (show_numbers) {
    rgb <- grDevices::col2rgb(fill) / 255
    lin <- ifelse(rgb <= .04045, rgb / 12.92, ((rgb + .055) / 1.055)^2.4)
    light <- c(.2126, .7152, .0722) %*% lin
    labels <- sprintf("%.*f", as.integer(digits), values)
    size <- min(fontsize, .78 * cell * 10 / text_width(unique(labels), 10))
    grid::grid.text(labels, cx, cy, gp = grid::gpar(fontsize = size, col = ifelse(as.vector(light) > .179, "black", "white")))
  }
  axis_gp <- grid::gpar(fontsize = axis_size)
  grid::grid.text(samples, pt(x0 - 5), pt(y), just = "right", gp = axis_gp)
  grid::grid.text(samples, pt(x), pt(y0 - 6), just = c("right", "centre"), rot = 45, gp = axis_gp)
  if (tree_h > 0) {
    # 叶节点按原始索引定位；正索引引用此前的合并节点。
    xx <- c(x[order(tree$order)], numeric(n - 1))
    yy <- y0 + side + 3 + c(numeric(n), tree_h * tree$height / max(tree$height, .Machine$double.eps))
    edges <- ifelse(tree$merge < 0, -tree$merge, n + tree$merge)
    for (i in seq_len(n - 1)) xx[n + i] <- mean(xx[edges[i, ]])
    a <- edges[, 1]
    b <- edges[, 2]
    top <- yy[n + seq_len(n - 1)]
    grid::grid.segments(pt(c(xx[a], xx[a], xx[b])), pt(c(yy[a], top, top)),
                        pt(c(xx[a], xx[b], xx[b])), pt(c(top, top, yy[b])), gp = grid::gpar(lwd = .75))
  }
  lx <- x0 + side + 11
  key_h <- min(.68 * side, 150)
  ly <- y0 + (side - key_h - key_size) / 2
  band <- key_h / length(cols)
  grid::grid.rect(pt(lx + 4), pt(ly + (seq_along(cols) - .5) * band), pt(8), pt(band + .1),
                  gp = grid::gpar(fill = cols, col = NA))
  grid::grid.text(key_title, pt(lx), pt(ly + key_h + key_size), just = "left", gp = grid::gpar(fontsize = key_size))
  ty <- pt(ly + seq(0, key_h, length.out = length(ticks)))
  grid::grid.segments(pt(lx + 8), ty, pt(lx + 10), ty, gp = grid::gpar(lwd = .6))
  grid::grid.text(tick_labels, pt(lx + 12), ty, just = "left", gp = grid::gpar(fontsize = key_size))
}

plot_rank_abundance <- function(mat, group_info, out_pdf, out_csv, width = 3.3, height = 3.3, palette = "npg", transform = c("log2", "log10", "log2_raw", "already_log2"), metric = NULL) {
  transform <- match.arg(transform)
  mode <- if (transform == "log2") "log2p1" else transform
  transform_label <- abundance_labels[[mode]]
  df <- as.data.frame(mat) |>
    tibble::rownames_to_column("ProteinID") |>
    tidyr::pivot_longer(-ProteinID, names_to = "Sample", values_to = "Raw_Abundance") |>
    dplyr::mutate(Transformed_Abundance = transform_abundance(Raw_Abundance, .env$mode)) |>
    dplyr::filter(!is.na(Raw_Abundance)) |>
    dplyr::group_by(Sample) |>
    dplyr::arrange(dplyr::desc(Raw_Abundance), .by_group = TRUE) |>
    dplyr::mutate(Rank = dplyr::row_number(), Transform = transform_label) |>
    dplyr::relocate(Rank, .before = Transformed_Abundance) |>
    dplyr::ungroup() |>
    dplyr::left_join(group_info, by = "Sample")
  if (!is.null(metric)) {
    df$Metric <- rep(metric, nrow(df))
    transform_label <- paste(metric, transform_label, sep = " · ")
  }
  data.table::fwrite(df, out_csv)
  p <- ggplot2::ggplot(df, ggplot2::aes(Rank, Transformed_Abundance, color = Group, group = Sample)) + ggplot2::geom_line(alpha = 0.55, linewidth = 0.35) + theme_sci() + ggplot2::scale_color_manual(values = sci_palette(length(levels(group_info$Group)), palette)) + ggplot2::labs(y = transform_label)
  ggplot2::ggsave(out_pdf, p, width = width, height = height)
  invisible(df)
}
# 常规 CV 仅适用于线性丰度，保留导入器定义的有效零，不填补缺失。
cv_statistics <- function(mat, group_info, cv_max = 60, scope = "common", range_mode = "full",
                          input_scale = "linear", rule = "both", min_count = if (rule == "both") 3 else 2,
                          min_percent = if (rule == "both") 75 else 50) {
  scope <- match.arg(scope, c("available", "within", "common"))
  if (scope == "common") {
    # Common 固定全齐，不受 Available 的数量或比例参数影响。
    rule <- "percent"
    min_percent <- 100
  } else if (scope == "available") {
    rule <- match.arg(rule, c("both", "count", "percent"))
    whole <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x) && x == floor(x)
    if (rule != "percent" && (!whole(min_count) || min_count < 2))
      stop("Enter a whole number of at least 2 valid values.")
    if (rule != "count" && (!whole(min_percent) || min_percent < 1 || min_percent > 100))
      stop("Enter a whole percentage from 1 to 100.")
  } else rule <- scope
  range_mode <- match.arg(range_mode, c("full", "legacy"))
  if (!identical(input_scale, "linear") || any(mat < 0, na.rm = TRUE))
    stop("CV requires non-negative linear abundance. Supply the original linear matrix, not log-transformed values.")
  if (any(is.infinite(mat) | is.nan(mat))) stop("Invalid non-finite abundance in CV input.")
  if (length(cv_max) != 1L || !is.finite(cv_max) || cv_max <= 0) stop("CV x-axis maximum must be positive.")
  if (anyDuplicated(group_info$Sample) || !setequal(group_info$Sample, colnames(mat))) stop("Sample metadata do not match the CV matrix.")
  if (!any(table(group_info$Group) >= 2L)) stop("CV requires at least two selected samples in at least one group.")
  # Common 先在全部所选列上判定一次，各组的均值和标准差仍只使用本组实测值。
  if (scope == "common") {
    selected_valid <- rowSums(!is.na(mat))
    selected_required <- ncol(mat)
  }
  rows <- lapply(levels(group_info$Group), function(g) {
    smp <- group_info$Sample[group_info$Group == g]
    vals <- mat[, smp, drop = FALSE]
    n <- rowSums(!is.na(vals))
    # 联合筛选按每组已选样本数向上取整，再取两项要求的较大值。
    required <- if (scope == "common") selected_required else if (scope == "within") max(2, length(smp)) else
      max(2, if (rule != "percent") min_count, if (rule != "count") ceiling(length(smp) * min_percent / 100))
    mu <- apply(vals, 1, mean, na.rm = TRUE)
    mu[!n] <- NA_real_
    sd <- apply(vals, 1, stats::sd, na.rm = TRUE)
    reason <- rep("", nrow(vals))
    if (scope == "within") reason[n < length(smp)] <- "Incomplete within group"
    if (scope == "available") reason[n < required] <- "Below within-group coverage threshold"
    reason[n < 2] <- "Fewer than two observations"
    reason[n >= 2 & mu <= 0] <- "Non-positive mean"
    if (scope == "common") reason[selected_valid < required] <- "Incomplete across selected samples"
    eligible <- reason == ""
    cv <- rep(NA_real_, length(n))
    cv[eligible] <- 100 * sd[eligible] / mu[eligible]
    if (any(!is.finite(cv[eligible]))) stop("Non-finite CV. Check the linear abundance range.")
    if (range_mode == "legacy") reason[eligible & cv > cv_max] <- "Above legacy cutoff"
    row <- data.frame(ProteinID = rownames(mat), Group = g, CV = cv, N_valid = n, N_samples = length(smp),
               Mean = mu, SD = sd, N_required = required, Valid_Percent = 100 * n / length(smp), Reason = reason, row.names = NULL)
    if (scope == "common") {
      row$Selected_N_valid <- selected_valid
      row$Selected_N_samples <- ncol(mat)
      row$Selected_Valid_Percent <- 100 * selected_valid / ncol(mat)
    }
    row
  })
  detail <- dplyr::bind_rows(rows)
  values <- detail[detail$Reason == "", setdiff(names(detail), "Reason"), drop = FALSE]
  excluded <- detail[detail$Reason != "", , drop = FALSE]
  med <- values |> dplyr::group_by(Group) |> dplyr::summarise(MedianCV = median(CV), .groups = "drop")
  summary <- dplyr::bind_rows(lapply(rows, function(row) {
    # 截断模式的统计分母为纳入数，上限外比例始终以截断前合格数为分母。
    x <- row$CV[row$Reason == ""]
    valid <- sum(is.finite(row$CV))
    above <- sum(row$CV > cv_max, na.rm = TRUE)
    n <- length(x)
    q <- stats::quantile(x, c(.25, .5, .75), names = FALSE)
    s <- data.frame(Group = row$Group[1], Samples = row$N_samples[1], Total_Proteins = nrow(row),
      Valid_CV = valid, Included = n, Excluded = nrow(row) - n, MeanCV = if (n) mean(x) else NA_real_,
      Q1 = q[1], MedianCV = q[2], Q3 = q[3], Above_Plot_Max = above,
      Above_Plot_Max_Percent = if (valid) 100 * above / valid else NA_real_,
      Plot_Max = cv_max, Scope = scope, Range_Mode = range_mode, Coverage_Rule = rule,
      Min_Percent = if (rule %in% c("both", "percent")) min_percent else NA_real_, N_required = row$N_required[1])
    if (rule == "both") s$Min_Count <- min_count
    if (scope == "common") {
      s$Selected_N_samples <- ncol(mat)
      s$Passed_Common <- sum(selected_valid >= selected_required)
    }
    for (k in c(10, 20, 30)) {
      s[[paste0("CV_LE_", k, "_N")]] <- sum(x <= k)
      s[[paste0("CV_LE_", k, "_Percent")]] <- if (n) 100 * mean(x <= k) else NA_real_
    }
    s
  }))
  list(values = values, medians = med, excluded = excluded, summary = summary)
}

plot_cv_ridges <- function(mat, group_info, out_pdf, out_csv, cv_max = 60, width = 3.3, height = 3.3, palette = "npg",
                           scope = "common", range_mode = "full", input_scale = "linear",
                           rule = "both", min_count = if (rule == "both") 3 else 2,
                          min_percent = if (rule == "both") 75 else 50) {
  out <- cv_statistics(mat, group_info, cv_max, scope, range_mode, input_scale, rule, min_count, min_percent)
  paths <- c(values = out_csv, medians = sub("[.]csv$", "_median.csv", out_csv),
             excluded = sub("[.]csv$", "_excluded.csv", out_csv), summary = sub("[.]csv$", "_group_summary.csv", out_csv))
  for (key in names(paths)) data.table::fwrite(out[[key]], paths[[key]])
  p <- cv_ridge_plot(out$values, out$medians, levels(group_info$Group), cv_max, palette, width, height)
  ggplot2::ggsave(out_pdf, p, width = width, height = height)
  invisible(list(files = paths, summary = out$summary))
}

cv_ridge_plot <- function(df, med, groups, cv_max, palette, width, height) {
  cols <- stats::setNames(sci_palette(length(groups), palette), groups)
  groups <- groups[groups %in% med$Group]
  n <- length(groups)
  if (!n) return(ggplot2::ggplot() + ggplot2::theme_void() +
                   ggplot2::annotate("text", x = 0, y = 0, label = "No eligible CV values.\nCheck replicate coverage and filters.", size = 3))
  med$base <- n - match(med$Group, groups)
  vals <- split(df$CV, factor(df$Group, levels = groups))
  # 沿用 ggridges 的联合带宽、取值网格及每组至少 3 个值的条件。
  eligible <- lengths(vals) >= 3L
  p <- ggplot2::ggplot()
  if (any(eligible)) {
    bw <- mean(vapply(vals[lengths(vals) >= 2L], stats::bw.nrd0, numeric(1)))
    curves <- lapply(vals[eligible], stats::density, bw = bw, from = min(df$CV) - 3 * bw,
                     to = max(df$CV) + 3 * bw, n = 512)
    scale <- .8 / max(vapply(curves, function(d) max(d$y), numeric(1)))
    lines <- do.call(rbind, lapply(names(curves), function(g) {
      d <- curves[[g]]
      base <- n - match(g, groups)
      data.frame(Group = g, x = d$x, base = base, y = base + d$y * scale)
    }))
    marks <- med[med$Group %in% names(curves), ]
    marks$top <- marks$base + scale * mapply(function(g, v) {
      d <- curves[[g]]
      stats::approx(d$x, d$y, xout = v)$y
    }, marks$Group, marks$MedianCV)
    p <- p + ggplot2::scale_fill_manual(values = plot_tint(cols, .31)) +
      ggplot2::geom_ribbon(data = lines, ggplot2::aes(x, ymin = base, ymax = y, fill = Group),
                                  stat = "identity", colour = NA) +
      ggplot2::geom_line(data = lines, ggplot2::aes(x, y, colour = Group), linewidth = .55) +
      ggplot2::geom_segment(data = marks, ggplot2::aes(x = MedianCV, xend = MedianCV, y = base, yend = top),
                            linetype = "dashed", linewidth = .45)
  }
  sparse <- med[med$Group %in% groups[!eligible], ]
  if (nrow(sparse)) {
    p <- p + ggplot2::geom_point(data = sparse, ggplot2::aes(MedianCV, base, colour = Group), size = 2) +
      ggplot2::labs(caption = "Point only = median of fewer than 3 values")
  }
  size <- min(3.2, height * 15 / n)
  group_size <- min(size, width * 8 / max(nchar(med$Group, type = "width")))
  # 超出视窗的中位数明确标明，不能将标记钉在边界上。
  med$right <- med$MedianCV > .65 * cv_max
  med$label <- ifelse(med$MedianCV > cv_max, sprintf("Off scale: %.2f%%", med$MedianCV), sprintf("%.2f%%", med$MedianCV))
  p + ggplot2::geom_text(data = med, ggplot2::aes(x = pmin(MedianCV, cv_max) + ifelse(right, -.022, .022) * cv_max,
                          y = base + .12, label = label, hjust = as.numeric(right)),
                          size = size * .88) +
    ggplot2::geom_text(data = med, ggplot2::aes(x = .96 * cv_max, y = base + .37, label = Group),
                       size = group_size, hjust = 1) +
    ggplot2::scale_colour_manual(values = plot_tint(cols, .76, "black")) +
    ggplot2::scale_x_continuous(breaks = seq(0, cv_max, length.out = 5)) +
    ggplot2::scale_y_continuous(breaks = NULL) +
    ggplot2::coord_cartesian(xlim = c(0, cv_max), ylim = c(-.05, n - .08), expand = FALSE) +
    ggplot2::labs(x = "Coefficient of variation (%)", y = NULL) + framed_plot_theme() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_line(colour = "grey84", linewidth = .28),
                   plot.caption = ggplot2::element_text(size = 7, hjust = 0, colour = "#464D54"))
}
