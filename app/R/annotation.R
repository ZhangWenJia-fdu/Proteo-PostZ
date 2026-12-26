# Offline physicochemical annotation analysis
physicochemical_distribution_plot <- function(df, prop, palette, width = 3.3, sqrt_axis = FALSE) {
  all_groups <- if (is.factor(df$Group)) levels(df$Group) else unique(as.character(df$Group))
  groups <- intersect(all_groups, as.character(df$Group))
  df$Group <- factor(df$Group, levels = groups)
  cols <- stats::setNames(sci_palette(length(all_groups), palette), all_groups)
  # 每个属性单独判断，常量组和单值组直接标出观测位置，不估计密度。
  varied <- df |>
    dplyr::group_by(Group) |>
    dplyr::filter(dplyr::n_distinct(.data[[prop]]) >= 2L) |>
    dplyr::ungroup()
  sparse <- df[!df$Group %in% varied$Group, , drop = FALSE]
  p <- ggplot2::ggplot(df, ggplot2::aes(Group, .data[[prop]], fill = Group, colour = Group))
  if (nrow(varied)) {
    p <- p + ggplot2::geom_violin(data = varied, trim = TRUE, width = .82, linewidth = .45) +
      ggplot2::geom_boxplot(data = varied, width = .13, staplewidth = .6, fill = "white",
                            colour = "#20252B", linewidth = .35, median.linewidth = .65,
                            outlier.size = .28, outlier.stroke = 0, outlier.alpha = .32)
  }
  if (nrow(sparse)) {
    p <- p + ggplot2::geom_point(data = sparse[!duplicated(sparse$Group), , drop = FALSE],
                                shape = 21, size = 2, stroke = 0.35) +
      ggplot2::labs(caption = "Point only = one distinct value")
  }
  title <- switch(prop, MW = "Molecular weight", Length = "Sequence length (aa)",
                  pI = "Isoelectric point (pI)", GRAVY = "GRAVY", prop)
  # 仅在统计图层计算完毕后压缩长尾，刻度和所有统计仍用原值。
  ticks <- ggplot2::waiver()
  if (sqrt_axis && prop %in% c("MW", "Length") && all(df[[prop]] >= 0)) {
    p <- p + ggplot2::coord_transform(y = "sqrt")
    title <- paste0(title, " (square-root axis)")
    ticks <- function(limits) {
      major <- pretty(limits, n = 4)
      minor <- pretty(c(0, diff(major)[1]), n = 3)
      sort(unique(c(major, minor[minor > 0 & minor < diff(major)[1]])))
    }
  }
  p + ggplot2::scale_x_discrete(limits = groups) +
    ggplot2::scale_fill_manual(values = plot_tint(cols, .46)) +
    ggplot2::scale_colour_manual(values = plot_tint(cols, .76, "black")) +
    ggplot2::scale_y_continuous(breaks = ticks, labels = function(x) format(x, big.mark = ",", trim = TRUE, scientific = FALSE)) +
    ggplot2::labs(x = NULL, y = title) + framed_plot_theme() + group_axis_theme(groups, width) +
    ggplot2::theme(plot.caption = ggplot2::element_text(size = 7, colour = "#464D54", hjust = 0))
}

run_physicochemical <- function(sets, annotation_file, outdir, width = 3.3, height = 3.3, palette = "npg", sqrt_axis = FALSE) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  ann <- data.table::fread(annotation_file, data.table = FALSE)
  required <- c("Accession", "GRAVY", "TM_helices", "Subcellular_class", "MW", "pI", "Length")
  miss <- setdiff(required, colnames(ann))
  if (length(miss) > 0) stop("Annotation table missing columns: ", paste(miss, collapse = ", "))
  if (is.null(names(sets)) || any(!nzchar(names(sets)))) stop("Physicochemical analysis requires non-empty experimental group labels.")
  names(sets) <- as.character(names(sets))
  long <- dplyr::bind_rows(lapply(names(sets), function(g) data.frame(Group = g, Accession = sets[[g]], stringsAsFactors = FALSE))) |>
    dplyr::left_join(ann, by = "Accession")
  coverage <- dplyr::bind_rows(lapply(names(sets), function(g) {
    ids <- unique(as.character(sets[[g]])); ids <- ids[!is.na(ids) & nzchar(ids)]
    matched <- sum(ids %in% as.character(ann$Accession))
    data.frame(Group = g, Queried_Proteins = length(ids), Matched_Proteins = matched, Unmatched_Proteins = length(ids) - matched, Match_Percent = if (length(ids)) 100 * matched / length(ids) else NA_real_, stringsAsFactors = FALSE)
  }))
  data.table::fwrite(coverage, file.path(outdir, "annotation_mapping_coverage.csv"))
  if (sum(coverage$Matched_Proteins) == 0) stop("No proteins could be matched to the selected annotation table/species. Check annotation species / ProteinID compatibility.", call. = FALSE)
  tm_status <- if ("AnnotationStatus" %in% colnames(long)) as.character(long$AnnotationStatus) else rep(NA_character_, nrow(long))
  if ("TM_helices" %in% colnames(long)) long$TM_helices[!is.na(tm_status) & tm_status == "not_found_in_uniprot"] <- NA
  data.table::fwrite(long, file.path(outdir, "detected_proteins_annotations_long.csv"))
  props <- c("GRAVY", "MW", "pI", "Length")
  for (prop in props) {
    df <- long |> dplyr::filter(is.finite(.data[[prop]]))
    if (nrow(df) == 0) next
    df$Group <- factor(df$Group, levels = names(sets))
    p <- physicochemical_distribution_plot(df, prop, palette, width, sqrt_axis)
    ggplot2::ggsave(file.path(outdir, paste0(prop, "_distribution.pdf")), p, width = width, height = height)
  }
  tm_df <- long |>
    dplyr::mutate(
      TM_helices_numeric = suppressWarnings(as.numeric(TM_helices)),
      TM_valid_annotation = !is.na(TM_helices_numeric) & (is.na(tm_status) | tm_status != "not_found_in_uniprot"),
      TM_category = dplyr::case_when(
        TM_valid_annotation & TM_helices_numeric == 0 ~ "0",
        TM_valid_annotation & TM_helices_numeric == 1 ~ "1",
        TM_valid_annotation & TM_helices_numeric == 2 ~ "2",
        TM_valid_annotation & TM_helices_numeric >= 3 ~ ">=3",
        TRUE ~ NA_character_
      )
    ) |>
    dplyr::filter(TM_valid_annotation, !is.na(TM_category))
  if (nrow(tm_df) > 0) {
    tm_levels <- c("0", "1", "2", ">=3")
    tm_tab <- tm_df |>
      dplyr::count(Group, TM_category, name = "protein_count") |>
      tidyr::complete(Group, TM_category = tm_levels, fill = list(protein_count = 0)) |>
      dplyr::group_by(Group) |>
      dplyr::mutate(
        denominator = sum(protein_count),
        proportion = dplyr::if_else(denominator > 0, protein_count / denominator, NA_real_)
      ) |>
      dplyr::ungroup() |>
      dplyr::mutate(TM_category = factor(TM_category, levels = tm_levels)) |>
      dplyr::arrange(Group, TM_category)
    data.table::fwrite(tm_tab, file.path(outdir, "TM_helices_category_proportions.csv"))
    cols <- sci_palette(length(tm_levels), palette)
    names(cols) <- tm_levels
    p <- ggplot2::ggplot(tm_tab, ggplot2::aes(Group, proportion, fill = TM_category)) +
      ggplot2::scale_x_discrete(limits = intersect(names(sets), tm_tab$Group)) +
      ggplot2::geom_col(width = .62, colour = "white", linewidth = .25) +
      ggplot2::scale_fill_manual(values = plot_tint(cols, .78), drop = FALSE) +
      ggplot2::scale_y_continuous(labels = function(x) paste0(round(x * 100), "%"), limits = c(0, 1), expand = ggplot2::expansion(mult = c(0, 0.02))) +
      framed_plot_theme("bottom") + group_axis_theme(unique(tm_tab$Group), width) +
      ggplot2::labs(x = NULL, y = "Proportion", fill = "TM helices")
    ggplot2::ggsave(file.path(outdir, "TM_helices_category_proportions.pdf"), p, width = width, height = height)
  }
  if (any(!is.na(long$Subcellular_class))) {
    tab <- long |>
      dplyr::filter(!is.na(Subcellular_class), Subcellular_class != "") |>
      dplyr::count(Group, Subcellular_class) |>
      dplyr::group_by(Group) |>
      dplyr::mutate(
        denominator = sum(n),
        proportion = dplyr::if_else(denominator > 0, n / denominator, NA_real_),
        label = dplyr::if_else(proportion >= 0.06, sprintf("%.1f%%\nn=%s", proportion * 100, n), NA_character_)
      ) |>
      dplyr::ungroup()
    data.table::fwrite(tab, file.path(outdir, "Subcellular_class_counts.csv"))
    # Labels below 6% are hidden because narrow stacked segments tend to overlap.
    p <- ggplot2::ggplot(tab, ggplot2::aes(Group, proportion, fill = Subcellular_class)) +
      ggplot2::scale_x_discrete(limits = intersect(names(sets), tab$Group)) +
      ggplot2::geom_col(width = .62, colour = "white", linewidth = .25) +
      ggplot2::geom_text(ggplot2::aes(label = label), position = ggplot2::position_stack(vjust = 0.5), size = 2.1, lineheight = .92, na.rm = TRUE) +
      ggplot2::scale_y_continuous(labels = function(x) paste0(round(x * 100), "%"), limits = c(0, 1), expand = ggplot2::expansion(mult = c(0, 0.02))) +
      ggplot2::scale_fill_discrete(l = 78, c = 65) +
      framed_plot_theme("bottom") + group_axis_theme(unique(tab$Group), width) +
      ggplot2::guides(fill = ggplot2::guide_legend(ncol = if (width < 4.5) 2 else 3, byrow = TRUE)) +
      ggplot2::labs(x = NULL, y = "Fraction", fill = NULL)
    ggplot2::ggsave(file.path(outdir, "Subcellular_class_distribution.pdf"), p, width = width, height = height)
  }
  invisible(list(data = long, coverage = coverage))
}
