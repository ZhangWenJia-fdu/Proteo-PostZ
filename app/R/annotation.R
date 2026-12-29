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

read_phys_annotation <- function(path) {
  sep <- switch(tolower(tools::file_ext(path)), csv = ",", tsv = "\t",
                stop("Choose a CSV or TSV annotation file."))
  # 按字符读取以保留编号前导零和 CSV 引号，逐列验证数值。
  ann <- read.table(path, sep = sep, header = TRUE, quote = '"', comment.char = "",
                    colClasses = "character", check.names = FALSE, row.names = NULL,
                    fileEncoding = "UTF-8-BOM", na.strings = c("", "NA"), fill = FALSE)
  required <- c("Accession", "GRAVY", "TM_helices", "Subcellular_class", "MW", "pI", "Length")
  miss <- setdiff(required, names(ann))
  if (length(miss)) stop("Annotation table missing columns (case-sensitive): ", paste(miss, collapse = ", "))
  if (!nrow(ann) || anyDuplicated(names(ann))) stop("Annotation table requires rows and unique headers.")
  ann$Accession <- trimws(ann$Accession)
  if (anyNA(ann$Accession) || any(!nzchar(ann$Accession))) stop("Blank Accession in annotation table.")
  dup <- anyDuplicated(ann$Accession)
  if (dup) stop("Duplicate Accession: ", ann$Accession[dup])
  for (key in c("GRAVY", "TM_helices", "MW", "pI", "Length")) {
    x <- trimws(ann[[key]])
    x[x %in% c("", "NA")] <- NA_character_
    v <- suppressWarnings(as.numeric(x))
    bad <- !is.na(x) & !is.finite(v)
    if (key %in% c("Length", "TM_helices")) bad <- bad | (!is.na(v) & v != floor(v))
    if (key %in% c("Length", "MW")) bad <- bad | (!is.na(v) & v <= 0)
    if (key == "TM_helices") bad <- bad | (!is.na(v) & v < 0)
    if (key == "pI") bad <- bad | (!is.na(v) & (v < 0 | v > 14))
    if (any(bad)) stop("Invalid ", key, " for Accession ", ann$Accession[which(bad)[1]])
    ann[[key]] <- v
  }
  # 旧表可包含未命中的占位行；保留自定义定位类别。
  if ("AnnotationStatus" %in% names(ann))
    ann <- ann[!ann$AnnotationStatus %in% "not_found_in_uniprot", , drop = FALSE]
  if ("TMStatus" %in% names(ann))
    ann$TM_helices[!ann$TMStatus %in% "valid"] <- NA_real_
  loc <- trimws(ann$Subcellular_class)
  loc[is.na(loc) | loc == ""] <- "Unknown"
  ann$Subcellular_class <- loc
  if ("Group" %in% names(ann)) names(ann) <- make.unique(c("Group", names(ann)))[-1]
  ann
}

run_physicochemical <- function(sets, annotation_file, outdir, width = 3.3, height = 3.3, palette = "npg", sqrt_axis = FALSE) {
  dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
  ann <- read_phys_annotation(annotation_file)
  if (is.null(names(sets)) || any(!nzchar(names(sets)))) stop("Physicochemical analysis requires non-empty experimental group labels.")
  sets <- lapply(sets, function(x) unique(as.character(x[!is.na(x) & nzchar(x)])))
  long <- dplyr::bind_rows(lapply(names(sets), function(g) data.frame(Group = rep(g, length(sets[[g]])), Accession = sets[[g]], stringsAsFactors = FALSE))) |>
    dplyr::left_join(ann, by = "Accession")
  coverage <- dplyr::bind_rows(lapply(names(sets), function(g) {
    ids <- unique(as.character(sets[[g]])); ids <- ids[!is.na(ids) & nzchar(ids)]
    matched <- sum(ids %in% as.character(ann$Accession))
    data.frame(Group = g, Queried_Proteins = length(ids), Matched_Proteins = matched, Unmatched_Proteins = length(ids) - matched, Match_Percent = if (length(ids)) 100 * matched / length(ids) else NA_real_, stringsAsFactors = FALSE)
  }))
  data.table::fwrite(coverage, file.path(outdir, "annotation_mapping_coverage.csv"))
  if (sum(coverage$Matched_Proteins) == 0) stop("No proteins could be matched to the selected annotation table/species. Check annotation species / ProteinID compatibility.", call. = FALSE)
  data.table::fwrite(long, file.path(outdir, "detected_proteins_annotations_long.csv"))
  props <- c("GRAVY", "MW", "pI", "Length")
  # 同一目录再次分析时，只向预览和导出返回本轮生成的文件。
  pdfs <- character()
  csvs <- c("annotation_mapping_coverage.csv", "detected_proteins_annotations_long.csv")
  for (prop in props) {
    df <- long |> dplyr::filter(is.finite(.data[[prop]]))
    if (nrow(df) == 0) next
    pdfs <- c(pdfs, paste0(prop, "_distribution.pdf"))
    df$Group <- factor(df$Group, levels = names(sets))
    p <- physicochemical_distribution_plot(df, prop, palette, width, sqrt_axis)
    ggplot2::ggsave(file.path(outdir, paste0(prop, "_distribution.pdf")), p, width = width, height = height)
  }
  tm_df <- long |>
    dplyr::mutate(
      TM_helices_numeric = TM_helices,
      TM_valid_annotation = !is.na(TM_helices_numeric),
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
    pdfs <- c(pdfs, "TM_helices_category_proportions.pdf")
    csvs <- c(csvs, "TM_helices_category_proportions.csv")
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
      ggplot2::scale_y_continuous(labels = function(x) paste0(round(x * 100), "%"), limits = c(0, 1), oob = scales::squish, expand = ggplot2::expansion(mult = c(0, 0.02))) +
      framed_plot_theme("bottom") + group_axis_theme(unique(tm_tab$Group), width) +
      ggplot2::labs(x = NULL, y = "Proportion", fill = "TM regions")
    ggplot2::ggsave(file.path(outdir, "TM_helices_category_proportions.pdf"), p, width = width, height = height)
  }
  if (any(!is.na(long$Subcellular_class))) {
    pdfs <- c(pdfs, "Subcellular_class_distribution.pdf")
    csvs <- c(csvs, "Subcellular_class_counts.csv")
    tab <- long |>
      dplyr::filter(!is.na(Subcellular_class), Subcellular_class != "") |>
      dplyr::count(Group, Subcellular_class) |>
      tidyr::complete(Group, Subcellular_class, fill = list(n = 0L)) |>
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
      ggplot2::scale_y_continuous(labels = function(x) paste0(round(x * 100), "%"), limits = c(0, 1), oob = scales::squish, expand = ggplot2::expansion(mult = c(0, 0.02))) +
      ggplot2::scale_fill_discrete(l = 78, c = 65) +
      framed_plot_theme("bottom") + group_axis_theme(unique(tab$Group), width) +
      ggplot2::guides(fill = ggplot2::guide_legend(ncol = if (width < 4.5) 2 else 3, byrow = TRUE)) +
      ggplot2::labs(x = NULL, y = "Fraction", fill = NULL)
    ggplot2::ggsave(file.path(outdir, "Subcellular_class_distribution.pdf"), p, width = width, height = height)
  }
  invisible(list(data = long, coverage = coverage, pdfs = file.path(outdir, pdfs), csvs = file.path(outdir, csvs)))
}
