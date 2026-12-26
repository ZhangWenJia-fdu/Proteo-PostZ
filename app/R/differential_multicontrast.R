# V2.2 T7: engine-independent multi-contrast summaries, effect heatmaps,
# standardized exports, and the downstream result interface.
#
# This module consumes completed DAResult objects only.  It never fits a model,
# recalculates P/q values, or joins rows by Gene/Accession/ProteinName.

da2_t7_require_result <- function(result) {
  if (is.null(result) || !inherits(result, "DAResult")) {
    stop("T7 requires a completed DAResult.", call. = FALSE)
  }
  if (!is.data.frame(result$results)) stop("DAResult directed results are not a data frame.", call. = FALSE)
  invisible(result)
}

da2_t7_result_rows <- function(result) {
  da2_t7_require_result(result)
  out <- result$results
  if (!"AnalysisID" %in% names(out)) {
    if (!"ProteinID" %in% names(out)) stop("Standardized directed results require AnalysisID/ProteinID.", call. = FALSE)
    out$AnalysisID <- as.character(out$ProteinID)
  }
  out$AnalysisID <- as.character(out$AnalysisID)
  if (!"ProteinID" %in% names(out)) out$ProteinID <- out$AnalysisID
  if (!"ContrastID" %in% names(out)) stop("Standardized directed results require ContrastID.", call. = FALSE)
  out$ContrastID <- as.character(out$ContrastID)
  out
}

da2_t7_contrast_map <- function(result) {
  rows <- da2_t7_result_rows(result)
  specs <- result$contrasts %||% list()
  ids <- if (length(specs)) {
    vapply(specs, function(x) as.character(x$ContrastID %||% ""), character(1))
  } else {
    unique(rows$ContrastID[nzchar(rows$ContrastID) & !is.na(rows$ContrastID)])
  }
  ids <- ids[nzchar(ids) & !is.na(ids)]
  if (!length(ids)) stop("The completed DA run has no directed ContrastID values.", call. = FALSE)
  rows_out <- lapply(ids, function(id) {
    spec <- specs[[match(id, vapply(specs, function(x) as.character(x$ContrastID %||% ""), character(1)))]]
    hit <- rows[rows$ContrastID == id, , drop = FALSE]
    label <- if (!is.null(spec)) as.character(spec$Label %||% id) else if (nrow(hit) && "Contrast" %in% names(hit)) as.character(hit$Contrast[[1L]]) else id
    data.frame(
      ContrastID = id,
      Contrast = label,
      ContrastLabel = label,
      Kind = if (!is.null(spec)) as.character(spec$Kind %||% "") else "",
      NumeratorGroup = if (!is.null(spec)) as.character(spec$NumeratorGroup %||% NA_character_) else NA_character_,
      DenominatorGroup = if (!is.null(spec)) as.character(spec$DenominatorGroup %||% NA_character_) else NA_character_,
      Direction = if (!is.null(spec)) da2_contrast_direction(spec) else label,
      Method = if (nrow(hit) && "Method" %in% names(hit)) as.character(hit$Method[[1L]]) else as.character(da2_result_engine(result)),
      EffectType = if (nrow(hit) && "EffectType" %in% names(hit)) as.character(hit$EffectType[[1L]]) else NA_character_,
      EffectScale = if (nrow(hit) && "EffectScale" %in% names(hit)) as.character(hit$EffectScale[[1L]]) else NA_character_,
      AdjustmentScope = if (nrow(hit) && "AdjustmentScope" %in% names(hit)) as.character(hit$AdjustmentScope[[1L]]) else "proteins_within_contrast",
      RunID = if (nrow(hit) && "RunID" %in% names(hit)) as.character(hit$RunID[[1L]]) else as.character(result$run$RunID %||% NA_character_),
      stringsAsFactors = FALSE
    )
  })
  do.call(rbind, rows_out)
}

da2_t7_select_contrasts <- function(result, contrast_ids = NULL, reorder = NULL) {
  map <- da2_t7_contrast_map(result)
  ids <- if (is.null(contrast_ids)) map$ContrastID else as.character(contrast_ids)
  ids <- ids[!is.na(ids) & nzchar(ids)]
  if (!length(ids)) stop("Select at least one directed contrast.", call. = FALSE)
  if (anyDuplicated(ids) || any(!ids %in% map$ContrastID)) stop("Selected contrasts must be existing unique ContrastID values.", call. = FALSE)
  if (!is.null(reorder)) {
    reorder <- as.character(reorder)
    if (!identical(sort(reorder), sort(ids))) stop("Contrast reorder must contain exactly the selected ContrastIDs.", call. = FALSE)
    ids <- reorder
  }
  map[match(ids, map$ContrastID), , drop = FALSE]
}

da2_t7_analysis_universe <- function(result, rows = da2_t7_result_rows(result)) {
  eligible <- result$features$eligible %||% character()
  eligible <- as.character(eligible)
  if (!length(eligible)) eligible <- unique(rows$AnalysisID[nzchar(rows$AnalysisID) & !is.na(rows$AnalysisID)])
  unique(eligible)
}

da2_t7_complete_contrast_rows <- function(result, contrast_id, map = da2_t7_contrast_map(result)) {
  rows <- da2_t7_result_rows(result)
  universe <- da2_t7_analysis_universe(result, rows)
  dat <- rows[rows$ContrastID == as.character(contrast_id), , drop = FALSE]
  if (anyDuplicated(dat$AnalysisID)) stop("Standardized directed results contain duplicate AnalysisID rows within ContrastID.", call. = FALSE)
  missing_ids <- setdiff(universe, dat$AnalysisID)
  if (length(missing_ids)) {
    label <- map$Contrast[match(as.character(contrast_id), map$ContrastID)]
    synthetic <- data.frame(
      AnalysisID = missing_ids, ProteinID = missing_ids,
      RunID = as.character(result$run$RunID %||% NA_character_),
      ContrastID = as.character(contrast_id), Contrast = label,
      Method = as.character(da2_result_engine(result)), Effect = NA_real_,
      EffectType = NA_character_, EffectScale = NA_character_, Statistic = NA_real_,
      StatisticType = NA_character_, P.Value = NA_real_, adj.P.Val = NA_real_,
      AdjustmentScope = "proteins_within_contrast", Status = "NotTestable",
      Reason = "missing_standardized_result_row", Regulation = "NotTestable",
      stringsAsFactors = FALSE
    )
    synthetic$.T7SyntheticNotTestable <- TRUE
    dat$.T7SyntheticNotTestable <- FALSE
    for (nm in setdiff(names(dat), names(synthetic))) synthetic[[nm]] <- NA
    for (nm in setdiff(names(synthetic), names(dat))) dat[[nm]] <- NA
    synthetic <- synthetic[, names(dat), drop = FALSE]
    dat <- rbind(dat, synthetic)
  } else if (!".T7SyntheticNotTestable" %in% names(dat)) {
    dat$.T7SyntheticNotTestable <- FALSE
  }
  dat[match(universe, dat$AnalysisID), , drop = FALSE]
}

da2_t7_count_summary <- function(result, contrast_ids = NULL) {
  selected_map <- da2_t7_select_contrasts(result, contrast_ids)
  rows <- lapply(seq_len(nrow(selected_map)), function(i) {
    id <- selected_map$ContrastID[[i]]
    dat <- da2_t7_complete_contrast_rows(result, id, selected_map)
    regulation <- if ("Regulation" %in% names(dat)) as.character(dat$Regulation) else rep(NA_character_, nrow(dat))
    regulation[is.na(regulation) | !nzchar(regulation)] <- "NotTestable"
    state_levels <- c("Up", "Down", "NotSig", "NotTestable")
    counts <- table(factor(regulation, levels = state_levels))
    other <- setdiff(unique(regulation), state_levels)
    status <- if ("Status" %in% names(dat)) as.character(dat$Status) else ifelse(regulation == "NotTestable", "NotTestable", "OK")
    tested_n <- sum(tolower(status) == "ok", na.rm = TRUE)
    data.frame(
      ContrastID = id, Contrast = selected_map$Contrast[[i]], ContrastLabel = selected_map$ContrastLabel[[i]],
      Kind = selected_map$Kind[[i]], NumeratorGroup = selected_map$NumeratorGroup[[i]],
      DenominatorGroup = selected_map$DenominatorGroup[[i]], Direction = selected_map$Direction[[i]],
      Method = selected_map$Method[[i]], EffectType = selected_map$EffectType[[i]], EffectScale = selected_map$EffectScale[[i]],
      EligibleN = nrow(dat), TestedN = tested_n,
      UpN = unname(counts[["Up"]]), DownN = unname(counts[["Down"]]), NotSigN = unname(counts[["NotSig"]]),
      NotTestableN = unname(counts[["NotTestable"]]), OtherN = sum(regulation %in% other),
      OtherStates = paste(other, collapse = ";"), AdjustmentScope = "proteins_within_contrast",
      BHScope = "BH within each contrast", CountInvariant = sum(counts) + sum(regulation %in% other) == nrow(dat),
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

da2_t7_count_plot <- function(counts) {
  if (!is.data.frame(counts) || !nrow(counts)) {
    return(ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::annotate("text", x = 1, y = 1, label = "No directed contrast results available."))
  }
  long <- do.call(rbind, lapply(seq_len(nrow(counts)), function(i) data.frame(
    ContrastID = counts$ContrastID[[i]], Contrast = counts$Contrast[[i]],
    State = c("Up", "Down", "NotSig", "NotTestable"),
    Count = as.numeric(counts[i, c("UpN", "DownN", "NotSigN", "NotTestableN")]), stringsAsFactors = FALSE
  )))
  labels <- stats::setNames(vapply(counts$Contrast, function(x) paste(strwrap(x, width = 24), collapse = "\n"), character(1)), counts$ContrastID)
  tested_note <- paste0("TestedN: ", paste(paste(counts$ContrastID, counts$TestedN, sep = "="), collapse = "; "), "; NotTestableN shown")
  ggplot2::ggplot(long, ggplot2::aes(x = ContrastID, y = Count, fill = State)) +
    ggplot2::geom_col(width = 0.72, color = "white", linewidth = 0.2) +
    ggplot2::scale_x_discrete(labels = labels) +
    ggplot2::scale_fill_manual(values = c(Up = "#B2182B", Down = "#2166AC", NotSig = "#BDBDBD", NotTestable = "#F0F0F0"), drop = FALSE) +
    theme_sci() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 35, hjust = 1)) +
    ggplot2::labs(x = NULL, y = "Protein count", title = "Multi-contrast regulation summary",
                  subtitle = paste("Up/Down/NotSig/NotTestable;", tested_note, "; BH within each contrast"))
}

da2_t7_validate_effect_compatibility <- function(result, contrast_ids = NULL) {
  selected <- da2_t7_select_contrasts(result, contrast_ids)
  rows <- da2_t7_result_rows(result)
  used <- rows[rows$ContrastID %in% selected$ContrastID, , drop = FALSE]
  method <- unique(as.character(used$Method[!is.na(used$Method) & nzchar(used$Method)]))
  type <- unique(as.character(used$EffectType[!is.na(used$EffectType) & nzchar(used$EffectType)]))
  scale <- unique(as.character(used$EffectScale[!is.na(used$EffectScale) & nzchar(used$EffectScale)]))
  run_ids <- unique(as.character(used$RunID[!is.na(used$RunID) & nzchar(used$RunID)]))
  if (!length(method)) method <- as.character(da2_result_engine(result))
  if (!length(type)) type <- NA_character_
  if (!length(scale)) scale <- NA_character_
  if (!length(run_ids)) run_ids <- as.character(result$run$RunID %||% "")
  issues <- character()
  if (length(method) > 1L) issues <- c(issues, "Selected contrasts use more than one Method.")
  if (length(type) > 1L) issues <- c(issues, "Selected contrasts use incompatible EffectType values.")
  if (length(scale) > 1L) issues <- c(issues, "Selected contrasts use incompatible EffectScale values.")
  if (length(run_ids) > 1L) issues <- c(issues, "Selected contrasts do not belong to one completed DA run.")
  list(valid = !length(issues), issues = issues, Method = method[[1L]], EffectType = type[[1L]],
       EffectScale = scale[[1L]], RunID = run_ids[[1L]], ContrastIDs = selected$ContrastID,
       contrast_map = selected)
}

da2_t7_select_analysis_ids <- function(result, contrast_ids, mode = c("significant_union", "selected_ids", "all_eligible"),
                                        selected_ids = NULL, top_n = 50L) {
  mode <- match.arg(mode)
  selected_map <- da2_t7_select_contrasts(result, contrast_ids)
  universe <- da2_t7_analysis_universe(result)
  if (mode == "selected_ids") {
    ids <- unique(intersect(as.character(selected_ids %||% character()), universe))
    return(list(mode = mode, analysis_ids = ids, universe = universe, top_n = top_n, empty_reason = if (length(ids)) "" else "No selected AnalysisID is in the eligible universe."))
  }
  if (mode == "all_eligible") {
    ids <- universe
  } else {
    rows <- da2_t7_result_rows(result)
    rows <- rows[rows$ContrastID %in% selected_map$ContrastID & rows$AnalysisID %in% universe, , drop = FALSE]
    if (!"Regulation" %in% names(rows)) stop("Significant-union selection requires standardized Regulation.", call. = FALSE)
    rows <- rows[as.character(rows$Regulation) %in% c("Up", "Down"), , drop = FALSE]
    if (!nrow(rows)) ids <- character() else {
      score <- lapply(universe, function(id) {
        x <- rows[rows$AnalysisID == id, , drop = FALSE]
        q <- if ("adj.P.Val" %in% names(x)) suppressWarnings(as.numeric(x$adj.P.Val)) else NA_real_
        e <- if ("Effect" %in% names(x)) suppressWarnings(as.numeric(x$Effect)) else NA_real_
        c(min_q = if (any(is.finite(q))) min(q[is.finite(q)]) else Inf,
          max_abs_effect = if (any(is.finite(e))) max(abs(e[is.finite(e)])) else -Inf)
      })
      score_df <- data.frame(AnalysisID = universe, do.call(rbind, score), stringsAsFactors = FALSE)
      score_df <- score_df[score_df$AnalysisID %in% rows$AnalysisID, , drop = FALSE]
      score_df <- score_df[order(score_df$min_q, -score_df$max_abs_effect, score_df$AnalysisID), , drop = FALSE]
      ids <- score_df$AnalysisID
    }
  }
  top_n <- if (is.null(top_n)) NULL else suppressWarnings(as.integer(top_n))
  if (!is.null(top_n) && (length(top_n) != 1L || is.na(top_n) || top_n < 0L)) stop("T7 top_n must be NULL or a non-negative integer.", call. = FALSE)
  if (!is.null(top_n)) ids <- head(ids, top_n)
  list(mode = mode, analysis_ids = ids, universe = universe, top_n = top_n,
       empty_reason = if (length(ids)) "" else if (mode == "significant_union") "No proteins are classified Up or Down in the selected contrasts under their own within-contrast BH families." else "The selected AnalysisID set is empty.")
}

da2_t7_effect_matrix <- function(result, contrast_ids = NULL, analysis_ids = NULL) {
  selected_map <- da2_t7_select_contrasts(result, contrast_ids)
  compatibility <- da2_t7_validate_effect_compatibility(result, selected_map$ContrastID)
  if (!isTRUE(compatibility$valid)) stop(paste(compatibility$issues, collapse = " "), call. = FALSE)
  universe <- da2_t7_analysis_universe(result)
  ids <- if (is.null(analysis_ids)) universe else unique(intersect(as.character(analysis_ids), universe))
  mat <- matrix(NA_real_, nrow = length(ids), ncol = nrow(selected_map), dimnames = list(ids, selected_map$ContrastID))
  regulation <- matrix(NA_character_, nrow = length(ids), ncol = nrow(selected_map), dimnames = list(ids, selected_map$ContrastID))
  rows <- da2_t7_result_rows(result)
  for (j in seq_len(nrow(selected_map))) {
    dat <- rows[rows$ContrastID == selected_map$ContrastID[[j]], , drop = FALSE]
    dat <- dat[match(ids, dat$AnalysisID), , drop = FALSE]
    ok <- !is.na(dat$AnalysisID)
    if ("Status" %in% names(dat)) ok <- ok & tolower(as.character(dat$Status)) == "ok"
    if ("Effect" %in% names(dat)) {
      effects <- suppressWarnings(as.numeric(dat$Effect))
      ok <- ok & is.finite(effects)
      mat[ok, j] <- effects[ok]
    } else {
      ok[] <- FALSE
    }
    if ("Regulation" %in% names(dat)) regulation[ok, j] <- as.character(dat$Regulation[ok])
    regulation[!ok & !is.na(dat$AnalysisID), j] <- "NotTestable"
  }
  significance <- ifelse(is.na(regulation), NA, regulation %in% c("Up", "Down"))
  annotations <- da2_t7_analysis_annotations(result, ids, rows)
  list(AnalysisID = ids, ContrastID = selected_map$ContrastID, values = mat, effects = mat,
       regulation = regulation, significance = significance, annotations = annotations,
       contrast_map = selected_map, compatibility = compatibility, row_order = ids)
}

da2_t7_analysis_annotations <- function(result, analysis_ids, rows = da2_t7_result_rows(result)) {
  ids <- as.character(analysis_ids)
  first <- rows[match(ids, rows$AnalysisID), , drop = FALSE]
  get_col <- function(nms) if (nms %in% names(first)) as.character(first[[nms]]) else rep(NA_character_, length(ids))
  data.frame(AnalysisID = ids, Gene = get_col("Gene"), Accession = get_col("Accession"),
             ProteinName = get_col("ProteinName"), ProteinGroup = get_col("ProteinGroup"),
             stringsAsFactors = FALSE)
}

da2_t7_prepare_heatmap <- function(result, contrast_ids = NULL, selection_mode = c("significant_union", "selected_ids", "all_eligible"),
                                    selected_ids = NULL, top_n = 50L, row_cluster = FALSE, col_cluster = FALSE) {
  selection <- da2_t7_select_analysis_ids(result, contrast_ids, selection_mode, selected_ids, top_n)
  matrix_obj <- da2_t7_effect_matrix(result, contrast_ids, selection$analysis_ids)
  values <- matrix_obj$values
  row_order <- rownames(values)
  col_order <- colnames(values)
  clustering_note <- "Clustering off; stable AnalysisID/selection order preserved."
  complete_rows <- if (nrow(values)) apply(is.finite(values), 1L, all) else logical()
  if (isTRUE(row_cluster) && sum(complete_rows) >= 2L) {
    clustered <- rownames(values)[complete_rows][stats::hclust(stats::dist(values[complete_rows, , drop = FALSE]), method = "complete")$order]
    row_order <- c(clustered, setdiff(rownames(values), clustered))
    clustering_note <- "Rows with finite effects in every selected contrast were clustered; unavailable rows remain at the bottom without imputation."
  } else if (isTRUE(row_cluster)) {
    clustering_note <- "Row clustering unavailable: fewer than two complete-effect rows; no NA values were imputed."
  }
  if (isTRUE(col_cluster) && sum(complete_rows) >= 1L && ncol(values) >= 2L) {
    col_order <- colnames(values)[stats::hclust(stats::dist(t(values[complete_rows, , drop = FALSE])), method = "complete")$order]
    clustering_note <- paste(clustering_note, "Columns were clustered using complete-effect rows only.")
  } else if (isTRUE(col_cluster)) {
    clustering_note <- paste(clustering_note, "Column clustering unavailable; no complete-effect basis was available.")
  }
  ordered_values <- values[row_order, col_order, drop = FALSE]
  long <- expand.grid(AnalysisID = rownames(ordered_values), ContrastID = colnames(ordered_values), stringsAsFactors = FALSE)
  long$Effect <- as.numeric(ordered_values[cbind(match(long$AnalysisID, rownames(ordered_values)), match(long$ContrastID, colnames(ordered_values)))])
  long$Regulation <- as.character(matrix_obj$regulation[cbind(match(long$AnalysisID, rownames(matrix_obj$regulation)), match(long$ContrastID, colnames(matrix_obj$regulation)))])
  annotation <- matrix_obj$annotations[match(row_order, matrix_obj$annotations$AnalysisID), , drop = FALSE]
  list(values = values, ordered_values = ordered_values, long = long, annotations = annotation,
       selection = selection, contrast_map = matrix_obj$contrast_map[match(col_order, matrix_obj$contrast_map$ContrastID), , drop = FALSE],
       compatibility = matrix_obj$compatibility, row_order = row_order, col_order = col_order,
       clustering_note = clustering_note, empty = !length(row_order), empty_reason = selection$empty_reason)
}

da2_t7_effect_heatmap_plot <- function(prepared) {
  if (isTRUE(prepared$empty) || !nrow(prepared$long)) {
    return(ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::annotate("text", x = 1, y = 1, label = prepared$empty_reason %||% "No proteins selected for the effect heatmap."))
  }
  finite <- prepared$long$Effect[is.finite(prepared$long$Effect)]
  lim <- if (length(finite)) max(abs(finite)) else 1
  lim <- max(lim, 1e-8)
  labels <- stats::setNames(vapply(prepared$contrast_map$Contrast, function(x) paste(strwrap(x, width = 26), collapse = "\n"), character(1)), prepared$contrast_map$ContrastID)
  prepared$long$AnalysisID <- factor(prepared$long$AnalysisID, levels = rev(prepared$row_order))
  prepared$long$ContrastID <- factor(prepared$long$ContrastID, levels = prepared$col_order)
  ggplot2::ggplot(prepared$long, ggplot2::aes(x = ContrastID, y = AnalysisID, fill = Effect)) +
    ggplot2::geom_tile(color = "white", linewidth = 0.18) +
    ggplot2::scale_x_discrete(labels = labels, drop = FALSE) +
    ggplot2::scale_fill_gradient2(low = "#2166AC", mid = "white", high = "#B2182B", midpoint = 0, limits = c(-lim, lim), na.value = "#D9D9D9", name = "Effect") +
    theme_sci() + ggplot2::theme(axis.text.x = ggplot2::element_text(angle = 45, hjust = 1), axis.title = ggplot2::element_blank(), axis.text.y = ggplot2::element_text(size = 7)) +
    ggplot2::labs(title = "Contrast Effect heatmap", subtitle = paste0("", prepared$compatibility$Method, "; ", prepared$compatibility$EffectScale, "; ", length(prepared$col_order), " contrast(s); BH within each contrast"))
}

da2_t7_downstream_result <- function(result, contrast_ids = NULL, analysis_ids = NULL) {
  selected_map <- da2_t7_select_contrasts(result, contrast_ids)
  mat <- da2_t7_effect_matrix(result, selected_map$ContrastID, analysis_ids)
  rows <- da2_t7_result_rows(result)
  rows <- rows[rows$ContrastID %in% selected_map$ContrastID, , drop = FALSE]
  rows <- rows[order(match(rows$ContrastID, selected_map$ContrastID), match(rows$AnalysisID, mat$AnalysisID)), , drop = FALSE]
  for (field in c("ContrastLabel", "Kind", "NumeratorGroup", "DenominatorGroup", "Direction")) {
    rows[[field]] <- selected_map[[field]][match(rows$ContrastID, selected_map$ContrastID)]
  }
  structure(list(
    run = result$run, method = mat$compatibility$Method, effect_type = mat$compatibility$EffectType,
    effect_scale = mat$compatibility$EffectScale, adjustment_scope = "BH within each contrast",
    contrast_ids = selected_map$ContrastID, contrast_map = selected_map,
    analysis_ids = mat$AnalysisID, directed_results = rows, results = rows,
    overall = result$overall %||% data.frame(), annotations = mat$annotations,
    effect_matrix = mat$effects, regulation_matrix = mat$regulation,
    significance_mask = mat$significance, provenance = list(run = result$run,
      input = result$input_provenance, design = result$design,
      method = mat$compatibility$Method, effect_type = mat$compatibility$EffectType,
      effect_scale = mat$compatibility$EffectScale, adjustment_scope = "BH within each contrast")
  ), class = c("DA2DownstreamResult", "list"))
}

da2_t7_safe_write_csv <- function(x, path) {
  if (!is.data.frame(x)) x <- as.data.frame(x, stringsAsFactors = FALSE)
  if (!ncol(x)) x <- data.frame(Message = character(), stringsAsFactors = FALSE)
  data.table::fwrite(x, path, na = "NA")
  path
}

da2_t7_write_exports <- function(result, output_dir, contrast_ids = NULL, selection_mode = "significant_union",
                                  selected_ids = NULL, top_n = 50L, row_cluster = FALSE, col_cluster = FALSE,
                                  width = 8, height = 8, export_csv = TRUE) {
  selected_map <- da2_t7_select_contrasts(result, contrast_ids)
  downstream <- da2_t7_downstream_result(result, selected_map$ContrastID)
  counts <- da2_t7_count_summary(result, selected_map$ContrastID)
  heatmap <- da2_t7_prepare_heatmap(result, selected_map$ContrastID, selection_mode, selected_ids, top_n, row_cluster, col_cluster)
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  pdf_heatmap <- file.path(output_dir, "da2_t7_contrast_effect_heatmap.pdf")
  pdf_counts <- file.path(output_dir, "da2_t7_contrast_counts.pdf")
  ggplot2::ggsave(pdf_heatmap, da2_t7_effect_heatmap_plot(heatmap), width = max(as.numeric(width), 4), height = max(as.numeric(height), 3))
  ggplot2::ggsave(pdf_counts, da2_t7_count_plot(counts), width = max(as.numeric(width), 5), height = max(as.numeric(height) * 0.55, 3.3))
  csvs <- character()
  if (isTRUE(export_csv)) {
    write_one <- function(x, name) { path <- file.path(output_dir, name); da2_t7_safe_write_csv(x, path); csvs <<- c(csvs, path); path }
    write_one(downstream$directed_results, "da2_t7_directed_results.csv")
    write_one(counts, "da2_t7_count_summary.csv")
    matrix_df <- data.frame(AnalysisID = rownames(heatmap$ordered_values), as.data.frame(heatmap$ordered_values, check.names = FALSE), check.names = FALSE)
    regulation_df <- data.frame(AnalysisID = rownames(heatmap$ordered_values), as.data.frame(downstream$regulation_matrix[rownames(heatmap$ordered_values), selected_map$ContrastID, drop = FALSE], check.names = FALSE), check.names = FALSE)
    significance_df <- data.frame(AnalysisID = rownames(heatmap$ordered_values), as.data.frame(downstream$significance_mask[rownames(heatmap$ordered_values), selected_map$ContrastID, drop = FALSE], check.names = FALSE), check.names = FALSE)
    write_one(matrix_df, "da2_t7_effect_matrix.csv")
    write_one(regulation_df, "da2_t7_regulation_matrix.csv")
    write_one(significance_df, "da2_t7_significance_mask.csv")
    write_one(selected_map, "da2_t7_contrast_map.csv")
    write_one(heatmap$annotations, "da2_t7_analysis_map.csv")
    write_one(result$design$sample_table %||% data.frame(), "da2_t7_design_samples.csv")
    eligible <- data.frame(AnalysisID = da2_t7_analysis_universe(result), stringsAsFactors = FALSE)
    excluded <- result$features$excluded %||% data.frame()
    if (is.data.frame(excluded) && nrow(excluded)) eligible <- rbind(eligible, excluded)
    write_one(eligible, "da2_t7_eligible_universe.csv")
    write_one(result$overall %||% data.frame(), "da2_t7_overall_results.csv")
    if (is.data.frame(result$native$contrast)) write_one(result$native$contrast, "da2_t7_native_contrast.csv")
    if (is.data.frame(result$native$overall)) write_one(result$native$overall, "da2_t7_native_overall.csv")
  }
  provenance <- list(
    RunID = as.character(result$run$RunID %||% NA_character_), Engine = da2_result_engine(result),
    Method = downstream$method, EffectType = downstream$effect_type, EffectScale = downstream$effect_scale,
    ContrastIDs = selected_map$ContrastID, ContrastLabels = selected_map$ContrastLabel,
    Selection = heatmap$selection, RowOrder = heatmap$row_order, ColumnOrder = heatmap$col_order,
    Clustering = list(row = isTRUE(row_cluster), column = isTRUE(col_cluster), note = heatmap$clustering_note),
    AdjustmentScope = "proteins_within_contrast", BHScope = "BH within each contrast",
    NotTestableEffectCell = "NA; unavailable, not zero", OverallSeparate = TRUE,
    InputProvenance = da2_strip_runtime_paths(result$input_provenance %||% list())
  )
  provenance_path <- file.path(output_dir, "da2_t7_provenance.json")
  if (requireNamespace("jsonlite", quietly = TRUE)) jsonlite::write_json(provenance, provenance_path, pretty = TRUE, auto_unbox = TRUE, na = "null")
  else writeLines(c("ProteoPostZ T7 provenance", capture.output(str(provenance))), provenance_path, useBytes = TRUE)
  list(pdf = c(counts = pdf_counts, heatmap = pdf_heatmap), csv = csvs, provenance = provenance_path,
       counts = counts, heatmap = heatmap, downstream = downstream)
}

# Short aliases keep future modules independent of GUI naming.
da2_multicontrast_counts <- da2_t7_count_summary
da2_contrast_effect_matrix <- da2_t7_effect_matrix
da2_prepare_contrast_effect_heatmap <- da2_t7_prepare_heatmap
da2_multicontrast_downstream <- da2_t7_downstream_result
da2_write_multicontrast_exports <- da2_t7_write_exports
