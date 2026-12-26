# Reusable Shiny UI helpers and analysis-card layout

is_valid_preview_file <- function(path) {
  if (!is.character(path) || length(path) != 1L || is.na(path) || !nzchar(path)) return(FALSE)
  isTRUE(file.exists(path)) && !isTRUE(dir.exists(path))
}

preview_file_or_null <- function(path) {
  if (is_valid_preview_file(path)) path else NULL
}

existing_files <- function(paths) {
  if (!is.character(paths) || !length(paths)) return(character())
  paths <- paths[!is.na(paths) & nzchar(paths)]
  if (!length(paths)) return(character())
  paths[vapply(paths, is_valid_preview_file, logical(1))]
}
empty_preview <- function(message, extra_class = character()) {
  classes <- c("preview-wrap", "preview-empty", extra_class)
  div(class = paste(classes[nzchar(classes)], collapse = " "), message)
}
output_summary_box <- function(content) {
  div(class = "output-summary",
    div(class = "output-summary-title", "Output summary"),
    content
  )
}
output_summary_content <- function(summary = NULL) {
  if (!is.list(summary)) return(div(class = "inline-status", "No output generated yet."))
  output_dir <- as.character(summary$output_dir %||% "")
  output_dir <- if (length(output_dir) == 1L && !is.na(output_dir) && nzchar(output_dir)) normalizePath(output_dir, winslash = "/", mustWork = FALSE) else "(unavailable)"
  compact_files <- function(paths, empty = "None generated", limit = 8L) {
    paths <- existing_files(paths)
    if (!length(paths)) return(empty)
    names <- basename(paths)
    shown <- paste(head(names, limit), collapse = ", ")
    if (length(names) > limit) paste0(shown, " + ", length(names) - limit, " more") else shown
  }
  row <- function(label, value) div(class = "output-summary-row", span(class = "output-summary-label", label), span(class = "output-summary-value", value %||% "(unavailable)"))
  pdfs <- existing_files(summary$pdfs %||% character())
  csvs <- existing_files(summary$csvs %||% character())
  metadata <- existing_files(summary$metadata %||% character())
  rows <- list()
  if (!is.null(summary$run_id) && length(summary$run_id) && nzchar(as.character(summary$run_id))) rows <- c(rows, list(row("RunID", summary$run_id)))
  if (!is.null(summary$engine) && length(summary$engine) && nzchar(as.character(summary$engine))) rows <- c(rows, list(row("Engine", summary$engine)))
  rows <- c(rows,
    list(row("Output directory", output_dir)),
    list(row(summary$pdf_label %||% "PDF", if (length(pdfs)) paste0(length(pdfs), " file(s): ", compact_files(pdfs)) else "None generated")),
    list(row(summary$csv_label %||% "CSV", if (length(csvs)) paste0(length(csvs), " file(s): ", compact_files(csvs)) else "None generated")),
    list(row(summary$metadata_label %||% "Provenance / summary", compact_files(metadata, empty = "None detected", limit = 6L)))
  )
  do.call(tagList, rows)
}
size_inputs <- function(prefix, width_pt = default_plot_width_pt, height_pt = default_plot_height_pt, show_note = TRUE) {
  controls <- tagList(
    numericInput(paste0(prefix, "_w_pt"), "PDF width (pt)", value = width_pt, min = 100),
    numericInput(paste0(prefix, "_h_pt"), "PDF height (pt)", value = height_pt, min = 100)
  )
  controls
}

heatmap_size_inputs <- function(prefix) {
  if (prefix == "cor") return(size_inputs(prefix, default_cor_heatmap_width_pt, default_cor_heatmap_height_pt))
  if (prefix %in% c("exprhm", "feature_hm")) return(size_inputs(prefix, default_expr_heatmap_width_pt, default_expr_heatmap_height_pt))
  size_inputs(prefix)
}

export_input <- function(id) checkboxInput(paste0(id, "_export_csv"), "Export corresponding plot data CSV", TRUE)
palette_input <- function(id) selectInput(paste0(id, "_palette"), "Palette", choices = palette_choices)

select_ml_feature_ids <- function(source, ml_results, n) {
  source <- match.arg(source, c("rf", "l1", "rfl1", "union"))
  final_ids <- function(x) {
    x <- unique(trimws(as.character(x %||% character())))
    x[nzchar(x) & !is.na(x)]
  }
  available <- ml_results[vapply(ml_results, function(x) length(final_ids(x)) > 0, logical(1))]
  if (source != "union") {
    ids <- final_ids(ml_results[[source]])
    if (length(ids) == 0) stop(source, " selected proteins have not been generated in the current session. Please run that machine-learning analysis first.")
    return(head(ids, n))
  }
  if (length(available) == 0) stop("No ML selected proteins are available in the current session. Please run RF, L1, or RF + L1 first.")
  if (length(available) == 1) return(head(final_ids(available[[1]]), n))
  head(unique(unlist(lapply(available, final_ids), use.names = FALSE)), n)
}

heatmap_display_controls <- function(prefix) {
  tagList(
    selectInput(paste0(prefix, "_row_cluster"), "Row clustering", choices = c("Hierarchical" = "hclust", "K-means" = "kmeans", "None" = "none")),
    conditionalPanel(sprintf("input.%s_row_cluster == 'hclust'", prefix), numericInput(paste0(prefix, "_row_hclust_k"), "Row hierarchical clustering k", 1, min = 1, step = 1), div(class = "small-note", "Cuts the row dendrogram into k clusters.")),
    conditionalPanel(sprintf("input.%s_row_cluster == 'kmeans'", prefix), numericInput(paste0(prefix, "_row_k"), "Row K-means k", 1, min = 1, step = 1)),
    selectInput(paste0(prefix, "_col_cluster"), "Column clustering", choices = c("Hierarchical" = "hclust", "K-means" = "kmeans", "None" = "none")),
    conditionalPanel(sprintf("input.%s_col_cluster == 'hclust'", prefix), numericInput(paste0(prefix, "_col_hclust_k"), "Column hierarchical clustering k", 1, min = 1, step = 1), div(class = "small-note", "Cuts the column dendrogram into k clusters; cluster annotation is shown above the heatmap.")),
    conditionalPanel(sprintf("input.%s_col_cluster == 'kmeans'", prefix), numericInput(paste0(prefix, "_col_k"), "Column K-means k", 1, min = 1, step = 1)),
    selectInput(paste0(prefix, "_row_labels"), "Row labels", choices = c("Accession" = "accession", "Protein name" = "protein_name", "Gene name" = "gene_name", "None" = "none"), selected = "none"),
    selectInput(paste0(prefix, "_color_scheme"), "Heatmap color scheme", choices = heatmap_color_scheme_choices, selected = "blue_white_red"),
    selectInput(paste0(prefix, "_group_palette"), "Group annotation colors", choices = annotation_palette_choices, selected = "npg"),
    conditionalPanel(sprintf("input.%s_group_palette == 'custom'", prefix), uiOutput(paste0(prefix, "_group_custom_colors"))),
    selectInput(paste0(prefix, "_cluster_palette"), "Cluster annotation colors", choices = annotation_palette_choices, selected = "lancet"),
    conditionalPanel(sprintf("input.%s_col_cluster != 'none' && input.%s_cluster_palette == 'custom'", prefix, prefix), uiOutput(paste0(prefix, "_cluster_custom_colors")))
  )
}

clean_group_suffix <- function(x) {
  x <- trimws(as.character(x %||% "1"))
  x <- sub("^Group", "", x, ignore.case = TRUE)
  x[x == ""] <- "1"
  x
}

venn_note <- uiOutput("venn_note")
upset_note <- uiOutput("upset_note")

# Page 4 的面板只切换可见性，保留原有输入、预览和分析状态。
# 各工作区共用分隔线和预览工具，分栏尺寸仅保留在当前页面。
panel_divider <- function() {
  div(class = "wb-divider", role = "separator", tabindex = "0",
      title = "Drag or use arrow keys. Double-click to reset.", `aria-label` = "Resize panels")
}

panel_tools <- function() {
  tagList(
    tags$button(type = "button", class = "wb-reset btn btn-sm btn-outline-secondary",
      title = "Reset layout", `aria-label` = "Reset layout", disabled = NA, "↺"),
    tags$button(type = "button", class = "wb-expand btn btn-sm btn-outline-secondary",
      `aria-expanded` = "false", "Full screen"))
}

p4_group <- function(title, ..., expanded = FALSE) {
  tags$details(open = if (expanded) NA else NULL,
    tags$summary(title), div(class = "p4-fields", ...))
}

p4_ml_settings <- function(id) {
  has_rf <- id != "l1"
  has_l1 <- id != "rf"
  weight <- function(key, label, value) {
    numericInput(paste0(id, "_stability_", key, "_weight"), label, value, min = 0, max = 1, step = 0.05)
  }
  rf_prefix <- if (id == "rfl1") "rf_" else ""
  tagList(
    div(class = "p4-fields",
      div(class = "p4-wide", abundance_input(id)),
      selectInput(paste0(id, "_split_mode"), "Train/test split mode", choices = split_mode_choices, selected = "auto"),
      numericInput(paste0(id, "_seed"), "Random seed", 123, min = 1, step = 1),
      numericInput(paste0(id, "_train_prop"), "Training proportion", 0.7, min = 0.1, max = 0.95, step = 0.05),
      numericInput(paste0(id, "_top"), "Top features", 50, min = 5),
      div(class = "p4-wide",
        checkboxInput(paste0(id, "_small_sample"), "Allow small-sample exploratory ML", FALSE),
        div(class = "p4-warning", "Exploratory only. No independent test set."),
        tags$details(class = "p4-help", tags$summary("Sample requirements"),
          "Strict mode requires at least 6 samples per group and an independent split requires 8. Resampling and inner folds must also be feasible."))),
    p4_group("Model parameters",
      if (has_rf) numericInput(paste0(id, "_ntree"), "RF trees (ntree)", 500, min = 50),
      if (has_rf) textInput(paste0(id, "_mtry"), "RF mtry", "Auto"),
      if (has_l1) numericInput(paste0(id, "_alpha"), "L1 alpha (1 = LASSO)", 1, min = 0, max = 1),
      if (has_l1) textInput(paste0(id, "_folds"), "CV folds", "Auto"),
      if (has_l1) selectInput(paste0(id, "_lambda"), "Lambda selection", lambda_selection_choices, selected = "lambda.1se"),
      if (has_l1) div(class = "p4-hint", "Use alpha below 1 for elastic net or ridge (0)."),
      expanded = TRUE),
    p4_group("Stability selection",
      numericInput(paste0(id, "_stability_repeats"), "Repeats", 50, min = 1, max = 1000, step = 1),
      numericInput(paste0(id, "_stability_top_var_n"), "Top variance features", 200, min = 10, step = 10),
      div(class = "p4-wide small-note", "Each repeat uses the training proportion for a stratified split. ",
          switch(id, rf = "Ranking uses stability. MeanDecreaseGini is also reported for diagnosis.",
                 l1 = "Ranking uses L1 selection frequency.", rfl1 = "Ranking uses the combined stability score."))),
    if (has_rf) p4_group("Stability weights",
      weight(paste0(rf_prefix, "top20"), "RF top 20 frequency", 0.35),
      weight(paste0(rf_prefix, "top50"), "RF top 50 frequency", 0.25),
      if (id == "rfl1") weight("l1", "L1 selection frequency", 0.30),
      weight("gini", "Mean Gini", 0.10),
      if (id == "rfl1") div(class = "p4-total p4-wide", role = "status", "Total weight: 1.00")))
}

p4_feature_settings <- function(id) {
  hm <- id == "feature_hm"
  tagList(
    div(class = "p4-fields",
      div(class = "p4-wide", abundance_input(id)),
      div(class = "p4-wide", selectInput(paste0(id, "_source"), "Selected feature source", feature_source_choices, selected = "rf")),
      numericInput(if (hm) "feature_top_hm" else "feature_top_umap", "Top features", 50, min = 5),
      if (!hm) numericInput("feature_umap_min_valid", "Minimum valid fraction", 0.5, min = 0, max = 1, step = 0.05)),
    if (hm) p4_group("Heatmap settings", heatmap_display_controls(id), expanded = TRUE)
    else p4_group("UMAP settings",
      numericInput("feature_umap_neighbors", "n_neighbors", 10, min = 2),
      numericInput("feature_umap_min_dist", "min_dist", 0.1, min = 0, max = 1, step = 0.05),
      div(class = "p4-wide small-note", "Minimum valid fraction is the proportion of samples with valid values required for each selected protein."),
      expanded = TRUE))
}

p4_panel <- function(id, label, title, action) {
  feature <- id %in% c("feature_umap", "feature_hm")
  hm <- id == "feature_hm"
  nav_panel(label, value = paste0("p4-", id),
    div(class = "p4-layout",
      div(class = "p4-settings",
        div(class = "p4-head", if (feature) "Feature selection" else "Analysis settings"),
        div(class = "p4-scroll",
          if (feature) p4_feature_settings(id) else p4_ml_settings(id),
          p4_group("Plot & export", if (hm) heatmap_size_inputs(id) else size_inputs(id),
            if (!hm) div(class = "p4-wide", palette_input(id)),
            div(class = "p4-wide", export_input(id)))),
        div(class = "p4-actions",
          actionButton(paste0("reset_", id), "Restore defaults", class = "btn-outline-secondary btn-sm"),
          actionButton(paste0("run_", id), action, class = "btn-primary btn-sm"))),
      panel_divider(),
      div(class = "p4-results",
        div(class = "p4-head", span(title), panel_tools()),
        uiOutput(paste0(id, "_preview_ui"), class = "p4-preview"),
        uiOutput(paste0(id, "_preview_controls")),
        tags$details(class = "p4-files", tags$summary("Output files"), uiOutput(paste0(id, "_output_summary"))))))
}

p4_workspace <- function() {
  div(class = "p4-workspace",
    navset_pill(
      p4_panel("rf", "Random Forest", "Random forest feature selection", "Generate RF selection"),
      p4_panel("l1", "L1", "L1 feature selection", "Generate L1 feature plot"),
      p4_panel("rfl1", "RF + L1", "RF + L1 combined feature selection", "Generate combined features"),
      p4_panel("feature_umap", "Feature UMAP", "Feature-protein UMAP", "Generate UMAP"),
      p4_panel("feature_hm", "Feature Heatmap", "Feature-protein heatmap", "Generate heatmap")))
}

make_short_sample_names <- function(group_suffix) {
  suffix <- clean_group_suffix(group_suffix)
  counters <- list()
  vapply(suffix, function(s) {
    counters[[s]] <<- (counters[[s]] %||% 0) + 1
    paste0(s, "-", counters[[s]])
  }, character(1))
}

analysis_card <- function(id, title, controls) {
  card(class = "analysis-card", full_screen = TRUE,
    card_header(title),
    layout_columns(col_widths = c(4, 8),
      div(class = "analysis-controls", controls, div(class = "control-actions", actionButton(paste0("reset_", id), "Restore defaults", class = "btn-outline-secondary btn-sm"))),
      div(class = "analysis-results",
        uiOutput(paste0(id, "_preview_ui")),
        uiOutput(paste0(id, "_preview_controls")),
        br(),
        output_summary_box(uiOutput(paste0(id, "_output_summary")))
      )
    )
  )
}

da2_card <- function(left_controls, right_results) {
  card(class = "analysis-card da2-card", full_screen = TRUE,
    card_header("Differential Analysis 2.0"),
    layout_columns(col_widths = c(5, 7),
      div(class = "analysis-controls da2-controls", left_controls,
        div(class = "control-actions", actionButton("reset_da2", "Restore defaults", class = "btn-outline-secondary btn-sm"))),
      div(class = "analysis-results da2-results", right_results, output_summary_box(uiOutput("da2_output_summary")))
    )
  )
}
quantitative_qc_card <- function(controls) {
  card(class = "analysis-card", full_screen = TRUE,
    card_header("Quantitative QC"),
    layout_columns(col_widths = c(4, 8),
      div(class = "analysis-controls", controls,
        div(class = "control-actions", actionButton("reset_qc", "Restore defaults", class = "btn-outline-secondary btn-sm"))),
      div(class = "analysis-results",
        navset_tab(
          nav_panel("Sample missingness", uiOutput("qc_sample_missingness_preview_ui")),
          nav_panel("Protein missingness", uiOutput("qc_protein_missingness_preview_ui")),
          nav_panel("Missingness heatmap", uiOutput("qc_missingness_heatmap_preview_ui")),
          nav_panel("Missingness vs abundance", uiOutput("qc_missingness_abundance_preview_ui")),
          nav_panel("Sample abundance", uiOutput("qc_sample_abundance_preview_ui"))
        ),
        br(),
        output_summary_box(uiOutput("qc_output_summary"))
      )
    )
  )
}
quant_page <- function(...) div(class = "quant-page-viewport", layout_columns(col_widths = c(6, 6), ...))

# 工作台保留同一份 Shiny 控件。放大时只改变可用空间。
workbench <- function(controls, results, actions = NULL, footer = NULL) {
  div(class = "wb-split",
    div(class = "wb-left",
      div(class = "wb-heading", "Analysis settings"),
      div(class = "wb-inputs tc-sidebar", tabindex = "0", controls),
      actions),
    panel_divider(),
    div(class = "wb-results",
      div(class = "wb-tools", panel_tools()),
      div(class = "wb-scroll", tabindex = "0", results), footer))
}

# 短表单复用 Page 4 的布局样式，切换标签时保留各自的输入与预览。
plot_workspace <- function(...) {
  div(class = "plot-workspace", navset_pill(...))
}

plot_dimension_inputs <- function(id) {
  tagList(div(class = "p4-wide", abundance_input(id)),
    div(class = "p4-wide", numericInput(paste0(id, "_min_valid"), "Minimum valid fraction",
      0.5, min = 0.1, max = 1, step = 0.05)))
}

plot_detection_input <- function(id) {
  div(class = "p4-wide", numericInput(paste0(id, "_min_reps"),
    "Minimum replicates detected in group", 1, min = 1, step = 1))
}

plot_panel <- function(id, label, title, action, ...) {
  compact <- id %in% c("pca", "idbar", "venn", "upset")
  nav_panel(label, value = paste0("plot-", id),
    div(class = if (compact) "p4-layout plot-compact" else "p4-layout",
      div(class = "p4-settings",
        div(class = "p4-head", "Analysis settings"),
        div(class = "p4-scroll",
          div(class = "p4-fields", ...),
          div(class = "p4-fields plot-export",
            if (id != "upset") div(class = "p4-wide", palette_input(id)),
            size_inputs(id),
            div(class = "p4-wide", export_input(id)))),
        div(class = "p4-actions",
          actionButton(paste0("reset_", id), "Restore defaults", class = "btn-outline-secondary btn-sm"),
          actionButton(paste0("run_", id), action, class = "btn-primary btn-sm"))),
      panel_divider(),
      div(class = "p4-results",
        div(class = "p4-head", span(title), panel_tools()),
        uiOutput(paste0(id, "_preview_ui"), class = "p4-preview"),
        uiOutput(paste0(id, "_preview_controls")),
        tags$details(class = "p4-files", tags$summary("Output files"), uiOutput(paste0(id, "_output_summary"))))))
}

# 共享固定操作和结果区。多图分析只切换已有结果，保留每个分析的控件。
quant_layout <- function(id, title, action, settings, results = NULL, compact = FALSE) {
  if (is.null(results)) results <- tagList(
    uiOutput(paste0(id, "_preview_ui"), class = "p4-preview"),
    uiOutput(paste0(id, "_preview_controls")))
  div(class = paste("p4-layout quant-layout", if (compact) "plot-compact" else "quant-wide"),
    div(class = "p4-settings",
      div(class = "p4-head", "Analysis settings"),
      div(class = "p4-scroll", settings),
      div(class = "p4-actions",
        actionButton(paste0("reset_", id), "Restore defaults", class = "btn-outline-secondary btn-sm"),
        actionButton(paste0("run_", id), action, class = "btn-primary btn-sm"))),
    panel_divider(),
    div(class = "p4-results",
      div(class = "p4-head", span(title), panel_tools()),
      results,
      tags$details(class = "p4-files", tags$summary("Output files"), uiOutput(paste0(id, "_output_summary")))))
}

quant_tab <- function(id, label, title, action, ...) {
  nav_panel(label, value = paste0("plot-", id), quant_layout(id, title, action, ...))
}

quant_sample_controls <- function(id) {
  key <- function(suffix) paste0(id, "_", suffix)
  tags$details(class = "quant-selection",
    tags$summary("Sample selection ", textOutput(key("selection_note"), inline = TRUE)),
    div(class = "p4-fields",
      div(class = "p4-wide", selectInput(key("subset"), "Include",
        choices = c("All samples" = "all", "Selected groups" = "groups", "Selected samples" = "samples",
                    "Groups and samples (intersection)" = "both"))),
      conditionalPanel(sprintf("['groups','both'].includes(input.%s)", key("subset")), class = "p4-wide",
        selectizeInput(key("groups"), "Groups", choices = NULL, multiple = TRUE)),
      conditionalPanel(sprintf("['samples','both'].includes(input.%s)", key("subset")), class = "p4-wide",
        selectizeInput(key("samples"), "Samples", choices = NULL, multiple = TRUE)))
  )
}

quant_export <- function(id, palette = FALSE, heatmap = FALSE, expanded = FALSE) {
  p4_group("Plot & export",
    if (palette) div(class = "p4-wide", palette_input(id)),
    if (heatmap) heatmap_size_inputs(id) else size_inputs(id),
    div(class = "p4-wide", export_input(id)), expanded = expanded)
}

qc_views <- function() {
  div(class = "quant-views qc-views",
    navset_tab(
          nav_panel("Sample missingness", uiOutput("qc_sample_missingness_preview_ui", class = "p4-preview")),
          nav_panel("Protein missingness", uiOutput("qc_protein_missingness_preview_ui", class = "p4-preview")),
          nav_panel("Missingness heatmap", uiOutput("qc_missingness_heatmap_preview_ui", class = "p4-preview")),
          nav_panel("Missingness vs abundance", uiOutput("qc_missingness_abundance_preview_ui", class = "p4-preview")),
          nav_panel("Sample abundance", uiOutput("qc_sample_abundance_preview_ui", class = "p4-preview"))
        ))
}
