# ProteoPostZ V2.3.1
# Developed by Wenjia Zhang

options(shiny.maxRequestSize = 1024^3)
library(shiny)
library(bslib)
library(DT)
library(dplyr)

source(file.path("R", "analysis_core.R"), encoding = "UTF-8")
source(file.path("R", "reproducibility.R"), encoding = "UTF-8")

app_version <- proteopostz_version_info()$display_version
app_root <- normalizePath(getwd(), winslash = "/", mustWork = TRUE)
package_root <- normalizePath(file.path(app_root, ".."), winslash = "/", mustWork = FALSE)
annotation_dir <- file.path(app_root, "annotations")
desktop_mode <- identical(Sys.getenv("PROTEOPOSTZ_DESKTOP"), "1")
desktop_output_candidate <- trimws(Sys.getenv("PROTEOPOSTZ_DEFAULT_OUTPUT_DIR", ""))
default_output <- if (desktop_mode) desktop_output_candidate else file.path(package_root, "outputs")
default_output_error <- NULL
if (desktop_mode) {
  output_ready <- tryCatch({
    if (!nzchar(default_output)) stop("Windows did not provide a Documents folder path.")
    dir.create(default_output, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(default_output)) stop("The default Documents output folder could not be created.")
    probe <- tempfile(".proteopostz-write-check-", tmpdir = default_output)
    if (!isTRUE(file.create(probe))) stop("The default Documents output folder is not writable.")
    unlink(probe)
    TRUE
  }, error = function(e) conditionMessage(e))
  if (!isTRUE(output_ready)) {
    default_output_error <- paste0("The default output folder is unavailable or not writable: ", output_ready, " Choose a writable folder with Browse.")
    default_output <- ""
  }
}
default_annotation_file <- file.path(annotation_dir, "uniprot_reviewed_human_9606_annotations.csv")
default_plot_width_pt <- 250
default_plot_height_pt <- 250
default_cor_heatmap_width_pt <- 420
default_cor_heatmap_height_pt <- 380
default_expr_heatmap_width_pt <- 600
default_expr_heatmap_height_pt <- 800

palette_choices <- c(
  "NPG / Nature Publishing: red-cyan-green-navy" = "npg",
  "Lancet: blue-red-green-purple" = "lancet",
  "JAMA: muted teal-orange-blue" = "jama",
  "NEJM: red-blue-orange-green" = "nejm",
  "UChicago: maroon-grey-gold" = "uchicago"
)
annotation_palette_choices <- c(palette_choices, "Custom #RRGGBB colors" = "custom")
heatmap_color_scheme_choices <- c(
  "Blue-White-Red" = "blue_white_red",
  "Red-White-Blue" = "red_white_blue",
  "Purple-White-Orange" = "purple_white_orange",
  "Green-Black-Red" = "green_black_red"
)

split_mode_choices <- c("Auto" = "auto", "Cross-validation only" = "cross_validation_only", "Train/test split" = "train_test_split")
lambda_selection_choices <- c("lambda.1se" = "lambda.1se", "lambda.min" = "lambda.min")
feature_source_choices <- c(
  "Random forest selected proteins" = "rf",
  "L1 selected proteins" = "l1",
  "RF + L1 selected proteins" = "rfl1",
  "All available ML selected proteins / union" = "union"
)
input_family_choices <- c("DIA result" = "dia", "DDA result" = "dda", "Standard quantitative matrix" = "standard_matrix")
dia_format_choices <- c("Auto-detect DIA format" = "auto", "DIA-NN" = "diann", "Spectronaut" = "spectronaut")
dda_format_choices <- c("Auto-detect DDA format" = "auto", "FragPipe / MSFragger" = "fragpipe", "PEAKS" = "peaks", "MaxQuant" = "maxquant")
standard_zero_mode_choices <- c(
  "0 is a valid quantitative value" = "zero_is_value",
  "0 represents missing or unquantified" = "zero_is_missing"
)

app_css <- "
body, .form-control, .selectize-input, .btn, table { font-family: 'Microsoft YaHei', Arial, sans-serif; }
.en, .brand { font-family: Arial, sans-serif; }
.sidebar { overflow: hidden !important; padding-bottom: 0; }
.sidebar .sidebar-content { height: 100%; display: flex; flex-direction: column; min-height: 0; }
.sidebar-scroll { flex: 1 1 auto; min-height: 0; overflow-y: auto; padding-right: 4px; }
.sidebar-fixed { flex: 0 0 auto; padding-top: 12px; border-top: 1px solid #d2d6da; background: transparent; }
.sidebar-fixed .form-group { margin-bottom: 10px; }
.input-control-grid { display: grid; grid-template-columns: minmax(220px, 1fr) minmax(260px, 1fr); gap: 10px 14px; align-items: start; }
.input-control-span-2 { grid-column: 1 / -1; }
.input-control-grid > div { min-width: 0; }
.input-control-grid .form-group { margin-bottom: 0; }
.input-control-grid .form-control, .input-control-grid .selectize-control { max-width: 100%; }
.path-browse-row { display: flex; align-items: end; gap: 8px; min-width: 0; }
.path-browse-input { flex: 1 1 auto; min-width: 0; }
.path-browse-input .form-group { margin-bottom: 0; }
.path-browse-row > .btn { flex: 0 0 auto; margin-bottom: 0; min-height: 38px; }
.brand { padding-top: 10px; margin-top: 12px; border-top: 1px solid #d2d6da; background: transparent; font-style: italic; color: #555; font-size: 13px; display: grid; grid-template-columns: minmax(0, 1fr) minmax(0, 1fr); gap: 0 18px; }
.brand > div { min-width: 0; }
.brand > div:first-child { grid-column: 1 / -1; }
.brand .developer-name { font-family: 'Segoe Script', 'Brush Script MT', 'Lucida Handwriting', cursive; font-size: 16px; color: #3b4b54; }
.brand .institution-cn, .brand .lab-line { font-family: 'Microsoft YaHei', Arial, sans-serif; font-style: normal; color: #263942; font-size: 13px; font-weight: 650; margin-top: 6px; }
.brand .institution-en, .brand .lab-line-en { font-family: Arial, sans-serif; font-style: normal; color: #40515c; font-size: 12px; margin-top: 2px; }
.brand .institution-cn { grid-column: 1; grid-row: 2; }
.brand .institution-en { grid-column: 1; grid-row: 3; }
.brand .lab-line { grid-column: 2; grid-row: 2; }
.brand .lab-line-en { grid-column: 2; grid-row: 3; }
.brand-grid { display: grid; grid-template-columns: minmax(0, 1fr) minmax(0, 1fr); gap: 8px 18px; margin-top: 8px; }
.brand-grid > div { min-width: 0; }
.card { border-radius: 6px; box-shadow: 0 1px 8px rgba(20, 35, 50, 0.06); }
.small-note { color: #666; font-size: 12px; line-height: 1.35; }
.detect-note { color: #2f5f73; font-size: 12px; line-height: 1.35; margin: 4px 0 8px 0; white-space: pre-wrap; }
.sample-warning { color: #B2182B; font-size: 13px; font-weight: 600; margin: 6px 0; }
.input-error { color: #B2182B; font-size: 13px; font-weight: 600; white-space: pre-wrap; margin-top: 8px; }
.zero-mode-detail { margin: 4px 0 8px 22px; color: #555; font-size: 12px; line-height: 1.35; }
.analysis-card .card-header { font-weight: 650; }
.quant-page-viewport { height: calc(100vh - 190px); min-height: 0; min-width: 0; overflow: hidden; }
.quant-page-viewport > .bslib-grid { height: 100%; min-height: 0; grid-auto-rows: minmax(0, 1fr); align-content: stretch; overflow: hidden; }
.quant-page-viewport .analysis-card { height: 100%; min-height: 0; overflow: hidden; }
.quant-page-viewport .analysis-card > .card-body { min-height: 0; height: calc(100% - 44px); overflow: hidden; }
.quant-page-viewport .analysis-card > .card-body > .bslib-grid { height: 100%; min-height: 0; overflow: hidden; }
.quant-page-viewport .analysis-card .analysis-controls, .quant-page-viewport .analysis-card .analysis-results { min-height: 0; height: 100%; overflow-y: auto; overflow-x: hidden; padding-right: 8px; }
.quant-page-viewport .analysis-card .preview-wrap { min-height: 180px; }
.analysis-card .explorer-preview-wrap { max-height: min(78vh, 860px); overflow: auto; align-items: flex-start; }
.analysis-card .explorer-preview-wrap img { max-height: none; width: 100%; height: auto; }
.input-main-stack { height: calc(100vh - 150px); min-height: 620px; min-width: 380px; display: flex; flex-direction: column; gap: 12px; overflow: hidden; }
.input-half-card { flex: 1 1 0; min-height: 0; }
.input-half-card > .card-body { overflow: auto; }
.input-overview-tables { min-width: 0; display: flex; flex-direction: column; gap: 12px; }
.input-overview-tables > div { min-width: 0; }
.input-counts-table { min-width: 0; display: flow-root; }
.input-counts-table .dataTables_wrapper { clear: both; }
.input-counts-table .dataTables_wrapper > table,
.input-counts-table .dataTables_wrapper > .dataTables_scroll { clear: both; }
.input-overview-metrics { min-width: 0; display: grid; grid-template-columns: repeat(auto-fit, minmax(150px, 1fr)); gap: 10px 14px; align-items: start; margin: 4px 0 16px; }
.input-overview-metric { min-width: 0; padding: 4px 8px; color: #263942; font-size: 16px; font-weight: 650; line-height: 1.25; white-space: normal; overflow-wrap: normal; }
.input-overview-metric .shiny-text-output { display: block; }
.control-actions { margin-top: 12px; display: flex; gap: 8px; flex-wrap: wrap; }
.preview-wrap { min-height: 180px; max-height: min(62vh, 560px); overflow: hidden; display: flex; align-items: center; justify-content: center; background: #fafafa; border: 1px solid #eee; border-radius: 6px; padding: 8px; }
.preview-wrap img { max-width: 100%; max-height: min(58vh, 520px); width: auto; height: auto; object-fit: contain; }
.preview-wrap.preview-empty { align-items: center; justify-content: center; text-align: center; }
.analysis-card > .card-body > .bslib-grid, .analysis-card .analysis-controls, .analysis-card .analysis-results { min-width: 0; }
.analysis-controls .form-group, .analysis-controls .form-control, .analysis-controls .selectize-control { min-width: 0; width: 100%; max-width: 100%; }
.analysis-controls label { display: block; max-width: 100%; white-space: normal; overflow-wrap: anywhere; }
.analysis-controls .radio label, .analysis-controls .checkbox label { display: flex; align-items: flex-start; gap: 0.35rem; white-space: nowrap; overflow-wrap: normal; }
.analysis-controls .radio input, .analysis-controls .checkbox input { flex: 0 0 auto; margin-top: 0.2rem; }
.analysis-controls, .analysis-results, .da2-controls, .da2-results { min-width: 0; }
.analysis-card .analysis-controls { overflow-y: auto; overflow-x: hidden; padding-right: 8px; }
.analysis-card .analysis-results { overflow-x: hidden; }
.da2-controls { overflow-y: auto; overflow-x: hidden; }
.da2-results { overflow: hidden; }
.da2-results .tab-content, .da2-results .da2-preview-panel, .da2-results .shiny-plot-output { min-width: 0; max-width: 100%; }
.table-pane { min-width: 0; max-width: 100%; overflow-x: auto; }
.table-pane .dataTables_wrapper, .table-pane .dataTables_scroll { min-width: 0; max-width: 100%; }
.table-pane .dataTables_scroll { overflow-x: auto; }
.table-pane table { max-width: 100%; }
.explorer-control-grid { display: grid; grid-template-columns: minmax(0, 1fr) minmax(0, 1fr); gap: 0 16px; min-width: 0; }
.explorer-control-column, .explorer-control-section { min-width: 0; }
.explorer-control-section { padding-bottom: 8px; }
.explorer-control-section + .explorer-control-section { border-top: 1px solid #d2d6da; padding-top: 10px; }
.section-label { font-size: 14px; font-weight: 700; color: #263942; margin: 4px 0 8px; }
.da2-summary-grid { display: grid; grid-template-columns: minmax(9rem, max-content) minmax(0, 1fr); gap: 4px 12px; margin: 6px 0 10px; }
.da2-summary-grid > div { min-width: 0; }
.da2-summary-grid .summary-value { overflow-wrap: anywhere; }
.inline-status { color: #666; font-size: 12px; line-height: 1.35; margin: 6px 0; }
.output-summary { margin-top: 12px; padding: 10px 12px; background: #f8f9fa; border: 1px solid #d2d6da; border-radius: 6px; color: #40515c; min-width: 0; }
.output-summary-title { color: #263942; font-size: 14px; font-weight: 700; margin-bottom: 7px; }
.output-summary-row { display: grid; grid-template-columns: minmax(8rem, max-content) minmax(0, 1fr); gap: 4px 12px; margin: 3px 0; font-size: 12px; line-height: 1.35; }
.output-summary-label { color: #40515c; font-weight: 650; }
.output-summary-value { min-width: 0; overflow-wrap: anywhere; white-space: normal; }
.output-summary pre { margin: 0; padding: 0; background: transparent; border: 0; color: inherit; font: inherit; white-space: pre-wrap; overflow-wrap: anywhere; }
.qc-section-title { font-size: 18px; font-weight: 700; margin-top: 8px; margin-bottom: 10px; }
.preview-nav { margin-top: 8px; display: flex; align-items: center; justify-content: center; gap: 10px; }
@media (max-width: 980px) {
  .input-control-grid { grid-template-columns: 1fr; }
  .input-control-span-2 { grid-column: 1; }
  .input-main-stack { min-width: 320px; }
  .quant-page-viewport { height: calc(100vh - 170px); min-height: 0; }
}
@media (max-width: 1100px) {
  .explorer-control-grid { grid-template-columns: 1fr; gap: 0; }
  .analysis-controls .radio label, .analysis-controls .checkbox label { white-space: normal; }
}
@media (max-width: 1250px), (max-height: 760px) {
  .input-control-grid { grid-template-columns: 1fr; }
  .input-control-span-2 { grid-column: 1; }
  .brand { grid-template-columns: 1fr; gap: 0; }
  .brand > div:first-child, .brand .institution-cn, .brand .institution-en, .brand .lab-line, .brand .lab-line-en { grid-column: 1; grid-row: auto; }
  .brand-grid { grid-template-columns: 1fr; gap: 4px; }
}
"

if (desktop_mode) app_css <- paste(
  app_css,
  ".navbar-nav { flex-direction: row !important; flex-wrap: wrap; } .brand { display: none !important; }",
  sep = "\n"
)

source(file.path("R", "ui_helpers.R"), encoding = "UTF-8", local = TRUE)
source(file.path("R", "timecourse_ui.R"), encoding = "UTF-8", local = TRUE)
abundance_ids <- c("qc", "cor", "rank", "pca", "umap", "tsne", "exprhm")
analysis_scale_ids <- c(abundance_ids, "volcano", "rf", "l1", "rfl1", "feature_umap", "feature_hm", "sling")
abundance_input <- function(id) {
  choices <- c("Log2(x + 1)" = "log2p1", "Log2(x)" = "log2_raw", "Already log2" = "already_log2")
  if (id %in% c("feature_umap", "feature_hm")) choices <- c("Use feature selection scale" = "inherit", choices)
  if (id == "rank") {
    choices[1] <- "log2"
    choices <- c(choices, "Log10(x + 1)" = "log10")
  }
  selectInput(paste0(id, "_transform"), "Abundance transformation", choices, selected = unname(choices[1]))
}

ui <- page_navbar(
  title = paste("ProteoPostZ", app_version),
  navbar_options = bslib::navbar_options(collapsible = !desktop_mode),
  theme = bs_theme(version = 5, primary = "#155F83", bootswatch = "flatly"),
  header = tags$head(tags$style(HTML(app_css)),
    tags$link(rel = "stylesheet", href = "workbench.css"),
    tags$script(src = "workbench.js", defer = NA)),
  nav_panel("Input",
    layout_sidebar(
      sidebar = sidebar(width = "50%",
        div(class = "sidebar-scroll",
          div(class = "input-control-grid",
            div(class = "input-control-span-2 path-browse-row",
              div(class = "path-browse-input", textInput("file_path", "Result file path (.csv/.tsv/.txt)", value = "")),
              if (desktop_mode) actionButton("native_browse_file", "Browse...", class = "btn-outline-secondary native-browse")
            ),
            radioButtons("input_family", "Input category", choices = input_family_choices, selected = "dia", inline = FALSE),
            conditionalPanel("input.input_family == 'dia'",
              selectInput("dia_format", "Software format", choices = dia_format_choices, selected = "auto")
            ),
            conditionalPanel("input.input_family == 'dda'",
              selectInput("dda_format", "Software format", choices = dda_format_choices, selected = "auto")
            ),
            div(class = "input-control-span-2",
              conditionalPanel("input.input_family != 'standard_matrix'",
                selectInput("row_id", "Feature identifier used as matrix row name", choices = c("Accessions" = "accession", "Protein name" = "protein_name", "Gene name" = "gene_name"), selected = "accession"),
                div(class = "small-note", "Accessions are recommended for stable annotation mapping. Gene names may be missing for some accessions, especially when the search FASTA is not one-gene-one-protein."),
                uiOutput("detected_format_message")
              )
            ),
            div(class = "input-control-span-2",
              conditionalPanel("input.input_family == 'standard_matrix'",
                div(class = "small-note", "Different software packages and processing workflows may use zero differently. Select the mode that matches the data source; the software will not infer this automatically."),
                div(class = "small-note", "For physicochemical property analysis, standard matrix feature identifiers are matched to the annotation Accession column as-is. Use UniProt accessions in the first column if you want built-in annotation matching."),
                checkboxInput("standard_accessions", "First column contains UniProt accessions", value = FALSE),
                div(class = "small-note", "Use column 1 directly for enrichment mapping. Changing this option requires reloading the data."),
                selectInput("standard_zero_mode", "0 values and missing values - Please select how zero should be interpreted", choices = c("Please select" = "", standard_zero_mode_choices), selected = ""),
                div(class = "zero-mode-detail", strong("0 is a valid quantitative value"), br(), "Zero is retained as a valid quantitative value. Only explicit missing entries, such as blank cells, whitespace-only cells, NA, and NaN, are treated as missing values."),
                div(class = "zero-mode-detail", strong("0 represents missing or unquantified"), br(), "Zero represents a missing or unquantified entry. Numeric zeros, blank cells, whitespace-only cells, NA, and NaN are all treated as missing values.")
              )
            )
          )
        ),
        div(class = "sidebar-fixed",
          div(class = "path-browse-row",
            div(class = "path-browse-input", textInput("outdir", "Output directory", value = default_output)),
            if (desktop_mode) actionButton("native_browse_folder", "Browse...", class = "btn-outline-secondary native-browse")
          ),
          actionButton("load_data", "Load data", class = "btn-primary"),
          div(class = "input-error", textOutput("input_error")),
          div(class = "brand", div("Developed by ", span(class = "developer-name", "Wenjia Zhang")), div(class = "institution-cn", "复旦大学化学系"), div(class = "institution-en", "Department of Chemistry, Fudan University"), div(class = "lab-line", "现代色谱分离分析实验室"), div(class = "lab-line-en", "Modern Chromatography Separation and Analysis"))
        )
      ),
      div(class = "input-main-stack",
        card(class = "input-half-card", full_screen = TRUE,
          card_header(uiOutput("input_overview_title")),
          div(class = "input-overview-metrics",
            div(class = "input-overview-metric", textOutput("n_proteins")),
            div(class = "input-overview-metric", textOutput("n_samples")),
            div(class = "input-overview-metric", textOutput("n_groups"))),
          div(class = "input-overview-tables",
            div(class = "input-summary-table", DTOutput("input_summary")),
            div(class = "input-counts-table", DTOutput("counts_table")))),
        card(class = "input-half-card", full_screen = TRUE,
          card_header("Sample groups"),
          div(class = "small-note", "Enter group suffixes only, for example 1, 2, A, or B. Internal group names become Group1, Group2, GroupA, or GroupB. Edit sample names to control names shown in downstream plots. Subject is optional metadata for future subject-aware workflows and is never inferred from sample names."),
          div(class = "control-actions", actionButton("auto_short_names", "Auto-generate short sample names", class = "btn-outline-primary btn-sm")),
          div(class = "sample-warning", textOutput("sample_name_warning")),
          div(class = "sample-warning", textOutput("subject_warning")),
          uiOutput("group_inputs")
        )
      )
    )
  ),
  nav_panel("Qualitative plots",
    plot_workspace(
      plot_panel("idbar", "Protein count", "Sample protein count barplot", "Generate barplot",
        uiOutput("idbar_count_control"), uiOutput("idbar_count_note")),
      plot_panel("venn", "Venn", "Venn diagram", "Generate Venn",
        plot_detection_input("venn"), venn_note),
      plot_panel("upset", "UpSet", "UpSet plot", "Generate UpSet",
        plot_detection_input("upset"), upset_note),
      plot_panel("phys", "Physicochemical properties", "Physicochemical property distributions", "Generate property plots",
        plot_detection_input("phys"),
        div(class = "p4-wide", checkboxInput("phys_sqrt_axis", "Square-root axis for MW and length", FALSE)),
        div(class = "p4-wide", selectInput("annotation_preset", "Built-in annotation",
          choices = c("Human reviewed Swiss-Prot" = "human", "Mouse reviewed Swiss-Prot" = "mouse",
            "C. elegans UniProtKB Swiss-Prot + TrEMBL" = "celegans", "Custom annotation path below" = "custom"),
          selected = "human")),
        div(class = "p4-wide", textInput("annotation_file", "Custom annotation table (CSV/TSV)", value = default_annotation_file)))
    )
  ),
  nav_panel("Quantitative plots",
    navset_tab(
      nav_panel("Page 1",
        plot_workspace(
          quant_tab("qc", "Quantitative QC", "Quantitative QC", "Generate QC",
            tagList(
              div(class = "p4-fields quant-stack", abundance_input("qc"),
                selectInput("qc_box_scope", "Abundance boxplots", choices = c("All quantified proteins" = "all",
                  "Common to all selected samples" = "common"))),
              quant_sample_controls("qc"),
              p4_group("General QC plots", size_inputs("qc", 420, 300, show_note = FALSE), expanded = TRUE),
              p4_group("Missingness heatmap",
                div(class = "p4-wide", numericInput("qc_heatmap_top_n", "Top N proteins shown", 200, min = 1, step = 1)),
                size_inputs("qc_heatmap", 480, 650, show_note = FALSE), expanded = TRUE),
              p4_group("Palette & export", div(class = "p4-wide", palette_input("qc")),
                div(class = "p4-wide", export_input("qc")), expanded = TRUE)),
            qc_views()),
          quant_tab("cor", "Correlation", "Sample correlation heatmap", "Generate heatmap",
            tagList(
              div(class = "p4-fields quant-stack",
                abundance_input("cor"),
                selectInput("cor_missing", "Protein coverage", choices = c(
                  "Pairwise complete (no imputation)" = "pairwise", "Complete across selected samples" = "complete",
                  "Legacy: 30% + median imputation" = "legacy")),
                conditionalPanel("input.cor_missing != 'legacy'",
                  numericInput("cor_min_shared", "Minimum shared proteins", 3, min = 3, step = 1)),
                selectInput("cor_method", "Correlation method", choices = c("Pearson" = "pearson", "Spearman" = "spearman")),
                selectInput("cor_order", "Sample order", choices = c("Original" = "original", "By group" = "group", "Hierarchical clustering" = "hclust"), selected = "original"),
                conditionalPanel("input.cor_order == 'hclust'", selectInput("cor_cluster_distance", "Clustering distance", choices = c("1 - correlation" = "one_minus_correlation", "Euclidean distance of correlation profiles" = "correlation_euclidean"), selected = "one_minus_correlation"), selectInput("cor_cluster_linkage", "Linkage", choices = c("Complete" = "complete", "Average" = "average"), selected = "complete"), numericInput("cor_cluster_k", "Clusters (k)", 1, min = 1, step = 1), div(class = "small-note", "The dendrogram is cut into k clusters. Lines or gaps mark cluster boundaries."))),
              quant_sample_controls("cor"),
              p4_group("Heatmap appearance",
                div(class = "p4-wide", selectInput("cor_style", "Heatmap style", choices = c("Clean" = "clean", "Classic" = "classic"))),
                div(class = "p4-wide", checkboxInput("cor_numbers", "Show correlation values", TRUE)),
                numericInput("cor_digits", "Displayed decimals", 2, min = 0, max = 5),
                numericInput("cor_font", "Number font size", 8, min = 4),
                div(class = "p4-wide", selectInput("cor_color", "Heatmap color", choices = c("Blue-white-red" = "blue_white_red", "Purple-white-orange" = "purple_white_orange"))),
                numericInput("cor_min", "Legend min", -1),
                numericInput("cor_max", "Legend max", 1), expanded = TRUE),
              quant_export("cor", heatmap = TRUE))),
          quant_tab("rank", "Rank-abundance", "Rank-abundance plot", "Generate plot",
            tagList(div(class = "p4-fields quant-stack", uiOutput("rank_metric_ui"), abundance_input("rank")),
              quant_export("rank", palette = TRUE, expanded = TRUE)), compact = TRUE),
          quant_tab("cv", "CV ridgeline", "Within-group CV ridgeline", "Generate plot",
            tagList(div(class = "p4-fields quant-stack",
              selectInput("cv_input_scale", "Input abundance", choices = c("Linear abundance" = "linear",
                "Already log-transformed" = "logged")),
              div(class = "small-note", "CV (%) = 100 × SD / mean. Confirm that the input is linear. Log-transformed values are unsupported."),
              selectInput("cv_scope", "Protein coverage", choices = c("Common – Non-NA in all selected samples" = "common",
                "Available · Filter within each group" = "available", "Complete within each group" = "within"), selected = "common"),
              conditionalPanel("input.cv_scope == 'available'",
                selectInput("cv_rule", "Within-group filter", choices = c("Count AND percentage" = "both",
                  "Minimum count" = "count", "Minimum percentage" = "percent"), selected = "both"),
                conditionalPanel("input.cv_rule == 'both'",
                  numericInput("cv_both_count", "Minimum valid values", 3, min = 2, step = 1),
                  numericInput("cv_both_percent", "Minimum valid percentage (%)", 75, min = 1, max = 100, step = 1),
                  div(class = "small-note", "Both limits must be met in each selected group. Percentages round up to whole samples.")),
                conditionalPanel("input.cv_rule == 'count'",
                  numericInput("cv_min_count", "Minimum valid values", 2, min = 2, step = 1)),
                conditionalPanel("input.cv_rule == 'percent'",
                  selectInput("cv_min_percent", "Minimum valid percentage", choices = c("≥ 50%" = "50", "≥ 75%" = "75",
                    "≥ 80%" = "80", "100%" = "100")),
                  div(class = "small-note", "Round up within each selected group. At least 2 valid values are required."))),
              selectInput("cv_range", "CV range for statistics", choices = c("All eligible values" = "full",
                "Legacy: exclude values above axis max" = "legacy")),
              numericInput("cv_max", "CV x-axis max (%)", 60, min = 1)),
              quant_sample_controls("cv"), quant_export("cv", palette = TRUE, expanded = TRUE)))
        )
      ),
      nav_panel("Page 2",
        plot_workspace(
          plot_panel("pca", "PCA", "PCA plot", "Generate PCA",
            plot_dimension_inputs("pca")),
          plot_panel("umap", "UMAP", "UMAP plot", "Generate UMAP",
            plot_dimension_inputs("umap"),
            numericInput("umap_neighbors", "n_neighbors", 10, min = 2),
            numericInput("umap_min_dist", "min_dist", 0.1, min = 0, max = 1, step = 0.05)),
          plot_panel("tsne", "t-SNE", "t-SNE plot", "Generate t-SNE",
            plot_dimension_inputs("tsne"),
            textInput("tsne_perplexity", "Perplexity", "Auto"),
            numericInput("tsne_max_iter", "Max iterations", 1000, min = 250, step = 250))
        )
      ),
      nav_panel("Page 3",
        plot_workspace(
          quant_tab("volcano", "Volcano", "Volcano plot", "Generate volcano",
            tagList(
              div(class = "p4-fields quant-stack",
                abundance_input("volcano"),
                uiOutput("volcano_groups"),
                selectInput("volcano_fc_method", "log2FC calculation", choices = c("Mean difference on selected scale" = "log2_then_diff", "log2 of raw mean ratio" = "ratio_then_log2"), selected = "log2_then_diff"),
                selectInput("volcano_test_method", "Statistical test", choices = c("limma" = "limma", "t test" = "ttest"), selected = "limma")),
              p4_group("Significance thresholds",
                div(class = "p4-wide", selectInput("volcano_sig_metric", "P-value threshold type", choices = c("BH-adjusted p value" = "adj_p", "P value" = "raw_p"), selected = "adj_p")),
                numericInput("log2fc", "log2FC cutoff", 1, min = 0),
                numericInput("adj_p_cutoff", "BH-adjusted p value cutoff", 0.05, min = 0, max = 1),
                numericInput("raw_p_cutoff", "P value cutoff", 0.05, min = 0, max = 1), expanded = TRUE),
              quant_export("volcano"))),
          quant_tab("da2", "Differential Analysis 2.0", "Differential Analysis 2.0", "Run DA 2.0",
            tagList(
              div(class = "p4-fields quant-stack",
                div(class = "small-note", "New-model DA uses the selected groups together in one validated group-mean model. Positive effects are comparison - reference. The legacy Volcano tab remains available for V2.1-compatible limma/Welch output."),
                selectInput("da2_engine", "DA 2.0 statistical engine", choices = c("limma" = "limma", "proDA" = "proDA"), selected = "limma"),
                uiOutput("da2_engine_status"), uiOutput("da2_group_controls"), uiOutput("da2_subject_control"), uiOutput("da2_scale_control"), uiOutput("da2_proda_controls"),
                numericInput("da2_min_valid_fraction", "Minimum observed fraction per protein (default: all non-missing proteins)", 0, min = 0, max = 1, step = 0.05)),
              p4_group("Contrasts",
                div(class = "p4-wide", selectInput("da2_contrast_mode", "Contrast generation", choices = c("Reference vs others" = "reference_vs_others", "Selected directed pairwise" = "selected_pairwise", "All pairwise (one deterministic direction)" = "all_pairwise", "Custom weighted group contrast (advanced)" = "custom_weighted"), selected = "reference_vs_others")),
                uiOutput("da2_pair_controls"), checkboxInput("da2_advanced_open", "Open advanced contrast controls", FALSE), uiOutput("da2_custom_weights"),
                checkboxInput("da2_request_overall", "Request overall group test when K >= 3", TRUE),
                div(class = "small-note", "Overall test: whether any selected-group effect exists overall. It has no direction, logFC, Up, or Down label and does not gate pairwise contrasts."),
                textOutput("da2_contrast_message"), expanded = TRUE),
              p4_group("Significance thresholds",
                div(class = "p4-wide", selectInput("da2_sig_metric", "Volcano significance display", choices = c("BH-adjusted q (within contrast)" = "adj_p", "Raw P (unadjusted display)" = "raw_p"), selected = "adj_p")),
                numericInput("da2_effect_cutoff", "Model effect cutoff", 1, min = 0), numericInput("da2_q_cutoff", "BH q cutoff", 0.05, min = 0, max = 1), numericInput("da2_raw_p_cutoff", "Raw P cutoff", 0.05, min = 0, max = 1), expanded = TRUE),
              quant_export("da2")),
            tagList(
              div(class = "quant-views da-views",
                navset_tab(
                  nav_panel("Volcano", div(class = "da2-preview-panel", uiOutput("da2_result_selector"), uiOutput("da2_result_note"), plotOutput("da2_volcano_plot", height = "380px"), actionButton("da2_export_selected", "Export selected contrast volcano PDF", class = "btn-outline-primary btn-sm"))),
                  nav_panel("Multi-contrast regulation summary", div(class = "da2-preview-panel", plotOutput("da2_t7_count_plot", height = "360px"), textOutput("da2_t7_note"))),
                  nav_panel("Effect heatmap", div(class = "da2-preview-panel", plotOutput("da2_t7_heatmap", height = "520px"))))),
              tags$details(class = "p4-files quant-summary", tags$summary("Multi-contrast settings & export"),
                div(class = "small-note", "Multi-contrast summary consumes completed DA 2.0 results. Display selections and clustering do not refit limma/proDA or recalculate BH."),
                uiOutput("da2_t7_controls"), actionButton("da2_t7_export", "Export multi-contrast tables and PDFs", class = "btn-outline-primary btn-sm")),
              tags$details(class = "p4-files quant-summary", tags$summary("Run and design summary"),
                uiOutput("da2_design_summary"), uiOutput("da2_contrast_summary")))),
          quant_tab("exprhm", "Expression heatmap", "Expression heatmap", "Generate heatmap",
            tagList(
              div(class = "p4-fields quant-stack", abundance_input("exprhm"),
                numericInput("hm_top", "Top variable proteins", 100, min = 5)),
              p4_group("Clustering & appearance", heatmap_display_controls("hm"), expanded = TRUE),
              quant_export("exprhm", heatmap = TRUE)))
        )
      ),
      nav_panel("Page 4", p4_workspace()),
      nav_panel("Page 5",
        div(class = "plot-workspace",
          quant_layout("sling", "Slingshot pseudotime", "Generate Slingshot",
            tagList(
              div(class = "p4-fields quant-stack",
                abundance_input("sling"),
                selectInput("sling_reduction", "Reduction", choices = c("PCA", "UMAP")),
                div(class = "small-note", "If groups have time/order: Start = earliest/control, End = final group. For exploratory analysis: Start = control, End = None."),
                uiOutput("slingshot_groups"),
                numericInput("sling_top", "Top pseudotime proteins", 50, min = 2)),
              p4_group("Plot & export",
                div(class = "p4-wide", palette_input("sling")),
                size_inputs("sling"),
                numericInput("sling_heatmap_w_pt", "Top heatmap PDF width (pt)", default_expr_heatmap_width_pt, min = 100),
                numericInput("sling_heatmap_h_pt", "Top heatmap PDF height (pt)", default_expr_heatmap_height_pt, min = 100),
                div(class = "p4-wide", export_input("sling")), expanded = TRUE)),
            tagList(uiOutput("sling_jump"), uiOutput("sling_preview_ui", class = "p4-preview"),
              uiOutput("sling_preview_controls"))))
      )
    )
  ),
  nav_panel("Protein Explorer",
    div(class = "wb-page wb-explorer", workbench(tagList(
      div(class = "small-note", "Select quantified AnalysisIDs through exact identifier lookup. Ambiguous matches require an explicit candidate choice; protein-group members identify the quantified group row and are not split into separate proteins."),
      div(class = "explorer-control-grid",
        div(class = "explorer-control-column",
          tags$details(open = NA, tags$summary("Lookup and protein selection"), uiOutput("explorer_lookup_field_ui"), textAreaInput("explorer_queries", "Protein queries (one per line)", value = "", rows = 4, placeholder = "AnalysisID, gene, accession, protein name, or protein group"), actionButton("explorer_resolve", "Resolve queries", class = "btn-outline-primary btn-sm"), uiOutput("explorer_resolution_status"), uiOutput("explorer_resolution_table_ui"), uiOutput("explorer_candidate_ui"), uiOutput("explorer_selected_controls"), uiOutput("explorer_selected_table_ui")),
          tags$details(tags$summary("Pairing and missingness"), uiOutput("explorer_pair_table_ui"), uiOutput("explorer_missingness_table_ui"))
        ),
        div(class = "explorer-control-column",
          tags$details(open = NA, tags$summary("Display and comparison"), selectInput("explorer_plot_mode", "Plot mode", choices = c("Boxplot + individual sample points" = "boxplot_points", "Boxplot" = "boxplot", "Violin" = "violin", "Individual sample points" = "points", "Violin + individual sample points" = "violin_points"), selected = "boxplot_points"), selectInput("explorer_scale", "Display and test scale", choices = c("log2(x + 1) (default raw-linear display)" = "log2p1", "Log2(x)" = "log2_raw", "Raw imported abundance" = "raw", "Already-log2 (explicit declaration)" = "already_log2"), selected = "log2p1"), selectInput("explorer_y_scale", "Panel y-axis", choices = c("Free y per protein (default)" = "free", "Common y across panel" = "common", "Display-only per-protein z-score" = "zscore"), selected = "free"), selectInput("explorer_summary_overlay", "Mean overlay", choices = c("None" = "none", "Mean" = "mean", "Mean +/- SD" = "mean_sd", "Mean +/- SEM" = "mean_sem"), selected = "none"), checkboxInput("explorer_subject_lines", "Show Subject connecting lines when structurally valid", TRUE), numericInput("explorer_point_size", "Individual point size", 1.8, min = 0.2, max = 6, step = 0.1), palette_input("explorer")),
          tags$details(tags$summary("Optional comparison"), checkboxInput("explorer_stats_enabled", "Enable optional exploratory comparison (default off)", FALSE), uiOutput("explorer_stat_controls"))
        )
      ),
      div(class = "small-note", "Exploratory P-values use one selected directed two-group comparison across the whole panel. BH is within the selected protein panel, not proteome-wide FDR. Subject lines are visualization only and do not imply that a paired test was run."),
      tags$details(id = "explorer_pdf", class = "wb-export",
          tags$summary("Plot & export"),
          div(class = "wb-dimensions", size_inputs("explorer")), export_input("explorer"))
    ), tagList(uiOutput("explorer_preview_ui"), uiOutput("explorer_preview_controls")),
      actions = div(class = "wb-bar",
        actionButton("reset_explorer", "Restore defaults", class = "btn-outline-secondary btn-sm"),
        actionButton("run_explorer", "Generate panel", class = "btn-primary")),
      footer = tags$details(class = "wb-files", tags$summary("Output files"),
        uiOutput("explorer_output_summary")))
    )
  ),
  nav_panel("Time-course", timecourse_ui("timecourse")),
  nav_panel("Exported files", card(card_header("Current output directory"), textOutput("outdir_text"), DTOutput("file_table"))),
  nav_spacer(),
  nav_item(actionButton("about_app", "About", class = "btn-outline-secondary btn-sm")),
  if (!desktop_mode) nav_item(actionButton("exit_app", "Exit app / 退出程序", class = "btn-danger btn-sm"))
)

server <- function(input, output, session) {
  observeEvent(input$about_app, {
    showModal(modalDialog(
      title = paste("ProteoPostZ", app_version),
      tags$p("A desktop application for downstream analysis of proteomics data."),
      tags$p("Developed and maintained by Wenjia Zhang"),
      tags$p("An independent personal software project, freely available for proteomics data analysis."),
      tags$p("Official releases are recommended for analytical consistency and reproducibility."),
      tags$p(tags$strong("Current build status: "), proteopostz_version_info()$stage_status),
      tags$p("Copyright © 2026 Wenjia Zhang (original portions)."),
      tags$p(tags$a(href = "https://github.com/ZhangWenJia-fdu/Proteo-PostZ",
                    "https://github.com/ZhangWenJia-fdu/Proteo-PostZ")),
      tags$p("Original R/Shiny application: GPL-3.0-or-later. Original C# desktop host: MIT."),
      tags$p(tags$a(href = "https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases", "Releases and source code (previous stable: V2.2.1)")),
      tags$p("See docs/SOFTWARE_LICENSE.md and docs/THIRD_PARTY_NOTICES.md in the installation directory."),
      tags$p("Provided as is, without warranty."),
      easyClose = TRUE, footer = modalButton("Close")
    ))
  }, ignoreInit = TRUE)
  rv <- reactiveValues(data = NULL, groups = NULL, preview = list(), preview_files = list(), preview_index = list(), preview_token = list(), status = list(), output_summary = list(), rf_features = NULL, ml_results = list(rf = NULL, l1 = NULL, rfl1 = NULL), load_error = NULL, outdir_error = default_output_error, explorer_resolution = protein_explorer_empty_resolution(), explorer_selected = character(), explorer_observations = NULL, explorer_pair_report = NULL, explorer_snapshot = NULL, explorer_stale = FALSE, da2_result = NULL, da2_snapshot = NULL, da2_stale = FALSE, da2_dataset_token = 0L, da2_selected_contrast = NULL)
  # 每个会话至多保留一张高清临时图。换页或重新生成后，旧图不再复用。
  explorer_hd <- new.env(parent = emptyenv())
  explorer_hd$template <- tempfile("explorer-", fileext = "-%d.%s")
  explorer_hd$file <- sprintf(explorer_hd$template, 1L, "png")
  clear_explorer_hd <- function() {
    explorer_hd$key <- NULL
    if (file.exists(explorer_hd$file)) unlink(explorer_hd$file)
  }
  session$onSessionEnded(clear_explorer_hd)
  explorer_index_cache <- reactiveVal(NULL)
  ids <- c("idbar","venn","upset","phys","cor","rank","cv","pca","umap","tsne","volcano","exprhm","rf","l1","rfl1","feature_umap","feature_hm","sling","explorer")

  observeEvent(input$exit_app, {
    try(tc_worker_cleanup_all(), silent = TRUE)
    shiny::stopApp()
  }, ignoreInit = TRUE)

  for (id in ids) {
    local({
      .id <- id
      output[[paste0(.id, "_preview_ui")]] <- renderUI({
        p <- preview_file_or_null(rv$preview[[.id]])
        preview_class <- paste("preview-wrap", if (identical(.id, "explorer")) "explorer-preview-wrap" else "")
        if (is.null(p)) return(empty_preview(rv$status[[.id]] %||% "No plot generated yet.", if (identical(.id, "explorer")) "explorer-preview-wrap" else character()))
        div(class = preview_class, imageOutput(paste0(.id, "_preview"), height = "auto"))
      })
      output[[paste0(.id, "_preview")]] <- renderImage({
        p <- preview_file_or_null(rv$preview[[.id]])
        if (.id == "explorer") {
          key <- list(p, rv$preview_token[[.id]])
          if (!is.null(explorer_hd$key) && !identical(key, explorer_hd$key)) clear_explorer_hd()
          if (!is.null(p) && isTRUE(input$explorer_expanded)) {
            pdfs <- rv$output_summary[[.id]]$pdfs
            prefix <- paste0(tools::file_path_sans_ext(pdfs), "_preview_")
            pdf <- pdfs[startsWith(p, prefix)]
            if (length(pdf) == 1L && file.exists(pdf)) {
              p <- tryCatch({
                if (!identical(key, explorer_hd$key) || !file.exists(explorer_hd$file)) {
                  size <- pdftools::pdf_pagesize(pdf)[1, c("width", "height")]
                  dpi <- min(432, floor(72 * 2200 / max(size)))
                  if (dpi > 144) {
                    pdftools::pdf_convert(pdf, format = "png", pages = 1, dpi = dpi,
                                          filenames = explorer_hd$template, verbose = FALSE)
                    explorer_hd$key <- key
                  }
                }
                if (identical(key, explorer_hd$key)) explorer_hd$file else p
              }, error = function(e) { clear_explorer_hd(); p })
            }
          }
        }
        req(p)
        list(src = p, contentType = "image/png", alt = paste(.id, "preview"), width = "100%", `data-refresh` = rv$preview_token[[.id]] %||% 0)
      }, deleteFile = FALSE)
      outputOptions(output, paste0(.id, "_preview_ui"), suspendWhenHidden = TRUE)
      outputOptions(output, paste0(.id, "_preview"), suspendWhenHidden = TRUE)
      output[[paste0(.id, "_preview_controls")]] <- renderUI({
        files <- rv$preview_files[[.id]]
        if (is.null(files) || length(files) <= 1) return(NULL)
        idx <- rv$preview_index[[.id]] %||% 1
        div(class = "preview-nav",
          actionButton(paste0(.id, "_preview_prev"), "\u524d\u4e00\u5f20", class = "btn-outline-secondary btn-sm"),
          span(class = "small-note", paste(idx, "/", length(files))),
          actionButton(paste0(.id, "_preview_next"), "\u540e\u4e00\u5f20", class = "btn-outline-secondary btn-sm")
        )
      })
      observeEvent(input[[paste0(.id, "_preview_prev")]], {
        files <- rv$preview_files[[.id]]
        if (is.null(files) || length(files) <= 1) return(NULL)
        idx <- rv$preview_index[[.id]] %||% 1
        idx <- if (idx <= 1) length(files) else idx - 1
        rv$preview_index[[.id]] <- idx
        rv$preview[[.id]] <- files[[idx]]
      }, ignoreInit = TRUE)
      observeEvent(input[[paste0(.id, "_preview_next")]], {
        files <- rv$preview_files[[.id]]
        if (is.null(files) || length(files) <= 1) return(NULL)
        idx <- rv$preview_index[[.id]] %||% 1
        idx <- if (idx >= length(files)) 1 else idx + 1
        rv$preview_index[[.id]] <- idx
        rv$preview[[.id]] <- files[[idx]]
      }, ignoreInit = TRUE)
      output[[paste0(.id, "_output_summary")]] <- renderUI({ output_summary_content(rv$output_summary[[.id]]) })
    })
  }

  # 按已生成的预览文件定位，缺少某张图时不按固定位置猜测。
  output$sling_jump <- renderUI({
    files <- rv$preview_files[["sling"]]
    if (length(files) < 2L) return(NULL)
    labels <- c(slingshot_pseudotime_trajectory = "Trajectory", UMAP_by_stage = "Stage",
                UMAP_by_pseudotime = "Pseudotime", Top_pseudotime_proteins_heatmap = "Top proteins")
    keys <- sub("_preview_.*$", "", basename(files))
    current <- rv$preview_index[["sling"]] %||% 1L
    div(class = "sling-views", lapply(seq_along(files), function(i) {
      label <- if (keys[i] %in% names(labels)) labels[[keys[i]]] else paste("Plot", i)
      tags$button(type = "button", class = if (i == current) "btn btn-primary btn-sm" else "btn btn-light btn-sm",
        `aria-pressed` = if (i == current) "true" else "false",
        onclick = sprintf("Shiny.setInputValue('sling_view', %d, {priority:'event'})", i), label)
    }))
  })
  observeEvent(input$sling_view, {
    files <- rv$preview_files[["sling"]]
    i <- input$sling_view
    req(i %in% seq_along(files))
    rv$preview_index[["sling"]] <- i
    rv$preview[["sling"]] <- files[[i]]
  })

  qc_preview_ids <- c(
    "qc_sample_missingness_preview",
    "qc_protein_missingness_preview",
    "qc_missingness_heatmap_preview",
    "qc_missingness_abundance_preview",
    "qc_sample_abundance_preview"
  )
  for (i in seq_along(qc_preview_ids)) {
    local({
      .id <- qc_preview_ids[[i]]
      .index <- i
      output[[paste0(.id, "_ui")]] <- renderUI({
        files <- rv$preview_files[["qc"]]
        p <- if (!is.null(files) && length(files) >= .index) preview_file_or_null(files[[.index]]) else NULL
        if (is.null(p)) return(empty_preview(rv$status[["qc"]] %||% "No plot generated yet."))
        div(class = "preview-wrap", imageOutput(.id, height = "auto"))
      })
      output[[.id]] <- renderImage({
        files <- rv$preview_files[["qc"]]
        if (is.null(files) || length(files) < .index) return(NULL)
        p <- files[[.index]]
        p <- preview_file_or_null(p)
        req(p)
        list(src = p, contentType = "image/png", alt = .id,
             width = "100%", `data-refresh` = rv$preview_token[["qc"]] %||% 0)
      }, deleteFile = FALSE)
      outputOptions(output, paste0(.id, "_ui"), suspendWhenHidden = TRUE)
      outputOptions(output, .id, suspendWhenHidden = TRUE)
    })
  }
  output$qc_output_summary <- renderUI({ output_summary_content(rv$output_summary[["qc"]]) })

  is_standard_matrix_data <- function(dat = rv$data) identical(dat$input_family %||% dat$input_source %||% dat$software %||% "", "standard_matrix")
  is_dda_data <- function(dat = rv$data) identical(dat$input_family %||% "", "dda")
  quant_only <- function(dat = rv$data) identical(dat$dda_evidence$mode, "quantification_only")
  observe({
    session$sendCustomMessage("ddaIdentification", list(disabled = quant_only()))
  })
  count_metric_choices <- function(dat = rv$data) {
    if (quant_only(dat)) return(c("Quantified protein count" = "Quantified_Protein_Count"))
    if (is_standard_matrix_data(dat)) {
      c("Quantified protein count" = "Quantified_Protein_Count")
    } else if (identical(dat$input_source %||% "", "peaks") && identical(dat$peaks_subtype %||% "", "lfq")) {
      c(
        "Identification count (unavailable)" = "Identified_Protein_Count",
        "Quantified protein count" = "Quantified_Protein_Count"
      )
    } else {
      c(
        "Identification count" = "Identified_Protein_Count",
        "Quantified protein count" = "Quantified_Protein_Count"
      )
    }
  }
  active_count_column <- reactive({
    req(rv$data)
    choices <- unname(count_metric_choices(rv$data))
    if (quant_only()) return("Quantified_Protein_Count")
    requested <- input$count_metric %||% if (is_standard_matrix_data() || (identical(rv$data$input_source %||% "", "peaks") && identical(rv$data$peaks_subtype %||% "", "lfq"))) "Quantified_Protein_Count" else "Identified_Protein_Count"
    if (requested %in% choices) requested else choices[[1]]
  })
  count_metric_text <- function(count_col = active_count_column()) {
    switch(
      count_col,
      Identified_Protein_Count = list(
        title = "Identification count",
        y_label = "Identified protein count",
        barplot_title = "Sample identification count"
      ),
      Quantified_Protein_Count = list(
        title = "Quantified protein count",
        y_label = "Quantified protein count",
        barplot_title = if (is_standard_matrix_data()) {
          "Available quantitative values"
        } else {
          "Sample quantified protein count"
        }
      ),
      list(
        title = count_col,
        y_label = count_col,
        barplot_title = count_col
      )
    )
  }
  reset_quant_selection <- function(id) {
    updateSelectInput(session, paste0(id, "_subset"), selected = "all")
    for (suffix in c("_samples", "_groups")) updateSelectizeInput(session, paste0(id, suffix), selected = character())
  }
  pending_dda <- reactiveVal(NULL)
  clear_loaded_input <- function() {
    if (!is.null(pending_dda())) {
      pending_dda(NULL)
      removeModal()
    }
    rv$dda_folder <- NULL
    for (id in c("qc", "cor", "cv")) reset_quant_selection(id)
    old_pngs <- unlist(rv$preview_files, use.names = FALSE)
    if (length(old_pngs) > 0) unlink(existing_files(old_pngs), force = TRUE)
    rv$data <- NULL
    rv$timecourse_input <- NULL
    rv$groups <- NULL
    rv$rf_features <- NULL
    rv$ml_results <- list(rf = NULL, l1 = NULL, rfl1 = NULL)
    rv$ml_modes <- list()
    rv$preview <- list()
    rv$preview_files <- list()
    rv$preview_index <- list()
    rv$preview_token <- list()
    rv$status <- list()
    rv$output_summary <- list()
    rv$load_error <- NULL
    rv$explorer_resolution <- protein_explorer_empty_resolution()
    rv$explorer_selected <- character()
    rv$explorer_observations <- NULL
    rv$explorer_pair_report <- NULL
    rv$explorer_snapshot <- NULL
    rv$explorer_stale <- FALSE
    explorer_index_cache(NULL)
    rv$da2_result <- NULL
    rv$da2_snapshot <- NULL
    rv$da2_stale <- FALSE
    rv$da2_selected_contrast <- NULL
    rv$da2_dataset_token <- as.integer(rv$da2_dataset_token %||% 0L) + 1L
  }
  observeEvent(input$input_family, {
    clear_loaded_input()
    if (!identical(input$input_family, "standard_matrix")) {
      updateSelectInput(session, "standard_zero_mode", selected = "")
      updateCheckboxInput(session, "standard_accessions", value = FALSE)
    }
  }, ignoreInit = TRUE)
  observeEvent(input$dia_format, { if (!is.null(rv$data)) clear_loaded_input() }, ignoreInit = TRUE)
  observeEvent(input$dda_format, { if (!is.null(rv$data)) clear_loaded_input() }, ignoreInit = TRUE)
  observeEvent(input$file_path, { clear_loaded_input() }, ignoreInit = TRUE)
  observeEvent(input$row_id, { if (!is.null(rv$data)) clear_loaded_input() }, ignoreInit = TRUE)
  observeEvent(input$standard_accessions, {
    if (is_standard_matrix_data() && !identical(isTRUE(rv$data$standard_accessions), isTRUE(input$standard_accessions))) {
      clear_loaded_input()
      showNotification("Enrichment mapping changed. Click Load data again.", type = "warning")
    }
  }, ignoreInit = TRUE, priority = 100)
  observeEvent(input$standard_zero_mode, {
    if (is_standard_matrix_data()) clear_loaded_input()
  }, ignoreInit = TRUE)
  output$detected_format_message <- renderUI({
    if (quant_only()) return(div(class = "detect-note", "Quantification only — identification-based analyses are unavailable. ",
      rv$data$dda_evidence$problem, " Output: ", outdir()))
    path <- trimws(input$file_path %||% "")
    family <- input$input_family %||% "dia"
    if (!nzchar(path) || identical(family, "standard_matrix")) return(NULL)
    if (!file.exists(path)) return(div(class = "detect-note", "Format detection: waiting for an existing file path."))
    selected <- if (family == "dia") input$dia_format %||% "auto" else input$dda_format %||% "auto"
    detected <- tryCatch(
      detect_input_format(path, family),
      error = function(e) list(id = NA_character_, label = "Detection failed", evidence = conditionMessage(e), ambiguous = FALSE)
    )
    selected_note <- if (identical(selected, "auto")) "Loader will use the detected format." else paste0("Manual override selected: ", selected, ".")
    msg <- paste0("Detected format: ", detected$label, "\n", detected$evidence, "\n", selected_note)
    if (isTRUE(detected$ambiguous)) msg <- paste0(msg, "\nMultiple signatures matched: ", paste(detected$all_hits, collapse = ", "), ". The first registered match is shown.")
    div(class = "detect-note", msg)
  })
  standard_input_summary_df <- function(dat) {
    total_cells <- length(dat$analysis_quant_matrix)
    total_missing <- sum(dat$missingness_matrix)
    available <- dat$available_quantitative_value_count
    data.frame(
      Metric = c(
        "File type",
        "First column name",
        "First column as UniProt accessions for enrichment",
        "Atypical accession formats",
        "Feature count",
        "Sample count",
        "Zero handling mode",
        "Original zero cell count",
        "Explicit missing value count",
        "Total missing value count after selected mode",
        "Number of available quantitative values",
        "Available quantitative value proportion",
        "Duplicate features present",
        "All-missing sample columns present"
      ),
      Value = c(
        toupper(tools::file_ext(input$file_path)),
        dat$feature_column_name,
        if (isTRUE(dat$standard_accessions)) "Yes" else "No",
        dat$accession_format_exceptions %||% "Not checked",
        nrow(dat$quantity),
        ncol(dat$quantity),
        paste0(dat$missingness_mode, " - ", dat$missingness_mode_label),
        dat$raw_zero_cell_count,
        dat$explicit_missing_value_count,
        total_missing,
        available,
        if (total_cells > 0) sprintf("%.2f%%", 100 * available / total_cells) else "NA",
        "No",
        "No"
      ),
      stringsAsFactors = FALSE
    )
  }
  standard_mode_note <- function() {
    if (is_standard_matrix_data()) paste0("Zero handling mode: ", rv$data$missingness_mode, " - ", rv$data$missingness_mode_label) else NULL
  }
  input_format_summary_df <- function(dat) {
    data.frame(
      Metric = c("Input category", "Detected/selected format", "Data level", "Feature count", "Sample count", "Format evidence"),
      Value = c(
        dat$input_family %||% dat$input_source %||% dat$software %||% "unknown",
        dat$format_label %||% dat$input_source %||% dat$software %||% "unknown",
        dat$data_level %||% "protein",
        nrow(dat$quantity),
        ncol(dat$quantity),
        dat$format_evidence %||% "Manual input format."
      ),
      stringsAsFactors = FALSE
    )
  }
  outdir <- reactive({
    root <- normalizePath(trimws(input$outdir %||% ""), winslash = "/", mustWork = FALSE)
    if (is.null(rv$dda_folder)) root else file.path(root, rv$dda_folder)
  })
  ensure_output_dir <- function() {
    path <- trimws(input$outdir %||% "")
    if (!nzchar(path)) stop("Choose an output directory before loading data or running an analysis.")
    path <- outdir()
    dir.create(path, recursive = TRUE, showWarnings = FALSE)
    if (!dir.exists(path)) stop("The output directory could not be created: ", path)
    probe <- tempfile(".proteopostz-write-check-", tmpdir = path)
    if (!isTRUE(file.create(probe))) stop("The output directory is not writable: ", path)
    unlink(probe)
    normalizePath(path, winslash = "/", mustWork = TRUE)
  }
  timecourse_server("timecourse", reactive(rv$data), reactive(rv$da2_dataset_token),
    function() req(rv$timecourse_input), ensure_output_dir)
  observeEvent(input$outdir, {
    rv$outdir_error <- tryCatch({ ensure_output_dir(); NULL }, error = function(e) conditionMessage(e))
  }, ignoreInit = FALSE)
  pts <- function(prefix) c(input[[paste0(prefix, "_w_pt")]] / 72, input[[paste0(prefix, "_h_pt")]] / 72)
  analysis_dir <- function(id) { d <- file.path(outdir(), id); dir.create(d, recursive = TRUE, showWarnings = FALSE); d }
  reset_common <- function(id, palette = TRUE, export = TRUE, width_pt = default_plot_width_pt, height_pt = default_plot_height_pt) {
    updateNumericInput(session, paste0(id, "_w_pt"), value = width_pt)
    updateNumericInput(session, paste0(id, "_h_pt"), value = height_pt)
    if (palette) updateSelectInput(session, paste0(id, "_palette"), selected = "npg")
    if (export) updateCheckboxInput(session, paste0(id, "_export_csv"), value = TRUE)
  }
  observeEvent(input$reset_idbar, { reset_common("idbar") })
  observeEvent(input$reset_venn, { updateNumericInput(session, "venn_min_reps", value = 1); reset_common("venn") })
  observeEvent(input$reset_upset, { updateNumericInput(session, "upset_min_reps", value = 1); reset_common("upset", palette = FALSE) })
  observeEvent(input$reset_phys, { updateNumericInput(session, "phys_min_reps", value = 1); updateCheckboxInput(session, "phys_sqrt_axis", value = FALSE); updateSelectInput(session, "annotation_preset", selected = "human"); updateTextInput(session, "annotation_file", value = default_annotation_file); reset_common("phys") })
  observeEvent(input$reset_cor, { reset_quant_selection("cor"); updateSelectInput(session, "cor_missing", selected = "pairwise"); updateNumericInput(session, "cor_min_shared", value = 3); updateSelectInput(session, "cor_transform", selected = "log2p1"); cluster_k <- if (is.null(rv$data)) 1 else length(levels(group_info()$Group)); cor_auto_cluster_k(cluster_k); updateSelectInput(session, "cor_method", selected = "pearson"); updateSelectInput(session, "cor_order", selected = "original"); updateSelectInput(session, "cor_cluster_distance", selected = "one_minus_correlation"); updateSelectInput(session, "cor_cluster_linkage", selected = "complete"); updateNumericInput(session, "cor_cluster_k", value = cluster_k); updateSelectInput(session, "cor_style", selected = "clean"); updateCheckboxInput(session, "cor_numbers", value = TRUE); updateNumericInput(session, "cor_digits", value = 2); updateNumericInput(session, "cor_font", value = 8); updateSelectInput(session, "cor_color", selected = "blue_white_red"); updateNumericInput(session, "cor_min", value = -1); updateNumericInput(session, "cor_max", value = 1); reset_common("cor", palette = FALSE, width_pt = default_cor_heatmap_width_pt, height_pt = default_cor_heatmap_height_pt) })
  observeEvent(input$reset_qc, { reset_quant_selection("qc"); updateSelectInput(session, "qc_box_scope", selected = "all"); updateSelectInput(session, "qc_transform", selected = "log2p1"); updateNumericInput(session, "qc_heatmap_top_n", value = 200); reset_common("qc", width_pt = 420, height_pt = 300); updateNumericInput(session, "qc_heatmap_w_pt", value = 480); updateNumericInput(session, "qc_heatmap_h_pt", value = 650) })
  rank_metrics <- c("PG.Quantity", "PG.IBAQ")
  output$rank_metric_ui <- renderUI({
    if (identical(rv$data$software, "Spectronaut"))
      selectInput("rank_metric", "Abundance metric", choices = rank_metrics)
  })
  rank_metric <- reactive({
    # 仅以实际载入的格式为准，忽略切换数据后残留的控件值。
    if (!identical(rv$data$software, "Spectronaut")) return(NULL)
    metric <- input$rank_metric %||% rank_metrics[1]
    if (!metric %in% rank_metrics) stop("Unknown Spectronaut rank-abundance metric.")
    metric
  })
  observeEvent(input$reset_rank, {
    updateSelectInput(session, "rank_metric", selected = rank_metrics[1])
    updateSelectInput(session, "rank_transform", selected = "log2")
    reset_common("rank")
  })
  observeEvent(input$reset_cv, { reset_quant_selection("cv"); updateSelectInput(session, "cv_input_scale", selected = "linear"); updateSelectInput(session, "cv_scope", selected = "common"); updateSelectInput(session, "cv_rule", selected = "both"); updateNumericInput(session, "cv_both_count", value = 3); updateNumericInput(session, "cv_both_percent", value = 75); updateNumericInput(session, "cv_min_count", value = 2); updateSelectInput(session, "cv_min_percent", selected = "50"); updateSelectInput(session, "cv_range", selected = "full"); updateNumericInput(session, "cv_max", value = 60); reset_common("cv") })
  observeEvent(input$reset_pca, { updateSelectInput(session, "pca_transform", selected = "log2p1"); updateNumericInput(session, "pca_min_valid", value = 0.5); reset_common("pca") })
  observeEvent(input$reset_umap, { updateSelectInput(session, "umap_transform", selected = "log2p1"); updateNumericInput(session, "umap_min_valid", value = 0.5); updateNumericInput(session, "umap_neighbors", value = 10); updateNumericInput(session, "umap_min_dist", value = 0.1); reset_common("umap") })
  observeEvent(input$reset_tsne, { updateSelectInput(session, "tsne_transform", selected = "log2p1"); updateNumericInput(session, "tsne_min_valid", value = 0.5); updateTextInput(session, "tsne_perplexity", value = "Auto"); updateNumericInput(session, "tsne_max_iter", value = 1000); reset_common("tsne") })
  observeEvent(input$reset_volcano, { updateSelectInput(session, "volcano_transform", selected = "log2p1"); updateSelectInput(session, "volcano_fc_method", selected = "log2_then_diff"); updateSelectInput(session, "volcano_test_method", selected = "limma"); updateSelectInput(session, "volcano_sig_metric", selected = "adj_p"); updateNumericInput(session, "log2fc", value = 1); updateNumericInput(session, "adj_p_cutoff", value = 0.05); updateNumericInput(session, "raw_p_cutoff", value = 0.05); reset_common("volcano", palette = FALSE) })
  observeEvent(input$reset_da2, {
    reset_groups <- if (is.null(rv$data)) NULL else levels(group_info()$Group)
    updateSelectizeInput(session, "da2_groups", selected = reset_groups)
    if (length(reset_groups)) updateSelectInput(session, "da2_reference", selected = reset_groups[[1L]])
    updateCheckboxInput(session, "da2_subject_adjust", value = FALSE)
    updateSelectInput(session, "da2_engine", selected = "limma")
    updateRadioButtons(session, "da2_scale", selected = "raw_linear")
    updateCheckboxInput(session, "da2_proda_median_normalization", value = FALSE)
    updateNumericInput(session, "da2_min_valid_fraction", value = 0)
    updateSelectInput(session, "da2_contrast_mode", selected = "reference_vs_others")
    updateCheckboxInput(session, "da2_advanced_open", value = FALSE)
    updateCheckboxInput(session, "da2_request_overall", value = TRUE)
    updateSelectInput(session, "da2_sig_metric", selected = "adj_p")
    updateNumericInput(session, "da2_effect_cutoff", value = 1)
    updateNumericInput(session, "da2_q_cutoff", value = 0.05)
    updateNumericInput(session, "da2_raw_p_cutoff", value = 0.05)
    reset_common("da2")
  }, ignoreInit = TRUE)
  reset_heatmap_controls <- function(prefix) {
    cluster_k <- if (is.null(rv$data)) 1 else length(levels(group_info()$Group))
    heatmap_auto_cluster_k[[prefix]] <- cluster_k
    updateSelectInput(session, paste0(prefix, "_row_cluster"), selected = "hclust")
    updateNumericInput(session, paste0(prefix, "_row_hclust_k"), value = 1)
    updateNumericInput(session, paste0(prefix, "_row_k"), value = 1)
    updateSelectInput(session, paste0(prefix, "_col_cluster"), selected = "hclust")
    updateNumericInput(session, paste0(prefix, "_col_hclust_k"), value = cluster_k)
    updateNumericInput(session, paste0(prefix, "_col_k"), value = cluster_k)
    updateSelectInput(session, paste0(prefix, "_row_labels"), selected = "none")
    updateSelectInput(session, paste0(prefix, "_color_scheme"), selected = "blue_white_red")
    updateSelectInput(session, paste0(prefix, "_group_palette"), selected = "npg")
    updateSelectInput(session, paste0(prefix, "_cluster_palette"), selected = "lancet")
  }
  observeEvent(input$reset_exprhm, { updateSelectInput(session, "exprhm_transform", selected = "log2p1"); updateNumericInput(session, "hm_top", value = 100); reset_heatmap_controls("hm"); reset_common("exprhm", palette = FALSE, width_pt = default_expr_heatmap_width_pt, height_pt = default_expr_heatmap_height_pt) })
  observeEvent(input$reset_rf, { updateSelectInput(session, "rf_transform", selected = "log2p1"); updateNumericInput(session, "rf_seed", value = 123); updateSelectInput(session, "rf_split_mode", selected = "auto"); updateNumericInput(session, "rf_train_prop", value = 0.7); updateCheckboxInput(session, "rf_small_sample", value = FALSE); updateNumericInput(session, "rf_stability_repeats", value = 50); updateNumericInput(session, "rf_stability_top_var_n", value = 200); updateNumericInput(session, "rf_stability_top20_weight", value = 0.35); updateNumericInput(session, "rf_stability_top50_weight", value = 0.25); updateNumericInput(session, "rf_stability_gini_weight", value = 0.10); updateNumericInput(session, "rf_top", value = 50); updateNumericInput(session, "rf_ntree", value = 500); updateTextInput(session, "rf_mtry", value = "Auto"); reset_common("rf") })
  observeEvent(input$reset_l1, { updateSelectInput(session, "l1_transform", selected = "log2p1"); updateNumericInput(session, "l1_seed", value = 123); updateSelectInput(session, "l1_split_mode", selected = "auto"); updateNumericInput(session, "l1_train_prop", value = 0.7); updateCheckboxInput(session, "l1_small_sample", value = FALSE); updateNumericInput(session, "l1_stability_repeats", value = 50); updateNumericInput(session, "l1_stability_top_var_n", value = 200); updateNumericInput(session, "l1_alpha", value = 1); updateSelectInput(session, "l1_lambda", selected = "lambda.1se"); updateTextInput(session, "l1_folds", value = "Auto"); updateNumericInput(session, "l1_top", value = 50); reset_common("l1") })
  observeEvent(input$reset_rfl1, { updateSelectInput(session, "rfl1_transform", selected = "log2p1"); updateNumericInput(session, "rfl1_seed", value = 123); updateSelectInput(session, "rfl1_split_mode", selected = "auto"); updateNumericInput(session, "rfl1_train_prop", value = 0.7); updateCheckboxInput(session, "rfl1_small_sample", value = FALSE); updateNumericInput(session, "rfl1_stability_repeats", value = 50); updateNumericInput(session, "rfl1_stability_top_var_n", value = 200); updateNumericInput(session, "rfl1_stability_rf_top20_weight", value = 0.35); updateNumericInput(session, "rfl1_stability_rf_top50_weight", value = 0.25); updateNumericInput(session, "rfl1_stability_l1_weight", value = 0.30); updateNumericInput(session, "rfl1_stability_gini_weight", value = 0.10); updateNumericInput(session, "rfl1_top", value = 50); updateNumericInput(session, "rfl1_ntree", value = 500); updateTextInput(session, "rfl1_mtry", value = "Auto"); updateNumericInput(session, "rfl1_alpha", value = 1); updateSelectInput(session, "rfl1_lambda", selected = "lambda.1se"); updateTextInput(session, "rfl1_folds", value = "Auto"); reset_common("rfl1") })
  observeEvent(input$reset_feature_umap, { updateSelectInput(session, "feature_umap_transform", selected = "inherit"); updateSelectInput(session, "feature_umap_source", selected = "rf"); updateNumericInput(session, "feature_top_umap", value = 50); updateNumericInput(session, "feature_umap_min_valid", value = 0.5); updateNumericInput(session, "feature_umap_neighbors", value = 10); updateNumericInput(session, "feature_umap_min_dist", value = 0.1); reset_common("feature_umap") })
  observeEvent(input$reset_feature_hm, { updateSelectInput(session, "feature_hm_transform", selected = "inherit"); updateSelectInput(session, "feature_hm_source", selected = "rf"); updateNumericInput(session, "feature_top_hm", value = 50); reset_heatmap_controls("feature_hm"); reset_common("feature_hm", palette = FALSE, width_pt = default_expr_heatmap_width_pt, height_pt = default_expr_heatmap_height_pt) })
  observeEvent(input$reset_sling, { updateSelectInput(session, "sling_transform", selected = "log2p1"); updateSelectInput(session, "sling_reduction", selected = "PCA"); updateNumericInput(session, "sling_top", value = 50); updateNumericInput(session, "sling_heatmap_w_pt", value = default_expr_heatmap_width_pt); updateNumericInput(session, "sling_heatmap_h_pt", value = default_expr_heatmap_height_pt); reset_common("sling") })
  observeEvent(input$reset_explorer, {
    rv$explorer_resolution <- protein_explorer_empty_resolution()
    rv$explorer_selected <- character()
    updateTextAreaInput(session, "explorer_queries", value = "")
    updateSelectInput(session, "explorer_plot_mode", selected = "boxplot_points")
    updateSelectInput(session, "explorer_summary_overlay", selected = "none")
    updateSelectInput(session, "explorer_scale", selected = "log2p1")
    updateCheckboxInput(session, "explorer_subject_lines", value = TRUE)
    updateSelectInput(session, "explorer_y_scale", selected = "free")
    updateNumericInput(session, "explorer_point_size", value = 1.8)
    updateCheckboxInput(session, "explorer_stats_enabled", value = FALSE)
    reset_common("explorer")
    rv$explorer_observations <- NULL
    rv$explorer_pair_report <- NULL
    rv$explorer_snapshot <- NULL
    rv$explorer_stale <- FALSE
    rv$output_summary[["explorer"]] <- NULL
  }, ignoreInit = TRUE)
  annotation_path <- reactive({
    preset <- input$annotation_preset %||% "human"
    if (preset == "human") return(file.path(annotation_dir, "uniprot_reviewed_human_9606_annotations.csv"))
    if (preset == "mouse") return(file.path(annotation_dir, "uniprot_reviewed_mouse_10090_annotations.csv"))
    if (preset == "celegans") return(file.path(annotation_dir, "uniprot_all_celegans_6239_annotations.csv"))
    input$annotation_file
  })

  preview_pdf <- function(pdf) {
    png_base <- file.path(dirname(pdf), paste0(tools::file_path_sans_ext(basename(pdf)), "_preview_", as.integer(Sys.time()), "_", sample.int(1000000, 1)))
    png_template <- paste0(png_base, "_%d.%s")
    png <- paste0(png_base, "_1.png")
    ok <- FALSE
    pdf <- preview_file_or_null(pdf)
    if (requireNamespace("pdftools", quietly = TRUE) && !is.null(pdf)) {
      try({ pdftools::pdf_convert(pdf, format = "png", pages = 1, dpi = 144, filenames = png_template, verbose = FALSE); ok <- !is.null(preview_file_or_null(png)) }, silent = TRUE)
    }
    if (ok) png else NA_character_
  }
  json_escape <- function(x) {
    x <- as.character(x %||% "")
    x <- gsub("\\\\", "\\\\\\\\", x)
    x <- gsub('"', '\\"', x)
    x <- gsub("\n", "\\\\n", x, fixed = TRUE)
    x
  }
  feature_source_modes <- function(id) {
    source <- input[[paste0(id, "_source")]]
    keys <- if (source == "union") names(Filter(length, rv$ml_results)) else source
    rv$ml_modes[keys]
  }
  cv_filter <- function() {
    scope <- input$cv_scope %||% "common"
    if (scope == "within") return(list(rule = "within", count = 2L))
    if (scope == "common") return(list(rule = "percent", count = 2L, percent = 100))
    rule <- input$cv_rule %||% "both"
    if (rule == "both") return(list(rule = rule, count = input$cv_both_count %||% 3L,
                                     percent = input$cv_both_percent %||% 75L))
    count <- input$cv_min_count
    pct <- input$cv_min_percent %||% "50"
    list(rule = rule, count = if (rule == "count") count %||% 2L else 2L,
         percent = if (rule == "percent") as.numeric(pct))
  }

  plot_mode <- function(id) {
    mode <- input[[paste0(id, "_transform")]] %||% "log2p1"
    if (mode == "inherit") {
      modes <- unique(unlist(feature_source_modes(id), use.names = FALSE))
      if (length(modes) != 1L) stop("Choose an explicit transformation for mixed or unavailable feature selection scales.")
      return(modes[[1L]])
    }
    if (id == "rank" && mode == "log2") "log2p1" else mode
  }
  analysis_parameters <- function(id) {
    switch(id,
      pca = list(min_valid_fraction = input$pca_min_valid),
      umap = list(min_valid_fraction = input$umap_min_valid, n_neighbors = input$umap_neighbors, min_dist = input$umap_min_dist),
      tsne = list(min_valid_fraction = input$tsne_min_valid, perplexity = input$tsne_perplexity, max_iter = input$tsne_max_iter),
      rf = list(seed = input$rf_seed, split_mode = input$rf_split_mode, train_prop = input$rf_train_prop, small_sample = isTRUE(input$rf_small_sample), top_n = input$rf_top, ntree = input$rf_ntree, mtry = input$rf_mtry, stability_repeats = input$rf_stability_repeats, stability_training_proportion = input$rf_train_prop, stability_top20_weight = input$rf_stability_top20_weight, stability_top50_weight = input$rf_stability_top50_weight, stability_gini_weight = input$rf_stability_gini_weight),
      l1 = list(seed = input$l1_seed, split_mode = input$l1_split_mode, train_prop = input$l1_train_prop, small_sample = isTRUE(input$l1_small_sample), alpha = input$l1_alpha, lambda = input$l1_lambda, cv_folds = input$l1_folds, top_n = input$l1_top, stability_repeats = input$l1_stability_repeats, stability_training_proportion = input$l1_train_prop),
      rfl1 = list(seed = input$rfl1_seed, split_mode = input$rfl1_split_mode, train_prop = input$rfl1_train_prop, small_sample = isTRUE(input$rfl1_small_sample), top_n = input$rfl1_top, ntree = input$rfl1_ntree, mtry = input$rfl1_mtry, alpha = input$rfl1_alpha, lambda = input$rfl1_lambda, cv_folds = input$rfl1_folds, stability_repeats = input$rfl1_stability_repeats, stability_training_proportion = input$rfl1_train_prop, stability_rf_top20_weight = input$rfl1_stability_rf_top20_weight, stability_rf_top50_weight = input$rfl1_stability_rf_top50_weight, stability_l1_weight = input$rfl1_stability_l1_weight, stability_gini_weight = input$rfl1_stability_gini_weight),
      volcano = list(reference_group = input$volcano_a, comparison_group = input$volcano_b, fc_method = input$volcano_fc_method, test_method = input$volcano_test_method, significance_metric = input$volcano_sig_metric, log2fc_cutoff = input$log2fc, adjusted_p_cutoff = input$adj_p_cutoff, raw_p_cutoff = input$raw_p_cutoff),
      da2 = list(selected_groups = input$da2_groups, reference_group = input$da2_reference, contrast_mode = input$da2_contrast_mode, subject_adjustment = isTRUE(input$da2_subject_adjust), input_scale = input$da2_scale, min_valid_fraction = input$da2_min_valid_fraction, significance_metric = input$da2_sig_metric, effect_cutoff = input$da2_effect_cutoff, q_cutoff = input$da2_q_cutoff, raw_p_cutoff = input$da2_raw_p_cutoff, overall_requested = isTRUE(input$da2_request_overall)),
      cv = list(coverage = input$cv_scope %||% "common", range_mode = input$cv_range %||% "full",
        plot_max_percent = input$cv_max, coverage_rule = cv_filter()$rule,
        minimum_observed = cv_filter()$count, minimum_percent = cv_filter()$percent,
        unit = "percent", formula = "100 * sample SD / mean"),
      qc = list(box_scope = input$qc_box_scope %||% "all", heatmap_top_n = input$qc_heatmap_top_n, palette = input$qc_palette, width_pt = input$qc_w_pt, height_pt = input$qc_h_pt, heatmap_width_pt = input$qc_heatmap_w_pt, heatmap_height_pt = input$qc_heatmap_h_pt),
      rank = c(list(transform = input$rank_transform %||% "log2"),
               if (!is.null(rank_metric())) list(metric = rank_metric())),
      cor = list(method = input$cor_method, coverage = input$cor_missing %||% "pairwise",
        min_shared = if (!identical(input$cor_missing, "legacy")) input$cor_min_shared %||% 3,
        style = input$cor_style, show_numbers = input$cor_numbers, sample_order = input$cor_order, clustering_distance = input$cor_cluster_distance, clustering_linkage = input$cor_cluster_linkage, clustering_k = input$cor_cluster_k),
      exprhm = list(top_n = input$hm_top, row_clustering = input$hm_row_cluster, row_hierarchical_k = input$hm_row_hclust_k, row_kmeans_k = input$hm_row_k, column_clustering = input$hm_col_cluster, column_hierarchical_k = input$hm_col_hclust_k, column_kmeans_k = input$hm_col_k, row_labels = input$hm_row_labels, color_scheme = input$hm_color_scheme, group_palette = input$hm_group_palette, group_annotation_colors = heatmap_annotation_colors("hm", "group", levels(group_info()$Group)), cluster_palette = input$hm_cluster_palette, cluster_annotation_colors = heatmap_annotation_colors("hm", "cluster", heatmap_cluster_labels("hm"))),
      feature_hm = list(source = input$feature_hm_source, top_n = input$feature_top_hm, row_clustering = input$feature_hm_row_cluster, row_hierarchical_k = input$feature_hm_row_hclust_k, row_kmeans_k = input$feature_hm_row_k, column_clustering = input$feature_hm_col_cluster, column_hierarchical_k = input$feature_hm_col_hclust_k, column_kmeans_k = input$feature_hm_col_k, row_labels = input$feature_hm_row_labels, color_scheme = input$feature_hm_color_scheme, group_palette = input$feature_hm_group_palette, group_annotation_colors = heatmap_annotation_colors("feature_hm", "group", levels(group_info()$Group)), cluster_palette = input$feature_hm_cluster_palette, cluster_annotation_colors = heatmap_annotation_colors("feature_hm", "cluster", heatmap_cluster_labels("feature_hm"))),
      feature_umap = list(source = input$feature_umap_source, top_n = input$feature_top_umap, min_valid_fraction = input$feature_umap_min_valid, n_neighbors = input$feature_umap_neighbors, min_dist = input$feature_umap_min_dist),
      explorer = explorer_settings(),
      list()
    )
  }
  write_analysis_manifest <- function(id, pdfs, csvs, note = NULL, quant_run = NULL) {
    if (!requireNamespace("jsonlite", quietly = TRUE) || is.null(rv$data)) return(invisible(NULL))
    dat <- data_for_analysis()
    files <- unique(normalizePath(c(existing_files(pdfs), existing_files(csvs)), winslash = "/", mustWork = FALSE))
    manifest <- list(
      app = list(name = "ProteoPostZ", version = app_version, generated_at = format(Sys.time(), "%Y-%m-%d %H:%M:%S %z")),
      runtime = list(proteopostz_version = app_version, r_version = R.version$version.string, platform = R.version$platform),
      package_versions = runtime_package_metadata(),
      input = list(
        file = normalizePath(input$file_path, winslash = "/", mustWork = FALSE),
        category = dat$input_family %||% dat$input_source %||% dat$software %||% "",
        format = dat$format_label %||% dat$input_source %||% dat$software %||% "",
        detection_evidence = dat$format_evidence %||% "",
        data_level = dat$data_level %||% "protein",
        features = nrow(dat$quantity),
        samples = ncol(dat$quantity),
        zero_handling = if (is_standard_matrix_data(dat)) paste0(dat$missingness_mode, " - ", dat$missingness_mode_label) else "not applicable"
      ),
      grouping = sample_metadata(),
      analysis = list(id = id, parameters = analysis_parameters(id), note = note %||% ""),
      preprocessing = if (id == "da2") {
        # 以已完成的模型为准，避免切换引擎后错误标注转换。
        provenance <- rv$da2_result$input_provenance
        transform <- provenance$transformation %||% provenance$transform
        list(input_scale = provenance$input_scale, transformation = transform,
             label = if (identical(transform, "none_already_log2")) "Already log2" else transform,
             imputation = "none", normalization = rv$da2_result$run$Normalization)
      } else if (id == "explorer") {
        mode <- explorer_settings()$display_scale
        list(input_scale = if (mode == "already_log2") "already_log2" else "raw_linear",
             transformation = mode, label = if (mode == "raw") "Raw abundance" else abundance_labels[[mode]],
             imputation = "none")
      } else if (id == "cv") {
        list(input_scale = "raw_linear", transformation = "none", label = "Linear abundance",
             imputation = "none", normalization = "none")
      } else if (id %in% analysis_scale_ids) {
        mode <- plot_mode(id)
        prep <- list(input_scale = if (mode == "already_log2") "already_log2" else "raw_linear",
             transformation = mode, label = abundance_labels[[mode]],
             imputation = if (id %in% c("qc", "rank", "volcano")) "none" else "protein_median",
             min_valid_fraction = switch(id, cor = 0.3, exprhm = 0.5, pca = input$pca_min_valid,
                                         umap = input$umap_min_valid, tsne = input$tsne_min_valid,
                                         feature_umap = input$feature_umap_min_valid, rf = , l1 = , rfl1 = ,
                                         feature_hm = , sling = 0.5, NULL))
        if (id == "cor" && !identical(input$cor_missing, "legacy")) {
          prep$imputation <- "none"
          prep$min_valid_fraction <- NULL
        }
        if (id %in% c("feature_hm", "feature_umap")) {
          prep$selection_scales <- feature_source_modes(id)
          prep$scale_choice <- input[[paste0(id, "_transform")]]
        }
        if (id %in% c("rf", "l1", "rfl1")) prep$stability_imputation <- "training_protein_median"
        prep
      } else list(default_matrix_preprocessing = "Most quantitative plots and ML use log2(x + 1), valid-feature filtering, and median imputation inside preprocess_expr where applicable."),
      outputs = files
    )
    manifest$input$dda_evidence <- dat$dda_evidence
    if (!is.null(quant_run)) {
      manifest$analysis$selection <- quant_run$selection
      manifest$analysis$counts <- quant_run$counts
      if (!is.null(dat$sample_column_map)) manifest$input$sample_column_map <- dat$sample_column_map
    }
    json_path <- file.path(outdir(), "analysis_manifest.json")
    jsonlite::write_json(manifest, json_path, pretty = TRUE, auto_unbox = TRUE, na = "null")
    html_path <- file.path(outdir(), "analysis_summary.html")
    rows <- paste0("<li>", json_escape(files), "</li>", collapse = "\n")
    html <- paste0(
      "<!doctype html><html><head><meta charset=\"utf-8\"><title>ProteoPostZ Analysis Summary</title>",
      "<style>body{font-family:Arial,'Microsoft YaHei',sans-serif;margin:24px;line-height:1.45;color:#263942}code{background:#f4f6f7;padding:2px 4px;border-radius:3px}table{border-collapse:collapse}td,th{border:1px solid #ddd;padding:5px 8px}</style></head><body>",
      "<h1>ProteoPostZ Analysis Summary</h1>",
      "<p><strong>Version:</strong> ", json_escape(app_version), "</p>",
      "<p><strong>Input:</strong> <code>", json_escape(manifest$input$file), "</code></p>",
      "<p><strong>Format:</strong> ", json_escape(manifest$input$category), " / ", json_escape(manifest$input$format), "</p>",
      "<p><strong>Detection evidence:</strong> ", json_escape(manifest$input$detection_evidence), "</p>",
      if (!is.null(dat$dda_evidence)) paste0("<p>Identification: ", json_escape(if (quant_only(dat))
        paste("Quantification only.", dat$dda_evidence$problem) else dat$dda_evidence$rule), "</p>") else "",
      "<p><strong>Latest analysis:</strong> ", json_escape(id), "</p>",
      if (!is.null(manifest$preprocessing$label)) paste0("<p><strong>Abundance transformation:</strong> ", json_escape(manifest$preprocessing$label), "</p><p><strong>Imputation:</strong> ", json_escape(manifest$preprocessing$imputation), "</p>") else "",
      if (!is.null(quant_run)) paste0("<p>", json_escape(note), "</p>") else "",
      "<p><strong>Manifest:</strong> <code>", json_escape(json_path), "</code></p>",
      "<h2>Output files</h2><ul>", rows, "</ul>",
      "</body></html>"
    )
    writeLines(html, html_path, useBytes = TRUE)
    invisible(list(json = json_path, html = html_path))
  }
  finish <- function(id, pdfs, csvs = character(), export_csv = TRUE, note = NULL, output_dir = NULL, run_id = NULL, engine = NULL, pdf_label = "PDF", csv_label = "CSV", quant_run = NULL) {
    if (!export_csv && length(csvs) > 0) unlink(existing_files(csvs), force = TRUE)
    valid_pdfs <- existing_files(pdfs)
    pngs <- character()
    old_pngs <- rv$preview_files[[id]]
    if (!is.null(old_pngs)) unlink(existing_files(old_pngs), force = TRUE)
    if (length(valid_pdfs) > 0) {
      pngs <- vapply(valid_pdfs, preview_pdf, character(1))
      pngs <- existing_files(pngs)
    }
    rv$preview_files[[id]] <- pngs
    rv$preview_index[[id]] <- if (length(pngs) > 0) 1 else NULL
    rv$preview[[id]] <- if (length(pngs) > 0) pngs[[1]] else NULL
    rv$preview_token[[id]] <- as.numeric(Sys.time())
    valid_csvs <- existing_files(csvs)
    csv_msg <- if (export_csv && length(valid_csvs)) paste("CSV:", paste(normalizePath(valid_csvs, winslash = "/"), collapse = "\n     ")) else "CSV: not generated"
    pdf_msg <- paste("PDF:", paste(normalizePath(valid_pdfs, winslash = "/"), collapse = "\n     "))
    if (!is.null(rv$data)) try(data.table::fwrite(sample_metadata(), file.path(outdir(), "sample_metadata.csv")), silent = TRUE)
    manifest_paths <- tryCatch(write_analysis_manifest(id, pdfs, if (export_csv) csvs else character(), note, quant_run),
      error = function(e) {
        if (!is.null(quant_run)) showNotification(paste("Analysis metadata could not be saved:", conditionMessage(e)), type = "warning")
        NULL
      })
    manifest_msg <- if (!is.null(manifest_paths)) paste("Summary:", normalizePath(manifest_paths$html, winslash = "/", mustWork = FALSE), "\nManifest:", normalizePath(manifest_paths$json, winslash = "/", mustWork = FALSE)) else NULL
    files_for_dir <- c(valid_pdfs, valid_csvs)
    summary_dir <- output_dir %||% if (length(files_for_dir)) dirname(files_for_dir[[1L]]) else outdir()
    rv$output_summary[[id]] <- list(
      run_id = run_id,
      engine = engine,
      output_dir = summary_dir,
      pdfs = valid_pdfs,
      csvs = if (export_csv) valid_csvs else character(),
      metadata = if (!is.null(manifest_paths)) unlist(manifest_paths, use.names = FALSE) else character(),
      pdf_label = pdf_label,
      csv_label = csv_label
    )
    rv$status[[id]] <- paste(c(note, pdf_msg, csv_msg, manifest_msg), collapse = "\n")
  }

  fail_analysis <- function(id, label, err) {
    while (grDevices::dev.cur() > 1) try(grDevices::dev.off(), silent = TRUE)
    detail <- conditionMessage(err)
    if (!nzchar(detail)) detail <- "Current input is incomplete or not suitable for this analysis."
    msg <- paste0(label, " failed: ", detail)
    rv$status[[id]] <- msg
    showNotification(msg, type = "error", duration = 10)
    invisible(NULL)
  }
  run_analysis <- function(id, label, expr) {
    rv$preview[[id]] <- NULL
    rv$preview_files[[id]] <- character()
    rv$preview_index[[id]] <- NULL
    rv$output_summary[[id]] <- NULL
    rv$status[[id]] <- paste0(label, " running...")
    withProgress(message = paste("Running", label), value = 0.1, {
      tryCatch({
        if (quant_only() && id %in% c("venn", "upset", "phys"))
          stop("Identification data unavailable in quantification-only mode.")
        ensure_output_dir()
        force(expr)
        incProgress(0.9)
      }, error = function(e) fail_analysis(id, label, e))
    })
  }
  sample_input_id <- function(prefix, i) paste0(prefix, "_", i)
  sample_metadata <- reactive({
    req(rv$data)
    originals <- rv$data$samples
    idx <- seq_along(originals)
    display <- vapply(idx, function(i) input[[sample_input_id("sample_name", i)]] %||% originals[[i]], character(1))
    display <- trimws(display)
    suffix <- vapply(idx, function(i) input[[sample_input_id("grp_suffix", i)]] %||% rv$groups[[originals[[i]]]] %||% "1", character(1))
    suffix <- clean_group_suffix(suffix)
    normalize_sample_metadata(data.frame(
      original_name = originals,
      display_name = display,
      group_suffix = suffix,
      group = paste0("Group", suffix),
      Subject = vapply(idx, function(i) input[[sample_input_id("subject", i)]] %||% "", character(1)),
      stringsAsFactors = FALSE
    ))
  })

  sample_name_problem <- reactive({
    req(rv$data)
    meta <- sample_metadata()
    if (any(!nzchar(meta$display_name))) return("Sample names cannot be empty.")
    dup <- unique(meta$display_name[duplicated(meta$display_name)])
    if (length(dup) > 0) return(paste("Duplicate sample names:", paste(dup, collapse = ", ")))
    ""
  })

  valid_sample_names <- reactive({
    req(rv$data)
    identical(sample_name_problem(), "")
  })

  data_for_analysis <- reactive({
    req(rv$data)
    meta <- sample_metadata()
    validate(
      need(valid_sample_names(), sample_name_problem())
    )
    dat <- rv$data
    colnames(dat$quantity) <- meta$display_name
    colnames(dat$qualitative) <- meta$display_name
    if (!is.null(dat$analysis_quant_matrix)) colnames(dat$analysis_quant_matrix) <- meta$display_name
    if (!is.null(dat$missingness_matrix)) colnames(dat$missingness_matrix) <- meta$display_name
    if (!is.null(dat$explicit_missing_matrix)) colnames(dat$explicit_missing_matrix) <- meta$display_name
    if (!is.null(dat$ibaq)) colnames(dat$ibaq) <- meta$display_name
    dat$counts$OriginalSample <- dat$counts$Sample
    dat$counts$Sample <- meta$display_name[match(dat$counts$OriginalSample, meta$original_name)]
    dat$samples <- meta$display_name
    dat$sample_metadata <- meta
    dat
  })
  explorer_index <- reactive({
    req(rv$data)
    cached <- shiny::isolate(explorer_index_cache())
    if (is.null(cached)) {
      cached <- build_protein_explorer_index(rv$data)
      explorer_index_cache(cached)
    }
    cached
  })

  explorer_settings <- reactive({
    list(
      plot_mode = input$explorer_plot_mode %||% "boxplot_points",
      summary_overlay = input$explorer_summary_overlay %||% "none",
      display_scale = input$explorer_scale %||% "log2p1",
      subject_lines = isTRUE(input$explorer_subject_lines),
      y_scale = input$explorer_y_scale %||% "free",
      columns = 2L,
      point_size = as.numeric(input$explorer_point_size %||% 1.8),
      palette = input$explorer_palette %||% "npg",
      statistics_enabled = isTRUE(input$explorer_stats_enabled),
      test_method = input$explorer_test_method %||% "welch",
      group_a = input$explorer_group_a %||% "",
      group_b = input$explorer_group_b %||% ""
    )
  })
  explorer_live_state <- reactive({
    req(rv$data)
    state <- protein_explorer_snapshot_state(data_for_analysis(), sample_metadata(), rv$explorer_selected, explorer_settings())
    state$lookup_resolution <- rv$explorer_resolution
    state
  })
  observe({
    if (is.null(rv$data) || is.null(rv$explorer_snapshot)) return()
    if (!protein_explorer_snapshot_matches(rv$explorer_snapshot, explorer_live_state())) {
      rv$explorer_stale <- TRUE
      old_pngs <- rv$preview_files[["explorer"]]
      if (!is.null(old_pngs)) unlink(existing_files(old_pngs), force = TRUE)
      rv$preview[["explorer"]] <- NULL
      rv$preview_files[["explorer"]] <- character()
      rv$preview_index[["explorer"]] <- NULL
      rv$explorer_observations <- NULL
      rv$explorer_pair_report <- NULL
      rv$status[["explorer"]] <- "Protein Explorer result is stale because dataset, sample metadata, selected proteins, or Explorer settings changed. Run Protein Explorer again."
    }
  })
  observe({
    if (is.null(rv$data) || is.null(rv$da2_snapshot)) return()
    if (!da2_snapshot_matches(rv$da2_snapshot, da2_live_snapshot())) {
      rv$da2_stale <- TRUE
      old_pngs <- rv$preview_files[["da2"]]
      if (!is.null(old_pngs)) unlink(existing_files(old_pngs), force = TRUE)
      rv$preview[["da2"]] <- NULL
      rv$preview_files[["da2"]] <- character()
      rv$preview_index[["da2"]] <- NULL
      rv$status[["da2"]] <- "DA 2.0 result is stale because a dataset, sample metadata, group, contrast, Subject, scale, filter, or method input changed. Run Differential Analysis 2.0 again."
    }
  })

  dda_request <- function() list(input$file_path, input$input_family, input$dda_format, input$row_id, input$outdir)
  load_dataset <- function(confirmed = NULL) {
    req(input$file_path)
    clear_loaded_input()
    withProgress(message = "Loading data", value = 0.2, {
      tryCatch({
        ensure_output_dir()
        source_type <- input$input_family %||% "dia"
        if (!is.null(confirmed)) {
          if (!identical(confirmed$request, dda_request()) || !identical(confirmed$hash, ora_sha256(input$file_path)))
            stop("Input or settings changed. Load the file again.")
          dat <- confirmed$data
          dat$dda_evidence$confirmed <- TRUE
          # 独立输出目录，避免误用同一路径中上一次的鉴定结果。
          rv$dda_folder <- basename(tempfile("quantification_only_", tmpdir = outdir()))
          ensure_output_dir()
        } else if (source_type == "standard_matrix") {
          mode <- input$standard_zero_mode %||% ""
          if (!nzchar(mode)) stop("Please select how zero should be interpreted before loading a standard quantitative matrix.")
          dat <- load_input_dataset(input$file_path, "standard_matrix", "standard_matrix", "d", input$row_id, mode,
            standard_accessions = isTRUE(input$standard_accessions))
          if (isTRUE(dat$accession_format_exceptions > 0L))
            showNotification(paste(dat$accession_format_exceptions, "IDs have atypical UniProt accession formats. IDs were kept unchanged. Preview mapping before enrichment."), type = "warning", duration = 12)
        } else if (source_type == "dia") {
          dat <- load_input_dataset(input$file_path, "dia", input$dia_format %||% "auto", "d", input$row_id)
        } else if (source_type == "dda") {
          dat <- load_input_dataset(input$file_path, "dda", input$dda_format %||% "auto", "d", input$row_id)
        } else {
          stop("Unknown input category: ", source_type)
        }
        if (quant_only(dat) && is.null(confirmed)) {
          pending_dda(list(data = dat, request = dda_request(), hash = ora_sha256(input$file_path)))
          showModal(modalDialog(title = "Identification data unavailable",
            tags$p(dat$format_label), tags$p(dat$dda_evidence$problem),
            tags$p(sprintf("Keep all %d quantitative samples in a new output subfolder? Identification counts, Venn, UpSet and physicochemical plots will be unavailable.", length(dat$samples))),
            easyClose = FALSE, footer = tagList(actionButton("cancel_dda", "Cancel"),
              actionButton("accept_dda", "Continue with quantification only", class = "btn-primary"))))
          return(invisible(NULL))
        }
        for (msg in dat$dda_evidence$warnings) showNotification(msg, type = "warning", duration = 12)
        rv$timecourse_input <- list(QuantitativeInput = list(Name = basename(input$file_path),
          SHA256 = ora_sha256(input$file_path)))
        if (is_standard_matrix_data(dat))
          rv$timecourse_input$QuantitativeInput$FirstColumnUniProtAccessions <- isTRUE(dat$standard_accessions)
        if (is_standard_matrix_data(dat)) {
          write_matrix_csv(dat$quantity, file.path(outdir(), "standard_matrix_analysis_quantity_matrix.csv"), id_col = "FeatureID")
          write_matrix_csv(dat$raw_quant_matrix, file.path(outdir(), "standard_matrix_raw_quantity_matrix.csv"), id_col = "FeatureID")
          write_matrix_csv(dat$missingness_matrix, file.path(outdir(), "standard_matrix_missingness_matrix.csv"), id_col = "FeatureID")
          data.table::fwrite(dat$counts, file.path(outdir(), "standard_matrix_available_quantitative_value_counts.csv"))
          data.table::fwrite(standard_input_summary_df(dat), file.path(outdir(), "standard_matrix_input_summary.csv"))
        } else {
          if (!is.null(dat$sample_column_map)) data.table::fwrite(dat$sample_column_map, file.path(outdir(), "spectronaut_sample_columns.csv"))
          write_matrix_csv(dat$quantity, file.path(outdir(), "protein_sample_quantity_matrix.csv"))
          if (!quant_only(dat)) write_matrix_csv(dat$qualitative, file.path(outdir(), "protein_sample_qualitative_matrix.csv"))
          if (!is.null(dat$ibaq)) write_matrix_csv(dat$ibaq, file.path(outdir(), "protein_sample_ibaq_matrix.csv"))
          data.table::fwrite(dat$counts, file.path(outdir(), "identified_protein_counts.csv"))
        }
        data.table::fwrite(dat$meta, file.path(outdir(), if (is_standard_matrix_data(dat)) "feature_metadata.csv" else "protein_metadata.csv"))
        data.table::fwrite(data.frame(original_name = dat$samples, display_name = dat$samples, group_suffix = "1", group = "Group1", Subject = NA_character_, stringsAsFactors = FALSE), file.path(outdir(), "sample_metadata.csv"))
        rv$groups <- setNames(rep("1", length(dat$samples)), dat$samples)
        rv$data <- dat
      }, error = function(e) {
        rv$dda_folder <- NULL
        rv$timecourse_input <- NULL
        rv$load_error <- conditionMessage(e)
        showNotification(rv$load_error, type = "error", duration = 10)
      })
    })
  }
  observeEvent(input$load_data, { load_dataset() })
  observeEvent(input$cancel_dda, {
    req(pending_dda())
    pending_dda(NULL)
    removeModal()
  })
  observeEvent(input$accept_dda, {
    candidate <- req(pending_dda())
    pending_dda(NULL)
    removeModal()
    load_dataset(candidate)
  })
  observeEvent(input$auto_short_names, {
    req(rv$data)
    meta <- sample_metadata()
    generated <- make_short_sample_names(meta$group_suffix)
    for (i in seq_len(nrow(meta))) updateTextInput(session, sample_input_id("sample_name", i), value = generated[[i]])
  })

  group_info <- reactive({ req(rv$data); meta <- sample_metadata(); make_group_info(meta$display_name, meta$group) })
  da2_selected_group_order <- reactive({
    req(rv$data)
    available <- levels(group_info()$Group)
    requested <- input$da2_groups
    if (is.null(requested)) available else intersect(as.character(requested), available)
  })
  da2_reference_group <- reactive({
    selected <- da2_selected_group_order()
    requested <- as.character(input$da2_reference %||% "")
    if (length(selected) && requested %in% selected) requested else if (length(selected)) selected[[1L]] else NA_character_
  })
  da2_subject_available <- reactive({
    req(rv$data)
    any(!is.na(normalize_subject_values(sample_metadata()$Subject)))
  })
  da2_engine <- reactive({
    requested <- as.character(input$da2_engine %||% "limma")
    if (requested %in% c("limma", "proDA")) requested else "limma"
  })
  da2_proda_normalization <- reactive({
    if (identical(da2_engine(), "proDA") && isTRUE(input$da2_proda_median_normalization)) {
      "proDA_median_normalization"
    } else {
      "none"
    }
  })
  da2_invalid_design <- function(message) list(
    valid = FALSE, full_rank = FALSE, subject_mode = FALSE, group_order = character(), selected_groups = character(),
    sample_table = data.frame(), included_sample_ids = character(), excluded_sample_ids = character(),
    design_rank = 0L, residual_df = NA_integer_, issues = da_empty_issue_table(), failure_reason = as.character(message)
  )
  da2_current_design <- reactive({
    req(rv$data)
    selected <- da2_selected_group_order()
    tryCatch(
      build_group_design(sample_metadata(), rv$data$samples, selected_sample_ids = rv$data$samples,
                         group_order = selected, selected_groups = selected,
                         subject_mode = isTRUE(input$da2_subject_adjust)),
      error = function(e) da2_invalid_design(conditionMessage(e))
    )
  })
  da2_current_contrast_bundle <- reactive({
    design <- da2_current_design()
    if (!isTRUE(design$valid)) return(list(valid = FALSE, design = design, contrasts = list(), review = data.frame(), message = design$failure_reason))
    mode <- input$da2_contrast_mode %||% "reference_vs_others"
    pairs <- NULL
    if (identical(mode, "selected_pairwise")) {
      pair_keys <- as.character(input$da2_pairwise_pairs %||% character())
      pairs <- lapply(pair_keys, function(key) {
        parts <- strsplit(key, "::", fixed = TRUE)[[1L]]
        selected <- design$group_order
        c(selected[[as.integer(parts[[1L]])]], selected[[as.integer(parts[[2L]])]])
      })
    }
    weights <- NULL
    if (identical(mode, "custom_weighted")) {
      if (!isTRUE(input$da2_advanced_open)) return(list(valid = FALSE, design = design, contrasts = list(), review = data.frame(), message = "Open advanced contrast controls before using a custom weighted contrast."))
      weights <- stats::setNames(vapply(seq_along(design$group_order), function(i) {
        value <- input[[paste0("da2_weight_", i)]]
        if (is.null(value)) NA_real_ else as.numeric(value)
      }, numeric(1)), design$group_order)
    }
    generated <- tryCatch(
      da2_generate_contrasts(design, mode = mode, reference_group = da2_reference_group(), pairwise = pairs, custom_weights = weights),
      error = function(e) list(valid = FALSE, contrasts = list(), review = data.frame(), mode = mode, validation = list(valid = FALSE, issues = da_issue("Contrasts", "invalid", conditionMessage(e)), duplicates = data.frame()), message = conditionMessage(e))
    )
    generated$design <- design
    generated$valid <- isTRUE(generated$validation$valid)
    generated
  })
  da2_live_snapshot <- reactive({
    req(rv$data)
    bundle <- da2_current_contrast_bundle()
    da2_snapshot_state(rv$da2_dataset_token, rv$data, sample_metadata(), da2_selected_group_order(), da2_reference_group(),
                       bundle$contrasts %||% list(), isTRUE(input$da2_subject_adjust), input$da2_scale %||% "raw_linear",
                       input$da2_min_valid_fraction %||% 0, method = da2_engine(),
                       normalization = da2_proda_normalization())
  })
  da2_diagnostic_rows <- function(design) {
    sample_table <- design$sample_table %||% data.frame()
    included <- design$included_sample_ids %||% character()
    excluded <- design$structural_exclusions %||% data.frame()
    rows <- data.frame(
      Check = c("Selected groups", "Structural sample count", "Included samples", "Excluded samples", "Subject adjustment", "Retained Subjects", "Design rank/status"),
      Status = c(if (length(design$group_order %||% character()) >= 2L) "OK" else "invalid", if (isTRUE(design$valid)) "OK" else "invalid", if (length(included)) "OK" else "invalid", if (nrow(excluded)) "review" else "none", if (isTRUE(design$subject_mode)) "ON" else "OFF", if (isTRUE(design$subject_mode)) paste(design$subject_order %||% character(), collapse = ", ") else "not used", if (isTRUE(design$full_rank)) "full rank" else "invalid"),
      Reason = c(paste(design$group_order %||% character(), collapse = " -> "), as.character(design$design_nrow %||% 0L), paste(included, collapse = ", "), if (nrow(excluded)) paste(paste(excluded$SampleID, excluded$ExclusionReason, sep = ": "), collapse = ", ") else "None", if (isTRUE(design$subject_mode)) "Subject-blocked fixed effects" else "Unpaired group means", if (isTRUE(design$subject_mode)) paste0(length(design$subject_order %||% character()), " retained") else "None", paste0(design$design_rank %||% 0L, "/", design$design_ncol %||% 0L, "; residual df ", design$residual_df %||% "NA")), stringsAsFactors = FALSE
    )
    if (!is.null(design$issues) && nrow(design$issues)) {
      rows <- rbind(rows, data.frame(Check = paste0("T4: ", design$issues$Check), Status = design$issues$Status, Reason = design$issues$Reason, stringsAsFactors = FALSE))
    }
    rows
  }
  # 下拉框的值使用原始样本键，重命名只改变显示文本。
  quant_selection <- function(id) {
    meta <- sample_metadata()
    scope <- input[[paste0(id, "_subset")]] %||% "all"
    groups <- input[[paste0(id, "_groups")]]
    samples <- input[[paste0(id, "_samples")]]
    idx <- quant_sample_indices(meta, scope, groups, samples)
    list(scope = scope, groups = if (scope %in% c("groups", "both")) groups,
         samples = if (scope %in% c("samples", "both")) samples,
         selected = meta[idx, , drop = FALSE], n_selected = length(idx), n_total = nrow(meta))
  }
  quant_input <- function(id) {
    dat <- data_for_analysis()
    selection <- quant_selection(id)
    meta <- selection$selected
    mat <- dat$quantity[, meta$display_name, drop = FALSE]
    list(mat = mat, groups = make_group_info(meta$display_name, meta$group), selection = selection)
  }
  for (id in c("cor", "cv", "qc")) local({
    key <- id
    observeEvent(sample_metadata(), {
      meta <- sample_metadata()
      available <- unique(meta$group)
      gid <- paste0(key, "_groups")
      sid <- paste0(key, "_samples")
      updateSelectizeInput(session, gid, choices = available, selected = intersect(input[[gid]], available) %||% character())
      updateSelectizeInput(session, sid, choices = stats::setNames(meta$original_name, meta$display_name),
                            selected = intersect(input[[sid]], meta$original_name) %||% character())
    })
    output[[paste0(key, "_selection_note")]] <- renderText({
      req(rv$data)
      tryCatch({
        pick <- quant_selection(key)
        sprintf("(%d/%d)", pick$n_selected, pick$n_total)
      }, error = conditionMessage)
    })
  })
  cor_auto_cluster_k <- reactiveVal(1)
  heatmap_auto_cluster_k <- reactiveValues(hm = 1, feature_hm = 1)
  heatmap_cluster_labels <- function(prefix) {
    req(rv$data)
    mode <- input[[paste0(prefix, "_col_cluster")]] %||% "hclust"
    if (mode == "none") return(character())
    k_id <- if (mode == "hclust") paste0(prefix, "_col_hclust_k") else paste0(prefix, "_col_k")
    k <- suppressWarnings(as.integer(input[[k_id]] %||% length(levels(group_info()$Group))))
    if (!is.finite(k) || k < 1) k <- 1
    paste0("Cluster ", seq_len(min(k, ncol(data_for_analysis()$quantity))))
  }
  heatmap_custom_color_ui <- function(prefix, type) {
    req(rv$data)
    labels <- if (type == "group") levels(group_info()$Group) else heatmap_cluster_labels(prefix)
    palette <- if (type == "group") "npg" else "lancet"
    defaults <- stats::setNames(sci_palette(length(labels), palette), labels)
    tagList(lapply(seq_along(labels), function(i) textInput(paste0(prefix, "_", type, "_color_", i), labels[[i]], value = defaults[[i]], placeholder = "#RRGGBB")))
  }
  output$hm_group_custom_colors <- renderUI({ heatmap_custom_color_ui("hm", "group") })
  output$hm_cluster_custom_colors <- renderUI({ heatmap_custom_color_ui("hm", "cluster") })
  output$feature_hm_group_custom_colors <- renderUI({ heatmap_custom_color_ui("feature_hm", "group") })
  output$feature_hm_cluster_custom_colors <- renderUI({ heatmap_custom_color_ui("feature_hm", "cluster") })
  heatmap_annotation_colors <- function(prefix, type, labels) {
    if (length(labels) == 0) return(NULL)
    palette <- input[[paste0(prefix, "_", type, "_palette")]] %||% if (type == "group") "npg" else "lancet"
    if (palette != "custom") return(stats::setNames(sci_palette(length(labels), palette), labels))
    values <- vapply(seq_along(labels), function(i) trimws(input[[paste0(prefix, "_", type, "_color_", i)]] %||% ""), character(1))
    stats::setNames(values, labels)
  }
  heatmap_row_labels <- function(mode) {
    if (identical(mode, "none")) return(NULL)
    dat <- data_for_analysis()
    meta <- dat$meta
    value_col <- switch(mode, accession = "Accession", protein_name = "ProteinName", gene_name = "GeneName", NULL)
    if (is.null(value_col) || !value_col %in% colnames(meta)) {
      labels <- rep("", nrow(dat$quantity))
    } else {
      key_col <- if ("AnalysisID" %in% colnames(meta)) "AnalysisID" else "RowID"
      labels <- as.character(meta[[value_col]][match(rownames(dat$quantity), meta[[key_col]])])
      labels[is.na(labels)] <- ""
    }
    stats::setNames(labels, rownames(dat$quantity))
  }
  sync_heatmap_cluster_k <- function(prefix, group_k) {
    ids <- c(paste0(prefix, "_col_hclust_k"), paste0(prefix, "_col_k"))
    prior_k <- heatmap_auto_cluster_k[[prefix]]
    for (id in ids) {
      current_k <- suppressWarnings(as.integer(input[[id]] %||% prior_k))
      if (is.na(current_k) || current_k == prior_k) updateNumericInput(session, id, value = group_k)
    }
    heatmap_auto_cluster_k[[prefix]] <- group_k
  }
  observe({
    req(rv$data)
    pick <- tryCatch(quant_selection("cor"), error = function(e) NULL)
    req(!is.null(pick))
    group_k <- length(unique(pick$selected$group))
    current_k <- isolate(suppressWarnings(as.integer(input$cor_cluster_k %||% cor_auto_cluster_k())))
    if (is.na(current_k) || current_k == isolate(cor_auto_cluster_k()) || current_k > pick$n_selected) {
      updateNumericInput(session, "cor_cluster_k", value = group_k)
    }
    cor_auto_cluster_k(group_k)
  })
  observeEvent(group_info(), {
    group_k <- length(levels(group_info()$Group))
    sync_heatmap_cluster_k("hm", group_k)
    sync_heatmap_cluster_k("feature_hm", group_k)
  }, ignoreInit = FALSE)
  output$group_inputs <- renderUI({
    req(rv$data)
    originals <- rv$data$samples
    tagList(lapply(seq_along(originals), function(i) {
      layout_columns(col_widths = c(4, 2, 3, 3),
        div(class = "small-note", originals[[i]]),
        textInput(sample_input_id("grp_suffix", i), "Group suffix", value = rv$groups[[originals[[i]]]] %||% "1", placeholder = "1"),
        textInput(sample_input_id("sample_name", i), "Display sample name", value = originals[[i]]),
        textInput(sample_input_id("subject", i), "Subject (optional)", value = "", placeholder = "e.g. S01")
      )
    }))
  })
  output$sample_name_warning <- renderText({
    req(rv$data)
    sample_name_problem()
  })
  output$subject_warning <- renderText({
    req(rv$data)
    validation <- validate_sample_metadata(sample_metadata(), matrix_sample_ids = rv$data$samples)
    optional_note <- "Subject is optional. Leave blank for independent samples. Use the same Subject ID only for matched or repeated measurements from the same biological unit."
    structural <- validation$issues[!validation$issues$Check %in% c("Subject", "SubjectGroup"), , drop = FALSE]
    subject_errors <- validation$issues[validation$issues$Check == "SubjectGroup", , drop = FALSE]
    if (!nrow(structural) && !nrow(subject_errors)) return(optional_note)
    details <- paste(sprintf("%s: %s", structural$Check, structural$Reason), collapse = " ")
    if (nrow(subject_errors)) details <- paste(details, paste(sprintf("%s: %s", subject_errors$Check, subject_errors$Reason), collapse = " "))
    paste(optional_note, details)
  })
  output$input_error <- renderText({
    errors <- c(rv$load_error %||% "", rv$outdir_error %||% "")
    paste(errors[nzchar(errors)], collapse = "\n")
  })
  output$input_overview_title <- renderUI({
    if (is_standard_matrix_data()) {
      "Available quantitative values overview"
    } else {
      "Sample count"
    }
  })
  output$n_proteins <- renderText({ req(rv$data); paste0(nrow(rv$data$quantity), if (is_standard_matrix_data()) " features" else " proteins") })
  output$n_samples <- renderText({ req(rv$data); paste0(ncol(rv$data$quantity), " samples") })
  output$n_groups <- renderText({ req(rv$data); paste0(length(unique(group_info()$Group)), " groups") })
  output$input_summary <- renderDT({
    req(rv$data)
    df <- if (is_standard_matrix_data()) standard_input_summary_df(rv$data) else input_format_summary_df(rv$data)
    datatable(df, rownames = FALSE, options = list(dom = "t", pageLength = 12))
  })
  output$idbar_count_control <- renderUI({
    req(rv$data)
    selectInput(
      "count_metric",
      "Count type",
      choices = count_metric_choices(rv$data),
      selected = if (quant_only() || is_standard_matrix_data() || (identical(rv$data$input_source %||% "", "peaks") && identical(rv$data$peaks_subtype %||% "", "lfq"))) "Quantified_Protein_Count" else "Identified_Protein_Count"
    )
  })
  output$idbar_count_note <- renderUI({
    req(rv$data)
    if (is_standard_matrix_data()) {
      return(div(
        class = "small-note",
        "Standard quantitative matrix does not provide independent sample-level identification evidence. Counts shown here are available quantitative values only."
      ))
    }
    if (!is.null(rv$data$dda_evidence)) return(div(class = "small-note",
      if (quant_only()) "Quantification only. Identification data unavailable." else
        paste("Identification:", rv$data$dda_evidence$rule)))
    if (identical(rv$data$input_source %||% "", "peaks") && identical(rv$data$peaks_subtype %||% "", "lfq")) {
      return(div(
        class = "small-note",
        rv$data$count_approximation_note_en %||% "Sample-level identification counts are unavailable for this PEAKS LFQ result."
      ))
    }
    NULL
  })
  output$counts_table <- renderDT({
    req(rv$data)
    datatable(dplyr::left_join(data_for_analysis()$counts, sample_metadata(), by = c("Sample" = "display_name", "OriginalSample" = "original_name")), options = list(pageLength = 8))
  })
  venn_upset_note_ui <- function() {
    if (is_standard_matrix_data()) {
      return(div(class = "small-note", "Venn/UpSet use group-level quantified-feature sets based on non-missing available quantitative values after the selected zero handling mode. Recommended: Venn for 2-4 groups; UpSet for 5 or more groups."))
    } else {
      return(div(class = "small-note", "Venn/UpSet use group-level protein sets, not sample-level sets. Each group set is decided by Minimum replicates detected in group. Recommended: Venn for 2-4 groups; UpSet for 5 or more groups."))
    }
  }
  output$venn_note <- renderUI({ venn_upset_note_ui() })
  output$upset_note <- renderUI({ venn_upset_note_ui() })
  output$volcano_groups <- renderUI({ req(rv$data); gs <- levels(group_info()$Group); tagList(selectInput("volcano_a", "Reference group", choices = gs), selectInput("volcano_b", "Comparison group", choices = gs, selected = gs[min(2, length(gs))])) })
  output$da2_group_controls <- renderUI({
    req(rv$data)
    gs <- levels(group_info()$Group)
    selected <- if (is.null(input$da2_groups)) gs else intersect(as.character(input$da2_groups), gs)
    reference <- if (!is.null(input$da2_reference) && input$da2_reference %in% selected) input$da2_reference else if (length(selected)) selected[[1L]] else character()
    tagList(
      selectizeInput("da2_groups", "Groups", choices = gs, selected = selected, multiple = TRUE, options = list(plugins = list("remove_button"))),
      selectInput("da2_reference", "Reference group", choices = selected, selected = reference),
      div(class = "small-note", "Automatic contrasts use comparison - reference. Selected samples outside these groups are excluded from this run and shown in diagnostics.")
    )
  })
  output$da2_engine_status <- renderUI({
    if (!identical(da2_engine(), "proDA")) {
      return(div(class = "small-note", "Default engine: limma. proDA is an explicit validated alternative; the legacy Volcano workflow is unchanged."))
    }
    status <- proda_validated_runtime_status()
    if (!isTRUE(status$available) || !isTRUE(status$compatible)) {
      return(div(class = "sample-warning", status$message))
    }
    div(class = "small-note", paste0(status$message, " Incompatible scale, zero values, or prior imputation will stop the proDA analysis. ProteoPostZ will not automatically switch to limma."))
  })
  output$da2_scale_control <- renderUI({
    proda <- identical(da2_engine(), "proDA")
    choices <- if (proda) {
      c("Raw linear abundance -> log2(x)" = "raw_linear", "Already log2 abundance -> use as supplied" = "already_log2")
    } else {
      c("Raw linear abundance -> log2(x + 1)" = "raw_linear", "Positive raw abundance -> log2(x)" = "raw_log2", "Already log2 abundance -> use as supplied" = "already_log2")
    }
    tagList(
      radioButtons("da2_scale", "Input scale (declare explicitly)", choices = choices, selected = if (isTRUE(input$da2_scale %in% choices)) input$da2_scale else "raw_linear"),
      if (proda) div(class = "small-note", "proDA uses explicit log2(x) for raw-linear input; it never guesses scale and never uses log2(x + 1).") else NULL
    )
  })
  output$da2_proda_controls <- renderUI({
    if (!identical(da2_engine(), "proDA")) return(NULL)
    status <- proda_validated_runtime_status()
    if (!isTRUE(status$available) || !isTRUE(status$compatible)) return(NULL)
    tagList(
      checkboxInput("da2_proda_median_normalization", "Use proDA median normalization (advanced; default OFF)", FALSE),
      div(class = "small-note", "Uses native proDA::median_normalization(). Missing values are ignored. The method assumes the majority of protein rows do not systematically change; it is optional and not universally appropriate.")
    )
  })
  output$da2_subject_control <- renderUI({
    req(rv$data)
    if (!isTRUE(da2_subject_available())) {
      if (isTRUE(input$da2_subject_adjust)) updateCheckboxInput(session, "da2_subject_adjust", value = FALSE)
      return(div(class = "small-note", "Subject is optional. Leave blank for independent samples. Use the same Subject ID only for matched or repeated measurements from the same biological unit. Subject is never inferred from sample names."))
    }
    checkboxInput("da2_subject_adjust", "Adjust for Subject (fixed effects)", value = isTRUE(input$da2_subject_adjust))
  })
  output$da2_pair_controls <- renderUI({
    req(rv$data)
    if (!identical(input$da2_contrast_mode %||% "reference_vs_others", "selected_pairwise")) return(NULL)
    groups <- da2_selected_group_order()
    if (length(groups) < 2L) return(div(class = "small-note", "Select at least two groups before choosing directed pairwise contrasts."))
    pairs <- expand.grid(comparison = groups, reference = groups, stringsAsFactors = FALSE)
    pairs <- pairs[pairs$comparison != pairs$reference, , drop = FALSE]
    values <- paste0(match(pairs$comparison, groups), "::", match(pairs$reference, groups))
    labels <- paste0(pairs$comparison, " - ", pairs$reference, " (positive means ", pairs$comparison, " higher)")
    names(values) <- labels
    checkboxGroupInput("da2_pairwise_pairs", "Directed pairwise contrasts", choices = values, selected = intersect(input$da2_pairwise_pairs %||% character(), values))
  })
  output$da2_custom_weights <- renderUI({
    if (!identical(input$da2_contrast_mode %||% "reference_vs_others", "custom_weighted")) return(NULL)
    if (!isTRUE(input$da2_advanced_open)) return(div(class = "small-note", "Custom weights are hidden until advanced controls are opened."))
    groups <- da2_selected_group_order()
    if (length(groups) < 2L) return(div(class = "small-note", "Select at least two groups before entering weights."))
    tagList(div(class = "small-note", "Enter finite group weights only. T4 requires sum = 0, positive weights = +1, negative weights = -1; Subject weights are not accepted. Example: C = 1, A = -0.5, B = -0.5."), lapply(seq_along(groups), function(i) numericInput(paste0("da2_weight_", i), paste0(groups[[i]], " weight"), value = as.numeric(input[[paste0("da2_weight_", i)]] %||% 0), step = 0.1)))
  })
  output$da2_design_summary <- renderUI({
    if (is.null(rv$data)) return(div(class = "inline-status", "Load data to review the DA 2.0 design."))
    design <- da2_current_design()
    scale <- input$da2_scale %||% "raw_linear"
    scale_label <- switch(scale, already_log2 = "Already log2", raw_log2 = "Raw linear -> log2(x)", if (da2_engine() == "proDA") "Raw linear -> log2(x)" else "Raw linear -> log2(x + 1)")
    normalization <- da2_proda_normalization()
    normalization_label <- if (identical(normalization, "none")) "None" else "proDA median normalization"
    design_label <- if (isTRUE(design$full_rank)) {
      paste0("Valid, full rank (", design$design_rank %||% 0L, "/", design$design_ncol %||% 0L, "; residual df ", design$residual_df %||% "NA", ")")
    } else {
      paste0("Invalid: ", design$failure_reason %||% "design validation failed")
    }
    rows <- list(
      c("Engine", da2_engine()),
      c("Groups", paste(design$group_order %||% character(), collapse = " -> ")),
      c("Samples", as.character(length(design$included_sample_ids %||% character()))),
      c("Subject adjustment", if (isTRUE(design$subject_mode)) "On (fixed effects)" else "Off"),
      c("Design", design_label),
      c("Input scale", scale_label),
      c("Normalization", normalization_label)
    )
    div(class = "da2-summary-grid", lapply(rows, function(row) {
      div(strong(row[[1L]]), div(class = "summary-value", row[[2L]]))
    }))
  })
  output$da2_contrast_message <- renderText({
    req(rv$data)
    bundle <- da2_current_contrast_bundle()
    if (!isTRUE(bundle$valid)) return(paste0("Contrast review unavailable: ", bundle$message %||% "T4 validation failed."))
    paste0(length(bundle$contrasts), " biological contrast(s). Direction is comparison - reference; positive effect means comparison is higher.")
  })
  output$da2_contrast_summary <- renderUI({
    if (is.null(rv$data)) return(NULL)
    bundle <- da2_current_contrast_bundle()
    labels <- if (isTRUE(bundle$valid) && length(bundle$contrasts)) {
      vapply(bundle$contrasts, function(x) as.character(x$Label %||% "Unnamed contrast"), character(1))
    } else character()
    if (!length(labels)) return(NULL)
    div(class = "inline-status", strong("Contrasts: "), paste(labels, collapse = "; "))
  })
  output$da2_result_selector <- renderUI({
    result <- rv$da2_result
    if (is.null(result)) return(NULL)
    ids <- vapply(result$contrasts, function(x) as.character(x$ContrastID), character(1))
    labels <- vapply(result$contrasts, function(x) paste0(x$Label, " (", x$ContrastID, ")"), character(1))
    names(ids) <- labels
    selected_id <- as.character(input$da2_result_contrast %||% rv$da2_selected_contrast %||% ids[[1L]])
    selectInput("da2_result_contrast", "Contrast to inspect", choices = ids, selected = if (selected_id %in% ids) selected_id else ids[[1L]])
  })
  output$da2_result_note <- renderUI({
    if (is.null(rv$da2_result)) return(empty_preview(rv$status[["da2"]] %||% "No DA 2.0 run generated yet."))
    if (isTRUE(rv$da2_stale)) return(div(class = "da2-result-note", "DA 2.0 result is STALE because a dataset, metadata, group, contrast, Subject, scale, filter, or method input changed. Run again before export."))
    result <- rv$da2_result
    div(class = "da2-result-note", paste0("RunID ", result$run$RunID, "; engine ", da2_result_engine(result), "; design = ", result$run$Model,
           "; effect scale = ", unique(result$results$EffectScale)[[1L]], "; contrast q adjustment = BH within contrast."))
  })
  output_summary_files <- function(output_dir, pattern = NULL) {
    if (!is.character(output_dir) || length(output_dir) != 1L || is.na(output_dir) || !nzchar(output_dir) || !dir.exists(output_dir)) return(character())
    files <- list.files(output_dir, full.names = TRUE, include.dirs = FALSE)
    files <- files[file.exists(files)]
    if (!is.null(pattern)) files <- files[grepl(pattern, basename(files), perl = TRUE)]
    files
  }
  output_summary_metadata <- function(output_dir) {
    own <- output_summary_files(output_dir, "\\.(json|html|txt)$")
    root <- tryCatch(outdir(), error = function(e) "")
    root_paths <- if (is.character(root) && length(root) == 1L && nzchar(root) && dir.exists(root) && is.character(output_dir) && length(output_dir) == 1L && nzchar(output_dir) && !identical(normalizePath(root, winslash = "/", mustWork = FALSE), normalizePath(output_dir, winslash = "/", mustWork = FALSE))) {
      existing_files(file.path(root, c("analysis_manifest.json", "analysis_summary.html")))
    } else character()
    c(own, root_paths)
  }
  output$da2_output_summary <- renderUI({
    if (is.null(rv$da2_result)) return(output_summary_content())
    result <- rv$da2_result
    output_dir <- result$run$OutputDirectory %||% ""
    pdfs <- output_summary_files(output_dir, "\\.pdf$")
    csvs <- output_summary_files(output_dir, "\\.csv$")
    output_summary_content(list(
      run_id = result$run$RunID %||% "(unavailable)",
      engine = result$run$Engine %||% da2_result_engine(result),
      output_dir = output_dir,
      pdfs = pdfs,
      csvs = csvs,
      metadata = output_summary_metadata(output_dir)
    ))
  })
  output$da2_volcano_plot <- renderPlot({
    req(rv$da2_result, !isTRUE(rv$da2_stale))
    selected_id <- input$da2_result_contrast %||% rv$da2_selected_contrast %||% rv$da2_result$contrasts[[1L]]$ContrastID
    stored_rows <- da2_result_for_contrast(rv$da2_result, selected_id)
    req(is.data.frame(stored_rows))
    da2_volcano_plot(rv$da2_result, selected_id, input$da2_sig_metric %||% "adj_p", input$da2_effect_cutoff %||% 1, input$da2_q_cutoff %||% 0.05, input$da2_raw_p_cutoff %||% 0.05, "npg")
  }, res = 110)
  output$da2_t7_controls <- renderUI({
    result <- rv$da2_result
    if (is.null(result)) return(div(class = "small-note", "Run DA 2.0 to enable multi-contrast summaries."))
    map <- tryCatch(da2_t7_contrast_map(result), error = function(e) data.frame())
    if (!nrow(map)) return(div(class = "sample-warning", "No directed contrasts are available for the multi-contrast summary."))
    labels <- stats::setNames(map$ContrastID, paste0(map$ContrastLabel, " (", map$ContrastID, ")"))
    selected <- intersect(as.character(input$da2_t7_contrasts %||% map$ContrastID), map$ContrastID)
    if (!length(selected)) selected <- map$ContrastID
    tagList(
      selectizeInput("da2_t7_contrasts", "Selected directed contrasts", choices = labels, selected = selected, multiple = TRUE, options = list(plugins = list("remove_button"))),
      selectInput("da2_t7_selection_mode", "Heatmap protein selection", choices = c("Significant union (stored Up/Down; max 50 by default)" = "significant_union", "All eligible AnalysisIDs" = "all_eligible", "Explicit AnalysisIDs" = "selected_ids"), selected = input$da2_t7_selection_mode %||% "significant_union"),
      conditionalPanel("input.da2_t7_selection_mode == 'selected_ids'",
        textInput("da2_t7_selected_ids", "AnalysisIDs to include in heatmap", value = input$da2_t7_selected_ids %||% ""),
        div(class = "small-note", "Used only when Heatmap protein selection is set to Explicit AnalysisIDs. Enter IDs separated by commas or new lines.")
      ),
      numericInput("da2_t7_top_n", "Maximum heatmap rows (display only; 0 = empty)", value = input$da2_t7_top_n %||% 50, min = 0, step = 1),
      checkboxInput("da2_t7_row_cluster", "Cluster complete-effect rows (display only)", value = isTRUE(input$da2_t7_row_cluster)),
      checkboxInput("da2_t7_col_cluster", "Cluster contrasts using complete-effect rows (display only)", value = isTRUE(input$da2_t7_col_cluster)),
      numericInput("da2_t7_width", "PDF width (inches)", value = input$da2_t7_width %||% 8, min = 4, step = 0.5),
      numericInput("da2_t7_height", "Heatmap PDF height (inches)", value = input$da2_t7_height %||% 8, min = 3, step = 0.5),
      checkboxInput("da2_t7_export_csv", "Export CSV tables", value = if (is.null(input$da2_t7_export_csv)) TRUE else isTRUE(input$da2_t7_export_csv))
    )
  })
  da2_t7_view <- reactive({
    req(rv$da2_result, !isTRUE(rv$da2_stale))
    result <- rv$da2_result
    map <- da2_t7_contrast_map(result)
    contrast_ids <- intersect(as.character(input$da2_t7_contrasts %||% map$ContrastID), map$ContrastID)
    if (!length(contrast_ids)) contrast_ids <- map$ContrastID
    mode <- input$da2_t7_selection_mode %||% "significant_union"
    explicit <- trimws(unlist(strsplit(as.character(input$da2_t7_selected_ids %||% ""), "[,;\\r\\n]+")))
    explicit <- explicit[nzchar(explicit)]
    counts <- da2_t7_count_summary(result, contrast_ids)
    heatmap <- da2_t7_prepare_heatmap(result, contrast_ids, mode, explicit, input$da2_t7_top_n %||% 50,
                                      isTRUE(input$da2_t7_row_cluster), isTRUE(input$da2_t7_col_cluster))
    list(result = result, contrast_ids = contrast_ids, counts = counts, heatmap = heatmap)
  })
  output$da2_t7_count_plot <- renderPlot({
    if (is.null(rv$da2_result)) return(da2_t7_count_plot(data.frame()))
    if (isTRUE(rv$da2_stale)) return(ggplot2::ggplot() + ggplot2::theme_void() + ggplot2::annotate("text", x = 1, y = 1, label = "Multi-contrast summary is stale; rerun DA 2.0."))
    da2_t7_count_plot(da2_t7_view()$counts)
  }, res = 110)
  output$da2_t7_heatmap <- renderPlot({
    if (is.null(rv$da2_result)) return(da2_t7_effect_heatmap_plot(list(empty = TRUE, empty_reason = "Run DA 2.0 to generate the multi-contrast effect heatmap.")))
    if (isTRUE(rv$da2_stale)) return(da2_t7_effect_heatmap_plot(list(empty = TRUE, empty_reason = "Multi-contrast summary is stale; rerun DA 2.0.")))
    da2_t7_effect_heatmap_plot(da2_t7_view()$heatmap)
  }, res = 110)
  output$da2_t7_note <- renderText({
    if (is.null(rv$da2_result)) return("Multi-contrast summary uses completed standardized DA results only.")
    if (isTRUE(rv$da2_stale)) return("Multi-contrast summary is stale because the DA run inputs changed; rerun DA 2.0 before interpreting or exporting it.")
    view <- da2_t7_view()
    paste0("RunID ", rv$da2_result$run$RunID, "; engine ", da2_result_engine(rv$da2_result), "; ", length(view$contrast_ids),
           " selected contrast(s); Effect scale = ", view$heatmap$compatibility$EffectScale,
           "; ", view$heatmap$clustering_note, " BH within each contrast; NotTestable effect cells are NA, not zero.")
  })
  output$slingshot_groups <- renderUI({ req(rv$data); gs <- levels(group_info()$Group); tagList(selectInput("sling_start", "Start group", choices = gs, selected = gs[1]), selectInput("sling_end", "Optional end group", choices = c("None", gs), selected = "None")) })
  output$explorer_lookup_field_ui <- renderUI({
    choices <- protein_explorer_supported_fields()
    selectInput("explorer_lookup_field", "Identifier field", choices = choices, selected = "Auto")
  })
  output$explorer_stat_controls <- renderUI({
    if (!isTRUE(input$explorer_stats_enabled) || is.null(rv$data)) return(NULL)
    gs <- levels(group_info()$Group)
    tagList(
      selectInput("explorer_test_method", "Exploratory test", choices = c("Unpaired Welch t-test" = "welch", "True paired comparison (Subject)" = "paired"), selected = "welch"),
      selectInput("explorer_group_a", "Reference group (A)", choices = gs, selected = gs[[1L]]),
      selectInput("explorer_group_b", "Comparison group (B)", choices = gs, selected = gs[[min(2L, length(gs))]]),
      div(class = "small-note", "Only this directed two-group comparison is tested across every selected protein. Paired validation failures stop paired P-value generation; there is no paired-to-Welch fallback.")
    )
  })
  output$explorer_candidate_ui <- renderUI({
    d <- rv$explorer_resolution
    if (is.null(d) || !nrow(d)) return(NULL)
    amb <- d[!is.na(d$AnalysisID) & d$AmbiguityStatus == "exact_ambiguous", , drop = FALSE]
    if (!nrow(amb)) return(div(class = "small-note", "No unresolved ambiguous exact lookup is waiting for candidate selection."))
    ids <- unique(as.character(amb$AnalysisID))
    tagList(
      selectInput("explorer_candidate_id", "Ambiguous candidate AnalysisID (explicit selection required)", choices = ids),
      actionButton("explorer_select_candidate", "Add explicit candidate", class = "btn-outline-primary btn-sm")
    )
  })
  output$explorer_selected_controls <- renderUI({
    ids <- unique(as.character(rv$explorer_selected %||% character()))
    if (!length(ids)) return(div(class = "small-note", "No quantified proteins selected yet."))
    tagList(
      selectInput("explorer_remove_id", "Remove selected AnalysisID", choices = ids, selected = ids[[1L]]),
      actionButton("explorer_remove_selected", "Remove selected protein", class = "btn-outline-secondary btn-sm")
    )
  })
  output$explorer_resolution_status <- renderUI({
    d <- rv$explorer_resolution
    if (is.null(d) || !nrow(d)) return(div(class = "inline-status", "No lookup results yet."))
    NULL
  })
  output$explorer_resolution_table_ui <- renderUI({
    d <- rv$explorer_resolution
    if (is.null(d) || !nrow(d)) return(NULL)
    div(class = "table-pane", tableOutput("explorer_resolution_table"))
  })
  output$explorer_resolution_table <- renderTable({
    d <- rv$explorer_resolution
    req(is.data.frame(d), nrow(d) > 0L)
    shown <- d[, intersect(c("Query", "QueriedField", "MatchedField", "MatchType", "AnalysisID", "AmbiguityStatus", "Selected", "SourceEvidence", "Reason"), colnames(d)), drop = FALSE]
    shown
  }, striped = TRUE, bordered = TRUE, hover = TRUE, spacing = "s", rownames = FALSE)
  output$explorer_selected_table_ui <- renderUI({
    ids <- unique(as.character(rv$explorer_selected %||% character()))
    if (!length(ids) || is.null(rv$data)) return(NULL)
    div(class = "table-pane", DTOutput("explorer_selected_table"))
  })
  output$explorer_selected_table <- renderDT({
    ids <- unique(as.character(rv$explorer_selected %||% character()))
    req(length(ids), rv$data)
    index <- explorer_index()
    shown <- index$representative[match(ids, index$representative$AnalysisID), , drop = FALSE]
    shown$SelectionOrder <- seq_len(nrow(shown)); shown <- shown[, c("SelectionOrder", setdiff(colnames(shown), "SelectionOrder")), drop = FALSE]
    datatable(shown, rownames = FALSE, options = list(pageLength = 5, scrollX = TRUE, deferRender = TRUE, processing = TRUE))
  }, server = TRUE)
  output$explorer_pair_table_ui <- renderUI({
    report <- rv$explorer_pair_report
    if (is.null(report) || is.null(report$summary) || !nrow(report$summary)) return(div(class = "inline-status", report$reason %||% "Run Protein Explorer to see structural and protein-level pairing."))
    div(class = "table-pane", DTOutput("explorer_pair_table"))
  })
  output$explorer_pair_table <- renderDT({
    report <- rv$explorer_pair_report
    req(!is.null(report), is.data.frame(report$summary), nrow(report$summary) > 0L)
    datatable(report$summary, rownames = FALSE, options = list(pageLength = 5, scrollX = TRUE))
  })
  output$explorer_missingness_table_ui <- renderUI({
    observations <- rv$explorer_observations
    if (is.null(observations)) return(div(class = "inline-status", "Run Protein Explorer to see observed N / total N and missingness."))
    div(class = "table-pane", DTOutput("explorer_missingness_table"))
  })
  output$explorer_missingness_table <- renderDT({
    observations <- rv$explorer_observations
    req(!is.null(observations))
    datatable(protein_explorer_missingness(observations), rownames = FALSE, options = list(pageLength = 8, scrollX = TRUE))
  })
  observeEvent(input$explorer_resolve, {
    req(rv$data)
    queries <- trimws(unlist(strsplit(as.character(input$explorer_queries %||% ""), "\\r?\\n")))
    queries <- queries[nzchar(queries)]
    if (!length(queries)) { rv$explorer_resolution <- protein_explorer_empty_resolution(); rv$explorer_selected <- character(); return() }
    index <- explorer_index()
    field <- input$explorer_lookup_field %||% "Auto"
    records <- lapply(seq_along(queries), function(i) {
      q <- resolve_protein_explorer_lookup(index, queries[[i]], field)
      if (nrow(q$resolution)) {
        out <- q$resolution
        out$ResolutionStatus <- q$status
        out$Reason <- q$reason
        out$ResolutionOrder <- i
        out
      } else {
        out <- as.data.frame(setNames(replicate(length(protein_explorer_resolution_columns()), NA, simplify = FALSE), protein_explorer_resolution_columns()), stringsAsFactors = FALSE)
        out$Query <- q$query; out$QueriedField <- q$queried_field; out$AmbiguityStatus <- q$status; out$SourceEvidence <- q$reason; out$Selected <- FALSE; out$CandidateRank <- NA_integer_; out$ResolutionStatus <- q$status; out$Reason <- q$reason; out$ResolutionOrder <- i
        out
      }
    })
    rv$explorer_resolution <- do.call(rbind, records)
    auto_ids <- unique(unlist(lapply(records, function(x) as.character(x$AnalysisID[x$ResolutionStatus == "exact_unique" & x$Selected %in% TRUE])), use.names = FALSE))
    auto_ids <- auto_ids[!is.na(auto_ids) & nzchar(auto_ids)]
    rv$explorer_selected <- unique(c(rv$explorer_selected, auto_ids))
    rv$explorer_stale <- is.null(rv$explorer_snapshot)
  }, ignoreInit = TRUE)
  observeEvent(input$explorer_select_candidate, {
    req(input$explorer_candidate_id)
    chosen <- as.character(input$explorer_candidate_id)
    d <- rv$explorer_resolution
    use <- !is.na(d$AnalysisID) & as.character(d$AnalysisID) == chosen & d$AmbiguityStatus == "exact_ambiguous"
    if (!any(use)) { showNotification("Select an exact ambiguous candidate before adding it.", type = "error"); return() }
    d$Selected[use] <- TRUE
    d$ResolutionStatus[use] <- "explicit_selected"
    rv$explorer_resolution <- d
    rv$explorer_selected <- unique(c(rv$explorer_selected, chosen))
    rv$explorer_stale <- is.null(rv$explorer_snapshot)
  }, ignoreInit = TRUE)
  observeEvent(input$explorer_remove_selected, {
    remove_id <- as.character(input$explorer_remove_id %||% "")
    if (!nzchar(remove_id)) return()
    rv$explorer_selected <- setdiff(rv$explorer_selected, remove_id)
    if (nrow(rv$explorer_resolution)) rv$explorer_resolution$Selected[as.character(rv$explorer_resolution$AnalysisID) == remove_id] <- FALSE
    rv$explorer_stale <- is.null(rv$explorer_snapshot)
  }, ignoreInit = TRUE)

  observeEvent(input$run_explorer, {
    # A new run owns its snapshot.  Clearing this before execution prevents a
    # failed run from leaving the previous successful result looking current.
    rv$explorer_snapshot <- NULL
    rv$explorer_stale <- FALSE
    rv$explorer_observations <- NULL
    rv$explorer_pair_report <- NULL
    run_analysis("explorer", "Protein Explorer", {
      req(rv$data)
      selected_ids <- unique(as.character(rv$explorer_selected %||% character()))
      selected_ids <- selected_ids[!is.na(selected_ids) & nzchar(selected_ids)]
      if (!length(selected_ids)) stop("Select at least one quantified AnalysisID before running Protein Explorer.", call. = FALSE)
      settings <- explorer_settings()
      if (isTRUE(settings$statistics_enabled)) {
        if (!settings$group_a %in% levels(group_info()$Group) || !settings$group_b %in% levels(group_info()$Group)) stop("Select two displayed groups for the exploratory comparison.", call. = FALSE)
        if (identical(settings$group_a, settings$group_b)) stop("Exploratory comparison requires two different displayed groups.", call. = FALSE)
      }
      dat <- data_for_analysis()
      observations <- protein_explorer_long_data(dat, selected_ids, sample_metadata(), display_scale = settings$display_scale)
      group_order <- levels(group_info()$Group)
      pair_report <- protein_explorer_subject_pair_report(observations, group_order = group_order)
      exploratory <- NULL
      if (isTRUE(settings$statistics_enabled)) {
        stats_rows <- lapply(selected_ids, function(id) {
          if (identical(settings$test_method, "paired")) protein_explorer_paired_test(observations, settings$group_a, settings$group_b, id) else protein_explorer_unpaired_test(observations, settings$group_a, settings$group_b, id)
        })
        exploratory <- do.call(rbind, lapply(stats_rows, function(x) { if ("Pairs" %in% colnames(x)) x$Pairs <- NULL; x }))
        exploratory <- protein_explorer_panel_bh(exploratory, selected_ids, settings$group_a, settings$group_b)
      }
      run_dir <- protein_explorer_safe_run_directory(analysis_dir("explorer"))
      page_ids <- protein_explorer_panel_page_ids(selected_ids, max_per_page = 12L)
      pdfs <- vapply(seq_along(page_ids), function(i) {
        page_id <- sprintf("protein_explorer_page_%03d.pdf", i)
        pdf <- file.path(run_dir, page_id)
        dims <- protein_explorer_adaptive_dimensions(length(page_ids[[i]]), input$explorer_w_pt, input$explorer_h_pt)
        p <- protein_explorer_panel_plot(observations, page_ids[[i]], mode = settings$plot_mode, summary_overlay = settings$summary_overlay, palette = settings$palette, point_size = settings$point_size, subject_lines = settings$subject_lines, columns = dims$columns, y_scale = settings$y_scale)
        ggplot2::ggsave(pdf, p, width = dims$width, height = dims$height, limitsize = FALSE)
        pdf
      }, character(1))
      csvs <- protein_explorer_export_tables(observations, rv$explorer_resolution, run_dir, exploratory_statistics = exploratory, export_csv = isTRUE(input$explorer_export_csv), pair_report = pair_report)
      state <- protein_explorer_snapshot_state(dat, sample_metadata(), selected_ids, settings)
      state$lookup_resolution <- rv$explorer_resolution
      rv$explorer_observations <- observations
      rv$explorer_pair_report <- pair_report
      rv$explorer_snapshot <- list(state = state, run_id = basename(run_dir), output_dir = run_dir, selected_analysis_ids = selected_ids)
      rv$explorer_stale <- FALSE
      notes <- c(
        "Protein Explorer uses imported quantitative observations without imputation. Missing values remain NA and are not plotted as zero.",
        paste0("Display scale: ", settings$display_scale, ". Subject connecting lines are adjacent-group visualizations only; they do not imply a time trajectory or a paired test."),
        if (identical(settings$y_scale, "free")) "Panel y-axis: free y; absolute facet heights are not directly comparable between proteins." else if (identical(settings$y_scale, "common")) "Panel y-axis: common y across selected protein facets." else "Panel y-axis: display-only per-protein z-score; statistics use the un-z-scored displayed observations.",
        if (!is.null(pair_report$reason) && nzchar(pair_report$reason)) pair_report$reason else "Subject pairing report distinguishes structural pairs from protein-level complete observed pairs.",
        if (isTRUE(settings$statistics_enabled)) "Exploratory statistics are labeled BH within selected protein panel; this is not proteome-wide FDR." else "Exploratory P-values were not requested."
      )
      finish("explorer", pdfs, csvs, isTRUE(input$explorer_export_csv), paste(notes, collapse = "\n"), output_dir = run_dir, run_id = basename(run_dir), pdf_label = "PDF panel", csv_label = "CSV outputs")
    })
  })

  observeEvent(input$run_idbar, {
    run_analysis("idbar", count_metric_text()$barplot_title, {
      req(rv$data)
      d <- analysis_dir("idbar")
      wh <- pts("idbar")
      count_col <- active_count_column()
      labels <- count_metric_text(count_col)
      if (identical(count_col, "Identified_Protein_Count") && all(is.na(data_for_analysis()$counts[[count_col]]))) {
        stop(rv$data$count_approximation_note_en %||% "Sample-level identification counts are unavailable for this input.", call. = FALSE)
      }
      if (is_standard_matrix_data()) {
        pdf <- file.path(d, "available_quantitative_values_barplot.pdf")
        csv <- file.path(d, "available_quantitative_values_group_summary.csv")
      } else if (identical(count_col, "Identified_Protein_Count")) {
        pdf <- file.path(d, "identification_barplot.pdf")
        csv <- file.path(d, "identification_group_summary.csv")
      } else {
        pdf <- file.path(d, "quantified_protein_barplot.pdf")
        csv <- file.path(d, "quantified_protein_group_summary.csv")
      }
      plot_sample_count_bar(
        data_for_analysis()$counts,
        group_info(),
        count_col,
        pdf,
        csv,
        wh[1],
        wh[2],
        input$idbar_palette,
        y_label = labels$y_label,
        plot_title = labels$barplot_title
      )
      finish(
        "idbar",
        pdf,
        c(csv, sub("\\.csv$", "_sample_counts.csv", csv)),
        input$idbar_export_csv,
        paste(c(labels$title, standard_mode_note()), collapse = "\n")
      )
    })
  })

  make_sets <- function(min_reps) {
    if (quant_only()) stop("Identification data unavailable in quantification-only mode.")
    identified_by_group(data_for_analysis()$qualitative, group_info(), min_reps)
  }
  validate_current_sets <- function(sets, min_reps, analysis) {
    tryCatch(validate_group_sets(sets, min_reps, analysis), error = function(e) {
      msg <- conditionMessage(e)
      if (is_standard_matrix_data()) msg <- gsub("protein sets", "quantified-feature sets", msg, fixed = TRUE)
      stop(msg, call. = FALSE)
    })
  }
  membership_for_current_input <- function(sets) {
    set_df <- make_set_membership(sets)
    if (is_standard_matrix_data() && "ProteinID" %in% colnames(set_df)) colnames(set_df)[colnames(set_df) == "ProteinID"] <- "FeatureID"
    set_df
  }
  observeEvent(input$run_venn, { run_analysis("venn", "Venn diagram", { req(rv$data); d <- analysis_dir("venn"); wh <- pts("venn"); sets <- validate_current_sets(make_sets(input$venn_min_reps), input$venn_min_reps, "venn"); pdf <- file.path(d, "venn.pdf"); csv <- file.path(d, "venn_membership.csv"); set_df <- membership_for_current_input(sets); if (input$venn_export_csv) data.table::fwrite(set_df, csv); grDevices::pdf(pdf, width = wh[1], height = wh[2]); grid::grid.draw(VennDiagram::venn.diagram(sets, filename = NULL, fill = sci_palette(length(sets), input$venn_palette), alpha = 0.45, cex = 0.8, cat.cex = 0.8, margin = 0.08)); grDevices::dev.off(); finish("venn", pdf, csv, input$venn_export_csv, standard_mode_note()) }) })
  observeEvent(input$run_upset, { run_analysis("upset", "UpSet plot", { req(rv$data); d <- analysis_dir("upset"); wh <- pts("upset"); sets <- validate_current_sets(make_sets(input$upset_min_reps), input$upset_min_reps, "upset"); pdf <- file.path(d, "upset.pdf"); csv <- file.path(d, "upset_membership.csv"); set_df <- membership_for_current_input(sets); if (nrow(set_df) == 0 || ncol(set_df) - 1 < 2) stop("UpSet plot requires a membership table with at least one ", if (is_standard_matrix_data()) "feature" else "protein", " and at least 2 non-empty group columns."); if (input$upset_export_csv) data.table::fwrite(set_df, csv); grDevices::pdf(pdf, width = max(wh[1], 5), height = max(wh[2], 4)); draw_upset_membership(set_df); grDevices::dev.off(); finish("upset", pdf, csv, input$upset_export_csv, standard_mode_note()) }) })
  observeEvent(input$run_phys, { run_analysis("phys", "Physicochemical property distributions", {
    req(rv$data)
    d <- analysis_dir("phys")
    wh <- pts("phys")
    sets <- make_sets(input$phys_min_reps)
    meta <- data_for_analysis()$meta
    if (is_standard_matrix_data()) {
      sets_acc <- lapply(sets, function(ids) unique(ids[nzchar(ids) & !is.na(ids)]))
      annotation_note <- "Standard matrix feature identifiers are matched to the annotation Accession column as-is; check identifier compatibility if coverage is low."
    } else {
      sets_acc <- lapply(sets, function(ids) unique(analysis_ids_to_accessions(meta, ids)))
      annotation_note <- NULL
    }
    phys_result <- run_physicochemical(sets_acc, annotation_path(), d, wh[1], wh[2], input$phys_palette, sqrt_axis = isTRUE(input$phys_sqrt_axis))
    phys_pdfs <- phys_result$pdfs
    phys_csvs <- phys_result$csvs
    coverage_note <- paste(apply(phys_result$coverage, 1, function(x) paste0(x[["Group"]], ": ", x[["Matched_Proteins"]], "/", x[["Queried_Proteins"]], " matched (", format(round(as.numeric(x[["Match_Percent"]]), 1), trim = TRUE), "%)")), collapse = "; ")
    finish("phys", phys_pdfs, phys_csvs, input$phys_export_csv, paste(c(standard_mode_note(), annotation_note, paste("Annotation:", annotation_path()), paste("Annotation mapping:", coverage_note), "TM proportions use all valid counts, including zero. Localization includes Unknown among matched proteins."), collapse = "\n"))
  }) })

  finish_quant <- function(id, selected, pdfs, csvs, counts, message) {
    note <- paste(c(standard_mode_note(), sprintf("%d/%d samples selected.", selected$n_selected, selected$n_total), message), collapse = " ")
    finish(id, pdfs, csvs, input[[paste0(id, "_export_csv")]], note,
           quant_run = list(selection = selected, counts = counts))
  }
  observeEvent(input$run_qc, { run_analysis("qc", "Quantitative QC", {
    data <- quant_input("qc")
    wh <- pts("qc")
    hm_wh <- pts("qc_heatmap")
    scope <- input$qc_box_scope %||% "all"
    result <- run_quantitative_qc(data$mat, data$groups, analysis_dir("qc"), input$qc_heatmap_top_n,
      input$qc_palette, wh[1], wh[2], hm_wh[1], hm_wh[2], plot_mode("qc"), scope)
    summary <- result$qc$sample_summary
    finish_quant("qc", data$selection, result$files[grepl("[.]pdf$", result$files)], result$files[grepl("[.]csv$", result$files)],
      summary[, c("Sample", "Quantified_Proteins", "Common_Proteins", "Box_Proteins")],
      sprintf("Boxplots: %s. %d common proteins. NA-only missingness, no imputation or normalization.", scope, summary$Common_Proteins[1]))
  }) })
  observeEvent(input$run_cor, { run_analysis("cor", "Correlation heatmap", {
    data <- quant_input("cor")
    d <- analysis_dir("cor")
    wh <- pts("cor")
    pdf <- file.path(d, paste0(input$cor_method, "_correlation_heatmap.pdf"))
    csv <- file.path(d, paste0(input$cor_method, "_correlation_ordered_matrix.csv"))
    mode <- input$cor_missing %||% "pairwise"
    result <- plot_correlation_heatmap(data$mat, data$groups, pdf, csv, input$cor_method, input$cor_order,
      input$cor_cluster_distance, input$cor_cluster_linkage, input$cor_cluster_k, input$cor_digits, input$cor_font,
      input$cor_color, input$cor_min, input$cor_max, wh[1], wh[2], abundance_mode = plot_mode("cor"),
      style = input$cor_style %||% "clean", show_numbers = input$cor_numbers %||% TRUE,
      missing_mode = mode, min_shared = input$cor_min_shared %||% 3, return_details = TRUE)
    if (result$undefined_pairs) showNotification("Some correlations are NA. Check shared counts and variance in the long table.", type = "warning")
    finish_quant("cor", data$selection, pdf, result$files,
      list(rows_after_filter = result$rows, undefined_pairs = result$undefined_pairs, within_groups = result$summary),
      sprintf("Coverage: %s. %d retained rows, %d undefined sample pairs.", mode, result$rows, result$undefined_pairs))
  }) })
  observeEvent(input$run_rank, {
    run_analysis("rank", "Rank-abundance plot", {
      req(rv$data)
      metric <- rank_metric()
      dat <- data_for_analysis()
      mat <- dat$quantity
      if (identical(metric, "PG.IBAQ")) {
        if (is.null(dat$ibaq) || !identical(dimnames(rv$data$ibaq), dimnames(rv$data$quantity)))
          stop("PG.IBAQ is missing or misaligned. Reload the Spectronaut report.")
        mat <- dat$ibaq
      }
      d <- analysis_dir("rank")
      wh <- pts("rank")
      pdf <- file.path(d, "rank_abundance.pdf")
      csv <- file.path(d, "rank_abundance_data.csv")
      plot_rank_abundance(mat, group_info(), pdf, csv, wh[1], wh[2], input$rank_palette,
                          input$rank_transform %||% "log2", metric = metric)
      note <- if (is.null(metric)) standard_mode_note() else paste("Abundance metric:", metric)
      finish("rank", pdf, csv, input$rank_export_csv, note)
    })
  })
  observeEvent(input$run_cv, { run_analysis("cv", "CV ridgeline", {
    data <- quant_input("cv")
    d <- analysis_dir("cv")
    wh <- pts("cv")
    pdf <- file.path(d, "cv_ridgeline.pdf")
    scope <- input$cv_scope %||% "common"
    range_mode <- input$cv_range %||% "full"
    filter <- cv_filter()
    result <- plot_cv_ridges(data$mat, data$groups, pdf, file.path(d, "cv_values.csv"), input$cv_max,
      wh[1], wh[2], input$cv_palette, scope, range_mode, input$cv_input_scale %||% "linear",
      filter$rule, filter$count, filter$percent)
    empty <- result$summary$Group[result$summary$Included == 0]
    if (length(empty)) showNotification(paste("No eligible CV in:", paste(empty, collapse = ", ")), type = "warning")
    finish_quant("cv", data$selection, pdf, result$files, result$summary,
      sprintf("Linear CV (%%), %s, %s. %d protein-group values included, %d above %.2f%%.", scope, range_mode,
              sum(result$summary$Included), sum(result$summary$Above_Plot_Max), input$cv_max))
  }) })

  observeEvent(input$run_pca, { run_analysis("pca", "PCA plot", { req(rv$data); d <- analysis_dir("pca"); wh <- pts("pca"); used <- prepare_plot_expr(data_for_analysis()$quantity, plot_mode("pca"), input$pca_min_valid); sample_matrix <- t(used); res <- run_pca_core(sample_matrix); df <- res$coordinates |> left_join(group_info(), by = "Sample"); pdf <- file.path(d, "PCA_plot.pdf"); csv <- file.path(d, "PCA_coordinates.csv"); if (input$pca_export_csv) data.table::fwrite(df, csv); p <- ggplot2::ggplot(df, ggplot2::aes(PC1, PC2, color = Group)) + ggplot2::geom_point(size = 2.4) + ggplot2::scale_color_manual(values = sci_palette(length(levels(group_info()$Group)), input$pca_palette)) + theme_sci() + ggplot2::labs(x = sprintf("PC1 (%.2f%%)", res$variance_percent[1]), y = sprintf("PC2 (%.2f%%)", res$variance_percent[2])); ggplot2::ggsave(pdf, p, width = wh[1], height = wh[2]); finish("pca", pdf, csv, input$pca_export_csv, standard_mode_note()) }) })
  observeEvent(input$run_umap, { run_analysis("umap", "UMAP plot", { req(rv$data); d <- analysis_dir("umap"); wh <- pts("umap"); used <- prepare_plot_expr(data_for_analysis()$quantity, plot_mode("umap"), input$umap_min_valid); sample_matrix <- t(used); res <- run_umap_core(sample_matrix, input$umap_neighbors, input$umap_min_dist, seed = 123); df <- res$coordinates |> left_join(group_info(), by = "Sample"); pdf <- file.path(d, "UMAP_plot.pdf"); csv <- file.path(d, "UMAP_coordinates.csv"); if (input$umap_export_csv) data.table::fwrite(df, csv); p <- ggplot2::ggplot(df, ggplot2::aes(UMAP1, UMAP2, color = Group)) + ggplot2::geom_point(size = 2.4) + ggplot2::scale_color_manual(values = sci_palette(length(levels(group_info()$Group)), input$umap_palette)) + theme_sci(); ggplot2::ggsave(pdf, p, width = wh[1], height = wh[2]); finish("umap", pdf, csv, input$umap_export_csv, standard_mode_note()) }) })
  observeEvent(input$run_tsne, { run_analysis("tsne", "t-SNE plot", { req(rv$data); if (!requireNamespace("Rtsne", quietly = TRUE)) stop("t-SNE requires the Rtsne package, which is not available in the current runtime."); d <- analysis_dir("tsne"); wh <- pts("tsne"); used <- prepare_plot_expr(data_for_analysis()$quantity, plot_mode("tsne"), input$tsne_min_valid); sample_matrix <- t(used); if (nrow(sample_matrix) < 4) stop("t-SNE requires at least four samples after filtering."); perplexity <- resolve_tsne_perplexity(input$tsne_perplexity, nrow(sample_matrix)); res <- run_tsne_core(sample_matrix, perplexity, input$tsne_max_iter, seed = 123); df <- res$coordinates; df$Perplexity <- res$perplexity; df$MaxIter <- res$max_iter; df <- df |> left_join(group_info(), by = "Sample"); pdf <- file.path(d, "tSNE_plot.pdf"); csv <- file.path(d, "tSNE_coordinates.csv"); if (input$tsne_export_csv) data.table::fwrite(df, csv); p <- ggplot2::ggplot(df, ggplot2::aes(tSNE1, tSNE2, color = Group)) + ggplot2::geom_point(size = 2.4) + ggplot2::scale_color_manual(values = sci_palette(length(levels(group_info()$Group)), input$tsne_palette)) + theme_sci() + ggplot2::labs(x = "t-SNE 1", y = "t-SNE 2"); ggplot2::ggsave(pdf, p, width = wh[1], height = wh[2]); finish("tsne", pdf, csv, input$tsne_export_csv, standard_mode_note()) }) })

  observeEvent(input$run_volcano, { run_analysis("volcano", "Volcano plot", { req(rv$data); d <- analysis_dir("volcano"); wh <- pts("volcano"); pdf <- file.path(d, paste0("volcano_", input$volcano_b, "_vs_", input$volcano_a, ".pdf")); csv <- file.path(d, paste0("volcano_", input$volcano_b, "_vs_", input$volcano_a, ".csv")); run_volcano(data_for_analysis()$quantity, group_info(), input$volcano_a, input$volcano_b, pdf, csv, input$log2fc, input$adj_p_cutoff, input$raw_p_cutoff, input$volcano_fc_method, input$volcano_test_method, input$volcano_sig_metric, wh[1], wh[2], abundance_mode = plot_mode("volcano"), include_scales = TRUE); finish("volcano", pdf, csv, input$volcano_export_csv, standard_mode_note()) }) })
  observeEvent(input$run_da2, {
    rv$da2_result <- NULL
    rv$da2_snapshot <- NULL
    rv$da2_stale <- FALSE
    run_analysis("da2", "Differential Analysis 2.0", {
      req(rv$data)
      design <- da2_current_design()
      if (!isTRUE(design$valid)) stop("T4 design validation failed: ", design$failure_reason)
      bundle <- da2_current_contrast_bundle()
      if (!isTRUE(bundle$valid) || !length(bundle$contrasts)) stop("T4 contrast validation failed: ", bundle$message %||% "At least one valid contrast is required.")
      if (isTRUE(input$da2_subject_adjust) && !isTRUE(da2_subject_available())) stop("Adjust for Subject is unavailable because no Subject metadata are present; no unadjusted fallback was used.")
      engine <- da2_engine()
      normalization <- da2_proda_normalization()
      if (identical(engine, "proDA")) {
        runtime_status <- proda_validated_runtime_status()
        if (!isTRUE(runtime_status$available) || !isTRUE(runtime_status$compatible)) stop(runtime_status$message)
      }
      scale <- input$da2_scale %||% "raw_linear"
      zero_mode <- if (is_standard_matrix_data(rv$data)) rv$data$missingness_mode else "source_defined"
      prepared <- if (identical(engine, "proDA")) {
        proda_prepare_da_input(rv$data, sample_metadata(), selected_sample_ids = design$included_sample_ids,
                               scale = scale, zero_mode = zero_mode,
                               min_valid_fraction = input$da2_min_valid_fraction %||% 0,
                               normalization = normalization)
      } else {
        prepare_da_input(rv$data, sample_metadata(), selected_sample_ids = design$included_sample_ids,
                         scale = scale, zero_mode = zero_mode,
                         min_valid_fraction = input$da2_min_valid_fraction %||% 0,
                         normalization = "none")
      }
      prepared$meta <- rv$data$meta
      run_id <- paste0("DA2_", if (identical(engine, "proDA")) "proDA_" else "",
                       format(Sys.time(), "%Y%m%d_%H%M%S"), "_", sprintf("%06d", sample.int(999999, 1L)))
      result <- if (identical(engine, "proDA")) {
        fit_da_proda(prepared, design, bundle$contrasts, run_id = run_id,
                     effect_cutoff = input$da2_effect_cutoff %||% 1,
                     q_cutoff = input$da2_q_cutoff %||% 0.05)
      } else {
        fit_da_limma(prepared, design, bundle$contrasts, run_id = run_id,
                     effect_cutoff = input$da2_effect_cutoff %||% 1,
                     q_cutoff = input$da2_q_cutoff %||% 0.05)
      }
      run_dir <- file.path(analysis_dir("da2"), run_id)
      result$run$Engine <- engine
      result$run$ReferenceGroup <- da2_reference_group()
      result$run$ContrastMode <- input$da2_contrast_mode %||% "reference_vs_others"
      result$run$InputScale <- scale
      result$run$Normalization <- normalization
      result$run$SubjectAdjustment <- isTRUE(input$da2_subject_adjust)
      result$run$OutputDirectory <- normalizePath(run_dir, winslash = "/", mustWork = FALSE)
      result$input_provenance$run_snapshot <- list(dataset_token = rv$da2_dataset_token, selected_groups = design$group_order,
                                                    reference_group = da2_reference_group(), contrast_mode = result$run$ContrastMode,
                                                    subject_adjustment = isTRUE(input$da2_subject_adjust), method = engine,
                                                    normalization = normalization,
                                                    thresholds = list(effect_cutoff = input$da2_effect_cutoff, q_cutoff = input$da2_q_cutoff, raw_p_cutoff = input$da2_raw_p_cutoff))
      selected_id <- as.character(input$da2_result_contrast %||% bundle$contrasts[[1L]]$ContrastID)
      exports <- da2_write_result_exports(result, run_dir, selected_id, sig_metric = input$da2_sig_metric %||% "adj_p",
                                          effect_cutoff = input$da2_effect_cutoff %||% 1, q_cutoff = input$da2_q_cutoff %||% 0.05,
                                          raw_p_cutoff = input$da2_raw_p_cutoff %||% 0.05,
                                          width = pts("da2")[[1L]], height = pts("da2")[[2L]], export_csv = isTRUE(input$da2_export_csv),
                                          include_overall = isTRUE(input$da2_request_overall))
      rv$da2_result <- result
      rv$da2_selected_contrast <- exports$selected_contrast_id
      rv$da2_snapshot <- da2_snapshot_state(rv$da2_dataset_token, rv$data, sample_metadata(), design$group_order,
                                            da2_reference_group(), bundle$contrasts, isTRUE(input$da2_subject_adjust), scale,
                                            input$da2_min_valid_fraction %||% 0, method = engine,
                                            normalization = normalization)
      rv$da2_stale <- FALSE
      transform_note <- result$input_provenance$transformation %||% result$input_provenance$transform %||% result$input_provenance$output_scale
      note <- paste0("RunID: ", run_id, "\nEngine: ", engine, "; ", if (isTRUE(input$da2_subject_adjust)) "Subject-adjusted fixed effects" else "Unpaired group means", "; scale/transform: ", transform_note, "; normalization: ", normalization, "; BH is within each contrast.")
      finish("da2", exports$pdf, exports$csv, isTRUE(input$da2_export_csv), note)
    })
  })
  observeEvent(input$da2_export_selected, {
    req(rv$da2_result)
    if (isTRUE(rv$da2_stale)) {
      showNotification("The DA 2.0 result is stale; rerun before exporting.", type = "error", duration = 8)
      return()
    }
    tryCatch({
      id <- as.character(input$da2_result_contrast %||% rv$da2_selected_contrast)
      run_dir <- rv$da2_result$run$OutputDirectory
      pdf <- file.path(run_dir, paste0(da2_result_export_prefix(rv$da2_result), id, "_volcano.pdf"))
      ggplot2::ggsave(pdf, da2_volcano_plot(rv$da2_result, id, input$da2_sig_metric %||% "adj_p", input$da2_effect_cutoff %||% 1, input$da2_q_cutoff %||% 0.05, input$da2_raw_p_cutoff %||% 0.05, "npg"), width = pts("da2")[[1L]], height = pts("da2")[[2L]])
      old_pngs <- rv$preview_files[["da2"]]
      if (!is.null(old_pngs)) unlink(existing_files(old_pngs), force = TRUE)
      png <- preview_file_or_null(preview_pdf(pdf))
      rv$preview_files[["da2"]] <- if (!is.null(png)) png else character()
      rv$preview_index[["da2"]] <- 1L
      rv$preview[["da2"]] <- png
      rv$preview_token[["da2"]] <- as.numeric(Sys.time())
      rv$status[["da2"]] <- paste0("RunID ", rv$da2_result$run$RunID, "; selected contrast ", id, " exported to:\n", normalizePath(pdf, winslash = "/", mustWork = FALSE))
    }, error = function(e) fail_analysis("da2", "Selected DA 2.0 contrast export", e))
  }, ignoreInit = TRUE)
  observeEvent(input$da2_t7_export, {
    req(rv$da2_result)
    if (isTRUE(rv$da2_stale)) {
      showNotification("The DA 2.0 result is stale; rerun before exporting multi-contrast outputs.", type = "error", duration = 8)
      return()
    }
    tryCatch({
      view <- da2_t7_view()
      run_dir <- rv$da2_result$run$OutputDirectory
      exports <- da2_t7_write_exports(
        rv$da2_result, run_dir, contrast_ids = view$contrast_ids,
        selection_mode = input$da2_t7_selection_mode %||% "significant_union",
        selected_ids = trimws(unlist(strsplit(as.character(input$da2_t7_selected_ids %||% ""), "[,;\\r\\n]+"))),
        top_n = input$da2_t7_top_n %||% 50,
        row_cluster = isTRUE(input$da2_t7_row_cluster), col_cluster = isTRUE(input$da2_t7_col_cluster),
        width = input$da2_t7_width %||% 8, height = input$da2_t7_height %||% 8,
        export_csv = isTRUE(input$da2_t7_export_csv)
      )
      updated_result <- rv$da2_result
      updated_result$files$t7 <- c(exports$pdf, exports$csv, exports$provenance)
      rv$da2_result <- updated_result
      note <- paste0("RunID: ", rv$da2_result$run$RunID, "; selected ", length(view$contrast_ids),
                     " directed contrast(s); ", exports$heatmap$selection$mode,
                     "; BH within each contrast; NotTestable effect cells are NA.")
      finish("da2", exports$pdf, exports$csv, isTRUE(input$da2_t7_export_csv), note)
    }, error = function(e) fail_analysis("da2", "Multi-contrast export", e))
  }, ignoreInit = TRUE)
  observeEvent(input$run_exprhm, { run_analysis("exprhm", "Expression heatmap", { req(rv$data); d <- analysis_dir("exprhm"); wh <- pts("exprhm"); pdf <- file.path(d, "expression_heatmap.pdf"); csv <- file.path(d, "expression_heatmap_values.csv"); plot_expression_heatmap(data_for_analysis()$quantity, group_info(), pdf, csv, input$hm_top, input$hm_row_cluster, input$hm_col_cluster, input$hm_row_k, input$hm_col_k, input$hm_row_hclust_k, input$hm_col_hclust_k, input$hm_color_scheme, heatmap_annotation_colors("hm", "group", levels(group_info()$Group)), heatmap_annotation_colors("hm", "cluster", heatmap_cluster_labels("hm")), heatmap_row_labels(input$hm_row_labels), max(wh[1], 3), max(wh[2], 3), abundance_mode = plot_mode("exprhm")); finish("exprhm", pdf, list.files(d, pattern = "\\.csv$", full.names = TRUE), input$exprhm_export_csv, standard_mode_note()) }) })

  observeEvent(input$run_rf, { run_analysis("rf", "Random forest feature selection", { req(rv$data); d <- analysis_dir("rf"); wh <- pts("rf"); top <- run_random_forest_selection(data_for_analysis()$quantity, group_info(), d, input$rf_top, input$rf_ntree, input$rf_seed, input$rf_split_mode, input$rf_train_prop, input$rf_mtry, isTRUE(input$rf_small_sample), abundance_mode = plot_mode("rf")); rv$ml_modes[["rf"]] <- plot_mode("rf"); rv$rf_features <- top; ml_results <- rv$ml_results; ml_results$rf <- top; rv$ml_results <- ml_results; imp <- data.table::fread(file.path(d, "random_forest_importance.csv"), data.table = FALSE); plot_df <- head(imp, input$rf_top); plot_df$ProteinID <- factor(plot_df$ProteinID, levels = rev(plot_df$ProteinID)); pdf <- file.path(d, "random_forest_top_importance.pdf"); csvs <- list.files(d, pattern = "\\.csv$", full.names = TRUE); p <- ggplot2::ggplot(plot_df, ggplot2::aes(ProteinID, RFImportance, fill = RFImportance)) + ggplot2::geom_col() + ggplot2::coord_flip() + ggplot2::scale_fill_gradient(low = "#DCEAF7", high = sci_palette(1, input$rf_palette)) + theme_sci() + ggplot2::labs(x = NULL, y = "MeanDecreaseGini"); ggplot2::ggsave(pdf, p, width = wh[1], height = max(wh[2], 4)); finish("rf", pdf, csvs, input$rf_export_csv, standard_mode_note()) }) })
  observeEvent(input$run_l1, { run_analysis("l1", "L1 feature selection", { req(rv$data); d <- analysis_dir("l1"); wh <- pts("l1"); top <- run_l1_selection(data_for_analysis()$quantity, group_info(), d, input$l1_top, input$l1_alpha, input$l1_seed, input$l1_split_mode, input$l1_train_prop, input$l1_lambda, input$l1_folds, isTRUE(input$l1_small_sample), abundance_mode = plot_mode("l1")); rv$ml_modes[["l1"]] <- plot_mode("l1"); ml_results <- rv$ml_results; ml_results$l1 <- top; rv$ml_results <- ml_results; scores <- data.table::fread(file.path(d, "l1_feature_scores.csv"), data.table = FALSE); plot_df <- head(scores, input$l1_top); plot_df$ProteinID <- factor(plot_df$ProteinID, levels = rev(plot_df$ProteinID)); pdf <- file.path(d, "l1_top_coefficients.pdf"); csvs <- list.files(d, pattern = "\\.csv$", full.names = TRUE); if (nrow(plot_df) > 0) { p <- ggplot2::ggplot(plot_df, ggplot2::aes(ProteinID, L1Score, fill = L1Score)) + ggplot2::geom_col() + ggplot2::coord_flip() + ggplot2::scale_fill_gradient(low = "#E9EDF3", high = sci_palette(1, input$l1_palette)) + theme_sci() + ggplot2::labs(x = NULL, y = "Sum absolute L1 coefficient"); ggplot2::ggsave(pdf, p, width = wh[1], height = max(wh[2], 4)) }; finish("l1", pdf, csvs, input$l1_export_csv, standard_mode_note()) }) })
  observeEvent(input$run_rfl1, { run_analysis("rfl1", "RF + L1 feature selection", { req(rv$data); d <- analysis_dir("rfl1"); wh <- pts("rfl1"); top <- run_feature_selection(data_for_analysis()$quantity, group_info(), d, input$rfl1_top, input$rfl1_ntree, input$rfl1_alpha, input$rfl1_seed, input$rfl1_split_mode, input$rfl1_train_prop, input$rfl1_mtry, input$rfl1_lambda, input$rfl1_folds, isTRUE(input$rfl1_small_sample), abundance_mode = plot_mode("rfl1")); rv$ml_modes[["rfl1"]] <- plot_mode("rfl1"); rv$rf_features <- top; ml_results <- rv$ml_results; ml_results$rfl1 <- top; rv$ml_results <- ml_results; rf <- data.table::fread(file.path(d, "random_forest_importance.csv"), data.table = FALSE); l1 <- data.table::fread(file.path(d, "l1_feature_scores.csv"), data.table = FALSE); summary_df <- data.frame(ProteinID = top, CombinedRank = seq_along(top), stringsAsFactors = FALSE) |> dplyr::left_join(rf, by = "ProteinID") |> dplyr::left_join(l1, by = "ProteinID") |> dplyr::mutate(Source = dplyr::case_when(!is.na(RFImportance) & !is.na(L1Score) ~ "RF + L1", !is.na(RFImportance) ~ "RF only", !is.na(L1Score) ~ "L1 only", TRUE ~ "Other")); summary_csv <- file.path(d, "combined_feature_summary.csv"); data.table::fwrite(summary_df, summary_csv); plot_df <- summary_df; plot_df$ProteinID <- factor(plot_df$ProteinID, levels = rev(plot_df$ProteinID)); pdf <- file.path(d, "rf_l1_combined_features.pdf"); p <- ggplot2::ggplot(plot_df, ggplot2::aes(ProteinID, CombinedRank, fill = Source)) + ggplot2::geom_col() + ggplot2::coord_flip() + ggplot2::scale_fill_manual(values = c("RF + L1" = sci_palette(1, input$rfl1_palette), "RF only" = "#8FB9D9", "L1 only" = "#E8A35D", "Other" = "grey70")) + ggplot2::scale_y_reverse() + theme_sci() + ggplot2::labs(x = NULL, y = "Combined rank"); ggplot2::ggsave(pdf, p, width = wh[1], height = max(wh[2], 4)); finish("rfl1", pdf, list.files(d, pattern = "\\.csv$", full.names = TRUE), input$rfl1_export_csv, standard_mode_note()) }) })
  observe({
    options(proteopostz.stability = list(
      rf = list(repeats = input$rf_stability_repeats, sample_fraction = input$rf_train_prop, top_var_n = input$rf_stability_top_var_n, top20_weight = input$rf_stability_top20_weight, top50_weight = input$rf_stability_top50_weight, gini_weight = input$rf_stability_gini_weight),
      l1 = list(repeats = input$l1_stability_repeats, sample_fraction = input$l1_train_prop, top_var_n = input$l1_stability_top_var_n),
      rfl1 = list(repeats = input$rfl1_stability_repeats, sample_fraction = input$rfl1_train_prop, top_var_n = input$rfl1_stability_top_var_n, rf_top20_weight = input$rfl1_stability_rf_top20_weight, rf_top50_weight = input$rfl1_stability_rf_top50_weight, l1_weight = input$rfl1_stability_l1_weight, gini_weight = input$rfl1_stability_gini_weight)
    ))
  })

  get_ml_features <- function(source, n) {
    select_ml_feature_ids(source, rv$ml_results, n)
  }
  observeEvent(input$run_feature_umap, { run_analysis("feature_umap", "Feature UMAP", { req(rv$data); d <- analysis_dir("feature_umap"); wh <- pts("feature_umap"); feats <- get_ml_features(input$feature_umap_source, input$feature_top_umap); feats <- intersect(feats, rownames(data_for_analysis()$quantity)); if (length(feats) < 2) stop("Feature UMAP requires at least two selected proteins present in the current quantity matrix."); used <- prepare_plot_expr(data_for_analysis()$quantity[feats, , drop = FALSE], plot_mode("feature_umap"), input$feature_umap_min_valid); if (nrow(used) < 2) stop("Feature UMAP requires at least two selected proteins after preprocessing."); sample_matrix <- t(used); res <- run_umap_core(sample_matrix, input$feature_umap_neighbors, input$feature_umap_min_dist, seed = 123); df <- res$coordinates |> left_join(group_info(), by = "Sample"); pdf <- file.path(d, "feature_UMAP.pdf"); csv <- file.path(d, "feature_UMAP_coordinates.csv"); source_csv <- file.path(d, "feature_UMAP_selected_proteins.csv"); if (input$feature_umap_export_csv) { data.table::fwrite(df, csv); data.table::fwrite(data.frame(ProteinID = rownames(used), Source = input$feature_umap_source), source_csv) }; p <- ggplot2::ggplot(df, ggplot2::aes(UMAP1, UMAP2, color = Group)) + ggplot2::geom_point(size = 2.4) + ggplot2::scale_color_manual(values = sci_palette(length(levels(group_info()$Group)), input$feature_umap_palette)) + theme_sci(); ggplot2::ggsave(pdf, p, width = wh[1], height = wh[2]); finish("feature_umap", pdf, c(csv, source_csv), input$feature_umap_export_csv, standard_mode_note()) }) })
  observeEvent(input$run_feature_hm, { run_analysis("feature_hm", "ML selected expression heatmap", { req(rv$data); d <- analysis_dir("feature_hm"); wh <- pts("feature_hm"); feats <- get_ml_features(input$feature_hm_source, input$feature_top_hm); feats <- intersect(feats, rownames(data_for_analysis()$quantity)); if (length(feats) < 2) stop("Feature heatmap requires at least two selected proteins present in the current quantity matrix."); pdf <- file.path(d, "feature_heatmap.pdf"); csv <- file.path(d, "feature_heatmap_values.csv"); source_csv <- file.path(d, "feature_heatmap_selected_proteins.csv"); plot_expression_heatmap(data_for_analysis()$quantity[feats, , drop = FALSE], group_info(), pdf, csv, input$feature_top_hm, input$feature_hm_row_cluster, input$feature_hm_col_cluster, input$feature_hm_row_k, input$feature_hm_col_k, input$feature_hm_row_hclust_k, input$feature_hm_col_hclust_k, input$feature_hm_color_scheme, heatmap_annotation_colors("feature_hm", "group", levels(group_info()$Group)), heatmap_annotation_colors("feature_hm", "cluster", heatmap_cluster_labels("feature_hm")), heatmap_row_labels(input$feature_hm_row_labels), max(wh[1], 3), max(wh[2], 3), abundance_mode = plot_mode("feature_hm")); if (isTRUE(input$feature_hm_export_csv)) data.table::fwrite(data.frame(ProteinID = feats, Source = input$feature_hm_source), source_csv); finish("feature_hm", pdf, list.files(d, pattern = "\\.csv$", full.names = TRUE), input$feature_hm_export_csv, standard_mode_note()) }) })
  observeEvent(input$run_sling, { run_analysis("sling", "Slingshot", { req(rv$data); d <- analysis_dir("sling"); wh <- pts("sling"); hm_wh <- c(input$sling_heatmap_w_pt / 72, input$sling_heatmap_h_pt / 72); run_slingshot_pseudotime(data_for_analysis()$quantity, group_info(), d, input$sling_reduction, input$sling_start, input$sling_end, wh[1], wh[2], input$sling_palette, top_n = input$sling_top, heatmap_width = hm_wh[1], heatmap_height = hm_wh[2], abundance_mode = plot_mode("sling")); sling_pdfs <- file.path(d, c("slingshot_pseudotime_trajectory.pdf", "UMAP_by_stage.pdf", "UMAP_by_pseudotime.pdf", "Top_pseudotime_proteins_heatmap.pdf")); sling_csvs <- file.path(d, c("slingshot_input_PCA_coordinates.csv", "slingshot_input_UMAP_coordinates.csv", "slingshot_pseudotime_by_sample.csv", "slingshot_sample_pseudotime.csv", "slingshot_group_clusters.csv", "slingshot_lineages.txt", "pseudotime_associated_proteins_spearman.csv")); finish("sling", existing_files(sling_pdfs), existing_files(sling_csvs), input$sling_export_csv, paste(c(standard_mode_note(), "Outputs are under the selected output directory / sling."), collapse = "\n")) }) })

  for (name in c("da2_volcano_plot", "da2_t7_count_plot", "da2_t7_heatmap", "explorer_resolution_table", "explorer_selected_table", "explorer_pair_table", "explorer_missingness_table", paste0(ids, "_preview_ui"), paste0(qc_preview_ids, "_ui"))) {
    outputOptions(output, name, suspendWhenHidden = TRUE)
  }
  output$outdir_text <- renderText(outdir())
  output$file_table <- renderDT({ dir.create(outdir(), recursive = TRUE, showWarnings = FALSE); files <- list.files(outdir(), recursive = TRUE, full.names = FALSE); info <- file.info(file.path(outdir(), files)); datatable(data.frame(File = files, SizeKB = round(info$size / 1024, 1), Modified = info$mtime), options = list(pageLength = 12)) })
}

shinyApp(ui, server)
