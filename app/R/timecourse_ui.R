timecourse_ui <- function(id) {
  ns <- shiny::NS(id)
  sel <- function(id, label, choices = NULL, ...) selectInput(ns(id), label, choices, ...)
  num <- function(id, label, value, ...) numericInput(ns(id), label, value, ...)
  txt <- function(id, label) textInput(ns(id), label, "")
  ck <- function(id, label, value = FALSE) checkboxInput(ns(id), label, value)
  area <- function(id, label) textAreaInput(ns(id), label, rows = 3)
  up <- function(id, label, types = c(".csv", ".tsv")) fileInput(ns(id), label, accept = types)
  btn <- function(id, label) actionButton(ns(id), label, class = "btn-primary tc-run-button")
  patterns <- timecourse_pattern_labels()
  all_patterns <- c(patterns, "LowAmplitude", "Ambiguous", "Unclassified", "NotTestable")
  pattern_picker <- function(key, title, choices, help) {
    tags$details(class = "pattern-picker",
      tags$summary(title, tags$span(class = "pattern-total", "All patterns")),
      p(help),
      div(class = "pattern-actions",
        tags$button(type = "button", class = "btn btn-default", "Select all"),
        tags$button(type = "button", class = "btn btn-default", "Clear")),
      checkboxGroupInput(ns(key), NULL, choices, selected = choices))
  }
  pane <- function(label, key, controls, extra = NULL, plot = TRUE, below_plot = NULL) bslib::nav_panel(label, value = key,
    workbench(controls,
      div(class = "tc-main-pane",
        div(class = "tc-status-line", textOutput(ns(paste0(key, "_status")))),
        extra,
        if (key == "enrichment") conditionalPanel("output.ora_ready", ns = ns,
          div(class = "tc-plot-wrap", uiOutput(ns("ora_height")), plotOutput(ns("enrichment_plot"), height = "460px")))
        else if (plot) div(class = "tc-plot-wrap", plotOutput(ns(paste0(key, "_plot")), height = "460px")),
        below_plot,
        div(class = "tc-table-wrap", DT::DTOutput(ns(paste0(key, "_table")))))))
  tagList(
    tags$style(HTML("
      .tc-sidebar details { margin-bottom: 10px; border: 1px solid #e1e6ea; border-radius: 6px; padding: 6px 8px; background: #fafbfc; }
      .tc-sidebar summary { font-weight: 650; color: #263942; cursor: pointer; font-size: 13px; padding: 2px 0; }
      .tc-sidebar details[open] > summary { margin-bottom: 8px; border-bottom: 1px solid #e7ebee; padding-bottom: 4px; }
      .tc-main-pane { min-width: 0; display: flex; flex-direction: column; gap: 8px; }
      .tc-status-line { font-size: 13px; font-weight: 600; color: #263942; background: #f4f7f9; border-left: 3px solid #3c6e8f; padding: 6px 10px; border-radius: 4px; overflow-wrap: anywhere; }
      .tc-alert-deferred { background: #fdf2f2; border: 1px solid #e0a0a0; border-left: 4px solid #b42318; color: #7a271a; padding: 8px 10px; border-radius: 4px; font-size: 12.5px; }
      .tc-info-box { background: #f7f9fb; border: 1px solid #d7e0e7; padding: 7px 10px; border-radius: 4px; font-size: 12px; color: #364954; line-height: 1.4; }
      .tc-plot-wrap { min-width: 0; overflow: hidden; border: 1px solid #eceff1; border-radius: 6px; padding: 4px; background: #ffffff; }
      .tc-plot-wrap .shiny-plot-output { height: clamp(320px, 52vh, 540px) !important; max-width: 100%; }
      .tc-table-wrap { min-width: 0; max-width: 100%; overflow-x: auto; }
      .tc-progress-panel { margin-top: 6px; padding: 8px 10px; background: #f4f7fa; border: 1px solid #cfdbe3; border-radius: 6px; font-size: 12.5px; }
      .tc-progress-track { width: 100%; height: 10px; background: #e1e8ed; border-radius: 5px; overflow: hidden; margin-top: 4px; }
      .tc-progress-fill { height: 100%; background: #2c6e91; transition: width 0.2s ease; }
    ")),
    tags$script(HTML(paste0(
      "window.tcWorkerBusy = false;",
      "Shiny.addCustomMessageHandler('tc-worker-busy', function(msg) { ",
      "window.tcWorkerBusy = !!msg.busy;",
      "var root = document.getElementById('", ns("page"), "')?.closest('.tab-pane') || document; ",
      "var runs = root.querySelectorAll('.tc-run-button'); runs.forEach(function(b){ b.disabled = window.tcWorkerBusy; }); ",
      "var cancels = root.querySelectorAll('.tc-cancel-button'); cancels.forEach(function(b){ b.disabled = !window.tcWorkerBusy; }); ",
      "});",
      "$(document).on('shiny:busy shiny:idle', function(event) { ",
      "var busyNow = (event.type === 'shiny:busy') || !!window.tcWorkerBusy;",
      "$('.tc-run-button').prop('disabled', busyNow); ",
      "});",
      "document.addEventListener('click', function(event) { const b = event.target.closest('.tc-run-button'); if (!b) return; ",
      "const now = performance.now(); if (b.dataset.lastClick && now - Number(b.dataset.lastClick) < 350) { ",
      "event.preventDefault(); event.stopImmediatePropagation(); } else b.dataset.lastClick = String(now); }, true);"))),
    div(class = "wb-page wb-timecourse", bslib::navset_tab(id = ns("page"),
    pane("Study Design", "design", tagList(
      tags$details(open = "open", tags$summary("Study Metadata & Experimental Design"),
        sel("axis", "Research axis", c(Time = "time", Stage = "stage")),
        sel("design", "Study design", c(Independent = "independent", "Repeated measures (Preflight only)" = "repeated")),
        txt("reference", "Reference condition"), txt("single", "Label if Condition is absent"),
        txt("baseline", "Baseline time or stage"),
        ck("batch", "Adjust for Batch", TRUE), ck("aggregate", "Aggregate technical runs"),
        conditionalPanel("input.aggregate", ns = ns,
          ck("technical", "Confirm comparable runs within ObservationID")),
        sel("scale", "Input scale and transform", c("Declare scale" = "", "Already log2" = "logged", "Raw log2(x)" = "raw",
                                                    "Raw log2(x+1)" = "rawp")),
        sel("norm", "Upstream normalization", c("Unknown", "Normalized", "Not normalized"))
      ),
      tags$details(open = "open", tags$summary("Study Design Review"),
        sel("design_view", "Review table", c("Validation Issues" = "issues")),
        textOutput(ns("review_hint"))
      )
    ), extra = div(class = "meta-editor", id = ns("editor"),
      tags$fieldset(disabled = NA, inert = NA,
        div(class = "meta-actions",
          tags$button(type = "button", class = "btn btn-default meta-edit", "Edit metadata in app"),
          tags$button(type = "button", class = "btn btn-default meta-import", "Import metadata file"),
          downloadButton(ns("template"), "Download metadata template")),
        div(style = "display:none", uiOutput(ns("upload_metadata"))),
        uiOutput(ns("mapping")),
        conditionalPanel("input.axis === 'time'", ns = ns,
          "Enter Time and one consistent TimeUnit for included samples. Fill missing units in older files before applying."),
        conditionalPanel("input.axis === 'stage'", ns = ns, "Enter Stage and StageOrder. TimeUnit is optional."),
        conditionalPanel("input.design === 'repeated'", ns = ns,
          div(class = "tc-alert-deferred", "Enter Subject for each visit. Preflight only. Longitudinal inference is disabled.")),
        div(class = "meta-options",
          tags$label(tags$input(type = "checkbox", class = "meta-batch"), " Show Batch"),
          tags$label(tags$input(type = "checkbox", class = "meta-all"), " Show all fields"),
          tags$span("Paste in visible column order.")),
        div(class = "meta-help"),
        div(class = "meta-grid"),
        div(class = "meta-actions",
          tags$button(type = "button", class = "btn btn-primary meta-apply", "Apply metadata"),
          tags$button(type = "button", class = "btn btn-default meta-save", "Save CSV"),
          tags$span(class = "meta-note", role = "status"))),
      tags$strong(textOutput(ns("review_title"), inline = TRUE))
    ), plot = FALSE),
    pane("Statistics", "statistics", tagList(
      tags$details(open = "open", tags$summary("1. Eligibility & Inference Thresholds"),
        num("fraction", "Minimum observed fraction", 0, min = 0, max = 1, step = .05),
        num("alpha", "FDR threshold", .05, min = .001, max = 1, step = .01),
        num("ci", "Pointwise confidence level", .95, min = .01, max = .999, step = .01),
        btn("fit", "Run Analysis")
      ),
      tags$details(open = "open", tags$summary("2. Plot & Table Display"),
        sel("protein", "AnalysisID"), ck("centered", "Baseline-center profile"),
        sel("condition", "Overall condition"), sel("contrast", "Contrast"),
        sel("stat_plot", "Plot", c("Protein profile", "Overall FDR and amplitude", "Contrast volcano", "Coverage", "Residual diagnostics")),
        sel("stat_view", "Results table", c("overall", "contrast_statistics", "interaction", "model_estimated_profiles",
                                           "protein_diagnostics", "multiple_testing_scope", "validation_issues", "target_definitions")),
        sel("plot_dpi", "Preview DPI", c("96 (Default)" = "96", "120 (HiDPI)" = "120", "144 (Retina)" = "144"), selected = "96")
      )
    ), tagList(
      div(class = "tc-info-box", textOutput(ns("preflight"))),
      uiOutput(ns("applicability_notes"))
    )),
    pane("Patterns", "patterns", tagList(
      tags$details(open = "open", tags$summary("1. Pattern Classification"),
        num("pq", "Overall FDR", .05, min = 0, max = 1),
        div(class = "shiny-input-container pattern-amplitude",
          num("pa", "Minimum amplitude", log2(1.5), min = 0)),
        num("ptau", "Tolerance", .20, min = 0),
        sel("prep", "Profile", c("Model-estimated" = "model_estimated", "Baseline-centered" = "baseline_centered")),
        conditionalPanel("input.scale === 'rawp'", ns = ns,
          ck("pconfirm", "Confirm log2(x+1) amplitude scale")),
        pattern_picker("pselect", "Advanced · Eligible pattern types", patterns,
          "Limits SelectionPass, not shape labels. Changes require Run Patterns and can affect downstream analyses."),
        btn("patterns", "Run Patterns")
      ),
      tags$details(open = "open", tags$summary("2. Results & Visualization"),
        sel("pplot", "Plot", c("Counts", "Profiles", "Heatmap", "Protein detail")),
        sel("pview", "Results table", c("Pattern Classification" = "classification")),
        conditionalPanel("input.pplot === 'Protein detail'", ns = ns,
          sel("pprotein", "Protein detail · AnalysisID"),
          p("Protein detail shows all conditions, regardless of display filters.")),
        conditionalPanel("output.multiple_conditions", ns = ns,
          sel("pcondition", "Display conditions", multiple = TRUE)),
        pattern_picker("pshow", "Pattern filter", all_patterns,
          "Display only. Filters Counts, Profiles, Heatmap and tables containing both Condition and Pattern."),
        textOutput(ns("pattern_hint")),
        tags$small("Current selection exports the displayed table and plot. Other CSV exports ignore display filters. PDFs keep plot filters. Profiles and Heatmap plots show up to 100 proteins.")
      ),
      tags$details(class = "pattern-guide", tags$summary("Pattern Definitions"),
        p("Shapes describe fitted values in time or stage order. Tolerance allows small departures from a trend."),
        tags$dl(
          tags$dt("Early increase / decrease"), tags$dd("The step is between the first two points. Later values form a plateau."),
          tags$dt("Late increase / decrease"), tags$dd("The step is between the last two points after a plateau."),
          tags$dt("Internal Step increase / decrease"), tags$dd("A step separates two plateaus, each spanning at least two points."),
          tags$dt("Monotonic increase / decrease"), tags$dd("A net rise or fall with no reversal beyond tolerance. A matching step takes priority."),
          tags$dt("Peak / Valley"), tags$dd("An interior high or low stands apart from both endpoints. The turning region may form a plateau."),
          tags$dt("Complex"), tags$dd("At least three alternating changes reach the minimum amplitude and no simpler rule resolves the shape."),
          tags$dt("LowAmplitude"), tags$dd("The fitted range is below the minimum amplitude."),
          tags$dt("Ambiguous"), tags$dd("Multiple rules or separated turning regions compete."),
          tags$dt("Unclassified"), tags$dd("No predefined shape matches."),
          tags$dt("NotTestable"), tags$dd("The profile is incomplete, has fewer than three points or lacks a testable overall result.")))
    ), div(class = "tc-info-box",
      "A shape label alone does not establish significance. SelectionPass also requires a testable profile, the overall FDR and amplitude thresholds, and an eligible pattern type."
    )),
    pane("Clustering", "clustering", tagList(
      tags$details(open = "open", tags$summary("1. Protein Selection"),
        conditionalPanel("output.multiple_conditions", ns = ns, sel("ccondition", "Condition")),
        sel("cselect", "Selection", c("FDR and amplitude" = "significant", "All eligible" = "all_eligible",
          Patterns = "patterns", "Custom AnalysisIDs" = "custom")),
        conditionalPanel("input.cselect === 'patterns'", ns = ns,
          textOutput(ns("pattern_hint")), sel("clabels", "Patterns to cluster", multiple = TRUE),
          ck("cpass", "Require SelectionPass from Patterns"),
          ck("cthresholds", "Also apply Clustering FDR and amplitude", TRUE)),
        conditionalPanel("input.cselect === 'significant' || (input.cselect === 'patterns' && input.cthresholds)", ns = ns,
          num("cq", "Overall FDR", .05, min = 0, max = 1), num("ca", "Minimum amplitude", log2(1.5), min = 0),
          conditionalPanel("input.scale === 'rawp'", ns = ns, ck("cconfirm", "Confirm log2(x+1) amplitude scale"))),
        conditionalPanel("input.cselect === 'custom'", ns = ns, area("cids", "Custom AnalysisIDs, one per line"))
      ),
      tags$details(open = "open", tags$summary("2. Clustering Settings"),
        sel("method", "Method", c("K-means" = "kmeans", "Hierarchical" = "hierarchical", "Fuzzy C-means (FCM)" = "fcm")),
        num("k", "Number of clusters (k)", 4, min = 2, step = 1),
        conditionalPanel("input.method === 'hierarchical'", ns = ns,
          p("Euclidean distance · Complete linkage · Up to 2,000 selected trajectories.")),
        conditionalPanel("input.method === 'fcm'", ns = ns,
          sel("m_mode", "Fuzzifier m", c(Manual = "manual", "Automatic (Schwämmle and Jensen)" = "auto")),
          conditionalPanel("input.m_mode === 'manual'", ns = ns, num("fuzzifier", "Manual m (>1)", 2, min = 1, step = .05)),
          num("core_threshold", "Core membership threshold", .6, min = 0, max = 1, step = .05)),
        tags$details(tags$summary("Advanced settings"),
          conditionalPanel("input.method !== 'hierarchical'", ns = ns, num("seed", "Seed", 123, min = 0, step = 1)),
          conditionalPanel("input.method === 'kmeans'", ns = ns,
            sel("algorithm", "Algorithm", c("Hartigan-Wong", "Lloyd", "MacQueen")),
            num("starts", "K-means starts", 50, min = 1, step = 1), num("iterations", "Iteration limit", 100, min = 1, step = 1)),
          conditionalPanel("input.method === 'fcm'", ns = ns,
            num("fcm_starts", "FCM starts", 10, min = 1, step = 1), num("fcm_iterations", "FCM iteration limit", 300, min = 1, step = 1)),
          conditionalPanel("input.method !== 'fcm'", ns = ns, ck("silhouette", "Exact silhouette within size limit", TRUE))),
        tags$details(tags$summary("Candidate k diagnostics"), sel("ks", "Additional candidate k", 2:8, multiple = TRUE)),
        btn("cluster", "Run Clustering")
      ),
      conditionalPanel("output.cluster_ready", ns = ns,
        tags$details(open = "open", tags$summary("3. Results & Visualization"),
          sel("cview", "Results table"),
          conditionalPanel("['membership','core_members'].includes(input.cview)", ns = ns, sel("member", "Display cluster")),
          conditionalPanel("output.has_cluster_plots", ns = ns, sel("cplot", "Plot")),
          conditionalPanel("['Profiles','Membership profiles','Heatmap'].includes(input.cplot)", ns = ns,
            sel("plot_member", "Plot cluster")),
          conditionalPanel("['Profiles','Membership profiles','Heatmap','Cluster centroids'].includes(input.cplot)", ns = ns,
            sel("z", "Display scale", c("Standardized trajectories (Z-score)" = "z", "Model-estimated expression" = "model")),
            helpText("Display only. Clustering always uses row-wise Z-scores.")),
          helpText("Full results exports profiles and a heatmap for each cluster, then one copy of each available overview and diagnostic plot. Member plots show up to 100 proteins. Current selection exports the displayed plot and table.")))
    ), tagList(
      uiOutput(ns("cluster_overview")),
      tags$details(class = "tc-info-box", tags$summary("Clustering Guide"),
        p("Eligible proteins need testable, complete, nonconstant profiles. Use all eligible proteins, filter by overall FDR and amplitude, choose Patterns or supply AnalysisIDs. Pattern SelectionPass and extra clustering thresholds are independent filters. When both are checked, both must pass."),
        p("Each trajectory is centered and divided by its standard deviation. This emphasizes shape and can amplify noise in low-amplitude profiles. Choose k groups to explore. K-means assigns each protein to one center. Hierarchical clustering cuts a complete-linkage tree at k groups."),
        p("FCM fits soft memberships. Larger m softens assignments. Maximum membership determines assignment. Core members meet the threshold and may occur in several clusters. Membership measures relative affinity, not probability."),
        p("Higher silhouette indicates better separation relative to cohesion. WSS measures within-cluster variation and usually decreases with k. Dmin is the shortest distance between fuzzy centers. Compare candidate k values and check stability. These diagnostics cannot establish discrete biological classes.")))
    ),
    pane("Enrichment", "enrichment", tagList(
      tags$details(open = "open", tags$summary("1. Resource Manager"),
        sel("resource_mode", "Resource source", c("Built-in or scanned bundle" = "local",
          "Official download" = "download", "Offline bundle (.zip)" = "zip",
          "Custom CSV / TSV / GMT upload" = "custom", "Managed local resource" = "managed"), selected = "local"),
        conditionalPanel("input.resource_mode === 'local'", ns = ns,
          sel("bundle_choice", "Annotation resource", c("None selected" = "")),
          tags$details(tags$summary("Additional local resources"), txt("bundle_dir", "Optional local bundle directory"),
          actionButton(ns("refresh_bundles"), "Scan local bundles", class = "btn-outline-secondary btn-sm"))),
        conditionalPanel("input.resource_mode === 'download'", ns = ns,
          sel("download_resource", "Official species, release and identifier namespace", c("Select a release" = "",
            "Rat [10116] · GO 2026-08-05 · UniProt accession" = "go_rat",
            "Human [9606] · Reactome v97 · UniProt accession" = "reactome_human")),
          conditionalPanel(sprintf("input['%s'] === 'go_rat'", ns("download_resource")), sel("go_aspect", "GO aspect", c("BP", "MF", "CC"))),
          btn("download_annotation", "Download and build resource"),
          p("Official downloads cover rat GO BP/MF/CC (2026-08-05) and human Reactome v97. Both use UniProt accessions. Use a compatible local resource for other species, releases or namespaces.")
        ),
        conditionalPanel("['custom','zip'].includes(input.resource_mode)", ns = ns,
          uiOutput(ns("resource_uploads")),
          btn("save_resource", "Validate and save uploaded resource")),
        textOutput(ns("resource_manager_status")),
        conditionalPanel("input.resource_mode === 'managed'", ns = ns,
          txt("resource_filter", "Filter by species, taxonomy, database, release or namespace"),
          sel("managed_resource", "Cached resource"),
          div(class = "wb-actions", actionButton(ns("scan_resources"), "Refresh catalog"), actionButton(ns("verify_resource"), "Verify integrity"),
          downloadButton(ns("save_offline_resource"), "Save offline ZIP")),
          div(class = "wb-actions wb-remove", ck("confirm_resource_removal", "Confirm removal of the selected cache entry"),
          actionButton(ns("remove_resource"), "Remove from cache")),
          div(class = "wb-inventory", style = "grid-column: 1 / -1;",
            tags$button(type = "button", class = "btn btn-sm btn-outline-primary wb-expand", "Expand inventory"),
            DT::DTOutput(ns("resource_inventory"))))
      ),
      tags$details(tags$summary("Database access & help"),
        p(tags$a("GO release archive", href = "https://release.geneontology.org/", target = "_blank", rel = "noopener noreferrer"), " · ",
          tags$a("Reactome downloads", href = "https://reactome.org/download-data", target = "_blank", rel = "noopener noreferrer"), " · ",
          tags$a("KEGG access and licensing", href = "https://www.kegg.jp/kegg/legal.html", target = "_blank", rel = "noopener noreferrer")),
        p("Obtain files under the database terms that apply to your use. KEGG is supported through local import of user-supplied annotations. Prepare a positive TERM2GENE table or GMT, optional TERM2NAME, and a mapping to the same taxonomy and namespace. Record the source, release, license and exact file SHA-256 values in the manifest."),
        sel("resource_template_file", "Blank templates and synthetic examples", names(ora_resource_templates())),
        downloadButton(ns("resource_table_template"), "Save selected template")
      ),
      tags$details(open = "open", tags$summary("2. Protein ID Mapping"),
        txt("study_taxonomy", "Study species NCBI Taxonomy ID (if known)"),
        textOutput(ns("mapping_taxonomy_status")),
        textOutput(ns("study_map_hint")),
        helpText("Species ID checks taxonomy only. For UniProt resources, gene symbols and entry names (e.g. P53_HUMAN) need corresponding accessions."),
        tags$details(tags$summary("Upload or replace protein mapping"),
          p("CSV/TSV with AnalysisID, Accession and optional TaxonomyID. Upload replaces all automatic keys."),
          uiOutput(ns("study_upload")),
          actionButton(ns("clear_idmap"), "Clear protein mapping", class = "btn-outline-secondary btn-sm"))
      ),
      tags$details(open = "open", tags$summary("3. Protein Selection & Background"),
        conditionalPanel("output.multiple_conditions", ns = ns, sel("ocondition", "Condition")),
        sel("osource", "Query source", c(Patterns = "pattern", Clusters = "cluster",
            "Dynamic proteins" = "dynamic", "Custom AnalysisIDs" = "custom")),
        conditionalPanel("input.osource === 'pattern'", ns = ns, ck("opass", "Require SelectionPass from Patterns", TRUE)),
        uiOutput(ns("fc_ora_controls")),
        conditionalPanel("['pattern','cluster'].includes(input.osource)", ns = ns,
          sel("olabels", "Sets to enrich", multiple = TRUE),
          conditionalPanel("input.olabels && input.olabels.length > 1", ns = ns,
            sel("union", "Analysis mode", c("Analyze each set separately" = "separate", "Combine into one query" = "union")))),
        conditionalPanel("input.osource === 'custom'", ns = ns, area("oids", "Custom query AnalysisIDs, one per line")),
        sel("bg", "Background", c("All eligible proteins" = "eligible", "All selected temporal" = "selected",
          "All assigned cluster members" = "assigned", "Custom background AnalysisIDs" = "custom")),
        conditionalPanel("input.osource === 'dynamic' || (input.osource === 'custom' && input.bg === 'selected')", ns = ns,
          num("oq", "Dynamic overall FDR", .05, min = 0, max = 1),
          num("oa", "Dynamic minimum amplitude", log2(1.5), min = 0),
          conditionalPanel("input.scale === 'rawp'", ns = ns, ck("oconfirm", "Confirm log2(x+1) amplitude scale"))),
        conditionalPanel("input.bg === 'custom'", ns = ns, area("bids", "Custom background AnalysisIDs, one per line")),
        textOutput(ns("set_summary"))
      ),
      tags$details(open = "open", tags$summary("4. Enrichment Settings"),
        num("minsize", "Minimum term size", 5, min = 1, step = 1), num("maxsize", "Maximum term size", 500, min = 1, step = 1),
        num("ofdr", "Term FDR threshold", .05, min = 0, max = 1),
        p("One-sided hypergeometric test. BH correction includes zero hits within each query."),
        actionButton(ns("ora_preview"), "Preview mapping & background", class = "tc-run-button"), btn("ora", "Run Enrichment")
      ),
      conditionalPanel("output.ora_ready", ns = ns,
        tags$details(open = "open", tags$summary("5. Results & Visualization"),
          conditionalPanel("output.many_queries", ns = ns, sel("query", "Display query")),
          sel("oview", "Results table"),
          conditionalPanel("['id_audit','background','mapping_links'].includes(input.oview)", ns = ns,
            sel("map_status", "Mapping status", "All")),
          sel("term_filter", "Display terms", c("All tested terms" = "all", "Terms with hits" = "hits", "Significant terms only" = "significant")),
          sel("bars", "Plot type", c("Dot plot" = "Dot", "Bar plot" = "Bar")),
          num("top", "Top terms", 15, min = 1, max = 40, step = 1),
          conditionalPanel("output.has_hits", ns = ns, sel("term", "Term details")),
          helpText("Full results exports a dot plot and a bar plot for every query. Other PDFs use the displayed query. All plots retain the current term filters and Top terms setting. Current selection saves filtered statistics and the chosen term’s hits. Other CSV exports ignore display filters.")))
    ), tagList(
      div(class = "tc-info-box", textOutput(ns("resource")),
        tags$details(style = "overflow-wrap:anywhere;", tags$summary("Resource details"), textOutput(ns("resource_details")),
          downloadButton(ns("ora_template"), "Resource manifest template"))),
      uiOutput(ns("ora_overview")),
      tags$details(class = "tc-info-box", tags$summary("Enrichment Guide"),
        p("ORA tests whether a term is more frequent in a query than in its background. Each query must be a subset of the background. SelectionPass applies the original pattern filters. FCM threshold sets can overlap. Membership is not a statistical weight."),
        p("Only unambiguously mapped, annotated entities count, once per set. Check mapping losses and the reference population. Term size K counts entities in the actual background N. For query size n and hits k, expected hits = n × K/N and fold enrichment = (k/n)/(K/N)."),
        p("BH includes every eligible term per query, including zero hits. Plots show hits ranked by FDR, P value and ID. Color shows −log10(FDR), dot size shows hits. Enrichment cannot establish pathway activation. No significant terms does not exclude biological change.")),
      conditionalPanel("output.preview_only", ns = ns, div(class = "tc-table-wrap", DT::DTOutput(ns("denominator"))))
    ), below_plot = conditionalPanel("output.has_hits && input.oview !== 'term_hits'", ns = ns,
      tags$details(tags$summary("Selected term hits"), div(class = "tc-table-wrap", DT::DTOutput(ns("hits"))))))
  ),
  # 五页共享同一份设置，切换时仅移动现有控件，保留 Shiny 绑定。
  div(class = "wb-shared-settings",
    tags$details(id = ns("settings"), class = "wb-export",
      tags$summary(tags$span(class = "wb-design-label", "Export settings"), tags$span(class = "wb-plot-label", "Plot & export")),
      sel("scope", "Export scope", c("Full results" = "full", "Summary results" = "summary", "Current selection" = "selection", "Custom export" = "custom")),
      conditionalPanel("input.page === 'design'", ns = ns,
        p("Study Design exports CSV tables. Choose Custom export to select individual tables.")),
      conditionalPanel("input.page !== 'design'", ns = ns,
        div(class = "wb-dimensions",
          num("width", "PDF width (in)", 9, min = 3, max = 30),
          num("height", "PDF height (in)", 6, min = 3, max = 30))),
      conditionalPanel("input.scope == 'custom'", ns = ns,
        checkboxGroupInput(ns("custom_tables"), "Custom export tables", choices = character()),
        conditionalPanel("input.page !== 'design'", ns = ns,
          ck("custom_plots", "Include PDF figures in custom export", TRUE)))),
    conditionalPanel("input.page !== 'design'", ns = ns,
      tags$details(class = "wb-advanced", tags$summary("Advanced task settings"),
        num("worker_timeout", "Worker timeout (s)", 300, min = 15, max = 3600, step = 15)))),
  div(class = "wb-bar",
    actionButton(ns("cancel_worker"), "Cancel running task", class = "tc-cancel-button btn-outline-danger", disabled = "disabled"),
    actionButton(ns("export"), "Export current tab", class = "tc-run-button btn-primary")),
  div(class = "wb-state", uiOutput(ns("worker_progress_ui")), textOutput(ns("export_status")))
  ))
}

timecourse_server <- function(id, dataset, dataset_token, input_provenance, export_root) {
  shiny::moduleServer(id, function(input, output, session) {
    records <- reactiveValues(statistics = NULL, patterns = NULL, clustering = NULL, enrichment = NULL)
    messages <- reactiveValues()
    cluster_failure <- reactiveVal(NULL)
    export_location <- reactiveVal(NULL)
    preview <- reactiveVal(NULL)
    busy <- reactiveVal(FALSE)
    session_token <- paste0("sess_", basename(tempfile("")))
    active_worker <- reactiveVal(NULL)
    worker_state <- reactiveValues(running = FALSE, pct = 0, task = "", stage = "", message = "Idle",
                                   elapsed = 0, pid = NA_integer_, status = "idle")
    is_mock_session <- inherits(session, "MockShinySession") ||
      (inherits(session, "session_proxy") && inherits(tryCatch(get("self", envir = environment(session$makeScope)), error = function(e) NULL), "MockShinySession"))
    use_async_workers <- function() !is_mock_session || isTRUE(getOption("proteopostz.tc_async_mock", FALSE))
    set_worker_ui_busy <- function(is_busy) {
      if (!is_mock_session) try(session$sendCustomMessage("tc-worker-busy", list(busy = isTRUE(is_busy))), silent = TRUE)
    }
    session$onSessionEnded(function() {
      try(tc_worker_cleanup_session(session_token), silent = TRUE)
    })
    nullable <- function(x) if (length(x) && nzchar(trimws(x))) trimws(x) else NULL
    report_issue <- function(name, msg) {
      if (!nzchar(trimws(msg))) msg <- "Check the required inputs for this step and try again."
      messages[[name]] <- msg
      if (!is_mock_session) showNotification(msg, type = "warning", duration = 8, id = session$ns("stage_warning"))
      invisible(NULL)
    }
    attempt <- function(name, work) {
      if (name == "enrichment" && blocked(name)) return(invisible(NULL))
      if (busy() || isTRUE(worker_state$running)) {
        if (!is_mock_session) showNotification("A task is already running. Cancel it or wait for completion.", type = "warning")
        return(invisible(NULL))
      }
      busy(TRUE)
      on.exit(busy(FALSE), add = TRUE)
      tryCatch({
        work()
        messages[[name]] <- "Ready"
      }, error = function(e) report_issue(name, conditionMessage(e)))
    }
    launch_worker_task <- function(name, payload, on_commit, check_stale_fn) {
      if (isTRUE(worker_state$running) || busy()) {
        if (!is_mock_session) showNotification("A background worker is already running. Cancel it first.", type = "warning")
        return(invisible(NULL))
      }
      timeout_sec <- suppressWarnings(as.numeric(input$worker_timeout %||% 300))
      if (!is.finite(timeout_sec) || timeout_sec < 15 || timeout_sec > 3600) timeout_sec <- 300
      h <- tc_worker_submit(name, payload, session_token = session_token, dataset_token = dataset_token(), timeout_sec = timeout_sec)
      h$on_commit <- on_commit
      h$check_stale_fn <- check_stale_fn
      active_worker(h)
      worker_state$running <- TRUE
      worker_state$pct <- 1
      worker_state$task <- name
      worker_state$stage <- "queued"
      worker_state$message <- sprintf("Background %s worker started (PID %s)...", name, as.character(h$pid))
      worker_state$elapsed <- 0
      worker_state$pid <- h$pid
      worker_state$status <- "running"
      messages[[name]] <- sprintf("Running in isolated worker (PID %s)...", as.character(h$pid))
      set_worker_ui_busy(TRUE)
      invisible(h)
    }
    observe({
      req(isTRUE(worker_state$running))
      invalidateLater(150L, session)
      h <- isolate(active_worker())
      if (is.null(h)) {
        worker_state$running <- FALSE
        set_worker_ui_busy(FALSE)
        return()
      }
      poll <- tc_worker_poll(h, h$check_stale_fn)
      if (identical(poll$status, "running")) {
        worker_state$pct <- poll$pct
        worker_state$stage <- poll$stage
        worker_state$message <- poll$message
        worker_state$elapsed <- poll$elapsed
        worker_state$pid <- poll$pid
        return()
      }
      worker_state$running <- FALSE
      worker_state$stage <- poll$status
      worker_state$elapsed <- poll$elapsed %||% 0
      active_worker(NULL)
      set_worker_ui_busy(FALSE)
      if (identical(poll$status, "done")) {
        stale <- h$task != "export" && tryCatch(!isTRUE(h$check_stale_fn()), error = function(e) TRUE)
        if (stale) {
          worker_state$pct <- 0
          worker_state$status <- "stale_discarded"
          worker_state$message <- sprintf("Stale %s worker output discarded because inputs changed.", h$task)
          messages[[h$task]] <- worker_state$message
          if (!is_mock_session) showNotification(worker_state$message, type = "warning", duration = 6)
        } else {
          tryCatch({
            h$on_commit(poll$value)
            worker_state$pct <- 100
            worker_state$status <- "done"
            worker_state$message <- sprintf("Completed %s in %.2fs.", h$task, poll$elapsed %||% 0)
            messages[[h$task]] <- "Ready"
          }, error = function(e) {
            worker_state$status <- "error"
            worker_state$message <- conditionMessage(e)
            messages[[h$task]] <- conditionMessage(e)
          })
        }
      } else {
        worker_state$pct <- 0
        worker_state$status <- poll$status
        worker_state$message <- poll$message %||% sprintf("Task %s stopped (%s).", h$task, poll$status)
        messages[[h$task]] <- worker_state$message
      }
    })
    observeEvent(input$cancel_worker, {
      h <- active_worker()
      if (is.null(h) || !isTRUE(worker_state$running)) return()
      tc_worker_cancel(h)
      active_worker(NULL)
      worker_state$running <- FALSE
      worker_state$pct <- 0
      worker_state$status <- "cancelled"
      worker_state$message <- sprintf("Cancelled %s worker (PID %s).", h$task, as.character(h$pid))
      messages[[h$task]] <- "Cancelled by user."
      set_worker_ui_busy(FALSE)
    }, ignoreInit = TRUE)
    output$worker_progress_ui <- renderUI({
      st <- worker_state$status
      if (identical(st, "idle") && !isTRUE(worker_state$running)) return(NULL)
      pct <- max(0, min(100, round(worker_state$pct %||% 0)))
      div(class = "tc-progress-panel",
        div(tags$strong(toupper(worker_state$task)), " | ", worker_state$message,
            if (is.finite(worker_state$elapsed) && worker_state$elapsed > 0) sprintf(" (%.1fs)", worker_state$elapsed)),
        if (isTRUE(worker_state$running)) div(class = "tc-progress-track",
          div(class = "tc-progress-fill", style = sprintf("width:%d%%;", pct)))
      )
    })
    # 草稿留在浏览器。矩阵切换时更换上传控件，拒绝迟到的旧提交。
    applied <- reactiveVal(NULL)
    draft <- reactiveVal(NULL)
    imported <- reactiveVal(NULL)
    metadata_epoch <- reactiveVal(0L)
    metadata_upload_id <- function() paste0("metadata_", metadata_epoch())
    output$upload_metadata <- renderUI(fileInput(session$ns(metadata_upload_id()), NULL, accept = c(".csv", ".tsv")))
    outputOptions(output, "upload_metadata", suspendWhenHidden = FALSE)
    send_editor <- function(...) session$sendCustomMessage("tcMetadata", list(id = session$ns("editor"), ...))
    draft_pending <- reactiveVal(FALSE)
    set_draft <- function(x, source = NULL, map = NULL) {
      x[] <- lapply(x, function(v) { v <- as.character(v); v[is.na(v)] <- ""; v })
      draft_pending(!is.null(applied()))
      draft(list(data = x, source = source, map = map))
      send_editor(epoch = metadata_epoch(), columns = names(x), rows = unname(lapply(x, as.list)))
    }
    observeEvent(list(dataset_token(), dataset()), {
      metadata_epoch(metadata_epoch() + 1L)
      applied(NULL)
      imported(NULL)
      draft(NULL)
      if (is.null(dataset())) send_editor(reset = TRUE)
      else set_draft(timecourse_metadata_template(dataset()))
    }, priority = 110)
    # 仅按精确键重排预览，未编辑的文件保留原始行号、列映射及指纹。
    preview_import <- function(src, map = NULL) {
      x <- src$data
      cols <- setNames(timecourse_metadata_fields, timecourse_metadata_fields)
      if (length(map)) cols[names(map)] <- map
      used <- cols[cols %in% names(x)]
      if (any(timecourse_blank(names(x))) || anyDuplicated(names(x)) || anyDuplicated(used) || !all(map %in% names(x)))
        stop("Use distinct metadata columns and check the mapping.", call. = FALSE)
      y <- timecourse_metadata_template(req(dataset()))
      ids <- x[[cols[["SampleID"]]]]
      if (anyDuplicated(ids) || length(ids) != nrow(y) || !setequal(ids, y$SampleID))
        stop("SampleID must match every matrix sample exactly once. Check column mapping.", call. = FALSE)
      y[names(used)] <- x[match(y$SampleID, ids), unname(used), drop = FALSE]
      set_draft(y, src, if (length(map)) map else NULL)
    }
    import_error <- function(e) showNotification(paste("Import failed. Draft unchanged.", conditionMessage(e)),
      type = "error", duration = 10)
    observeEvent(input[[metadata_upload_id()]], {
      req(dataset())
      f <- input[[metadata_upload_id()]]
      imported(NULL)
      tryCatch({
        src <- list(data = ora_read_table(f$datapath, f$name), file = f)
        imported(src)
        preview_import(src)
      }, error = import_error)
    })
    observeEvent(input$remap, {
      map <- vapply(timecourse_metadata_fields, function(f) input[[paste0("map_", f)]] %||% "", "")
      tryCatch(preview_import(req(imported()), map[nzchar(map)]), error = import_error)
    })
    observeEvent(input$axis, {
      updateTextInput(session, "baseline", label = if (input$axis == "stage") "Baseline stage" else "Baseline time")
    })
    observeEvent(input$commit_metadata, {
      msg <- input$commit_metadata
      d <- req(draft())
      req(identical(as.integer(msg$epoch), metadata_epoch()))
      x <- d$data
      req(identical(names(msg$values), names(x)), all(lengths(msg$values) == nrow(x)))
      x[] <- lapply(msg$values, function(v) as.character(unlist(v, use.names = FALSE)))
      req(identical(x$SampleID, d$data$SampleID))
      if (!is.null(d$source) && identical(x, d$data)) {
        f <- d$source$file
        result <- list(data = d$source$data, map = d$map,
          provenance = list(Name = basename(f$name), SHA256 = ora_sha256(f$datapath)))
      } else {
        # 使用与导入相同的文本解析器，指纹对应实际提交的 CSV。
        path <- tempfile(fileext = ".csv")
        on.exit(unlink(path), add = TRUE)
        lines <- capture.output(utils::write.csv(x, row.names = FALSE))
        writeBin(charToRaw(enc2utf8(paste0("\ufeff", paste(lines, collapse = "\r\n"), "\r\n"))), path)
        result <- list(data = ora_read_table(path), map = NULL,
          provenance = list(Name = "study-metadata.csv", SHA256 = ora_sha256(path)))
      }
      draft_pending(FALSE)
      applied(result)
      send_editor(ack = msg$revision)
    })
    metadata <- reactive(req(applied())$data)
    output$template <- downloadHandler("timecourse-metadata.csv", function(path)
      utils::write.csv(timecourse_metadata_template(req(dataset())), path, row.names = FALSE, na = "", fileEncoding = "UTF-8"))
    output$ora_template <- downloadHandler("ora-resource.json", function(path) {
      jsonlite::write_json(list(SchemaVersion = "1.0", ResourceID = "example", Database = "Example", Release = "1",
        Species = "Homo sapiens", TaxonomyID = "9606", Namespace = "Entrez Gene", Source = "Source or URL",
        AcquiredOn = "YYYY-MM-DD", EvidencePolicy = "Describe positive annotations", HierarchyPolicy = "Describe supplied associations",
        License = "License", Citation = "Citation", AssociationSemantics = "positive_as_supplied",
        SHA256 = list(associations = "64 hexadecimal characters", mapping = "64 hexadecimal characters")), path,
        auto_unbox = TRUE, pretty = TRUE)
    })
    output$resource_table_template <- downloadHandler(function() input$resource_template_file, function(path) {
      writeBin(charToRaw(ora_resource_templates()[[input$resource_template_file]]), path)
    })
    output$mapping <- renderUI({
      fields <- names(req(imported())$data)
      tags$details(tags$summary("Metadata column mapping"),
        actionButton(session$ns("remap"), "Reload mapped file"), lapply(timecourse_metadata_fields, function(f)
        selectInput(session$ns(paste0("map_", f)), f, c("Automatic" = "", fields))))
    })
    design_spec <- reactive({
      list(axis = input$axis, design = input$design,
        reference_condition = nullable(input$reference), single_condition = nullable(input$single),
        baseline = nullable(input$baseline), upstream_normalization = input$norm,
        column_map = applied()$map,
        adjust_batch = isTRUE(input$batch), aggregate_technical = isTRUE(input$aggregate), technical_confirmed = isTRUE(input$aggregate) && isTRUE(input$technical))
    })
    study <- reactive(validate_timecourse_design(req(dataset()), metadata(), design_spec()))
    review_tables <- reactive(tc_export_tables(study(), "design"))
    observeEvent(review_tables(), {
      tables <- review_tables()
      ids <- names(tables)
      selected <- if (nrow(tables$issues) || !"cells" %in% ids) "issues" else "cells"
      updateSelectInput(session, "design_view", choices = setNames(ids, tc_design_labels[ids]), selected = selected)
    })
    output$review_title <- renderText({
      req(applied())
      paste("Applied design ·", tc_design_labels[[req(input$design_view)]])
    })
    output$review_hint <- renderText({
      req(applied())
      switch(req(input$design_view),
        issues = "Check errors and warnings before analysis.",
        cells = "Counts by condition and time or stage, before protein-specific missing values.",
        axis = "Match AxisID to time or stage and check the baseline.",
        aligned_metadata = "Check the submitted rows against matrix column order.",
        sample_to_observation = "Check sample inclusion and technical run assignments.",
        observations = "One row per biological observation after grouping technical runs.",
        subject_support = "Check visit counts and observed time points or stages for each subject.",
        targets = "Check which tests the design supports. Protein-level results come later.")
    })
    scale <- reactive(switch(input$scale %||% "", logged = list(input_scale = "log2"),
        raw = list(input_scale = "raw"), rawp = list(input_scale = "raw", transform = "log2p1"), list()))
    stat_key <- reactive(list(dataset_token(), applied()$provenance$SHA256, design_spec(), scale(), input$fraction, input$alpha, input$ci))
    current <- function(name, key) {
      rec <- records[[name]]
      if (!is.null(rec) && identical(rec$key, key())) rec
    }
    fit <- reactive(current("statistics", stat_key))
    p_spec <- reactive(list(A = input$pa, tau = input$ptau, fdr_threshold = input$pq,
      profile = input$prep, selected_patterns = input$pselect %||% character(), confirm_log2p1 = isTRUE(input$pconfirm)))
    output$multiple_conditions <- reactive(length(unique(fit()$run$cells$Condition)) > 1L)
    outputOptions(output, "multiple_conditions", suspendWhenHidden = FALSE)
    p_key <- reactive(list(fit()$run$AnalysisRunID, p_spec()))
    pat <- reactive(current("patterns", p_key)$run)
    c_spec <- reactive({
      spec <- list(condition = input$ccondition, method = input$method, algorithm = input$algorithm,
      k = input$k, nstart = input$starts, iter.max = input$iterations, seed = input$seed, selection = input$cselect,
      fdr_threshold = input$cq, minimum_amplitude = input$ca, confirm_log2p1 = isTRUE(input$cconfirm),
      pattern_labels = input$clabels %||% character(), pattern_require_thresholds = isTRUE(input$cthresholds),
      pattern_require_selection_pass = isTRUE(input$cpass), analysis_ids = tc_ids(input$cids),
      candidate_k = as.integer(input$ks), silhouette = isTRUE(input$silhouette))
      if (identical(spec$method, "fcm")) {
        spec$algorithm <- "Hartigan-Wong"
        spec$nstart <- input$fcm_starts
        spec$iter.max <- input$fcm_iterations
        spec$silhouette <- FALSE
        spec <- c(spec, list(m_mode = input$m_mode, m = if (identical(input$m_mode, "manual")) input$fuzzifier,
          core_threshold = input$core_threshold))
      }
      spec
    })
    c_key <- reactive(list(fit()$run$AnalysisRunID, c_spec(), if (identical(input$cselect, "patterns")) pat()$PatternRunID))
    clu <- reactive(current("clustering", c_key)$run)
    failed <- reactive({
      x <- cluster_failure()
      if (!is.null(x) && identical(x$key, c_key())) x$run
    })
    roles <- c(associations = "assoc", names = "names", mapping = "map")
    # 切换来源时更换上传控件身份，迟到的上传事件不能进入新来源。
    upload_epoch <- reactiveVal(0L)
    observeEvent(input$resource_mode, {
      upload_epoch(upload_epoch() + 1L)
      messages$resource_import <- messages$resource_download <- messages$resources <- NULL
      updateCheckboxInput(session, "confirm_resource_removal", value = FALSE)
    }, priority = 100)
    upload_id <- function(key) paste0(key, "_", upload_epoch())
    upload <- function(key) input[[upload_id(key)]]
    output$resource_uploads <- renderUI({
      file <- function(key, label, accept) fileInput(session$ns(upload_id(key)), label, accept = accept)
      switch(input$resource_mode %||% "",
        zip = file("bundle_zip", "Versioned resource bundle (.zip, required)", ".zip"),
        custom = tagList(
          file("manifest", "Resource manifest (.json, required)", ".json"),
          file("assoc", "TERM2GENE or GMT (required)", c(".csv", ".tsv", ".gmt")),
          file("names", "TERM2NAME (only if listed in manifest)", c(".csv", ".tsv")),
          file("map", "Resource mapping (required)", c(".csv", ".tsv")),
          p("Resource mapping links Accession → EntityID. Include TaxonomyID and Namespace matching the manifest.")))
    })
    local_files <- function() {
      files <- Filter(Negate(is.null), lapply(roles, upload))
      if (is.null(upload("manifest")) || !all(c("associations", "mapping") %in% names(files)))
        ora_stop("Provide a resource manifest, TERM2GENE or GMT, and resource mapping.")
      list(manifest_path = upload("manifest")$datapath, paths = vapply(files, "[[", "", "datapath"), filenames = vapply(files, "[[", "", "name"))
    }
    root <- ora_cache_root()
    inventory <- reactiveVal(ora_cache_inventory(root))
    filtered_inventory <- reactive({
      rows <- inventory()
      term <- trimws(input$resource_filter %||% "")
      if (nzchar(term)) rows <- rows[grepl(tolower(term), tolower(do.call(paste, rows)), fixed = TRUE), , drop = FALSE]
      rows
    })
    update_resources <- function(selected = isolate(input$managed_resource)) {
      rows <- filtered_inventory()
      labels <- if (nrow(rows)) paste(rows$ResourceID, rows$Species, rows$Release, substr(rows$SHA256, 1L, 12L), sep = " · ") else character()
      choices <- c("Select a cached resource" = "", setNames(rows$SHA256, labels))
      if (length(selected) == 1L && nzchar(selected) && !selected %in% choices)
        choices <- c(choices, setNames(selected, "Current resource (outside filter or removed)"))
      updateSelectInput(session, "managed_resource", choices = choices, selected = selected %||% "")
    }
    observe(update_resources())
    observeEvent(input$scan_resources, inventory(ora_cache_inventory(root)))
    output$resource_inventory <- DT::renderDT(filtered_inventory(), rownames = FALSE,
      options = list(pageLength = 4, lengthMenu = c(4, 10, 25), searching = FALSE, scrollX = TRUE))
    output$resource_manager_status <- renderText(paste(Filter(Negate(is.null),
      list(messages$resource_import, messages$resource_download, messages$resources)), collapse = " · "))
    cache_ready <- function(key) {
      inventory(ora_cache_inventory(root))
      session$onFlushed(function() isolate(update_resources(key)), once = TRUE)
      updateSelectInput(session, "resource_mode", selected = "managed")
    }
    observeEvent(input$download_annotation, {
      if (!identical(input$resource_mode, "download")) return()
      key <- input$download_resource
      if (is.null(key) || !key %in% names(ora_download_catalog())) {
        messages$resource_download <- "Select an official resource release."
        return()
      }
      aspect <- input$go_aspect %||% "BP"
      tryCatch(launch_worker_task("resource_download", list(root = root, key = key, aspect = aspect), cache_ready,
        function() identical(input$resource_mode, "download") && identical(input$download_resource, key) && identical(input$go_aspect %||% "BP", aspect)),
        error = function(e) messages$resource_download <- conditionMessage(e))
    }, ignoreInit = TRUE)
    import_spec <- reactive({
      mode <- input$resource_mode
      if (identical(mode, "custom")) return(local_files())
      if (!identical(mode, "zip")) ora_stop("Choose a file upload source first.")
      f <- upload("bundle_zip")
      if (is.null(f) || tolower(tools::file_ext(f$name)) != "zip") ora_stop("Select a versioned .zip bundle.")
      list(zip_path = f$datapath)
    })
    observeEvent(input$save_resource, {
      tryCatch({
        files <- import_spec()
        launch_worker_task("resource_import", list(root = root, files = files), cache_ready,
          function() identical(import_spec(), files))
      }, error = function(e) messages$resource_import <- conditionMessage(e))
    }, ignoreInit = TRUE)
    observeEvent(input$verify_resource, attempt("resources", function() ora_cache_read(root, input$managed_resource)))
    observeEvent(input$managed_resource, updateCheckboxInput(session, "confirm_resource_removal", value = FALSE))
    observeEvent(input$remove_resource, attempt("resources", function() {
      if (!identical(input$resource_mode, "managed")) ora_stop("Choose Managed local resource first.")
      if (!isTRUE(input$confirm_resource_removal)) ora_stop("Confirm removal for the selected resource first.")
      ora_cache_remove(root, input$managed_resource)
      updateCheckboxInput(session, "confirm_resource_removal", value = FALSE)
      inventory(ora_cache_inventory(root))
    }))
    output$save_offline_resource <- downloadHandler(function() {
      paste0("ora-", substr(input$managed_resource, 1L, 12L), ".zip")
    }, function(path) {
      ora_cache_read(root, input$managed_resource)
      bundle <- ora_cache_path(root, input$managed_resource)
      archiver <- if (.Platform$OS.type == "windows") file.path(Sys.getenv("SystemRoot"), "System32", "tar.exe") else Sys.which("zip")
      if (!nzchar(archiver) || !file.exists(archiver)) ora_stop("Archive utility is unavailable. Copy the verified resource directory from the cache for offline reuse.")
      archive <- paste0(path, ".zip")
      on.exit(unlink(archive), add = TRUE)
      files <- list.files(bundle, pattern = "^[A-Za-z0-9_.-]+$")
      args <- if (.Platform$OS.type == "windows") c("-a", "-cf", archive, files) else c("-q", archive, files)
      processx::run(archiver, args, wd = bundle, timeout = 30)
      if (!identical(read_ora_bundle_zip(archive)$manifest$ManifestSHA256, input$managed_resource) || !file.rename(archive, path))
        ora_stop("Could not save a verified offline archive.")
    })
    bundle_catalog <- reactiveVal(ora_discover_local_bundles())
    observeEvent(bundle_catalog(), {
      b <- bundle_catalog()
      ch <- if (nrow(b)) c("— Select an offline bundle —" = "", stats::setNames(b$Path, b$Label)) else c("No offline bundles scanned" = "")
      updateSelectInput(session, "bundle_choice", choices = ch, selected = "")
    })
    observeEvent(input$refresh_bundles, {
      dirs <- c(ora_default_bundle_dirs(), nullable(input$bundle_dir))
      dirs <- unique(dirs[!is.na(dirs) & nzchar(dirs)])
      b <- ora_discover_local_bundles(dirs)
      bundle_catalog(b)
    }, ignoreInit = TRUE)
    resource <- reactive({
      mode <- input$resource_mode
      if (identical(mode, "managed")) {
        inventory()
        if (!nzchar(input$managed_resource %||% "")) ora_stop("Select a cached resource.")
        return(ora_cache_read(root, input$managed_resource))
      }
      if (identical(mode, "local")) {
        path <- input$bundle_choice
        if (!length(path) || !nzchar(path) || !path %in% bundle_catalog()$Path) ora_stop("Select a discovered offline bundle.")
        return(ora_load_bundle_path(path))
      }
      if (identical(mode, "download")) ora_stop("Download a release or choose a cached resource.")
      files <- import_spec()
      if (identical(mode, "zip")) read_ora_bundle_zip(files$zip_path) else do.call(read_ora_resource, files)
    })
    o_spec <- reactive(list(min_size = input$minsize, max_size = input$maxsize, fdr = input$ofdr))
    o_options <- reactive({
      src <- req(input$osource)
      dynamic <- src == "dynamic" || (src == "custom" && identical(input$bg, "selected"))
      list(condition = input$ocondition, source = src,
      labels = if (isTRUE(input$osource %in% c("pattern", "cluster"))) input$olabels %||% character() else character(),
      union = src %in% c("pattern", "cluster") && length(input$olabels) > 1L && identical(input$union, "union"), background = input$bg,
      pattern_pass = src != "pattern" || isTRUE(input$opass), q = if (dynamic) input$oq else .05,
      amplitude = if (dynamic) input$oa else log2(1.5), confirm_log2p1 = dynamic && isTRUE(input$oconfirm),
      custom_query = if (src == "custom") tc_ids(input$oids) else character(),
      custom_background = if (identical(input$bg, "custom")) tc_ids(input$bids) else character(),
      membership_threshold = if (identical(input$osource, "cluster") && !is.null(clu()$membership_matrix) &&
          identical(input$fc_ora_mode, "threshold")) input$fc_ora_threshold %||% NA_real_)
    })
    output$fc_ora_controls <- renderUI({
      if (!identical(input$osource, "cluster") || is.null(clu()$membership_matrix) || !identical(clu()$Condition, input$ocondition)) return(NULL)
      tagList(selectInput(session$ns("fc_ora_mode"), "FCM query membership", c("Maximum-membership assignment" = "maximum",
        "Membership threshold" = "threshold")),
        conditionalPanel(sprintf("input['%s'] === 'threshold'", session$ns("fc_ora_mode")),
          numericInput(session$ns("fc_ora_threshold"), "Membership threshold (>0)", clu()$cluster_specification$core_threshold,
            min = 0, max = 1, step = .05), p("Sets may overlap. ORA counts each mapped entity once within each query.")))
    })
    pattern_source <- reactive(identical(input$osource, "pattern"))
    cluster_source <- reactive(identical(input$osource, "cluster") || identical(input$bg, "assigned"))
    o_key <- reactive(list(fit()$run$AnalysisRunID, o_options(), o_spec(), nullable(input$study_taxonomy),
      input$resource_mode, switch(input$resource_mode %||% "",
        managed = input$managed_resource, local = input$bundle_choice, zip = upload("bundle_zip")$datapath,
        custom = lapply(c(unname(roles), "manifest"), function(key) upload(key)$datapath)),
      study_file()$datapath,
      if (pattern_source()) pat()$PatternRunID, if (cluster_source()) clu()$ClusterRunID))
    enr <- reactive(current("enrichment", o_key)$run)
    require_fit <- function() {
      x <- fit()
      if (is.null(x)) ora_stop("Run the current Statistics analysis first.")
      if (timecourse_uses_within_subject_change(x$run)) ora_stop("Longitudinal inference is disabled in this build.")
      x$run
    }
    study_epoch <- reactiveVal(0L)
    observeEvent(dataset_token(), study_epoch(study_epoch() + 1L), ignoreInit = TRUE, priority = 100)
    observeEvent(input$clear_idmap, study_epoch(study_epoch() + 1L), ignoreInit = TRUE)
    study_id <- function() paste0("idmap_", study_epoch())
    study_file <- reactive(input[[study_id()]])
    output$study_upload <- renderUI(fileInput(session$ns(study_id()), "Protein ID mapping", accept = c(".csv", ".tsv")))
    observeEvent(study_file(), {
      messages$enrichment <- NULL
    }, ignoreNULL = FALSE, ignoreInit = TRUE)
    mapping_override <- reactive({
      f <- study_file()
      if (is.null(f)) return(NULL)
      x <- ora_read_table(f$datapath, f$name)
      ora_columns(x, c("AnalysisID", "Accession"), "Protein ID mapping")
      x
    })
    first_column_keys <- reactive(identical(dataset()$input_source, "standard_matrix") &&
      isTRUE(dataset()$standard_accessions))
    mapping_help <- function() {
      paste("Protein ID mapping required.",
        if (identical(dataset()$input_source, "standard_matrix") && !first_column_keys())
          "If column 1 contains UniProt accessions, enable that option on Input and reload. Otherwise supply a mapping." else "",
        "Open Protein ID Mapping and upload a CSV/TSV with matching AnalysisID and Accession for the background. Then select Preview mapping & background.")
    }
    output$study_map_hint <- renderText(tryCatch({
      meta <- fit()$run$analysis_metadata
      if (is.null(meta)) return("Run Statistics to check study identifiers.")
      manual <- mapping_override()
      map <- if (is.null(manual)) tc_analysis_accessions(meta, first_column_keys()) else manual
      n <- sum(meta$AnalysisID %in% map$AnalysisID)
      if (!n) return(mapping_help())
      prefix <- if (!is.null(manual)) "Uploaded" else if (first_column_keys()) "Automatic (Standard matrix column 1)" else "Automatic"
      paste0(prefix, " mapping: ", n, "/", nrow(meta), " study IDs with keys. ",
        if (is.null(manual)) "Upload only to replace these keys. " else "",
        if (n < nrow(meta)) "Partial coverage. " else "",
        "Preview actual mapping to check resource coverage.")
    }, error = conditionMessage))
    check_mapping_taxonomy <- function(annotation, map) tc_ora_taxonomy(annotation, nullable(input$study_taxonomy), map)
    output$mapping_taxonomy_status <- renderText({
      annotation <- tryCatch(resource(), error = function(e) NULL)
      if (is.null(annotation)) return("")
      tryCatch(check_mapping_taxonomy(annotation, mapping_override())$Message, error = conditionMessage)
    })
    o_input <- function() {
      parent <- require_fit()
      a <- tc_ora_sets(parent, if (pattern_source()) pat(), if (cluster_source()) clu(), o_options())
      f <- study_file()
      override <- mapping_override()
      a$map <- if (is.null(f)) tc_analysis_accessions(parent$analysis_metadata, first_column_keys()) else override
      if (!any(parent$analysis_metadata$AnalysisID %in% a$map$AnalysisID))
        ora_stop(mapping_help())
      a$provenance$AccessionSource <- if (is.null(f)) list(
        Source = if (first_column_keys()) "Standard matrix column 1 (user-declared UniProt accessions)" else "Importer accession fields") else
        list(Source = basename(f$name), SHA256 = ora_sha256(f$datapath))
      a$resource <- if (identical(input$resource_mode, "managed")) ora_cache_read(root, input$managed_resource) else resource()
      a$provenance$Taxonomy <- check_mapping_taxonomy(a$resource, override)
      a
    }
    output$design_status <- renderText({
      if (is.null(dataset())) return("Load a quantitative matrix on the Input page before configuring study metadata.")
      if (draft_pending() || isTRUE(input$metadata_dirty)) return("Unapplied edits. Click Apply metadata to update the design.")
      if (is.null(applied())) return("Edit cells or paste from Excel, then apply metadata to run preflight.")
      d <- tryCatch(study(), error = identity)
      if (inherits(d, "error")) return(conditionMessage(d))
      if (!d$valid) return(if ("missing_time_unit" %in% d$issues$Code)
        "Fill TimeUnit for each included sample, then apply again." else "Correct the validation issues before fitting.")
      if (d$spec$design == "repeated") return(paste(
        nrow(d$subject_support), "Subjects and", nrow(d$observations), "biological observations.",
        sum(d$subject_support$VisitN == 1L), "Subjects have one visit. Longitudinal inference is disabled in this build."))
      if (!d$ready_for_stage2) return("No structurally eligible target.")
      paste(sum(d$sample_to_observation$Include), "included samples and", nrow(d$observations), "biological observations.")
    })
    output$preflight <- renderText({
      d <- study()
      if (d$spec$design == "repeated") return(paste(
        "Subject fixed-effects candidate. Within-Condition change and differences in change require scientific validation.",
        "Absolute differences between Conditions are absorbed by Subject intercepts.",
        "Longitudinal inference is disabled in this build. Only design checks and their export are available."))
      paste("Design:", d$spec$design, "| Cell factor model with optional additive Batch | Batch adjusted:",
        isTRUE(d$spec$batch_adjusted), "| Technical aggregation:", isTRUE(d$spec$aggregate_technical),
        "| Included samples:", sum(d$sample_to_observation$Include), "| Input scale:", input$scale,
        "| Eligible structural targets:", sum(d$targets$Availability == "EligibleForStage2"))
    })
    output$applicability_notes <- renderUI({
      d <- tryCatch(study(), error = function(e) NULL)
      if (is.null(d)) return(NULL)
      if (identical(d$spec$design, "repeated")) {
        return(div(class = "tc-alert-deferred",
          tags$strong("Repeated measures: preflight only. "),
          "Review the Subject and visit information below. Observations from the same subject may be correlated, so the independent-sample model will not be used. ",
          "Longitudinal inference, pattern analysis, clustering, enrichment and export of analysis results are disabled for this design. You can export the Study Design checks."
        ))
      }
      notes <- c(
        "Limma empirical Bayes assumes common variance across proteins and an additive model; strong heteroscedasticity degrades FDR/coverage.",
        "Unequal effective technical run counts and batch-confounded targets are automatically marked Untestable / UnsupportedTarget.",
        "MNAR missingness and small group sizes (n < 3) reduce power."
      )
      min_n <- if (is.data.frame(d$cells) && nrow(d$cells)) min(d$cells$ObservationN, na.rm = TRUE) else NA_integer_
      r <- fit()
      untest_txt <- if (!is.null(r) && is.data.frame(r$run$protein_diagnostics)) {
        pd <- r$run$protein_diagnostics
        n_tot <- nrow(pd)
        n_prior <- length(r$run$moderation$EligibleAnalysisIDs %||% character())
        n_uneq <- sum(pd$UnequalEffectiveRunN %in% TRUE, na.rm = TRUE)
        fr <- as.character(pd$FilterReason %||% character())
        fr <- fr[!is.na(fr) & nzchar(trimws(fr))]
        reasons <- if (length(fr)) sort(table(fr), decreasing = TRUE) else integer()
        rs <- if (length(reasons)) paste(names(reasons), reasons, sep = "=", collapse = "; ") else "none"
        sprintf(" | Empirical Bayes prior eligible: %d/%d proteins (unequal technical runs: %d; filtered reasons: %s).",
                n_prior, n_tot, n_uneq, rs)
      } else ""
      small_n <- if (is.finite(min_n) && min_n < 3L) sprintf(" Warning: minimum cell size n=%d (<3).", min_n) else ""
      div(class = "tc-info-box", paste0(paste(notes, collapse = " "), small_n, untest_txt))
    })
    observeEvent(list(dataset_token(), applied()$provenance$SHA256), {
      h <- active_worker()
      if (!is.null(h) && isTRUE(worker_state$running)) {
        tc_worker_cancel(h)
        active_worker(NULL)
        worker_state$running <- FALSE
        worker_state$pct <- 0
        worker_state$status <- "cancelled"
        worker_state$message <- "Background worker cancelled because upstream inputs changed."
        set_worker_ui_busy(FALSE)
      }
      records$statistics <- records$patterns <- records$clustering <- records$enrichment <- NULL
      messages$statistics <- messages$patterns <- messages$clustering <- messages$enrichment <- messages$export <- NULL
      cluster_failure(NULL)
      export_location(NULL)
      preview(NULL)
    }, ignoreInit = TRUE)
    # 仅检查当前步骤依赖，不自动应用草稿或代跑上游分析。
    prerequisite <- function(page) {
      if (is.null(dataset())) return("Load a quantitative matrix on the Input page first.")
      if (is.null(applied())) return("Go to Study Design and click Apply metadata before running analysis.")
      if (draft_pending() || isTRUE(input$metadata_dirty))
        return("Unapplied changes. Return to Study Design and click Apply metadata again.")
      if (page == "statistics") return(NULL)
      if (is.null(fit())) return("Run the current Statistics analysis first.")
      if ((page == "clustering" && identical(input$cselect, "patterns")) ||
          (page == "enrichment" && pattern_source())) {
        if (is.null(pat())) return("Run Patterns for the current Statistics results first.")
      }
      if (page == "enrichment" && cluster_source() && is.null(clu()))
        return("Run Clustering for the selected query or assigned background first.")
      NULL
    }
    blocked <- function(page) {
      msg <- prerequisite(page)
      if (is.null(msg)) return(FALSE)
      if (!is_mock_session) showNotification(msg, type = "warning", duration = 8, id = session$ns("stage_warning"))
      TRUE
    }
    metadata_provenance <- function() req(applied())$provenance
    observeEvent(input$fit, {
      if (blocked("statistics")) return()
      d <- tryCatch(study(), error = identity)
      if (inherits(d, "error")) { report_issue("statistics", conditionMessage(d)); return() }
      if (!d$valid) { report_issue("statistics", "Correct the design validation issues."); return() }
      if (d$spec$design == "repeated") { report_issue("statistics", "Longitudinal inference is disabled in this build."); return() }
      if (!d$ready_for_stage2) { report_issue("statistics", "No structurally eligible targets."); return() }
      cur_key <- stat_key()
      scale_spec <- c(scale(), list(minimum_observed_fraction = input$fraction))
      run_id <- tc_new_run_id("analysis")
      prov <- c(input_provenance(), list(Metadata = metadata_provenance()))
      obs_prep <- function(r) {
        records$statistics <- list(key = cur_key, run = r, observed = r$observed_quantity, provenance = prov)
        records$patterns <- records$clustering <- records$enrichment <- NULL
        cluster_failure(NULL)
        export_location(NULL)
        preview(NULL)
      }
      if (use_async_workers()) {
        tryCatch(
          launch_worker_task("statistics", list(
            data = dataset(), design = d, scale_spec = scale_spec, run_id = run_id,
            alpha = input$alpha, confidence_level = input$ci, is_longitudinal = FALSE
          ), on_commit = function(res) {
            records$statistics <- list(key = cur_key, run = res$run, observed = res$observed, provenance = prov)
            records$patterns <- records$clustering <- records$enrichment <- NULL
            cluster_failure(NULL)
            export_location(NULL)
            preview(NULL)
          }, check_stale_fn = function() identical(stat_key(), cur_key)),
          error = function(e) report_issue("statistics", conditionMessage(e))
        )
      } else {
        attempt("statistics", function() {
          a <- prepare_timecourse_input(dataset(), d, scale_spec)
          r <- fit_timecourse_limma(a, run_id, alpha = input$alpha, confidence_level = input$ci)
          records$statistics <- list(key = cur_key, run = r, observed = a$quantity, provenance = prov)
          records$patterns <- records$clustering <- records$enrichment <- NULL
          cluster_failure(NULL)
          export_location(NULL)
          preview(NULL)
        })
      }
    }, ignoreInit = TRUE)
    observeEvent(input$patterns, {
      if (blocked("patterns")) return()
      parent <- tryCatch(require_fit(), error = identity)
      if (inherits(parent, "error")) { report_issue("patterns", conditionMessage(parent)); return() }
      cur_key <- p_key()
      spec <- p_spec()
      if (use_async_workers()) {
        tryCatch(
          launch_worker_task("patterns", list(
            result = parent, spec = spec, is_longitudinal = timecourse_uses_within_subject_change(parent)
          ), on_commit = function(run) {
            records$patterns <- list(key = cur_key, run = run)
          }, check_stale_fn = function() identical(p_key(), cur_key) && !is.null(fit())),
          error = function(e) report_issue("patterns", conditionMessage(e))
        )
      } else {
        attempt("patterns", function() {
          run <- classify_temporal_profiles(parent, spec)
          records$patterns <- list(key = cur_key, run = run)
        })
      }
    }, ignoreInit = TRUE)
    observeEvent(input$cluster, {
      if (blocked("clustering")) return()
      key <- c_key()
      commit <- function(run) {
        if (run$status != "Success") {
          if (identical(run$cluster_specification$method, "fcm")) records$clustering <- NULL
          cluster_failure(list(key = key, run = run))
          ora_stop(run$failure, " Eligible: ", run$population_counts$Eligible, ". Selected: ", run$population_counts$Selected,
            ". ", paste(run$diagnostics$warnings, collapse = " "))
        }
        cluster_failure(NULL)
        records$clustering <- list(key = key, run = run)
      }
      if (identical(input$method, "fcm") && use_async_workers()) {
        tryCatch(launch_worker_task("clustering", list(result = require_fit(), spec = c_spec(),
          pattern = if (identical(input$cselect, "patterns")) pat()), on_commit = commit,
          check_stale_fn = function() identical(c_key(), key) && !is.null(fit())),
          error = function(e) report_issue("clustering", conditionMessage(e)))
      } else attempt("clustering", function() {
        if (input$method != "hierarchical" && RNGkind()[2L] == "Box-Muller")
          ora_stop("Use a separate R session or hierarchical clustering with the Box-Muller normal RNG.")
        commit(cluster_temporal_profiles(require_fit(), c_spec(), if (input$cselect == "patterns") pat()))
      })
    }, ignoreInit = TRUE)
    observeEvent(input$ora_preview, attempt("enrichment", function() {
      a <- o_input()
      p <- ora_prepare(a$query_sets, a$universe, a$map, a$resource, o_spec())
      preview(list(key = o_key(), denominator = p$denominator))
    }), ignoreInit = TRUE)
    observeEvent(input$ora, attempt("enrichment", function() {
      a <- o_input()
      run <- run_ora(a$query_sets, a$universe, a$map, a$resource, o_spec())
      preview(list(key = o_key(), denominator = run$denominator))
      if (run$status != "Success") ora_stop(paste(run$families$Query, run$families$Status, collapse = ", "))
      run$source_sets <- a$source_sets
      if (!is.null(a$provenance$criteria$membership_threshold)) run$query_overlap <- a$query_overlap
      run$provenance <- a$provenance
      run$EnrichmentRunID <- tc_new_run_id("ora")
      records$enrichment <- list(key = o_key(), run = run)
    }), ignoreInit = TRUE)

    choose <- function(id, values, multi = FALSE, remote = FALSE) {
      old <- isolate(input[[id]])
      selected <- if (length(old) && all(old %in% values)) old else if (multi) values else head(values, 1L)
      if (remote) updateSelectizeInput(session, id, choices = values, selected = selected, server = TRUE) else
        updateSelectInput(session, id, choices = values, selected = selected)
    }
    # 初次填充默认 ID 时保留 Counts，主动改选蛋白后切换详情。
    detail_id <- reactiveVal(NULL)
    observeEvent(input$pprotein, {
      id <- input$pprotein
      if (!nzchar(id) || !id %in% fit()$run$analysis_metadata$AnalysisID) return()
      if (!is.null(detail_id()) && !identical(id, detail_id()))
        updateSelectInput(session, "pplot", selected = "Protein detail")
      detail_id(id)
    })
    observeEvent(fit()$run$AnalysisRunID, {
      x <- fit()$run
      detail_id(if (length(input$pprotein) && input$pprotein %in% x$analysis_metadata$AnalysisID)
        input$pprotein else head(x$analysis_metadata$AnalysisID, 1L))
      choose("protein", x$analysis_metadata$AnalysisID, remote = TRUE)
      choose("pprotein", x$analysis_metadata$AnalysisID, remote = TRUE)
      choose("contrast", unique(x$contrast_statistics$ContrastID))
      for (key in c("condition", "pcondition", "ccondition", "ocondition"))
        choose(key, unique(x$cells$Condition), multi = key == "pcondition")
    })
    # 预览、当前选择和全量导出共用同一组可用表与列。
    pattern_tables <- reactive(tc_export_tables(req(pat()), "patterns"))
    observeEvent(pattern_tables(), {
      ids <- names(pattern_tables())
      selected <- if (isTRUE(input$pview %in% ids)) input$pview else "classification"
      updateSelectInput(session, "pview", choices = setNames(ids, tc_pattern_table_labels(input$axis)[ids]),
        selected = selected)
    })
    output$pattern_hint <- renderText(switch(req(input$pview),
      classification = "Each protein and condition with shape, amplitude, overall evidence and SelectionPass.",
      counts = "Profile counts by condition, pattern and SelectionPass.",
      profiles = "Fitted values by protein, condition and axis point. This table ignores display filters.",
      selection_summary = "Totals across all profiles. Threshold counts are separate, not cumulative.",
      condition_comparison = "Compare shape and overall evidence for each protein across conditions.",
      interactions = "Overall interaction tests across conditions. This table ignores display filters.",
      selected = "Only passing profiles. See Pattern Classification for full evidence."))
    observe({
      d <- pat()$classification
      counts <- if (!is.null(d)) table(as.character(d$Pattern[d$Condition == input$ccondition & d$Pattern != "NotTestable"]))
      ids <- names(counts)
      updateSelectInput(session, "clabels", choices = if (length(ids)) setNames(ids, sprintf("%s (%d)", ids, counts)) else character(),
        selected = intersect(isolate(input$clabels), ids))
    })
    output$pattern_hint <- renderText(if (is.null(pat())) "Run Patterns with current inputs first." else
      "Counts for this condition precede clustering eligibility and filters.")
    cluster_result <- reactive(clu() %||% failed())
    output$cluster_ready <- reactive(!is.null(cluster_result()))
    outputOptions(output, "cluster_ready", suspendWhenHidden = FALSE)
    output$has_cluster_plots <- reactive(length(tc_cluster_plot_choices(req(cluster_result()))) > 0L)
    outputOptions(output, "has_cluster_plots", suspendWhenHidden = FALSE)
    output$cluster_overview <- renderUI({
      x <- req(clu())
      n <- x$population_counts
      div(class = "tc-info-box", style = "display:flex;flex-wrap:wrap;gap:6px 22px;",
        tags$strong(x$Condition), span("Eligible ", n$Eligible), span("Selected ", n$Selected),
        span("Assigned ", n$Assigned), span("Clusters ", nrow(x$clusters)),
        if (!is.null(x$membership_matrix)) span("Unique core members ", length(unique(x$core_members$AnalysisID))))
    })
    observeEvent(cluster_result(), {
      x <- cluster_result()
      ids <- as.character(x$clusters$ClusterID)
      updateSelectInput(session, "member", choices = c("All clusters" = "all", ids), selected = "all")
      choose("plot_member", ids)
      plots <- tc_cluster_plot_choices(x)
      updateSelectInput(session, "cplot", choices = plots, selected = head(plots, 1L))
      tables <- names(tc_export_tables(x, "clustering"))
      updateSelectInput(session, "cview", choices = setNames(tables, tc_cluster_labels[tables]),
        selected = if ("clusters" %in% tables) "clusters" else "eligibility")
    })
    observeEvent(input$osource, {
      label <- switch(input$osource, pattern = "All proteins passing Pattern selection",
        cluster = "All proteins selected for clustering", "All proteins passing dynamic filters")
      choose("bg", setNames(c("eligible", "selected", "assigned", "custom"),
        c("All eligible proteins", label, "All assigned cluster members", "Custom background AnalysisIDs")))
    })
    observe({
      src <- req(input$osource)
      ids <- labels <- character()
      if (src == "pattern" && !is.null(pat())) {
        d <- pat()$classification
        d <- d[d$Condition %in% input$ocondition, , drop = FALSE]
        ids <- unique(as.character(d$Pattern))
        total <- table(factor(d$Pattern, ids))
        pass <- table(factor(d$Pattern[d$SelectionPass], ids))
        labels <- sprintf("%s (%d passing / %d total)", ids, pass, total)
      } else if (src == "cluster" && !is.null(clu()) && identical(clu()$Condition, input$ocondition)) {
        x <- clu()
        ids <- as.character(x$clusters$ClusterID)
        n <- x$clusters$Size
        if (!is.null(x$membership_matrix) && identical(input$fc_ora_mode, "threshold"))
          n <- colSums(x$membership_matrix[, ids, drop = FALSE] >= req(input$fc_ora_threshold))
        labels <- sprintf("Cluster %s (%d proteins)", ids, n)
      }
      old <- intersect(isolate(input$olabels), ids)
      updateSelectInput(session, "olabels", choices = setNames(ids, labels),
        selected = if (length(old)) old else head(ids, 1L))
    })
    # 只复用原有集合构建函数，预览不执行注释映射或检验。
    output$set_summary <- renderText({
      parent <- req(fit()$run)
      opt <- o_options()
      tryCatch({
        a <- tc_ora_sets(parent, if (pattern_source()) pat(), if (cluster_source()) clu(), opt)
        ids <- unique(unlist(a$query_sets, use.names = FALSE))
        outside <- length(setdiff(ids, a$universe))
        paste(if (opt$source == "cluster") paste(clu()$cluster_specification$method, "·"),
          sprintf("Queries: %d · Unique proteins: %d · Shared: %d · Background proteins: %d.",
            length(a$query_sets), length(ids), nrow(a$query_overlap), length(unique(a$universe))),
          if (opt$source == "custom") sprintf("%d nonblank entries before deduplication.",
            sum(nzchar(trimws(strsplit(input$oids, "\n")[[1]])))),
          if (any(!lengths(a$query_sets))) paste("Empty queries:", paste(names(a$query_sets)[!lengths(a$query_sets)], collapse = ", ")),
          if (opt$source == "custom") sprintf("%d matched unique IDs.", length(ids)),
          if (outside) sprintf("%d outside background. Revise selection.", outside),
          if (any(vapply(a$query_sets, setequal, logical(1), a$universe)))
            "A query equals its background. No enrichment contrast. Consider All eligible proteins.",
          if (!is.null(opt$membership_threshold)) paste("Original core threshold", clu()$cluster_specification$core_threshold,
            if (identical(opt$membership_threshold, clu()$cluster_specification$core_threshold)) "(unchanged)" else "(modified)"))
      }, error = conditionMessage)
    })
    ora_tables <- reactive(tc_export_tables(req(enr()), "enrichment"))
    observeEvent(enr()$EnrichmentRunID, {
      x <- enr()
      f <- x$families
      n <- x$denominator$ActualEntityN[-1L]
      sig <- table(factor(x$term_statistics$Query[x$term_statistics$Significant], f$Query))
      choices <- setNames(f$Query, ifelse(f$Status == "Success",
        sprintf("%s (%d entities, %d significant)", f$Query, n, sig), paste(f$Query, f$Status)))
      choose("query", choices)
      keys <- names(ora_tables())
      updateSelectInput(session, "oview", choices = setNames(keys, tc_ora_labels[keys]), selected = "term_statistics")
      updateSelectInput(session, "map_status", choices = c("All", unique(x$id_audit$MappingStatus)), selected = "All")
    })
    displayed_terms <- reactive({
      x <- req(enr())$term_statistics
      x <- x[x$Query %in% input$query, , drop = FALSE]
      switch(input$term_filter %||% "all", hits = x[x$k > 0, , drop = FALSE],
        significant = x[x$Significant, , drop = FALSE], x)
    })
    term_choices <- reactive({
      x <- displayed_terms()
      x <- x[x$k > 0, , drop = FALSE]
      setNames(x$TermID, sprintf("%s [%s]", x$TermName, x$TermID))
    })
    observe({
      choices <- term_choices()
      updateSelectizeInput(session, "term", choices = choices, server = TRUE,
        selected = if (isTRUE(isolate(input$term) %in% choices)) isolate(input$term) else head(choices, 1L))
    })
    mapped <- reactive({
      p <- preview()
      if (!is.null(p) && identical(p$key, o_key())) p$denominator else enr()$denominator
    })
    output$ora_height <- renderUI({
      rows <- tc_ora_top(req(enr()), input$query, req(input$top), identical(input$term_filter, "significant"))
      lines <- sum(lengths(lapply(tc_ora_labels_wrapped(rows), function(x) strsplit(x, "\n")[[1]])))
      tags$style(sprintf(".wb-page .tc-plot-wrap #%s { min-height: %dpx; }",
        session$ns("enrichment_plot"), max(320L, 135L + lines * 19L)))
    })
    output$ora_ready <- reactive(!is.null(enr()))
    output$many_queries <- reactive(NROW(enr()$families) > 1L)
    output$has_hits <- reactive(!is.null(enr()) && length(term_choices()) > 0L)
    output$preview_only <- reactive(is.null(enr()) && !is.null(mapped()))
    for (id in c("ora_ready", "many_queries", "has_hits", "preview_only"))
      outputOptions(output, id, suspendWhenHidden = FALSE)
    output$ora_overview <- renderUI({
      d <- req(mapped())
      x <- enr()
      f <- x$families
      q <- d$Role == "Query" & d$Set %in% input$query
      t <- x$term_statistics
      if (!is.null(t)) t <- t[t$Query %in% input$query, , drop = FALSE]
      bad <- if (!is.null(f)) f$Status != "Success"
      div(class = "tc-info-box",
        tags$strong(paste(input$ocondition, "· Background", d$ActualEntityN[1],
          if (!is.null(x)) sprintf(" · %d/%d queries completed", sum(!bad), nrow(f)))),
        if (!is.null(x) && any(q)) div(sprintf("%s · %d entities · %d tested · %d with hits · %d significant",
          d$Set[q], d$ActualEntityN[q], nrow(t), sum(t$k > 0), sum(t$Significant))),
        if (isTRUE(any(bad))) div(paste(f$Query[bad], f$Status[bad], collapse = " / ")),
        if (!is.null(x) && nrow(t) && !any(t$Significant)) div("No terms passed the FDR threshold."),
        if (any(d$ActualEntityN[-1] == d$ActualEntityN[1] & d$ActualEntityN[1] > 0))
          div("A mapped query equals the background. There is no enrichment contrast."),
        if (any(d$CoveredProteinN < d$InputProteinN)) div("Some proteins lack usable annotations. Review Protein Mapping Audit after running."),
        if (any(!d$ActualEntityN)) div(paste("No usable entities:", paste(d$Set[!d$ActualEntityN], collapse = ", "))),
        lapply(which(d$Role == "Background" | q | is.null(x)), function(i)
          div(sprintf("%s · %d/%d proteins covered (%s) · %d unique entities", d$Set[i],
            d$CoveredProteinN[i], d$InputProteinN[i], if (d$InputProteinN[i])
              sprintf("%.1f%%", 100 * d$CoveredProteinN[i] / d$InputProteinN[i]) else "n/a", d$ActualEntityN[i]))))
    })
    output$resource_details <- renderText({
      m <- req(tryCatch(resource(), error = function(e) NULL))$manifest
      paste(m$ResourceID, m$Source, m$EvidencePolicy, m$HierarchyPolicy, m$License, m$ManifestSHA256, sep = " · ")
    })
    output$resource <- renderText({
      x <- tryCatch(resource(), error = identity)
      if (inherits(x, "error")) return(conditionMessage(x))
      m <- x$manifest
      paste0(m$Database, " (", m$Release, ") | ", m$Species, " [", m$TaxonomyID, "] | ",
             "Entity IDs: ", m$Namespace, " | Mapping: input keys in Accession → ", m$Namespace,
             " EntityID | ", length(x$terms), " terms; ", length(x$entities), " entities")
    })
    get_run <- function(page) switch(page, design = study(), statistics = fit()$run,
                                     patterns = pat(), clustering = clu(), enrichment = enr())
    pages <- c("statistics", "patterns", "clustering", "enrichment")
    fields <- setNames(c("AnalysisRunID", "PatternRunID", "ClusterRunID", "EnrichmentRunID"), pages)
    view_plot <- function(page, type = NULL, query = input$query) switch(page, statistics = {
      r <- req(fit())
      type <- type %||% input$stat_plot
      if (type == "Protein profile") tc_profile_plot(r$run, input$protein, r$observed, input$centered) else
        tc_stat_plot(r$run, type, if (type == "Contrast volcano") input$contrast else input$condition)
    }, patterns = {
      p <- req(pat())
      type <- type %||% input$pplot
      if (type == "Protein detail") tc_profile_plot(fit()$run, input$pprotein, fit()$observed,
        p$pattern_specification$profile == "baseline_centered") else
        tc_pattern_plot(p, type, input$pshow, input$pcondition)
    }, clustering = {
      x <- req(cluster_result())
      plot_type <- req(type %||% input$cplot)
      req(plot_type %in% tc_cluster_plot_choices(x))
      tc_cluster_plot(x, plot_type, input$plot_member, identical(input$z, "z"))
    },
    enrichment = tc_ora_plot(req(enr()), query, min(40L, max(1L, input$top)),
      if (is.null(type)) identical(input$bars, "Bar") else type == "Bar", identical(input$term_filter, "significant")))
    table_data <- function(page) {
      if (page == "design") {
        view <- review_tables()[[req(input$design_view)]]
        req(!is.null(view))
        if (identical(input$design_view, "issues") && any(view$Code == "missing_time_unit"))
          view$Action[view$Code == "missing_time_unit"] <- "Fill TimeUnit in metadata using one common unit."
        return(view)
      }
      if (page == "statistics") {
        r <- req(fit())$run
        f <- input$stat_view
        if (f %in% c("overall", "interaction")) {
          d <- r$target_definitions
          selected <- if (f == "overall") d$Type == "overall_time" & d$Condition %in% input$condition else
            grepl("interaction", d$Type)
          x <- r$omnibus_statistics
          return(x[x$TestID %in% d$TargetID[selected], , drop = FALSE])
        }
        x <- r[[f]]
        if (f == "contrast_statistics") return(x[x$ContrastID %in% input$contrast, , drop = FALSE])
        if (f == "model_estimated_profiles") return(x[x$AnalysisID %in% input$protein, , drop = FALSE])
        return(x)
      }
      if (page == "patterns") {
        d <- pattern_tables()[[req(input$pview)]]
        if (!is.null(d) && all(c("Condition", "Pattern") %in% names(d)))
          d <- d[d$Condition %in% input$pcondition & d$Pattern %in% input$pshow, , drop = FALSE]
        return(d)
      }
      if (page == "clustering") {
        x <- req(clu() %||% failed())
        f <- req(input$cview)
        d <- tc_export_tables(x, "clustering")[[f]]
        if (f %in% c("membership", "core_members") && !is.null(d) && !identical(input$member, "all"))
          d <- d[as.character(d$ClusterID) %in% input$member, , drop = FALSE]
        return(d)
      }
      key <- req(input$oview)
      if (key %in% c("term_statistics", "significant_terms")) {
        t <- displayed_terms()
        if (key == "significant_terms") t <- t[t$Significant, , drop = FALSE]
        return(t[order(t$FDR, t$PValue, t$TermID, method = "radix"), , drop = FALSE])
      }
      if (key == "term_hits") return(hits())
      if (key == "query_sets") {
        d <- ora_tables()$query_sets
        return(d[d$Set %in% input$query, , drop = FALSE])
      }
      d <- req(ora_tables()[[key]])
      if (key %in% c("id_audit", "background", "mapping_links") && !identical(input$map_status, "All"))
        return(d[d$MappingStatus %in% input$map_status, , drop = FALSE])
      if ("Query" %in% names(d) && key != "families") return(d[d$Query %in% input$query, , drop = FALSE])
      d
    }
    dt <- function(x) {
      validate(need(!is.null(x) && nrow(x) > 0L, "No matching results."))
      DT::datatable(tc_table(x), rownames = FALSE, escape = TRUE, options = list(pageLength = 12L, lengthMenu = c(12, 25, 50, 100), scrollX = TRUE))
    }
    for (page in pages) local({
      key <- page
      output[[paste0(key, "_status")]] <- renderText({
        issue <- prerequisite(key)
        if (!is.null(issue)) return(issue)
        x <- get_run(key)
        last <- records[[key]]
        if (is.null(x) && !is.null(last)) return(paste("STALE. Re-run with the current inputs.", messages[[key]]))
        counts <- x$population_counts
        fcm_status <- if (key == "clustering" && !is.null(x$membership_matrix)) {
          spec <- x$cluster_specification
          starts <- x$diagnostics$initializations
          selected <- starts$k == spec$k
          sprintf("| m %.6g | %d/%d starts converged", spec$m_effective, sum(starts$Converged[selected]), sum(selected))
        }
        paste(messages[[key]] %||% "Run this stage to view results.", x[[fields[[key]]]],
          if (key != "clustering" && !is.null(counts)) paste("Eligible", counts$Eligible, "| Selected", counts$Selected, "| Assigned", counts$Assigned),
          fcm_status)
      })
      outputOptions(output, paste0(key, "_status"), suspendWhenHidden = FALSE)
      output[[paste0(key, "_plot")]] <- renderPlot(tc_draw(view_plot(key)), res = 96L)
    })
    observeEvent(input$plot_dpi, {
      dpi <- suppressWarnings(as.integer(input$plot_dpi %||% 96L))
      if (!is.finite(dpi) || dpi < 72L || dpi > 300L) dpi <- 96L
      for (page in pages) local({
        key <- page
        output[[paste0(key, "_plot")]] <- renderPlot(tc_draw(view_plot(key)), res = dpi)
      })
    }, ignoreInit = TRUE)
    for (page in c("design", pages)) local({
      key <- page
      output[[paste0(key, "_table")]] <- DT::renderDT({
        x <- table_data(key)
        if (key == "design" && identical(input$design_view, "issues") && !nrow(x))
          return(DT::datatable(tc_table(x), rownames = FALSE, options = list(dom = "t", scrollX = TRUE,
            language = list(emptyTable = "No validation issues found."))))
        if (key == "enrichment" && input$oview %in% c("term_statistics", "significant_terms")) {
          validate(need(nrow(x) > 0, "No terms match this query and filter. Check Multiple Testing Summary."))
          # 通过行数据传递条目键，避免分页或排序后把屏幕行号误作原表行号。
          link_term <- DT::JS(sprintf(
            "table.on('click', 'tbody tr', function(){var r=table.row(this).data(); if(r && r[%d]>0) Shiny.setInputValue('%s',r[%d],{priority:'event'});});",
            match("k", names(x)) - 1L, session$ns("clicked_term"), match("TermID", names(x)) - 1L))
          return(DT::datatable(x, rownames = FALSE, escape = TRUE, selection = "single", callback = link_term,
            options = list(pageLength = 12L, scrollX = TRUE, ordering = TRUE, order = list())))
        }
        dt(x)
      }, server = TRUE)
    })
    observeEvent(input$clicked_term, {
      id <- input$clicked_term
      if (isTRUE(id %in% term_choices()))
        updateSelectizeInput(session, "term", choices = term_choices(), selected = id, server = TRUE)
    })
    hits <- reactive({
      x <- req(enr())$term_hits
      x[x$Query %in% input$query & x$TermID %in% intersect(input$term, term_choices()), , drop = FALSE]
    })
    output$hits <- DT::renderDT(dt(hits()), server = TRUE)
    output$denominator <- DT::renderDT({
      p <- preview()
      dt(if (!is.null(p) && identical(p$key, o_key())) p$denominator else enr()$denominator)
    }, server = TRUE)
    available_export_tables <- reactive({
      page <- input$page
      run <- tryCatch(get_run(page), error = function(e) NULL)
      if (is.null(run)) return(character())
      if (page == "statistics") {
        d <- tryCatch(study(), error = function(e) NULL)
        return(unique(c(if (!is.null(d)) names(tc_export_tables(d, "design")), names(tc_export_tables(run, "statistics")))))
      }
      names(Filter(Negate(is.null), tc_export_tables(run, page)))
    })
    observeEvent(if (identical(input$scope, "custom")) list(input$page, available_export_tables()), {
      choices <- available_export_tables()
      labels <- choices
      catalog <- if (input$page == "enrichment") tc_ora_labels else if (input$page == "clustering") tc_cluster_labels else if (input$page == "patterns") tc_pattern_table_labels(input$axis) else tc_design_labels
      known <- choices %in% names(catalog)
      labels[known] <- catalog[choices[known]]
      updateCheckboxGroupInput(session, "custom_tables", choices = setNames(choices, labels), selected = head(choices, 3L))
      updateCheckboxInput(session, "custom_plots", value = TRUE)
    })
    observeEvent(input$export, {
      export_location(NULL)
      page <- input$page
      scope <- input$scope
      r <- fit()
      run <- tryCatch(get_run(page), error = function(e) NULL)
      if (is.null(run)) { messages[["export"]] <- "No current successful result on this tab."; return() }
      if (page == "design" && !run$valid) { messages[["export"]] <- "Correct the Study Design validation issues before exporting."; return() }
      if (!is.null(r) && timecourse_uses_within_subject_change(r$run)) {
        messages[["export"]] <- "Experimental longitudinal results cannot be exported from the production UI."
        return()
      }
      d <- study()
      ids <- list(AnalysisRunID = r$run$AnalysisRunID %||% tc_new_run_id("design"))
      if (page %in% pages[-1L]) ids[[fields[[page]]]] <- run[[fields[[page]]]]
      provenance <- if (is.null(r)) c(input_provenance(), list(Metadata = metadata_provenance())) else r$provenance
      details <- list(Input = provenance, StudyDesign = d$spec, StudyAxis = d$axis,
        Statistics = r$run$run_specification, InputRules = r$run$input_specification,
        ResultStatus = if (page == "design" && identical(d$spec$design, "repeated"))
          "PreflightOnly_LongitudinalDisabled" else run$status %||% "Success",
        Pattern = run$pattern_specification,
        Cluster = run$cluster_specification, ClusterPatternParent = run$PatternRunID,
        ClusterDiagnostics = run$diagnostics[c("warnings", "ifault", "iterations", "notes")],
        Enrichment = if (page == "enrichment") list(Resource = run$resource_manifest, Provenance = run$provenance,
          Specification = run$specification, BackgroundDefinition = run$background_definition, Limitations = run$limitations),
        FigureView = list(Protein = input$protein, PatternProtein = input$pprotein, Contrast = input$contrast, Condition = input$condition,
          Cluster = input$plot_member, TableCluster = input$member, RowWiseZ = identical(input$z, "z"), Query = input$query, Term = input$term,
          TopTerms = input$top, TermFilter = input$term_filter, Patterns = input$pshow, PatternConditions = input$pcondition, UsesCurrentPreviewScope = !identical(scope, "full")))
      full_clustering <- page == "clustering" && identical(scope, "full")
      if (full_clustering) {
        # 仅成员轨迹和普通热图按簇展开。FCM 隶属度热图覆盖所有簇。
        available <- tc_cluster_plot_choices(run)
        per_cluster <- intersect(available, c("Profiles", "Membership profiles", "Heatmap"))
        global_plots <- setdiff(available, per_cluster)
        cluster_ids <- as.character(run$clusters$ClusterID)
        details$FigureView$Cluster <- cluster_ids
        details$FigureView$PlotTypesPerCluster <- per_cluster
        details$FigureView$GlobalPlots <- global_plots
      }
      full_enrichment <- page == "enrichment" && identical(scope, "full")
      if (full_enrichment) {
        # 按本次分析实际生成的集合顺序导出，合并分析只有一个集合。
        queries <- as.character(run$families$Query)
        details$FigureView$Query <- queries
        details$FigureView$PlotTypesPerQuery <- c("Dot", "Bar")
      }
      full_tables <- tryCatch({
        ft <- tc_export_tables(run, page)
        if (page == "statistics" && !identical(scope, "selection")) ft <- c(tc_export_tables(d, "design"), ft)
        ft
      }, error = identity)
      if (inherits(full_tables, "error")) { messages[["export"]] <- conditionMessage(full_tables); return() }
      tables <- tryCatch({
        if (identical(scope, "full")) {
          full_tables
        } else if (identical(scope, "summary")) {
          tc_select_export_tables(full_tables, "summary")
        } else if (identical(scope, "custom")) {
          selected <- input$custom_tables %||% character()
          if (!all(selected %in% available_export_tables())) ora_stop("Select tables for the current tab.")
          tc_select_export_tables(full_tables, "custom", custom_tables = selected)
        } else {
          sel_tbl <- list(selection = if (page == "enrichment") displayed_terms() else table_data(page))
          if (page == "enrichment") sel_tbl$term_hits <- hits()
          sel_tbl
        }
      }, error = identity)
      if (inherits(tables, "error")) { messages[["export"]] <- conditionMessage(tables); return() }
      include_figs <- if (page == "design") FALSE else if (identical(scope, "custom")) isTRUE(input$custom_plots) else TRUE
      if (page == "patterns") {
        details$FigureView$UsesCurrentPreviewScope <- include_figs
        details$FigureView$PatternPlots <- if (!include_figs) character() else if (scope == "selection")
          input$pplot else c("Counts", "Profiles", "Heatmap", "Protein detail")
        details$FigureView$ProfileHeatmapProteinLimit <- tc_pattern_limit
        details$FigureView$PatternFilterScope <- "Counts, Profiles and Heatmap. Protein detail uses all conditions."
        details$FigureView$PatternTableView <- if (scope == "selection") input$pview
      }
      figures <- tryCatch({
        if (!include_figs) list() else if (identical(scope, "selection")) list(view_plot(page)) else if (full_clustering) {
          members <- Map(function(id, type) {
            plot <- tc_cluster_plot(run, type, id, identical(input$z, "z"))
            if (type == "Heatmap" || is.null(plot$labels$title))
              plot <- plot + ggplot2::labs(title = paste("Cluster", id, "-", type, "-", run$Condition))
            plot
          }, rep(cluster_ids, each = length(per_cluster)), rep(per_cluster, times = length(cluster_ids)), USE.NAMES = FALSE)
          c(members, lapply(global_plots, function(type) view_plot(page, type)))
        } else if (full_enrichment) {
          plots <- details$FigureView$PlotTypesPerQuery
          Map(function(query, type) {
            plot <- view_plot(page, type, query)
            # 无命中时仍标明集合及图型，避免空页无法辨认。
            if (is.null(plot$labels$title)) plot <- plot + ggplot2::labs(title = paste(query, "-", type))
            plot
          }, rep(queries, each = length(plots)), rep(plots, times = length(queries)), USE.NAMES = FALSE)
        } else
          lapply(switch(page, statistics = c("Protein profile", "Overall FDR and amplitude", "Contrast volcano",
            "Coverage", "Residual diagnostics"), patterns = c("Counts", "Profiles", "Heatmap", "Protein detail"),
            clustering = tc_cluster_plot_choices(run),
            enrichment = c("Dot", "Bar")), function(type) view_plot(page, type))
      }, error = identity)
      if (inherits(figures, "error")) { messages[["export"]] <- conditionMessage(figures); return() }
      dimensions <- c(input$width, input$height)
      if (length(dimensions) != 2L || any(!is.finite(dimensions) | dimensions < 3 | dimensions > 30)) {
        messages[["export"]] <- "Choose PDF dimensions from 3 to 30 inches."
        return()
      }
      root_dir <- tryCatch(export_root(), error = identity)
      if (inherits(root_dir, "error")) { messages[["export"]] <- conditionMessage(root_dir); return() }
      cur_tok <- dataset_token()
      cur_run_id <- ids$AnalysisRunID
      cur_page_run_id <- if (page %in% pages) run[[fields[[page]]]] else NULL
      if (use_async_workers() && !identical(page, "design")) {
        tryCatch(
          launch_worker_task("export", list(
            root = root_dir, ids = ids, tables = tables, figures = figures, details = details,
            scope = scope, width = dimensions[1L], height = dimensions[2L], is_longitudinal = FALSE
          ), on_commit = function(path) {
            export_location(path)
          }, check_stale_fn = function() identical(dataset_token(), cur_tok) &&
            identical(fit()$run$AnalysisRunID, cur_run_id) &&
            identical(get_run(page)[[fields[[page]]]], cur_page_run_id)),
          error = function(e) messages[["export"]] <- conditionMessage(e)
        )
      } else {
        attempt("export", function() {
          export_location(export_timecourse_run(root_dir, ids, tables, figures, details, scope, dimensions[1L], dimensions[2L]))
        })
      }
    }, ignoreInit = TRUE)
    output$export_status <- renderText(paste(messages$export, export_location()))
    # 导出和任务反馈不能因空白、切页或收起面板而暂停。
    outputOptions(output, "worker_progress_ui", suspendWhenHidden = FALSE)
    outputOptions(output, "export_status", suspendWhenHidden = FALSE)
    invisible(list(study = study, fit = fit, pattern = pat, cluster = clu, enrichment = enr, export = export_location))
  })
}

