tc_ids <- function(x) {
  ids <- trimws(strsplit(x %||% "", "\r?\n", perl = TRUE)[[1L]])
  unique(ids[nzchar(ids)])
}

tc_analysis_accessions <- function(metadata, first_column = FALSE) {
  # 用户声明的单列键逐行原样映射，包括异构体后缀。
  if (isTRUE(first_column))
    return(data.frame(AnalysisID = metadata$AnalysisID, Accession = metadata$AnalysisID, stringsAsFactors = FALSE))
  fields <- intersect(c("SourceAccessions", "Accession"), names(metadata))
  if (!length(fields)) return(data.frame(AnalysisID = character(), Accession = character()))
  value <- as.character(metadata[[fields[1L]]])
  if (length(fields) == 2L) value[timecourse_blank(value)] <- metadata[[fields[2L]]][timecourse_blank(value)]
  value[is.na(value)] <- ""
  acc <- lapply(strsplit(value, ";", fixed = TRUE), function(x) x <- trimws(x[nzchar(trimws(x))]))
  data.frame(AnalysisID = rep(metadata$AnalysisID, lengths(acc)), Accession = as.character(unlist(acc)))
}

tc_ora_taxonomy <- function(resource, study_taxonomy = NULL, override = NULL) {
  annotation <- resource$manifest$TaxonomyID
  ids <- trimws(as.character(override$TaxonomyID))
  unknown <- !length(ids) || anyNA(ids) || any(ids == "", na.rm = TRUE)
  declared <- unique(ids[!is.na(ids) & nzchar(ids)])
  supplied <- c(study_taxonomy, declared)
  if (any(!grepl("^[1-9][0-9]*$", supplied))) ora_stop("Taxonomy IDs must be positive NCBI identifiers.")
  if (any(supplied != annotation)) ora_stop("Selected resource taxonomy ", annotation,
    " conflicts with the study or uploaded mapping taxonomy: ", paste(unique(supplied[supplied != annotation]), collapse = ", "), ".")
  notes <- c(if (is.null(study_taxonomy)) "Study species is undeclared.",
    if (!is.null(override) && unknown) "Uploaded mapping has unknown source taxonomy for one or more rows. Add a TaxonomyID column to declare it.")
  list(StudyTaxonomyID = study_taxonomy, ResourceTaxonomyID = annotation, MappingTaxonomyID = declared,
    Message = if (length(notes)) paste(notes, collapse = " ") else paste("Declared taxonomy matches resource", annotation))
}

tc_ora_sets <- function(result, pattern, cluster, options) {
  longitudinal <- timecourse_uses_within_subject_change(result)
  condition <- options$condition
  if (length(condition) != 1L || !condition %in% result$cells$Condition) ora_stop("Choose an ORA condition.")
  pop <- tc_model_population(result, condition)
  eligible <- pop$FormallyTestable & pop$ProfileComplete
  selected <- eligible & pop$OverallFDR <= options$q & pop$Range >= options$amplitude
  if (result$input_specification$analysis_scale == "log2p1" &&
      (options$source == "dynamic" || (options$background == "selected" && options$source == "custom")) &&
      !isTRUE(options$confirm_log2p1)) ora_stop("Confirm the log2(x+1) amplitude threshold.")
  matching_cluster <- !is.null(cluster) && identical(cluster$AnalysisRunID, result$AnalysisRunID) &&
    identical(cluster$Condition, condition) &&
    (!longitudinal || identical(cluster$ParentSchemaVersion, result$schemaVersion))
  cluster_source <- options$source == "cluster"
  pattern_source <- options$source == "pattern"
  classification <- NULL
  if (pattern_source) {
    if (is.null(pattern) || !identical(pattern$AnalysisRunID, result$AnalysisRunID) ||
        (longitudinal && !identical(pattern$ParentSchemaVersion, result$schemaVersion))) ora_stop("Run Patterns for this analysis.")
    classification <- pattern$classification
    classification <- classification[classification$Condition == condition, , drop = FALSE]
    if (isTRUE(options$pattern_pass)) classification <- classification[classification$SelectionPass, , drop = FALSE]
  }
  if (cluster_source && (!matching_cluster || cluster$status != "Success")) ora_stop("Run a successful cluster analysis for this condition.")
  threshold <- if (cluster_source) options$membership_threshold
  if (!is.null(threshold) && (is.null(cluster$membership_matrix) || !is.numeric(threshold) ||
      length(threshold) != 1L || !is.finite(threshold) || threshold <= 0 || threshold > 1))
    ora_stop("Choose an FCM membership threshold in (0, 1].")
  if (cluster_source && !all(options$labels %in% as.character(cluster$clusters$ClusterID)))
    ora_stop("Choose clusters from the current result.")
  sets <- switch(options$source,
    pattern = setNames(lapply(options$labels, function(x) classification$AnalysisID[classification$Pattern == x]), options$labels),
    cluster = setNames(lapply(options$labels, function(x) {
      if (is.null(threshold)) cluster$membership$AnalysisID[cluster$membership$ClusterID == x] else
        rownames(cluster$membership_matrix)[cluster$membership_matrix[, x] >= threshold]
    }), paste("Cluster", options$labels)),
    custom = list(Custom = options$custom_query),
    dynamic = list(Dynamic = pop$AnalysisID[selected]))
  if (!length(options$labels) && (pattern_source || cluster_source)) ora_stop("Choose at least one pattern or cluster.")
  universe <- switch(options$background,
    eligible = if (cluster_source) cluster$population_ids$eligible else pop$AnalysisID[eligible],
    selected = if (cluster_source) cluster$population_ids$selected else if (pattern_source) {
      all <- pattern$classification
      all$AnalysisID[all$Condition == condition & all$SelectionPass]
    } else pop$AnalysisID[selected],
    assigned = {
      if (!matching_cluster || cluster$status != "Success") ora_stop("An assigned background requires a successful cluster run for this condition.")
      cluster$population_ids$assigned
    },
    custom = options$custom_background)
  unknown <- setdiff(c(universe, unlist(sets, use.names = FALSE)), result$analysis_metadata$AnalysisID)
  if (length(unknown)) ora_stop("Unknown AnalysisID values: ", paste(head(unknown, 12L), collapse = ", "))
  if (longitudinal && !all(c(universe, unlist(sets, use.names = FALSE)) %in% pop$AnalysisID[eligible]))
    ora_stop("Longitudinal ORA requires formally testable proteins with complete baseline-centered profiles.")
  source_sets <- sets
  occurrences <- table(unlist(source_sets, use.names = FALSE))
  overlap <- data.frame(AnalysisID = as.character(names(occurrences)[occurrences > 1L]),
    SetCount = as.integer(occurrences[occurrences > 1L]))
  if (options$union && length(sets) > 1L) sets <- list(Union = unique(unlist(sets, use.names = FALSE)))
  list(query_sets = sets, universe = universe, source_sets = source_sets, query_overlap = overlap,
    provenance = list(AnalysisRunID = result$AnalysisRunID,
      PatternRunID = if (pattern_source) pattern$PatternRunID else NULL,
      ClusterRunID = if (cluster_source || options$background == "assigned") cluster$ClusterRunID else NULL,
      Cluster = if (cluster_source && !is.null(cluster$membership_matrix)) cluster$cluster_specification,
      Condition = condition, Axis = result$axis, criteria = options))
}

tc_serialize_list_col <- function(col) {
  n <- length(col)
  if (!n) return(character())
  json_one <- function(v) as.character(jsonlite::toJSON(v, auto_unbox = FALSE, na = "null", digits = NA, null = "null"))
  if (n <= 128L) return(vapply(col, json_one, ""))

  lens <- lengths(col)
  null_mask <- (lens == 0L)
  non_null_n <- sum(!null_mask)
  # NULL and plain empty vectors have fixed encodings. Classed or structured
  # empties still use jsonlite, whose JSON representation need not be [].
  json_empty <- function(v) {
    if (is.null(v)) return("null")
    if (is.null(attributes(v)) && typeof(v) %in% c("logical", "integer", "double", "character", "list")) return("[]")
    json_one(v)
  }
  if (non_null_n == 0L) return(vapply(col, json_empty, ""))

  first_nn <- which(!null_mask)[[1L]]
  values <- col[!null_mask]
  element_type <- typeof(col[[first_nn]])
  # Flatten only plain vectors of one storage type. unlist() otherwise coerces
  # logical values and drops dimensions and class-dependent JSON behavior.
  if (!element_type %in% c("integer", "double", "character") ||
      !all(vapply(values, function(v) typeof(v) == element_type &&
        (is.null(attributes(v)) || identical(names(attributes(v)), "names")), logical(1L)))) {
    return(vapply(col, json_one, ""))
  }
  flat <- unlist(values, use.names = FALSE)

  if (is.atomic(flat) && !is.null(flat) && length(flat) == sum(lens[!null_mask])) {
    same_num <- is.numeric(flat) && !any(!is.finite(flat) & !is.na(flat))
    same_chr <- is.character(flat)
    if (same_num || same_chr) {
      if (same_num) {
        raw_json <- as.character(jsonlite::toJSON(flat, auto_unbox = FALSE, na = "null", digits = NA, null = "null"))
        inner <- substr(raw_json, 2L, nchar(raw_json) - 1L)
        toks <- strsplit(inner, ",", fixed = TRUE)[[1L]]
        ok_toks <- (length(toks) == length(flat))
      } else {
        u_str <- unique(flat)
        u_tok <- vapply(u_str, function(s) {
          if (is.na(s)) "null" else as.character(jsonlite::toJSON(s, auto_unbox = TRUE, na = "null"))
        }, "")
        toks <- u_tok[match(flat, u_str)]
        ok_toks <- TRUE
      }
      if (ok_toks) {
        l_sub <- lens[!null_mask]
        out <- rep("null", n)
        if (any(null_mask)) {
          out[null_mask] <- vapply(col[null_mask], json_empty, "")
        }
        if (length(unique(l_sub)) == 1L) {
          L <- l_sub[[1L]]
          if (L == 1L) {
            out[!null_mask] <- paste0("[", toks, "]")
          } else {
            mat <- matrix(toks, nrow = L, ncol = non_null_n)
            cols_list <- lapply(seq_len(L), function(r) mat[r, ])
            out[!null_mask] <- paste0("[", do.call(paste, c(cols_list, list(sep = ","))), "]")
          }
          return(out)
        }
        dt_tmp <- data.table::data.table(id = rep(seq_len(non_null_n), times = l_sub), tok = toks)
        out[!null_mask] <- dt_tmp[, .(s = paste0("[", paste(tok, collapse = ","), "]")), by = id]$s
        return(out)
      }
    }
  }

  vapply(col, json_one, "")
}

tc_table <- function(x) {
  if (is.null(x)) return(NULL)
  if (is.matrix(x)) return(data.frame(Key = rownames(x) %||% as.character(seq_len(nrow(x))), x, check.names = FALSE))
  for (f in names(x)[vapply(x, is.list, logical(1))]) {
    x[[f]] <- tc_serialize_list_col(x[[f]])
  }
  x
}

tc_select_export_tables <- function(tables, scope = c("full", "summary", "selection", "custom"),
                                    selected_ids = character(), condition = NULL,
                                    custom_tables = NULL) {
  scope <- match.arg(scope)
  if (!length(tables)) return(list())
  if (scope == "full") return(tables)
  if (scope == "summary") {
    keep <- intersect(names(tables), c(
      "overall", "interaction", "target_definitions", "multiple_testing_scope", "validation_issues",
      "aligned_metadata", "axis", "cells", "targets", "issues", "subject_support", "subject_visit_n",
      "pattern_counts", "pattern_selection_summary", "pattern_condition_comparison", "pattern_interactions",
      "cluster_clusters", "cluster_populations", "cluster_population_counts", "cluster_k_diagnostics",
      "ora_denominator", "ora_families", "ora_significant_terms", "counts", "selection_summary",
      "clusters", "populations", "population_counts", "k_diagnostics", "denominator", "families", "significant_terms"
    ))
    if ("membership_matrix" %in% names(tables)) keep <- c(keep, intersect("centroids_z", names(tables)))
    return(tables[keep])
  }
  if (scope == "selection") {
    out <- list()
    ids <- unique(as.character(selected_ids[!is.na(selected_ids) & nzchar(selected_ids)]))
    for (nm in names(tables)) {
      df <- tables[[nm]]
      if (!is.data.frame(df)) next
      if (length(ids) && "AnalysisID" %in% names(df)) {
        sub <- df[df$AnalysisID %in% ids, , drop = FALSE]
      } else if (!is.null(condition) && nzchar(condition) && "Condition" %in% names(df)) {
        sub <- df[df$Condition == condition, , drop = FALSE]
      } else {
        sub <- df
      }
      out[[nm]] <- sub
    }
    return(out)
  }
  # custom
  keep <- intersect(names(tables), as.character(custom_tables %||% names(tables)))
  if (!length(keep)) ora_stop("Choose at least one table for custom export.")
  tables[keep]
}

tc_set_rows <- function(sets, member = "AnalysisID") {
  d <- data.frame(Set = as.character(rep(names(sets), lengths(sets))), ID = as.character(unlist(sets, use.names = FALSE)))
  names(d)[2L] <- member
  d
}

# 预览、完整导出及自定义导出使用相同的表名与适用范围。
tc_design_labels <- c(aligned_metadata = "Aligned Sample Metadata",
  sample_to_observation = "Sample & Observation Mapping", axis = "Time / Stage Axis",
  cells = "Group Sizes", observations = "Biological Observations",
  targets = "Planned Statistical Tests", issues = "Validation Issues",
  subject_support = "Subject Visits")

tc_pattern_table_labels <- function(axis) {
  c(classification = "Pattern Classification", counts = "Pattern Counts",
    profiles = "Expression Profiles", selection_summary = "Selection Summary",
    condition_comparison = "Patterns by Condition",
    interactions = if (identical(axis, "stage")) "Condition × Stage Interaction" else "Condition × Time Interaction",
    selected = "Selected Proteins")
}

tc_ora_labels <- c(term_statistics = "Enrichment Results", significant_terms = "Significant Terms",
  term_hits = "Term Hits", denominator = "Mapping & Background Summary", families = "Multiple Testing Summary",
  query_sets = "Query Proteins", query_sources = "Original Query Sets", query_entities = "Query Entities",
  query_entity_membership = "Query Entity–Protein Mapping", query_overlap = "Overlapping Query Proteins",
  id_audit = "Protein Mapping Audit", mapping_links = "Accession Mapping Details",
  actual_universe = "Actual Background Entities", background = "Background Protein Audit (same as Protein Mapping Audit)")

tc_cluster_labels <- c(clusters = "Cluster Summary", membership = "Cluster Members",
  eligibility = "Eligibility and Selection", model_estimated_profiles = "Model-estimated Profiles",
  standardized_profiles = "Standardized Profiles", observation_counts = "Observation Counts",
  custom_requests = "Custom AnalysisID Audit", population_counts = "Population Counts", axis = "Study Axis",
  centroids_original = "Model-scale Centroids", centroids_z = "Standardized Centroids",
  populations = "Population Members", k_diagnostics = "Candidate k Diagnostics",
  dendrogram_leaves = "Dendrogram Leaf Order", membership_matrix = "FCM Membership Matrix",
  core_members = "FCM Core Members", initializations = "FCM Initialization Diagnostics")

tc_export_tables <- function(run, type) {
  if (type == "design") {
    tables <- Filter(Negate(is.null), run[names(tc_design_labels)])
    if (!isTRUE(nrow(tables$subject_support) > 0L)) tables$subject_support <- NULL
    return(tables)
  }
  if (type == "statistics") {
    omnibus <- run$omnibus_statistics
    selection <- run$target_definitions
    interaction <- selection$TargetID[grepl("interaction", selection$Type, fixed = TRUE)]
    longitudinal <- if (timecourse_uses_within_subject_change(run)) run[c("subject_support", "subject_visit_n",
      "observations", "sample_to_observation", "effective_run_n", "observed_mask", "observation_quantity")]
    return(c(run[c("analysis_metadata", "analysis_mapping", "contrast_statistics", "model_estimated_profiles",
                   "protein_diagnostics", "multiple_testing_scope", "target_definitions", "validation_issues", "design_matrix")],
      list(overall = omnibus[!omnibus$TestID %in% interaction, , drop = FALSE],
           interaction = omnibus[omnibus$TestID %in% interaction, , drop = FALSE]), longitudinal))
  }
  if (type == "patterns") {
    a <- run$classification
    tables <- c(run[c("classification", "counts", "profiles", "selection_summary")],
      list(condition_comparison = run$condition_comparison$by_condition,
        interactions = run$condition_comparison$interactions,
        selected = a[a$SelectionPass, c("Condition", "AnalysisID", "Pattern")]))
    return(Filter(Negate(is.null), tables))
  }
  if (type == "clustering") {
    tables <- c(run[c("eligibility", "membership", "clusters", "model_estimated_profiles",
    "standardized_profiles", "observation_counts", "custom_requests", "population_counts", "axis")],
    list(centroids_original = run$centroids$model_estimated, centroids_z = run$centroids$standardized,
      populations = tc_set_rows(run$population_ids), k_diagnostics = run$diagnostics$k_evaluation,
      dendrogram_leaves = if (!is.null(run$tree)) data.frame(Order = seq_along(run$tree$order),
        AnalysisID = run$tree$labels[run$tree$order])), if (!is.null(run$membership_matrix)) list(
      membership_matrix = tc_fcm_membership_table(run), core_members = run$core_members,
      initializations = run$diagnostics$initializations))
    if (!identical(run$cluster_specification$selection, "custom")) tables$custom_requests <- NULL
    if (!identical(run$status, "Success")) tables[c("clusters", "membership")] <- NULL
    return(Filter(Negate(is.null), tables))
  }
  tab <- run$term_statistics
  c(run[c("denominator", "id_audit", "mapping_links", "term_statistics", "term_hits", "families",
          "query_entities", "query_entity_membership")], list(
    query_sets = tc_set_rows(run$query_sets), query_sources = tc_set_rows(run$source_sets),
    background = run$id_audit, actual_universe = data.frame(EntityID = run$entities[[1L]]),
    significant_terms = tab[tab$Significant, , drop = FALSE]), if (!is.null(run$query_overlap))
      list(query_overlap = run$query_overlap))
}

tc_fcm_membership_table <- function(run) {
  u <- run$membership_matrix
  if (is.null(u)) return(NULL)
  colnames(u) <- paste0("Cluster_", colnames(u))
  data.frame(AnalysisID = rownames(u), Condition = run$Condition, u, row.names = NULL)
}

tc_new_run_id <- function(prefix) {
  paste0(prefix, "-", format(Sys.time(), "%Y%m%dT%H%M%S", tz = "UTC"), "-", basename(tempfile("")))
}

tc_export_parent <- function(root, ids) {
  components <- unlist(ids, use.names = FALSE)
  if (!length(components) || !all(grepl("^[a-z][a-zA-Z0-9-]{1,120}$", components))) ora_stop("Invalid export identity.")
  root <- normalizePath(root, winslash = "/", mustWork = TRUE)
  if (!dir.exists(root)) ora_stop("The export root must be a directory.")
  do.call(file.path, as.list(c(root, "timecourse", components)))
}

tc_publish_export <- function(staging, parent) {
  if (!dir.exists(parent)) dir.create(parent, recursive = TRUE)
  if (!dir.exists(parent)) ora_stop("Unable to create the requested run directory.")
  target <- file.path(parent, tc_new_run_id("export"))
  if (file.exists(target) || !file.rename(staging, target)) ora_stop("Could not publish the export directory. The existing exports are intact.")
  target
}

tc_write_export <- function(staging, ids, tables, figures, details, scope, width, height, progress_cb = NULL) {
  if (anyDuplicated(names(tables)) || !all(grepl("^[a-z][a-z0-9_]*$", names(tables)))) ora_stop("Invalid export filename.")
  locale <- l10n_info()
  if (.Platform$OS.type == "windows" && !locale[["UTF-8"]] && identical(locale$system.codepage, 65001L)) {
    previous <- Sys.getlocale("LC_CTYPE")
    on.exit(Sys.setlocale("LC_CTYPE", previous), add = TRUE, after = FALSE)
    if (!nzchar(Sys.setlocale("LC_CTYPE", ".UTF-8"))) ora_stop("The export requires an available UTF-8 Windows locale.")
  }
  t_names <- names(tables)
  n_tab <- length(t_names)
  for (i in seq_along(t_names)) {
    name <- t_names[[i]]
    if (is.function(progress_cb)) {
      progress_cb(15 + 50 * i / max(1L, n_tab), "tables", sprintf("Writing table %d/%d: %s.csv", i, n_tab, name))
    }
    d <- tc_table(tables[[name]])
    if (is.null(d)) next
    big <- is.data.frame(d) && nrow(d) > 100000L
    data.table::fwrite(d, file.path(staging, paste0(name, ".csv")), na = "", encoding = "UTF-8")
    rm(d)
    if (big) gc(FALSE)
  }
  if (length(figures)) {
    if (is.function(progress_cb)) progress_cb(72, "pdf", "Rendering vector PDF figures...")
    pdf <- file.path(staging, "figures.pdf")
    grDevices::cairo_pdf(pdf, width = width, height = height, onefile = TRUE)
    tryCatch(for (plot in figures) tc_draw(plot), finally = grDevices::dev.off())
    info <- pdftools::pdf_info(pdf)
    if (info$pages != length(figures)) ora_stop("PDF verification failed: unexpected page count.")
  }
  if (is.function(progress_cb)) progress_cb(88, "sha256", "Computing SHA-256 checksums for manifest...")
  paths <- list.files(staging, full.names = TRUE)
  packages <- c("limma", "shiny", "DT", "ggplot2", "pdftools", "digest", "jsonlite")
  ver_str <- if (exists("proteopostz_version_info", mode = "function")) {
    proteopostz_version_info()$manifest_version
  } else "2.3.0"
  scope_label <- switch(as.character(scope),
    full = "Full analysis export (all available tables and figures)",
    summary = "Summary tables and figures only (not a full protein-level export)",
    selection = "Current selection subset only (filtered to selected proteins/conditions)",
    custom = "Custom user-selected table/figure subset",
    as.character(scope)
  )
  manifest <- list(SchemaVersion = "1.0", Application = "ProteoPostZ", ApplicationVersion = ver_str,
    Scope = scope, ScopeDescription = scope_label,
    ExportedAtUTC = format(Sys.time(), "%Y-%m-%dT%H:%M:%SZ", tz = "UTC"),
    Identities = ids, RVersion = as.character(getRversion()),
    Packages = setNames(lapply(packages, function(x) as.character(utils::packageVersion(x))), packages),
    Details = details,
    Files = data.frame(Name = basename(paths), Bytes = file.info(paths)$size, SHA256 = vapply(paths, ora_sha256, "")))
  experimental_longitudinal <- isTRUE(details$experimental) ||
    identical(details$model_type, "subject_fixed_effects") ||
    identical(details$StudyDesign$design, "repeated") ||
    identical(details$ResultStatus, "PreflightOnly_LongitudinalDisabled")
  if (experimental_longitudinal) {
    manifest$SupportStatus <- "EXPERIMENTAL_DEFERRED_NOT_FORMALLY_SUPPORTED"
  }
  jsonlite::write_json(manifest, file.path(staging, "manifest.json"), auto_unbox = TRUE, pretty = TRUE, na = "null", digits = NA)
  invisible(TRUE)
}

export_timecourse_run <- function(root, ids, tables, figures, details, scope = "full", width = 9, height = 6,
                                  progress_cb = NULL) {
  force(tables)
  parent <- tc_export_parent(root, ids)
  staging <- tempfile(".partial-", tmpdir = normalizePath(root, winslash = "/", mustWork = TRUE))
  if (!dir.create(staging)) ora_stop("Unable to reserve an export staging directory.")
  on.exit(unlink(staging, recursive = TRUE, expand = FALSE), add = TRUE)
  tc_write_export(staging, ids, tables, figures, details, scope, width, height, progress_cb)
  tc_publish_export(staging, parent)
}

