# V2.2 T4: validated group designs, contrasts, and limma result core.
#
# This module is deliberately UI-independent.  It does not replace the
# legacy run_volcano() implementation; that compatibility path remains in
# differential_analysis.R with its original public arguments and defaults.

da_empty_issue_table <- function() {
  data.frame(Check = character(), Status = character(), Reason = character(),
             Samples = character(), stringsAsFactors = FALSE)
}

da_issue <- function(check, status, reason, samples = character()) {
  data.frame(
    Check = as.character(check), Status = as.character(status),
    Reason = as.character(reason), Samples = paste(as.character(samples), collapse = ", "),
    stringsAsFactors = FALSE
  )
}

da_add_issue <- function(issues, check, status, reason, samples = character()) {
  rbind(issues, da_issue(check, status, reason, samples))
}

da_internal_group_keys <- function(group_order) {
  stats::setNames(sprintf("G%03d", seq_along(group_order)), group_order)
}

da_internal_subject_keys <- function(subjects) {
  if (!length(subjects)) return(stats::setNames(character(), character()))
  stats::setNames(sprintf("S%03d", seq_along(subjects) + 1L), subjects)
}

da_connected_incidence <- function(sample_table, group_order, subjects) {
  if (length(group_order) <= 1L || length(subjects) <= 1L) return(TRUE)
  adjacency <- stats::setNames(vector("list", length(group_order) + length(subjects)),
                               c(paste0("G:", group_order), paste0("S:", subjects)))
  retained <- sample_table[sample_table$InAnalysis, , drop = FALSE]
  for (i in seq_len(nrow(retained))) {
    group_value <- if ("Group" %in% colnames(retained)) retained$Group[[i]] else retained$group[[i]]
    g <- paste0("G:", group_value)
    s <- paste0("S:", retained$Subject[[i]])
    adjacency[[g]] <- unique(c(adjacency[[g]], s))
    adjacency[[s]] <- unique(c(adjacency[[s]], g))
  }
  start <- names(adjacency)[1L]
  seen <- start
  queue <- start
  while (length(queue)) {
    current <- queue[[1L]]
    queue <- queue[-1L]
    neighbors <- adjacency[[current]]
    new_nodes <- setdiff(neighbors, seen)
    if (length(new_nodes)) {
      seen <- c(seen, new_nodes)
      queue <- c(queue, new_nodes)
    }
  }
  all_nodes <- names(adjacency)
  all_nodes %in% seen |> all()
}

da_full_rank <- function(x) {
  if (!is.matrix(x) || ncol(x) == 0L) return(FALSE)
  qr(x, tol = 1e-10)$rank == ncol(x)
}

da_empty_coefficient_map <- function() {
  data.frame(InternalKey = character(), Type = character(), Label = character(),
             Index = integer(), stringsAsFactors = FALSE)
}

# Build the complete, auditable sample/design object.  Invalid structural
# designs are returned as invalid reports and are rejected by the fit adapter
# before limma is called.
build_group_design <- function(sample_metadata, matrix_sample_ids,
                               selected_sample_ids = NULL, group_order = NULL,
                               selected_groups = NULL, subject_mode = FALSE) {
  matrix_sample_ids <- as.character(matrix_sample_ids)
  meta_validation <- validate_sample_metadata(
    sample_metadata, matrix_sample_ids = matrix_sample_ids,
    selected_sample_ids = selected_sample_ids
  )
  meta <- meta_validation$sample_metadata
  issues <- da_empty_issue_table()
  add <- function(...) issues <<- da_add_issue(issues, ...)

  selected <- if (is.null(selected_sample_ids)) matrix_sample_ids else as.character(selected_sample_ids)
  if (anyDuplicated(selected)) add("SelectedSamples", "invalid", "Selected sample IDs must be unique.", selected[duplicated(selected)])
  unknown <- setdiff(selected, meta$original_name)
  if (length(unknown)) add("SelectedSamples", "invalid", "Selected sample IDs are not present in metadata.", unknown)
  if (any(!selected %in% matrix_sample_ids)) add("SelectedSamples", "invalid", "Selected sample IDs are not present in the matrix.", setdiff(selected, matrix_sample_ids))
  if (nrow(meta_validation$issues)) {
    validation_issues <- meta_validation$issues
    if (!isTRUE(subject_mode)) validation_issues <- validation_issues[!validation_issues$Check %in% c("Subject", "SubjectGroup"), , drop = FALSE]
    if (nrow(validation_issues)) issues <- rbind(issues, validation_issues)
  }

  selected_meta <- meta[match(selected, meta$original_name), , drop = FALSE]
  selected_meta <- selected_meta[!is.na(selected_meta$original_name), , drop = FALSE]
  if (!nrow(selected_meta)) add("SelectedSamples", "invalid", "No samples were selected for the design.")
  if (any(is.na(selected_meta$group) | !nzchar(trimws(selected_meta$group)))) {
    add("Group", "invalid", "Selected samples must have non-empty group labels.", selected_meta$original_name[is.na(selected_meta$group) | !nzchar(trimws(selected_meta$group))])
  }

  observed_group_order <- unique(selected_meta$group)
  if (is.null(group_order)) group_order <- observed_group_order
  group_order <- as.character(group_order)
  if (anyDuplicated(group_order)) add("GroupOrder", "invalid", "Group order must not contain duplicates.", group_order[duplicated(group_order)])
  unknown_groups <- setdiff(group_order, observed_group_order)
  if (length(unknown_groups)) add("GroupOrder", "invalid", "Group order contains unknown groups.", unknown_groups)
  group_order <- group_order[group_order %in% observed_group_order]
  if (!is.null(selected_groups)) {
    selected_groups <- as.character(selected_groups)
    unknown_selected_groups <- setdiff(selected_groups, observed_group_order)
    if (length(unknown_selected_groups)) add("GroupSelection", "invalid", "Selected groups are not present in metadata.", unknown_selected_groups)
    group_order <- selected_groups[selected_groups %in% observed_group_order]
  }
  if (length(group_order) < 2L) add("GroupCount", "invalid", "At least two selected groups are required.", group_order)

  selected_meta$InAnalysis <- selected_meta$group %in% group_order
  selected_meta$ExclusionReason <- ifelse(selected_meta$InAnalysis, NA_character_, "group_not_selected")
  if (length(group_order) >= 2L) {
    group_counts <- table(factor(selected_meta$group[selected_meta$InAnalysis], levels = group_order))
    too_small <- names(group_counts)[as.integer(group_counts) < 2L]
    if (length(too_small)) add("GroupSize", "invalid", "Each selected group must contain at least two structural samples.", too_small)
  }

  group_key_map <- da_internal_group_keys(group_order)
  subject_key_map <- stats::setNames(character(), character())
  subject_order <- character()
  subject_excluded <- character()
  structural_subject_table <- data.frame()

  if (isTRUE(subject_mode)) {
    selected_meta$Subject <- normalize_subject_values(selected_meta$Subject)
    blank_subject <- is.na(selected_meta$Subject) | !nzchar(selected_meta$Subject)
    if (any(blank_subject & selected_meta$InAnalysis)) {
      add("Subject", "invalid", "Blank Subject values are invalid in selected Subject-adjusted model samples.", selected_meta$original_name[blank_subject & selected_meta$InAnalysis])
    }
    subject_group_key <- ifelse(blank_subject, NA_character_, paste(selected_meta$Subject, selected_meta$group, sep = "\u001f"))
    duplicate_cells <- unique(subject_group_key[duplicated(subject_group_key) & !is.na(subject_group_key) & selected_meta$InAnalysis])
    if (length(duplicate_cells)) {
      bad <- !is.na(subject_group_key) & subject_group_key %in% duplicate_cells & selected_meta$InAnalysis
      add("SubjectGroup", "invalid", "Duplicate Subject x Group cells are invalid; samples are not automatically aggregated.", selected_meta$original_name[bad])
    }
    if (!any(issues$Check %in% c("Subject", "SubjectGroup", "Group", "GroupCount"))) {
      active <- selected_meta[selected_meta$InAnalysis, , drop = FALSE]
      subject_order <- unique(active$Subject)
      subject_counts <- do.call(rbind, lapply(subject_order, function(s) {
        counts <- table(factor(active$group[active$Subject == s], levels = group_order))
        c(Subject = s, n_groups = sum(counts > 0), counts)
      }))
      subject_counts <- as.data.frame(subject_counts, stringsAsFactors = FALSE)
      subject_counts$Subject <- as.character(subject_counts$Subject)
      numeric_cols <- setdiff(colnames(subject_counts), "Subject")
      subject_counts[numeric_cols] <- lapply(subject_counts[numeric_cols], as.integer)
      if (length(group_order) == 2L) {
        retained <- subject_counts$Subject[subject_counts$n_groups == 2L &
          subject_counts[[group_order[[1L]]]] == 1L & subject_counts[[group_order[[2L]]]] == 1L]
      } else {
        retained <- subject_counts$Subject[subject_counts$n_groups >= 2L]
      }
      subject_excluded <- setdiff(subject_order, retained)
      if (length(subject_excluded)) {
        excluded_rows <- selected_meta$InAnalysis & selected_meta$Subject %in% subject_excluded
        selected_meta$ExclusionReason[excluded_rows] <- "subject_not_retained_for_selected_design"
        selected_meta$InAnalysis[excluded_rows] <- FALSE
      }
      subject_order <- retained
      structural_subject_table <- subject_counts
      if (length(subject_order) < 3L) add("SubjectCount", "invalid", "At least three retained Subjects are required.", subject_order)
      retained_meta <- selected_meta[selected_meta$InAnalysis, , drop = FALSE]
      per_group_subjects <- vapply(group_order, function(g) length(unique(retained_meta$Subject[retained_meta$group == g])), integer(1))
      if (length(group_order) >= 2L && any(per_group_subjects < 2L)) {
        add("SubjectGroupCoverage", "invalid", "Each selected group must occur in at least two retained Subjects.", group_order[per_group_subjects < 2L])
      }
      if (length(subject_order) >= 1L && nrow(retained_meta) > 0L &&
          !da_connected_incidence(selected_meta, group_order, subject_order)) {
        add("SubjectConnectivity", "invalid", "The retained group-Subject incidence is disconnected; group contrasts are not identifiable.", subject_order)
      }
    }
  }

  selected_meta$InAnalysis <- as.logical(selected_meta$InAnalysis)
  invalid_subject_structure <- isTRUE(subject_mode) && any(issues$Check %in% c("Subject", "SubjectGroup"))
  if (invalid_subject_structure) {
    selected_meta$InAnalysis[] <- FALSE
    subject_order <- character()
    subject_key_map <- stats::setNames(character(), character())
  }
  model_meta <- selected_meta[selected_meta$InAnalysis, , drop = FALSE]
  if (nrow(model_meta) == 0L) add("DesignSamples", "invalid", "No samples remain in the selected structural design.")
  if (isTRUE(subject_mode) && nrow(model_meta) > 0L) subject_order <- unique(model_meta$Subject)
  if (isTRUE(subject_mode)) subject_key_map <- da_internal_subject_keys(subject_order)

  x_group <- if (length(group_order) && nrow(model_meta)) {
    out <- sapply(group_order, function(g) as.numeric(model_meta$group == g))
    out <- as.matrix(out)
    colnames(out) <- unname(group_key_map[group_order])
    out
  } else matrix(numeric(), nrow = nrow(model_meta), ncol = 0L)
  if (isTRUE(subject_mode) && length(subject_order) > 1L && nrow(model_meta)) {
    x_subject <- sapply(subject_order[-1L], function(s) as.numeric(model_meta$Subject == s))
    x_subject <- as.matrix(x_subject)
    if (is.null(dim(x_subject))) x_subject <- matrix(x_subject, ncol = 1L)
    colnames(x_subject) <- unname(subject_key_map[subject_order[-1L]])
    x <- cbind(x_group, x_subject)
  } else {
    x <- x_group
  }
  rownames(x) <- model_meta$original_name
  storage.mode(x) <- "numeric"
  rank <- if (nrow(x) && ncol(x)) qr(x, tol = 1e-10)$rank else 0L
  full_rank <- ncol(x) > 0L && rank == ncol(x)
  if (!full_rank && ncol(x) > 0L) add("DesignRank", "invalid", "Structural design is rank deficient.")
  if (ncol(x) == 0L) add("DesignRank", "invalid", "Structural design has no coefficients.")

  group_map <- if (length(group_order)) data.frame(
    InternalKey = unname(group_key_map[group_order]), Type = "Group",
    Label = group_order, Index = seq_along(group_order), stringsAsFactors = FALSE
  ) else da_empty_coefficient_map()
  subject_map <- if (length(subject_order) > 1L) data.frame(
    InternalKey = unname(subject_key_map[subject_order[-1L]]), Type = "Subject",
    Label = subject_order[-1L], Index = seq_along(subject_order[-1L]) + length(group_order),
    stringsAsFactors = FALSE
  ) else da_empty_coefficient_map()
  coefficient_map <- rbind(group_map, subject_map)
  invalid_checks <- unique(c("SampleID", "DisplayName", "MetadataMatrix", "SelectedSamples", "Group", "GroupOrder", "GroupSelection", "GroupCount", "GroupSize", "Subject", "SubjectGroup", "SubjectCount", "SubjectGroupCoverage", "SubjectConnectivity", "DesignSamples", "DesignRank"))
  structural_invalid <- any(issues$Check %in% invalid_checks)
  sample_table <- selected_meta
  colnames(sample_table)[colnames(sample_table) == "original_name"] <- "SampleID"
  colnames(sample_table)[colnames(sample_table) == "display_name"] <- "Sample"
  colnames(sample_table)[colnames(sample_table) == "group"] <- "Group"
  sample_table <- sample_table[, c("SampleID", "Sample", "Group", "Subject", "InAnalysis", "ExclusionReason"), drop = FALSE]
  list(
    valid = !structural_invalid,
    valid_for_unpaired = !any(issues$Check %in% c("SampleID", "DisplayName", "MetadataMatrix", "SelectedSamples", "Group", "GroupOrder", "GroupSelection", "GroupCount", "GroupSize", "DesignSamples", "DesignRank")),
    valid_for_subject = !structural_invalid && isTRUE(subject_mode),
    subject_mode = isTRUE(subject_mode),
    group_order = group_order,
    selected_groups = group_order,
    sample_table = sample_table,
    included_sample_ids = model_meta$original_name,
    excluded_sample_ids = sample_table$SampleID[!sample_table$InAnalysis],
    structural_exclusions = sample_table[!sample_table$InAnalysis, , drop = FALSE],
    design = x,
    design_rank = as.integer(rank),
    design_nrow = nrow(x),
    design_ncol = ncol(x),
    residual_df = as.integer(nrow(x) - rank),
    full_rank = full_rank,
    coefficient_map = coefficient_map,
    group_coefficient_map = group_map,
    subject_coefficient_map = subject_map,
    subject_order = subject_order,
    structural_subject_table = structural_subject_table,
    group_key_map = group_key_map,
    subject_key_map = subject_key_map,
    issues = if (nrow(issues)) unique(issues) else da_empty_issue_table(),
    failure_reason = if (nrow(issues)) paste(unique(issues$Reason), collapse = " ") else ""
  )
}

da_group_weights_to_coefficients <- function(design, group_weights, tol = 1e-10) {
  if (is.null(group_weights) || !is.numeric(group_weights) || is.null(names(group_weights)) || any(!nzchar(names(group_weights)))) {
    stop("Custom group weights must be a named finite numeric vector.")
  }
  if (anyDuplicated(names(group_weights))) stop("Custom group weights must not repeat group labels.")
  unknown <- setdiff(names(group_weights), design$group_order)
  if (length(unknown)) stop("Custom group weights contain unknown groups: ", paste(unknown, collapse = ", "))
  if (any(!is.finite(group_weights))) stop("Custom group weights must be finite.")
  weights <- stats::setNames(numeric(length(design$group_order)), unname(design$group_key_map[design$group_order]))
  weights[unname(design$group_key_map[names(group_weights)])] <- as.numeric(group_weights)
  positive <- weights > tol
  negative <- weights < -tol
  if (!any(positive) || !any(negative)) stop("Custom group weights require at least one positive and one negative weight.")
  if (abs(sum(weights)) > tol) stop("Custom group weights must sum to zero within tolerance 1e-10.")
  if (abs(sum(weights[positive]) - 1) > tol || abs(sum(weights[negative]) + 1) > tol) {
    stop("Custom group weights must have positive weights summing to +1 and negative weights summing to -1.")
  }
  weights
}

new_contrast_spec <- function(design, label, kind, weights, numerator_group = NA_character_,
                              denominator_group = NA_character_, group_weights = NULL,
                              contrast_id = NULL, active = TRUE, tol = 1e-10) {
  if (is.null(label) || length(label) != 1L || !nzchar(trimws(as.character(label)))) stop("Contrast label must be non-empty.")
  if (is.null(weights) || !is.numeric(weights) || is.null(names(weights))) stop("Contrast weights must be a named numeric vector.")
  coefficient_keys <- design$coefficient_map$InternalKey
  unknown <- setdiff(names(weights), coefficient_keys)
  if (length(unknown)) stop("Contrast contains unknown coefficient keys: ", paste(unknown, collapse = ", "))
  full <- stats::setNames(numeric(length(coefficient_keys)), coefficient_keys)
  full[names(weights)] <- as.numeric(weights)
  if (any(!is.finite(full))) stop("Contrast weights must be finite.")
  subject_keys <- design$subject_coefficient_map$InternalKey
  if (length(subject_keys) && any(abs(full[subject_keys]) > tol)) stop("Subject nuisance coefficient weights must be zero.")
  if (all(abs(full) <= tol)) stop("Contrast weights cannot be all zero.")
  if (is.null(contrast_id)) contrast_id <- "C001"
  group_keys <- unname(design$group_key_map[design$group_order])
  if (is.null(group_weights)) group_weights <- stats::setNames(full[group_keys], design$group_order)
  if (anyDuplicated(as.character(label))) stop("Contrast label must be a single value.")
  structure(list(
    ContrastID = as.character(contrast_id), Label = as.character(label), Kind = as.character(kind),
    NumeratorGroup = if (length(numerator_group)) as.character(numerator_group)[1L] else NA_character_,
    DenominatorGroup = if (length(denominator_group)) as.character(denominator_group)[1L] else NA_character_,
    Weights = full, GroupWeights = group_weights, GroupOrder = design$group_order,
    Active = isTRUE(active)
  ), class = c("ContrastSpec", "list"))
}

da_pair_contrast <- function(design, numerator_group, denominator_group, contrast_id, kind = "selected_pairwise") {
  if (!numerator_group %in% design$group_order || !denominator_group %in% design$group_order) stop("Pairwise contrast contains an unknown group.")
  if (identical(numerator_group, denominator_group)) stop("A contrast cannot compare a group with itself.")
  keys <- design$group_key_map
  weights <- stats::setNames(c(1, -1), unname(keys[c(numerator_group, denominator_group)]))
  new_contrast_spec(design, paste0(numerator_group, " - ", denominator_group), kind, weights,
                    numerator_group, denominator_group, contrast_id = contrast_id)
}

make_reference_contrasts <- function(design, reference_group, contrast_id_start = 1L) {
  if (!reference_group %in% design$group_order) stop("Reference group is unknown.")
  others <- setdiff(design$group_order, reference_group)
  lapply(seq_along(others), function(i) da_pair_contrast(
    design, others[[i]], reference_group, sprintf("C%03d", contrast_id_start + i - 1L), "reference_vs_others"
  ))
}

make_selected_pairwise_contrasts <- function(design, comparisons, contrast_id_start = 1L) {
  if (is.data.frame(comparisons)) {
    nms <- tolower(colnames(comparisons))
    numerator_col <- colnames(comparisons)[match(TRUE, nms %in% c("comparison", "numerator", "numeratorgroup"))]
    denominator_col <- colnames(comparisons)[match(TRUE, nms %in% c("reference", "denominator", "denominatorgroup"))]
    if (is.na(numerator_col) || is.na(denominator_col)) stop("Selected pairwise comparisons require comparison/numerator and reference/denominator columns.")
    pairs <- Map(c, comparisons[[numerator_col]], comparisons[[denominator_col]])
  } else if (is.list(comparisons)) {
    pairs <- lapply(comparisons, function(x) {
      if (length(x) != 2L) stop("Each selected pairwise comparison must contain numerator and denominator groups.")
      as.character(x)
    })
  } else stop("Selected pairwise comparisons must be a data.frame or list of pairs.")
  lapply(seq_along(pairs), function(i) da_pair_contrast(design, pairs[[i]][[1L]], pairs[[i]][[2L]], sprintf("C%03d", contrast_id_start + i - 1L)))
}

make_all_pairwise_contrasts <- function(design, contrast_id_start = 1L) {
  pairs <- utils::combn(design$group_order, 2L, simplify = FALSE)
  lapply(seq_along(pairs), function(i) da_pair_contrast(design, pairs[[i]][[2L]], pairs[[i]][[1L]], sprintf("C%03d", contrast_id_start + i - 1L), "all_pairwise"))
}

make_custom_group_contrast <- function(design, group_weights, label = NULL, contrast_id = "C001") {
  weights <- da_group_weights_to_coefficients(design, group_weights)
  if (is.null(label)) {
    nonzero <- group_weights[abs(group_weights) > 1e-10]
    label <- paste(names(nonzero), format(unname(nonzero), trim = TRUE), sep = "", collapse = " + ")
  }
  new_contrast_spec(design, label, "custom_weighted_group", weights,
                    group_weights = stats::setNames(as.numeric(group_weights), names(group_weights)), contrast_id = contrast_id)
}

contrast_spec_table <- function(contrasts) {
  if (!length(contrasts)) return(data.frame())
  do.call(rbind, lapply(contrasts, function(x) data.frame(
    ContrastID = x$ContrastID, Label = x$Label, Kind = x$Kind,
    NumeratorGroup = x$NumeratorGroup, DenominatorGroup = x$DenominatorGroup,
    Active = x$Active, stringsAsFactors = FALSE
  )))
}

validate_contrast_specs <- function(design, contrasts, tol = 1e-10) {
  issues <- da_empty_issue_table()
  if (!length(contrasts)) return(list(valid = FALSE, issues = da_issue("Contrasts", "invalid", "At least one contrast is required."), duplicates = data.frame()))
  labels <- vapply(contrasts, function(x) as.character(x$Label %||% ""), character(1))
  ids <- vapply(contrasts, function(x) as.character(x$ContrastID %||% ""), character(1))
  if (any(!nzchar(labels))) issues <- da_add_issue(issues, "ContrastLabel", "invalid", "Contrast labels must be non-empty.")
  if (anyDuplicated(labels)) issues <- da_add_issue(issues, "ContrastLabel", "invalid", "Contrast labels must be unique.", labels[duplicated(labels)])
  if (anyDuplicated(ids)) issues <- da_add_issue(issues, "ContrastID", "invalid", "Contrast IDs must be unique.", ids[duplicated(ids)])
  coefficient_keys <- design$coefficient_map$InternalKey
  normalized <- lapply(contrasts, function(x) {
    w <- stats::setNames(numeric(length(coefficient_keys)), coefficient_keys)
    if (!is.null(x$Weights)) w[names(x$Weights)] <- x$Weights
    w
  })
  duplicates <- data.frame(First = character(), Second = character(), Type = character(), stringsAsFactors = FALSE)
  if (length(normalized) > 1L) for (i in seq_len(length(normalized) - 1L)) for (j in (i + 1L):length(normalized)) {
    same <- max(abs(normalized[[i]] - normalized[[j]])) <= tol
    reverse <- max(abs(normalized[[i]] + normalized[[j]])) <= tol
    if (same || reverse) {
      duplicates <- rbind(duplicates, data.frame(First = ids[[i]], Second = ids[[j]], Type = if (same) "same_direction" else "reverse_direction", stringsAsFactors = FALSE))
    }
  }
  if (nrow(duplicates)) issues <- da_add_issue(issues, "ContrastDuplicate", "invalid", "Duplicate or reverse-direction contrasts are not allowed in one requested set.", paste(duplicates$First, duplicates$Second, sep = " / "))
  list(valid = nrow(issues) == 0L, issues = issues, duplicates = duplicates, normalized_weights = normalized)
}

da_contrast_matrix <- function(design, contrasts) {
  keys <- design$coefficient_map$InternalKey
  out <- matrix(0, nrow = length(keys), ncol = length(contrasts), dimnames = list(keys, vapply(contrasts, `[[`, character(1), "ContrastID")))
  for (j in seq_along(contrasts)) out[names(contrasts[[j]]$Weights), j] <- contrasts[[j]]$Weights
  out
}

da_estimable <- function(c_vector, x_observed, tol = 1e-10) {
  if (!length(c_vector) || !nrow(x_observed)) return(FALSE)
  qr(rbind(x_observed, as.numeric(c_vector)), tol = tol)$rank == qr(x_observed, tol = tol)$rank
}

da_classify <- function(effect, q_value, effect_cutoff = 1, q_cutoff = 0.05) {
  if (!is.finite(effect) || !is.finite(q_value)) return("NotTestable")
  if (q_value < q_cutoff && effect_cutoff == 0 && effect > 0) return("Up")
  if (q_value < q_cutoff && effect >= effect_cutoff && effect_cutoff > 0) return("Up")
  if (q_value < q_cutoff && effect_cutoff == 0 && effect < 0) return("Down")
  if (q_value < q_cutoff && effect <= -effect_cutoff && effect_cutoff > 0) return("Down")
  "NotSig"
}

da_feature_metadata <- function(da_input, ids) {
  meta <- if (is.list(da_input)) da_input$meta else NULL
  if (is.null(meta) || !is.data.frame(meta)) return(data.frame(ProteinID = ids, stringsAsFactors = FALSE))
  key <- if ("AnalysisID" %in% colnames(meta)) as.character(meta$AnalysisID) else rownames(meta)
  out <- meta[match(ids, key), , drop = FALSE]
  data.frame(
    ProteinID = ids,
    Gene = if ("Gene" %in% colnames(out)) as.character(out$Gene) else if ("GeneName" %in% colnames(out)) as.character(out$GeneName) else NA_character_,
    Accession = if ("Accession" %in% colnames(out)) as.character(out$Accession) else NA_character_,
    ProteinName = if ("ProteinName" %in% colnames(out)) as.character(out$ProteinName) else NA_character_,
    ProteinGroup = if ("ProteinGroup" %in% colnames(out)) as.character(out$ProteinGroup) else if ("SourceProteinGroup" %in% colnames(out)) as.character(out$SourceProteinGroup) else NA_character_,
    stringsAsFactors = FALSE
  )
}

da_observation_counts <- function(y_row, sample_table, group_order, subject_mode = FALSE) {
  observed <- is.finite(y_row)
  counts <- stats::setNames(as.integer(vapply(group_order, function(g) sum(observed & sample_table$Group == g), integer(1))), paste0("ObservedN_", unname(da_internal_group_keys(group_order))))
  complete_pairs <- NA_integer_
  if (isTRUE(subject_mode) && length(group_order) == 2L) {
    subjects <- unique(sample_table$Subject)
    complete_pairs <- sum(vapply(subjects, function(s) {
      rows <- sample_table$Subject == s
      all(vapply(group_order, function(g) any(rows & sample_table$Group == g & observed), logical(1)))
    }, logical(1)))
  }
  c(ObservedN = sum(observed), counts, CompletePairN = complete_pairs)
}

da_ebayes <- function(fit) limma::eBayes(fit, trend = FALSE, robust = FALSE)

da_reparameterize <- function(design_matrix, contrast_matrix, tol = 1e-10) {
  z <- limma::contrastAsCoef(design_matrix, contrast = contrast_matrix, first = TRUE)
  target_index <- seq_len(ncol(contrast_matrix))
  if (is.null(colnames(z$design))) colnames(z$design) <- c(colnames(contrast_matrix), paste0("Nuisance", seq_len(ncol(z$design) - length(target_index))))
  rownames(z$design) <- rownames(design_matrix)
  if (!all(colnames(contrast_matrix) %in% colnames(z$design)[target_index])) stop("contrastAsCoef did not place target coefficients first.")
  full_mapping <- stats::lm.fit(z$design, design_matrix)$coefficients
  target_mapping <- full_mapping[target_index, , drop = FALSE]
  mapping_error <- max(abs(target_mapping - t(contrast_matrix)), na.rm = TRUE)
  span_error <- max(abs(z$design %*% full_mapping - design_matrix), na.rm = TRUE)
  if (!is.finite(mapping_error) || mapping_error > tol || !is.finite(span_error) || span_error > tol) stop("contrastAsCoef failed deterministic coefficient/span validation.")
  list(design = z$design, target_index = target_index, target_names = colnames(z$design)[target_index],
       mapping_error = mapping_error, span_error = span_error, strategy = "contrastAsCoef")
}

da_local_target_qr <- function(observed_design, target_index, tol = 1e-10) {
  if (!nrow(observed_design)) return(list(valid = FALSE, reason = "no_observed_values"))
  target <- observed_design[, target_index, drop = FALSE]
  if (qr(target, tol = tol)$rank < ncol(target)) return(list(valid = FALSE, reason = "non_estimable_target"))
  base_rank <- qr(observed_design, tol = tol)$rank
  for (j in seq_along(target_index)) {
    unit <- numeric(ncol(observed_design)); unit[target_index[[j]]] <- 1
    if (qr(rbind(observed_design, unit), tol = tol)$rank > base_rank) return(list(valid = FALSE, reason = "non_estimable_target"))
  }
  keep <- target_index
  if (ncol(observed_design) > length(target_index)) for (j in setdiff(seq_len(ncol(observed_design)), target_index)) {
    candidate <- observed_design[, c(keep, j), drop = FALSE]
    if (qr(candidate, tol = tol)$rank > length(keep)) keep <- c(keep, j)
  }
  qfit <- qr(observed_design[, keep, drop = FALSE], tol = tol)
  if (qfit$rank < length(target_index)) return(list(valid = FALSE, reason = "non_estimable_target"))
  if (nrow(observed_design) - qfit$rank <= 0L) return(list(valid = FALSE, reason = "residual_df_le_0"))
  r <- qr.R(qfit)[seq_len(qfit$rank), seq_len(qfit$rank), drop = FALSE]
  cov_perm <- chol2inv(r)
  cov <- matrix(0, nrow = ncol(observed_design), ncol = ncol(observed_design))
  cov[keep[qfit$pivot[seq_len(qfit$rank)]], keep[qfit$pivot[seq_len(qfit$rank)]]] <- cov_perm
  cov_target <- cov[target_index, target_index, drop = FALSE]
  sd_target <- sqrt(diag(cov_target))
  if (any(!is.finite(sd_target)) || any(sd_target <= 0)) return(list(valid = FALSE, reason = "non_estimable_target"))
  correlation <- cov_target / (sd_target %o% sd_target)
  list(valid = TRUE, covariance = cov_target, correlation = correlation, rank = qfit$rank,
       df.residual = nrow(observed_design) - qfit$rank, keep = keep)
}

da_native_target <- function(fit, target_index = 1L) {
  s2 <- as.numeric(fit$s2.post)
  effect <- as.numeric(fit$coefficients[, target_index])
  stdev <- as.numeric(fit$stdev.unscaled[, target_index])
  se <- stdev * sqrt(s2)
  list(effect = effect, se = se, t = as.numeric(fit$t[, target_index]), p = as.numeric(fit$p.value[, target_index]),
       s2.post = s2, stdev.unscaled = stdev, df.residual = as.numeric(fit$df.residual),
       df.total = as.numeric(fit$df.total), B = as.numeric(fit$lods[, target_index]))
}

da_fit_one_contrast <- function(y, design_matrix, spec, direct_route, full_fit = NULL) {
  cmat <- matrix(as.numeric(spec$Weights), nrow = ncol(design_matrix), ncol = 1L,
                 dimnames = list(colnames(design_matrix), spec$ContrastID))
  if (isTRUE(direct_route)) {
    parameterization <- da_reparameterize(design_matrix, cmat)
    fit <- da_ebayes(limma::lmFit(y, parameterization$design))
    extracted <- da_native_target(fit, parameterization$target_index[[1L]])
    return(list(fit = fit, extracted = extracted, parameterization = parameterization,
                target_index = parameterization$target_index[[1L]], strategy = "direct_coefficient_exact"))
  }
  fit <- if (is.null(full_fit)) limma::lmFit(y, design_matrix) else full_fit
  fit2 <- da_ebayes(limma::contrasts.fit(fit, cmat))
  extracted <- da_native_target(fit2, 1L)
  list(fit = fit2, extracted = extracted, parameterization = NULL, target_index = 1L,
       strategy = "reused_exact_contrast")
}

da_overall_local <- function(y, direct_fit, direct_parameterization, design_matrix, basis_matrix, eligible, tol = 1e-10) {
  q <- ncol(basis_matrix)
  f_stat <- p_value <- df2 <- rep(NA_real_, length(eligible))
  status <- rep(FALSE, length(eligible)); reason <- rep(NA_character_, length(eligible))
  for (i in seq_along(eligible)) {
    observed <- is.finite(y[i, ])
    z_obs <- direct_parameterization$design[observed, , drop = FALSE]
    local <- da_local_target_qr(z_obs, direct_parameterization$target_index, tol = tol)
    if (!isTRUE(local$valid)) { reason[[i]] <- local$reason; next }
    tvec <- as.numeric(direct_fit$coefficients[i, direct_parameterization$target_index]) /
      (sqrt(as.numeric(direct_fit$s2.post[[i]])) * sqrt(diag(local$covariance)))
    nu <- (as.numeric(direct_fit$df.residual[[i]]) + as.numeric(direct_fit$df.prior[[1L]]))
    if (any(!is.finite(tvec)) || !(is.finite(nu) || is.infinite(nu)) || nu <= 0) { reason[[i]] <- "limma_native_overall_statistic_unavailable"; next }
    f <- as.numeric(limma::classifyTestsF(matrix(tvec, nrow = 1L), cor.matrix = local$correlation,
                                          df = nu, fstat.only = TRUE))
    if (!is.finite(f) || f < 0) { reason[[i]] <- "limma_native_overall_statistic_unavailable"; next }
    f_stat[[i]] <- f; df2[[i]] <- nu; p_value[[i]] <- stats::pf(f, q, nu, lower.tail = FALSE); status[[i]] <- TRUE
  }
  list(F = f_stat, P = p_value, DF2 = df2, valid = status, reason = reason,
       DF1 = q, covariance_source = "protein_specific_observed_design_qr")
}

fit_da_limma <- function(da_input, design_report, contrasts, run_id = "RUN001",
                         effect_cutoff = 1, q_cutoff = 0.05) {
  if (!isTRUE(design_report$valid) || !isTRUE(design_report$full_rank)) stop("Invalid structural design; limma fitting was not attempted: ", design_report$failure_reason)
  validation <- validate_contrast_specs(design_report, contrasts)
  if (!isTRUE(validation$valid)) stop("Invalid contrast set: ", paste(validation$issues$Reason, collapse = " "))
  y <- as.matrix(if (is.list(da_input) && !is.null(da_input$fit_input)) da_input$fit_input else da_input)
  if (!is.numeric(y)) stop("DA limma input must be numeric.")
  included <- design_report$included_sample_ids
  if (!all(included %in% colnames(y))) stop("DA limma input is missing one or more included immutable sample identities.")
  y <- y[, match(included, colnames(y)), drop = FALSE]
  if (!identical(colnames(y), rownames(design_report$design))) stop("DA limma input and design rows are not explicitly aligned.")
  eligible <- if (is.list(da_input) && !is.null(da_input$eligible_proteins)) as.character(da_input$eligible_proteins) else rownames(y)
  eligible <- intersect(rownames(y), eligible)
  if (!length(eligible)) stop("No eligible proteins remain for the DA limma fit.")
  y <- y[eligible, , drop = FALSE]
  if (!requireNamespace("limma", quietly = TRUE)) stop("The limma package is required for the V2.2 DA engine.")
  design_matrix <- design_report$design
  subject_missing <- isTRUE(design_report$subject_mode) && anyNA(y)
  full_fit <- if (subject_missing) NULL else limma::lmFit(y, design_matrix)
  sample_table <- design_report$sample_table[match(included, design_report$sample_table$SampleID), , drop = FALSE]
  feature_meta <- da_feature_metadata(da_input, eligible)
  effect_type <- if (is.list(da_input) && isTRUE(da_input$scale %in% c("already_log2", "raw_log2"))) "modeled_log2_difference" else "modeled_log2p1_difference"
  effect_scale <- if (effect_type == "modeled_log2_difference") "log2" else "log2p1"
  contrast_rows <- native_rows <- list(); route_rows <- list()
  for (spec in contrasts) {
    route <- da_fit_one_contrast(y, design_matrix, spec, subject_missing, full_fit)
    ext <- route$extracted; effect <- ext$effect; se <- ext$se; t_stat <- ext$t; p_value <- ext$p
    valid <- logical(length(eligible)); reasons <- rep(NA_character_, length(eligible)); counts_list <- vector("list", length(eligible))
    local_rank <- local_df <- rep(NA_integer_, length(eligible))
    for (i in seq_along(eligible)) {
      observed <- is.finite(y[i, ]); x_obs <- design_matrix[observed, , drop = FALSE]
      local_rank[[i]] <- if (nrow(x_obs)) qr(x_obs, tol = 1e-10)$rank else 0L; local_df[[i]] <- nrow(x_obs) - local_rank[[i]]
      counts_list[[i]] <- da_observation_counts(y[i, ], sample_table, design_report$group_order, design_report$subject_mode)
      target_design <- if (isTRUE(subject_missing)) route$parameterization$design else design_matrix
      target_index <- if (isTRUE(subject_missing)) route$target_index else 1L
      estimable <- if (nrow(x_obs)) da_estimable(if (isTRUE(subject_missing)) { u <- numeric(ncol(target_design)); u[target_index] <- 1; u } else spec$Weights, target_design[observed, , drop = FALSE]) else FALSE
      if (!any(observed)) reasons[[i]] <- "no_observed_values"
      else if (!estimable) reasons[[i]] <- "non_estimable_contrast"
      else if (local_df[[i]] <= 0L) reasons[[i]] <- "residual_df_le_0"
      else if (!is.finite(effect[[i]]) || !is.finite(se[[i]]) || !is.finite(t_stat[[i]]) || !is.finite(p_value[[i]]) || p_value[[i]] < 0 || p_value[[i]] > 1) reasons[[i]] <- "limma_native_statistic_unavailable"
      else valid[[i]] <- TRUE
    }
    q_value <- rep(NA_real_, length(eligible)); if (any(valid)) q_value[valid] <- stats::p.adjust(p_value[valid], method = "BH")
    native_rows[[length(native_rows) + 1L]] <- data.frame(ProteinID = eligible, ContrastID = spec$ContrastID, Method = "limma",
      coefficient = effect, t = t_stat, s2.post = ext$s2.post, stdev.unscaled = ext$stdev.unscaled,
      df.residual = ext$df.residual, df.total = ext$df.total, B = ext$B, SE = se,
      InferenceStrategy = route$strategy, TargetCoefficient = route$target_index, stringsAsFactors = FALSE)
    contrast_rows[[length(contrast_rows) + 1L]] <- do.call(rbind, lapply(seq_along(eligible), function(i) {
      base <- feature_meta[i, , drop = FALSE]; counts <- counts_list[[i]]
      base$RunID <- run_id; base$ContrastID <- spec$ContrastID; base$Contrast <- spec$Label; base$Method <- "limma"
      base$Effect <- if (valid[[i]]) effect[[i]] else NA_real_; base$EffectType <- effect_type; base$EffectScale <- effect_scale; base$log2FC <- base$Effect
      base$Statistic <- if (valid[[i]]) t_stat[[i]] else NA_real_; base$StatisticType <- "limma_moderated_t"; base$P.Value <- if (valid[[i]]) p_value[[i]] else NA_real_; base$adj.P.Val <- if (valid[[i]]) q_value[[i]] else NA_real_
      base$AdjustmentScope <- "proteins_within_contrast"; base$Status <- if (valid[[i]]) "OK" else "NotTestable"; base$Reason <- if (valid[[i]]) NA_character_ else reasons[[i]]
      base$Regulation <- if (valid[[i]]) da_classify(effect[[i]], q_value[[i]], effect_cutoff, q_cutoff) else "NotTestable"; base$ObservedN <- unname(counts[["ObservedN"]]); base$CompletePairN <- unname(counts[["CompletePairN"]]); base$SE <- if (valid[[i]]) se[[i]] else NA_real_; base$DF <- if (valid[[i]]) ext$df.total[[i]] else NA_real_; base$EligibleN <- length(eligible); base$TestedN <- sum(valid); base$AdjustmentN <- sum(valid); base$InferenceStrategy <- route$strategy; base$TargetCoefficient <- route$target_index; base$LocalRank <- local_rank[[i]]; base$LocalDF <- local_df[[i]]
      for (key in names(counts)[grepl("^ObservedN_G", names(counts))]) base[[key]] <- unname(counts[[key]])
      base
    }))
    route_rows[[length(route_rows) + 1L]] <- list(ContrastID = spec$ContrastID, strategy = route$strategy, parameterization = route$parameterization)
  }
  contrast_results <- do.call(rbind, contrast_rows); rownames(contrast_results) <- NULL
  overall <- overall_native <- data.frame()
  if (length(design_report$group_order) >= 3L) {
    reference <- design_report$group_order[[1L]]
    basis <- lapply(seq_along(design_report$group_order)[-1L], function(i) da_pair_contrast(design_report, design_report$group_order[[i]], reference, sprintf("O%03d", i - 1L), "overall_basis"))
    basis_matrix <- da_contrast_matrix(design_report, basis)
    overall_param <- da_reparameterize(design_matrix, basis_matrix)
    overall_fit <- da_ebayes(limma::lmFit(y, overall_param$design))
    overall_local <- da_overall_local(y, overall_fit, overall_param, design_matrix, basis_matrix, eligible)
    overall_q <- rep(NA_real_, length(eligible)); if (any(overall_local$valid)) overall_q[overall_local$valid] <- stats::p.adjust(overall_local$P[overall_local$valid], method = "BH")
    overall <- data.frame(ProteinID = eligible, RunID = run_id, Method = "limma", Test = "overall_group_equal_means", Statistic = ifelse(overall_local$valid, overall_local$F, NA_real_), StatisticType = "limma_moderated_F", P.Value = ifelse(overall_local$valid, overall_local$P, NA_real_), adj.P.Val = overall_q, AdjustmentScope = "proteins_overall", Status = ifelse(overall_local$valid, "OK", "NotTestable"), Reason = ifelse(overall_local$valid, NA_character_, overall_local$reason), Effect = NA_real_, Regulation = NA_character_, DF1 = overall_local$DF1, DF2 = ifelse(overall_local$valid, overall_local$DF2, NA_real_), EligibleN = length(eligible), TestedN = sum(overall_local$valid), AdjustmentN = sum(overall_local$valid), OverallCovarianceSource = overall_local$covariance_source, stringsAsFactors = FALSE)
    overall_native <- data.frame(ProteinID = eligible, RunID = run_id, Method = "limma", F = overall_local$F, F.p.value = overall_local$P, df1 = overall_local$DF1, df2 = overall_local$DF2, df.prior = as.numeric(overall_fit$df.prior[[1L]]), stringsAsFactors = FALSE)
  }
  structure(list(run = list(RunID = run_id, Method = "limma", Model = if (design_report$subject_mode) "subject_adjusted_fixed_effects" else "unpaired_group_means"), sample_metadata = design_report$sample_table, input_provenance = if (is.list(da_input)) da_input$provenance else list(), features = list(eligible = eligible, excluded = if (is.list(da_input)) da_input$excluded_proteins else data.frame()), design = design_report, coefficient_map = design_report$coefficient_map, contrasts = contrasts, results = contrast_results, overall = overall, native = list(contrast = do.call(rbind, native_rows), overall = overall_native, fit = full_fit), diagnostics = list(eligible_n = length(eligible), contrast_count = length(contrasts), adjustment_scope = "proteins_within_contrast", overall_scope = "proteins_overall", contrast_routes = route_rows, moderation = list(trend = FALSE, robust = FALSE, universe = eligible)), files = list()), class = c("DAResult", "list"))
}

run_da_limma <- fit_da_limma
