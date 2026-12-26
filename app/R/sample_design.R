# V2.2 sample identity and metadata validation helpers.
# This module deliberately does not construct statistical designs or contrasts.

normalize_subject_values <- function(x) {
  value <- trimws(as.character(x))
  value[is.na(x) | !nzchar(value)] <- NA_character_
  value
}

normalize_sample_metadata <- function(sample_metadata) {
  if (is.null(sample_metadata) || !is.data.frame(sample_metadata)) {
    stop("Sample metadata must be a data.frame.")
  }
  required <- c("original_name", "display_name", "group_suffix", "group")
  missing <- setdiff(required, colnames(sample_metadata))
  if (length(missing) > 0) stop("Sample metadata is missing required columns: ", paste(missing, collapse = ", "))
  out <- sample_metadata
  out$original_name <- as.character(out$original_name)
  out$display_name <- trimws(as.character(out$display_name))
  out$group_suffix <- as.character(out$group_suffix)
  out$group <- as.character(out$group)
  out$Subject <- if ("Subject" %in% colnames(out)) normalize_subject_values(out$Subject) else rep(NA_character_, nrow(out))
  out
}

sample_metadata_issue <- function(check, status, reason, samples = character()) {
  data.frame(
    Check = check,
    Status = status,
    Reason = reason,
    Samples = paste(as.character(samples), collapse = ", "),
    stringsAsFactors = FALSE
  )
}

validate_sample_metadata <- function(sample_metadata, matrix_sample_ids = NULL, selected_sample_ids = NULL) {
  meta <- normalize_sample_metadata(sample_metadata)
  issues <- list()
  add_issue <- function(...) issues[[length(issues) + 1L]] <<- sample_metadata_issue(...)

  original <- meta$original_name
  display <- meta$display_name
  subject <- meta$Subject
  group <- meta$group
  original_bad <- is.na(original) | !nzchar(trimws(original))
  if (any(original_bad)) add_issue("SampleID", "invalid", "original_name is missing or blank.", which(original_bad))
  duplicate_original <- unique(original[duplicated(original) & !is.na(original) & nzchar(original)])
  if (length(duplicate_original) > 0) add_issue("SampleID", "invalid", "Duplicated immutable original_name values.", duplicate_original)

  display_bad <- is.na(display) | !nzchar(display)
  if (any(display_bad)) add_issue("DisplayName", "invalid", "display_name is missing or blank.", which(display_bad))
  duplicate_display <- unique(display[duplicated(display) & !is.na(display) & nzchar(display)])
  if (length(duplicate_display) > 0) add_issue("DisplayName", "invalid", "display_name values must be unique.", duplicate_display)

  missing_subject <- is.na(subject) | !nzchar(subject)
  if (any(missing_subject)) add_issue("Subject", "incomplete", "Subject is missing or blank; subject-aware workflows cannot use these samples.", original[missing_subject])
  subject_group_key <- ifelse(missing_subject, NA_character_, paste(subject, group, sep = "\u001f"))
  duplicate_subject_group <- unique(subject_group_key[duplicated(subject_group_key) & !is.na(subject_group_key)])
  if (length(duplicate_subject_group) > 0) {
    duplicated_rows <- !is.na(subject_group_key) & subject_group_key %in% duplicate_subject_group
    add_issue("SubjectGroup", "invalid", "Duplicate Subject x Group cells; samples are not automatically aggregated.", original[duplicated_rows])
  }

  matrix_ids <- if (is.null(matrix_sample_ids)) character() else as.character(matrix_sample_ids)
  duplicate_matrix <- unique(matrix_ids[duplicated(matrix_ids) & !is.na(matrix_ids) & nzchar(matrix_ids)])
  if (length(duplicate_matrix) > 0) add_issue("MetadataMatrix", "invalid", "Matrix sample columns contain duplicated immutable sample IDs.", duplicate_matrix)
  missing_in_matrix <- if (length(matrix_ids) == 0) character() else setdiff(original, matrix_ids)
  missing_in_metadata <- if (length(matrix_ids) == 0) character() else setdiff(matrix_ids, original)
  if (length(missing_in_matrix) > 0 || length(missing_in_metadata) > 0) {
    detail <- paste(c(
      if (length(missing_in_matrix) > 0) paste0("metadata-only: ", paste(missing_in_matrix, collapse = ", ")),
      if (length(missing_in_metadata) > 0) paste0("matrix-only: ", paste(missing_in_metadata, collapse = ", "))
    ), collapse = "; ")
    add_issue("MetadataMatrix", "invalid", paste0("Metadata and matrix sample identities are not a one-to-one match (", detail, ")."), c(missing_in_matrix, missing_in_metadata))
  }

  selected <- if (is.null(selected_sample_ids)) original else as.character(selected_sample_ids)
  duplicate_selected <- unique(selected[duplicated(selected) & !is.na(selected) & nzchar(selected)])
  if (length(duplicate_selected) > 0) add_issue("SelectedSamples", "invalid", "Selected sample IDs must be unique.", duplicate_selected)
  unknown_selected <- setdiff(selected, original)
  if (length(unknown_selected) > 0) add_issue("SelectedSamples", "invalid", "Selected sample IDs are not present in metadata.", unknown_selected)

  issue_df <- if (length(issues) == 0) data.frame(Check = character(), Status = character(), Reason = character(), Samples = character(), stringsAsFactors = FALSE) else do.call(rbind, issues)
  structural_checks <- c("SampleID", "DisplayName", "MetadataMatrix", "SelectedSamples")
  subject_checks <- c("Subject", "SubjectGroup")
  structural_invalid <- any(issue_df$Check %in% structural_checks)
  subject_invalid <- any(issue_df$Check %in% subject_checks)
  list(
    valid = !structural_invalid && !subject_invalid,
    valid_for_unpaired = !structural_invalid,
    valid_for_subject = !structural_invalid && !subject_invalid,
    status = if (structural_invalid) "invalid" else if (subject_invalid) "incomplete_subject_metadata" else "valid",
    reason = if (nrow(issue_df) == 0) "" else paste(unique(issue_df$Reason), collapse = " "),
    issues = issue_df,
    sample_metadata = meta,
    matrix_sample_ids = matrix_ids,
    selected_sample_ids = selected,
    missing_subject = original[missing_subject],
    duplicate_subject_group = original[!is.na(subject_group_key) & subject_group_key %in% duplicate_subject_group],
    duplicated_sample_id = duplicate_original,
    display_name_problems = unique(c(original[display_bad], duplicate_display)),
    metadata_matrix_mismatch = list(metadata_only = missing_in_matrix, matrix_only = missing_in_metadata)
  )
}

format_sample_metadata_validation <- function(validation, include_incomplete_subject = TRUE) {
  if (is.null(validation) || !is.data.frame(validation$issues) || nrow(validation$issues) == 0) return("")
  issues <- validation$issues
  if (!include_incomplete_subject) issues <- issues[issues$Check != "Subject", , drop = FALSE]
  if (nrow(issues) == 0) return("")
  paste(sprintf("%s: %s", issues$Check, issues$Reason), collapse = " ")
}
