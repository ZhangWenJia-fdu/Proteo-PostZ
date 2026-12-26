test_input_and_design_contracts <- function(ctx) {
  f <- ctx$canonical
  expect_error <- function(expr, pattern, message) {
    got <- tryCatch({ force(expr); "" }, error = function(e) conditionMessage(e))
    expect_true(nzchar(got) && grepl(pattern, got, fixed = TRUE), paste(message, "Actual:", got))
  }
  metadata <- function(subject = c("S01", "S01", "S02", "S02"), display = paste0("Display", 1:4), groups = c("GroupA", "GroupB", "GroupA", "GroupB")) {
    data.frame(
      original_name = paste0("Original", 1:4), display_name = display,
      group_suffix = sub("^Group", "", groups), group = groups,
      Subject = subject, stringsAsFactors = FALSE
    )
  }

  specs <- list(
    diann = function(p) { write_synthetic_diann(f, p); extract_protein_data(p, "DIANN", "d", "protein_name") },
    spectronaut = function(p) { write_synthetic_spectronaut(f, p); extract_protein_data(p, "Spectronaut", "d", "protein_name") },
    fragpipe = function(p) { write_synthetic_fragpipe(f, p); extract_dda_protein_data(p, "fragpipe", "protein_name") },
    peaks = function(p) { write_synthetic_peaks_db(f, p); extract_dda_protein_data(p, "peaks", "protein_name") },
    maxquant = function(p) { write_synthetic_maxquant(f, p); extract_dda_protein_data(p, "maxquant", "protein_name") }
  )
  for (id in names(specs)) {
    record_test(paste0("t1_source_metadata_", id), {
      path <- file.path(ctx$fixtures, paste0("t1_source_", id, ".tsv"))
      dat <- specs[[id]](path)
      expect_columns_include(dat$meta, c("SourceRowID", "SourceProteinGroup", "SourceAccessions", "SourceGenes"), paste(id, "source metadata missing"))
      expect_equal(dat$meta$SourceRowID, as.character(seq_len(nrow(dat$meta))), paste(id, "source row IDs are not aligned to retained rows"))
      expect_equal(nrow(dat$meta), nrow(dat$quantity), paste(id, "source metadata row count differs"))
      expect_equal(dat$meta$AnalysisID, rownames(dat$quantity), paste(id, "source metadata does not follow AnalysisID order"))
    })
  }

  record_test("source_metadata_after_blank_row_filter", {
    path <- file.path(ctx$fixtures, "t1_source_blank_row.tsv")
    raw <- data.frame(
      `Protein.Group` = c("GROUP_A", "GROUP_BLANK", "GROUP_C"),
      `Protein.Ids` = c("ACC_A", "ACC_BLANK", "ACC_C"),
      `Protein.Names` = c("PROT_A", NA_character_, "PROT_C"),
      Genes = c("GENE_A", "GENE_BLANK", "GENE_C"),
      `Sample1.d` = c(10, 20, 30), `Sample2.d` = c(11, 21, 31),
      check.names = FALSE, stringsAsFactors = FALSE
    )
    data.table::fwrite(raw, path, sep = "\t", na = "")
    dat <- extract_protein_data(path, "DIANN", "d", "protein_name")
    expect_equal(dat$meta$SourceRowID, c("1", "3"), "Blank RowID filter changed source row alignment")
    expect_equal(dat$meta$SourceProteinGroup, c("GROUP_A", "GROUP_C"), "Source group did not follow the retained row")
    expect_equal(dat$meta$SourceAccessions, c("ACC_A", "ACC_C"), "Source accession did not follow the retained row")
    expect_equal(dat$meta$SourceGenes, c("GENE_A", "GENE_C"), "Source gene did not follow the retained row")
    expect_equal(dat$quantity[, "Sample1"], c(10, 30), "Blank RowID filter changed retained quantitative rows")
  })

  record_test("subject_metadata_validation", {
    meta <- metadata()
    v <- validate_sample_metadata(meta, matrix_sample_ids = meta$original_name)
    expect_true(isTRUE(v$valid), "Valid Subject metadata was rejected")
    expect_true(isTRUE(v$valid_for_subject), "Valid Subject metadata is not subject-ready")
    expect_columns_include(v$sample_metadata, "Subject", "Subject was not retained")
    expect_equal(v$sample_metadata$Subject, meta$Subject, "Subject values changed during normalization")
    edited <- meta
    edited$display_name <- paste0("Renamed", 1:4)
    edited_v <- validate_sample_metadata(edited, matrix_sample_ids = edited$original_name)
    expect_equal(edited_v$sample_metadata$Subject, meta$Subject, "Subject was not bound to immutable original_name")
    old <- make_group_info(meta$display_name, meta$group)
    expect_equal(colnames(old), c("Sample", "Group"), "Legacy group_info contract changed")
    expect_equal(as.character(old$Sample), meta$display_name, "Legacy Sample labels changed")
  })

  record_test("subject_blank_and_duplicate_validation", {
    meta <- metadata(subject = c("S01", " ", "S02", "S02"), groups = c("GroupA", "GroupB", "GroupA", "GroupA"))
    v <- validate_sample_metadata(meta, matrix_sample_ids = meta$original_name)
    expect_true(!isTRUE(v$valid_for_subject), "Blank or duplicate Subject metadata was accepted")
    expect_true(any(v$issues$Check == "Subject"), "Blank Subject was not reported")
    expect_true(any(v$issues$Check == "SubjectGroup"), "Duplicate Subject x Group was not reported")
    expect_equal(v$sample_metadata$Subject[2], NA_character_, "Blank Subject was not normalized to missing")
  })

  record_test("identity_and_display_validation", {
    meta <- metadata(display = c("Shown", "Shown", "Shown3", "Shown4"))
    meta$original_name[2] <- meta$original_name[1]
    v <- validate_sample_metadata(meta, matrix_sample_ids = c("Original1", "Original2", "Original3", "Original4"))
    expect_true(any(v$issues$Check == "SampleID"), "Duplicated SampleID was not reported")
    expect_true(any(v$issues$Check == "DisplayName"), "Duplicated display name was not reported")
    mismatch <- validate_sample_metadata(metadata(), matrix_sample_ids = c("Original1", "Original3", "Other"))
    expect_true(any(mismatch$issues$Check == "MetadataMatrix"), "Metadata/matrix mismatch was not reported")
    expect_true(length(mismatch$metadata_matrix_mismatch$matrix_only) == 1L, "Matrix-only mismatch detail was not retained")
  })

  record_test("prepare_da_input_non_imputed", {
    meta <- data.frame(
      original_name = paste0("Original", 1:4), display_name = paste0("Shown", 1:4),
      group_suffix = c("A", "A", "B", "B"), group = c("GroupA", "GroupA", "GroupB", "GroupB"),
      Subject = NA_character_, stringsAsFactors = FALSE
    )
    source <- matrix(c(0, 1, NA, 2, NA, NA, NA, NA, 1, NA, 2, NA), nrow = 3, byrow = TRUE,
      dimnames = list(c("P_zero", "P_all_missing", "P_boundary"), meta$original_name))
    before <- source
    dat <- list(quantity = source, missingness_mode = "zero_is_value", input_source = "standard_matrix")
    result <- prepare_da_input(dat, meta, scale = "raw_linear", min_valid_fraction = 0)
    expect_equal(source, before, "prepare_da_input mutated the source matrix")
    expect_equal(result$eligible_proteins, c("P_zero", "P_boundary"), "All-missing rows were not removed")
    expect_equal(result$fit_input["P_zero", "Original1"], 0, "Observed raw zero did not remain zero after log2(x+1)")
    expect_true(is.na(result$fit_input["P_zero", "Original3"]), "Imported NA became an observed value")
    expect_true(any(result$excluded_proteins$AnalysisID == "P_all_missing"), "All-missing exclusion was not recorded")
    expect_equal(result$provenance$transform, "log2(x + 1)", "Raw transform provenance missing")
    expect_equal(result$provenance$normalization$method, "none", "Unexpected normalization provenance")
    expected_mask <- is.na(source)
    expect_equal(result$imported_missing_mask, expected_mask, "Imported missing mask was not preserved")
  })

  record_test("prepare_da_input_valid_fraction_full_universe", {
    meta <- data.frame(original_name = paste0("S", 1:4), display_name = paste0("D", 1:4), group_suffix = c("A", "A", "B", "B"), group = c("A", "A", "B", "B"), Subject = NA_character_, stringsAsFactors = FALSE)
    source <- matrix(c(1, NA, 2, NA, 1, 2, 3, 4), nrow = 2, byrow = TRUE, dimnames = list(c("P_one_each_group", "P_all"), meta$original_name))
    result <- prepare_da_input(source, meta, scale = "raw_linear", zero_mode = "zero_is_value", min_valid_fraction = 0.5)
    expect_equal(result$eligible_proteins, c("P_one_each_group", "P_all"), "Valid fraction was incorrectly required within each group")
    result_high <- prepare_da_input(source, meta, scale = "raw_linear", zero_mode = "zero_is_value", min_valid_fraction = 0.75)
    expect_equal(result_high$eligible_proteins, "P_all", "Valid fraction boundary did not use the full sample universe")
    expect_true(any(result_high$excluded_proteins$ExclusionReason == "valid_fraction_below_0.75"), "Valid-fraction exclusion reason missing")
  })

  record_test("prepare_da_input_already_log2_and_invalid_raw", {
    meta <- data.frame(original_name = c("S1", "S2"), display_name = c("D1", "D2"), group_suffix = c("A", "B"), group = c("A", "B"), Subject = NA_character_, stringsAsFactors = FALSE)
    logged <- matrix(c(-2, 0, 1, NA), nrow = 2, byrow = TRUE, dimnames = list(c("P_negative", "P_na"), meta$original_name))
    result <- prepare_da_input(logged, meta, scale = "already_log2", zero_mode = "zero_is_value")
    expect_equal(result$fit_input, logged, "Already-log2 input was transformed or imputed")
    expect_equal(colnames(result$fit_input), meta$original_name, "DA fit input did not retain immutable original sample identities")
    expect_equal(result$provenance$transform, "none_already_log2", "Already-log2 provenance missing")
    raw_negative <- matrix(c(-1, 2), nrow = 1, dimnames = list("P_bad", c("S1", "S2")))
    expect_error(prepare_da_input(raw_negative, meta, scale = "raw_linear", zero_mode = "zero_is_value"), "Raw linear abundance cannot contain negative", "Negative raw input was not rejected")
    nonfinite <- matrix(c(1, Inf), nrow = 1, dimnames = list("P_inf", c("S1", "S2")))
    expect_error(prepare_da_input(nonfinite, meta, scale = "raw_linear", zero_mode = "zero_is_value"), "non-finite observed", "Non-finite raw input was not rejected")
    expect_error(prepare_da_input(logged, meta, scale = "already_log2", zero_mode = "zero_is_value", normalization = "median"), "normalization='none' only", "Unsupported normalization was not rejected")
    expect_error(prepare_da_input(logged, meta, scale = "already_log2", zero_mode = "zero_is_value", upstream_imputed = TRUE), "non-imputed", "Imputed input was not rejected")
  })
  TRUE
}
