# Frozen V2.1 legacy import expectations for T1 metadata-additive changes.
# These checks intentionally compare parser output with the unchanged source
# fixture semantics before any T1 implementation code is modified.
test_legacy_import_reference <- function(ctx) {
  f <- ctx$canonical
  expected_row_ids <- function(kind) {
    if (kind %in% c("diann", "spectronaut", "fragpipe", "maxquant")) f$meta$ProteinName else if (kind %in% c("peaks_db", "peaks_lfq")) f$meta$ProteinID else rownames(f$quantity)
  }
  expected_matrix <- function(kind) {
    out <- f$quantity
    if (kind %in% c("maxquant", "fragpipe", "peaks_db", "peaks_lfq")) out[out == 0] <- NA_real_
    rownames(out) <- expected_row_ids(kind)
    out
  }
  expected_ident <- function(kind) {
    if (kind %in% c("spectronaut", "fragpipe", "peaks_db", "maxquant")) {
      if (kind == "spectronaut") return(ifelse(is.na(f$qualitative), NA_real_, 1))
      if (kind %in% c("fragpipe", "maxquant")) return(ifelse(is.na(f$qualitative), NA_real_, 1))
      return(ifelse(is.na(f$qualitative), NA_real_, 10))
    }
    expected_matrix(kind)
  }
  assert_import <- function(dat, kind, expected_samples = f$samples) {
    expected <- expected_matrix(kind)
    expect_equal(dim(dat$quantity), dim(expected), paste(kind, "golden dimensions changed"))
    expect_equal(rownames(dat$quantity), rownames(expected), paste(kind, "golden row order changed"))
    expect_equal(colnames(dat$quantity), expected_samples, paste(kind, "golden sample order changed"))
    expect_equal(dat$quantity, expected, paste(kind, "golden quantitative values or NA mask changed"))
    expect_equal(dat$meta$AnalysisID, rownames(expected), paste(kind, "golden AnalysisID changed"))
    expect_equal(dat$counts$Quantified_Protein_Count, colSums(!is.na(expected)), paste(kind, "golden quantitative counts changed"))
    if (kind == "spectronaut") expect_equal(dat$qualitative, expected_ident(kind), paste(kind, "golden qualitative values changed"))
    if (kind %in% c("fragpipe", "peaks_db", "maxquant")) expect_equal(dat$qualitative, expected_ident(kind), paste(kind, "golden identification values changed"))
  }

  diann_path <- file.path(ctx$fixtures, "t1_golden_diann.d.tsv")
  write_synthetic_diann(f, diann_path)
  assert_import(extract_protein_data(diann_path, "DIANN", "d", "protein_name"), "diann")
  raw_path <- file.path(ctx$fixtures, "t1_golden_diann.raw.tsv")
  raw_dat <- as.data.frame(f$quantity, check.names = FALSE)
  names(raw_dat) <- paste0(names(raw_dat), ".raw")
  raw_dat <- cbind(`Protein.Group` = f$meta$ProteinID, `Protein.Ids` = f$meta$ProteinID, `Protein.Names` = f$meta$ProteinName, Genes = f$meta$Gene, raw_dat)
  data.table::fwrite(raw_dat, raw_path, sep = "\t", na = "")
  assert_import(extract_protein_data(raw_path, "DIANN", "raw", "protein_name"), "diann")

  sn_path <- file.path(ctx$fixtures, "t1_golden_spectronaut.tsv")
  write_synthetic_spectronaut(f, sn_path)
  assert_import(extract_protein_data(sn_path, "Spectronaut", "d", "protein_name"), "spectronaut")

  fp_path <- file.path(ctx$fixtures, "t1_golden_fragpipe.tsv")
  write_synthetic_fragpipe(f, fp_path)
  fp <- extract_dda_protein_data(fp_path, "fragpipe", "protein_name")
  assert_import(fp, "fragpipe", colnames(fp$quantity))

  pq_path <- file.path(ctx$fixtures, "t1_golden_peaks_db.tsv")
  write_synthetic_peaks_db(f, pq_path)
  peaks_db <- extract_dda_protein_data(pq_path, "peaks", "protein_name")
  assert_import(peaks_db, "peaks_db", colnames(peaks_db$quantity))

  pl_path <- file.path(ctx$fixtures, "t1_golden_peaks_lfq.tsv")
  write_synthetic_peaks_lfq(f, pl_path)
  peaks_lfq <- extract_dda_protein_data(pl_path, "peaks", "protein_name")
  assert_import(peaks_lfq, "peaks_lfq", colnames(peaks_lfq$quantity))

  mq_path <- file.path(ctx$fixtures, "t1_golden_maxquant.tsv")
  write_synthetic_maxquant(f, mq_path)
  assert_import(extract_dda_protein_data(mq_path, "maxquant", "protein_name"), "maxquant")

  for (mode in c("zero_is_value", "zero_is_missing")) {
    path <- file.path(ctx$fixtures, paste0("t1_golden_standard_", mode, ".csv"))
    write_synthetic_standard(f, path, ",")
    dat <- read_standard_matrix(path, mode)
    expected <- f$quantity
    if (mode == "zero_is_missing") expected[expected == 0] <- NA_real_
    expect_equal(dat$quantity, expected, paste(mode, "golden quantitative values or NA mask changed"))
    expect_equal(dat$meta$AnalysisID, rownames(expected), paste(mode, "golden AnalysisID changed"))
    expect_equal(dat$samples, f$samples, paste(mode, "golden sample order changed"))
    expect_equal(dat$counts$Quantified_Protein_Count, colSums(!is.na(expected)), paste(mode, "golden counts changed"))
  }
  TRUE
}
