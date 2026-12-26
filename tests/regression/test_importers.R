test_importers <- function(ctx) {
  f <- ctx$canonical
  record_test("spectronaut_sample_alignment_and_invalid_fields", {
    path <- file.path(ctx$fixtures, "column_alignment.tsv")
    raw <- data.frame(PG.ProteinNames = c("P1","P2"), PG.ProteinAccessions = c("K1","K2"),
                      PG.Genes = c("G1","G2"), A.PG.Quantity = c(0,3), B.PG.Quantity = c(5,7),
                      B.PG.IBAQ = c(NA,2), A.PG.IBAQ = c(1,NA))
    load <- function(x) {
      data.table::fwrite(x, path, sep = "\t")
      extract_protein_data(path, "Spectronaut")
    }
    z <- load(raw)
    expect_equal(z$quantity[,1], c(0,3), "Quantity changed")
    expect_equal(z$qualitative[,1], c(1,NA), "IBAQ did not follow sample keys")
    expect_equal(z$sample_column_map$IBAQ, c("A.PG.IBAQ", "B.PG.IBAQ"), "Original header mapping lost")
    for (i in c(4,7)) {
      bad <- raw
      names(bad)[i] <- paste0("[1] folder/B.d.PG.", if (i == 4) "Quantity" else "IBAQ")
      expect_true(grepl("duplicated", tryCatch(load(bad), error = conditionMessage)), "Ambiguous names accepted")
      bad <- raw
      bad[1,i] <- "invalid"
      expect_true(grepl("data row 1", tryCatch(load(bad), error = conditionMessage)), "Bad value silently made missing")
    }
  })
  writers <- list(
    importer_diann_basic = function(p) write_synthetic_diann(f, p),
    importer_spectronaut_basic = function(p) write_synthetic_spectronaut(f, p),
    importer_fragpipe_basic = function(p) write_synthetic_fragpipe(f, p),
    importer_peaks_db_basic = function(p) write_synthetic_peaks_db(f, p),
    importer_peaks_lfq_basic = function(p) write_synthetic_peaks_lfq(f, p),
    importer_maxquant_basic = function(p) write_synthetic_maxquant(f, p)
  )
  for (id in names(writers)) {
    record_test(id, {
      path <- file.path(ctx$fixtures, paste0(id, ".tsv"))
      writers[[id]](path)
      dat <- if (grepl("diann", id)) extract_protein_data(path, "DIANN", "d", "protein_name") else if (grepl("spectronaut", id)) extract_protein_data(path, "Spectronaut", "d", "protein_name") else extract_dda_protein_data(path, if (grepl("fragpipe", id)) "fragpipe" else if (grepl("peaks", id)) "peaks" else "maxquant", "protein_name")
      expect_equal(dim(dat$quantity), dim(f$quantity), paste(id, "dimensions differ"))
      expect_equal(dat$samples, f$samples, paste(id, "sample names differ"))
      expect_equal(length(rownames(dat$quantity)), nrow(f$quantity), paste(id, "feature identifiers missing"))
    })
  }
  for (sep in c(",", "\t")) {
    record_test(paste0("importer_standard_", if (sep == ",") "csv" else "tsv"), {
      path <- file.path(ctx$fixtures, paste0("standard.", if (sep == ",") "csv" else "tsv"))
      write_synthetic_standard(f, path, sep)
      dat <- read_standard_matrix(path, "zero_is_value")
      expect_equal(dim(dat$quantity), dim(f$quantity), "Standard dimensions differ")
      expect_equal(dat$samples, f$samples, "Standard sample names differ")
    })
  }
}
