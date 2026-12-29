# 从仓库根目录运行。构造与定量独立的鉴定证据及异常输入。
Sys.setenv(R_USER_CACHE_DIR = tempdir())
setwd("app")
source("app.R", encoding = "UTF-8")
source("../tests/helpers/synthetic_canonical_data.R")
source("../tests/helpers/synthetic_format_writers.R")
source("../tests/helpers/regression_helpers.R")
root <- tempfile()
dir.create(root)
f <- make_canonical_fixture(101, 80, 12)
f$qualitative[1:4, 1] <- c(1, NA, 1, NA)
f$quantity[1:4, 1] <- c(0, 2, 3, 0)
path <- file.path(root, "fixture.tsv")
load_case <- function(x) {
  data.table::fwrite(x, path, sep = "\t")
  load_input_dataset(path, "dda", "auto", "d", "protein_name")
}
for (kind in c("maxquant", "fragpipe", "peaks_db")) {
  get(paste0("write_synthetic_", kind))(f, path)
  a <- read_result_file(path)
  a[[switch(kind, maxquant = "MS/MS count", fragpipe = "Combined Spectral Count", peaks_db = "Coverage(%)")]] <- 99
  if (kind == "fragpipe") {
    a[["Sample1 Unique Spectral Count"]] <- 99
    a[["Sample1 Total Spectral Count"]] <- 99
  }
  z <- load_case(a)
  q <- z$dda_evidence$quantity_columns
  i <- z$dda_evidence$identification_columns
  stopifnot(z$dda_evidence$mode == "full", identical(z$samples, f$samples),
            identical(unname(is.na(z$qualitative)), unname(is.na(f$qualitative))),
            identical(unname(z$quantity[1:4, 1]), c(NA, 2, 3, NA_real_)))
  shuffled <- load_case(a[c(setdiff(names(a), i), rev(i))])
  stopifnot(identical(z$qualitative, shuffled$qualitative), identical(z$quantity, shuffled$quantity))
  only <- function(x) {
    y <- load_case(x)
    stopifnot(y$dda_evidence$mode == "quantification_only", identical(y$quantity, z$quantity),
              all(is.na(y$qualitative)), all(is.na(y$counts$Identified_Protein_Count)))
  }
  only(a[setdiff(names(a), i)])
  only(a[setdiff(names(a), i[1])])
  b <- a
  names(b)[match(i[1], names(b))] <- tolower(i[1])
  only(b)
  b <- a
  names(b)[match(i[1], names(b))] <- i[2]
  only(b)
  b <- a
  b[[sub("Sample1", "Extra", i[1])]] <- 1
  only(b)
  for (bad in list(-1, NA, "invalid", Inf, "2;3", if (kind == "peaks_db") 101 else 0.5)) {
    b <- a
    b[[i[1]]][1] <- bad
    only(b)
  }
  b <- a
  b[[i[1]]] <- 0
  stopifnot(load_case(b)$counts$Identified_Protein_Count[1] == 0)
  if (kind == "peaks_db") {
    b[[i[1]]][1] <- 12.5
    stopifnot(load_case(b)$qualitative[1, 1] == 12.5)
  }
  rejected <- function(x) stopifnot(inherits(try(load_case(x), silent = TRUE), "try-error"))
  b <- a
  names(b)[match(q[1], names(b))] <- q[2]
  rejected(b)
  b <- a
  names(b)[match(q[1], names(b))] <- switch(kind, maxquant = "LFQ intensity ", fragpipe = " MaxLFQ Intensity", peaks_db = "Area ")
  rejected(b)
  for (bad in list(-2, Inf, "invalid")) {
    b <- a
    b[[q[1]]][1] <- bad
    rejected(b)
  }
  b <- a
  b[q] <- 0
  rejected(b)
  cat("PASS:", kind, "pairing and validation\n")
}

# 使用同一输出根目录，核查确认、取消、历史结果隔离与恢复。
write_synthetic_maxquant(f, path)
full <- read_result_file(path)
partial <- full[setdiff(names(full), "MS/MS count Sample1")]
dest <- file.path(root, "out")
shiny::testServer(server, {
  session$setInputs(file_path = path, input_family = "dda", dda_format = "auto",
                    row_id = "protein_name", outdir = dest, load_data = 1)
  old <- file.path(dest, "protein_sample_qualitative_matrix.csv")
  stopifnot(file.exists(old), identical(rv$data$dda_evidence$mode, "full"))
  saved <- tools::md5sum(old)
  data.table::fwrite(partial, path, sep = "\t")
  session$setInputs(load_data = 2)
  stopifnot(is.null(rv$data), !is.null(pending_dda()))
  session$setInputs(cancel_dda = 1)
  stopifnot(is.null(rv$data), is.null(pending_dda()))
  session$setInputs(load_data = 3)
  session$setInputs(accept_dda = 1)
  stopifnot(quant_only(), length(rv$data$samples) == 12, identical(saved, tools::md5sum(old)),
            file.exists(file.path(outdir(), "protein_sample_quantity_matrix.csv")),
            !file.exists(file.path(outdir(), basename(old))), active_count_column() == "Quantified_Protein_Count",
            inherits(try(make_sets(1), silent = TRUE), "try-error"))
  session$setInputs(run_venn = 1, run_upset = 1, run_phys = 1)
  for (id in c("venn", "upset", "phys")) stopifnot(grepl("unavailable", rv$status[[id]]))
  session$setInputs(idbar_w_pt = 250, idbar_h_pt = 250, idbar_palette = "npg",
                    idbar_export_csv = TRUE, run_idbar = 1)
  info <- jsonlite::read_json(file.path(outdir(), "analysis_manifest.json"))$input$dda_evidence
  stopifnot(info$confirmed, info$mode == "quantification_only", grepl("Sample1", info$problem))
  session$setInputs(load_data = 4)
  data.table::fwrite(full, path, sep = "\t")
  session$setInputs(accept_dda = 2)
  stopifnot(is.null(rv$data), grepl("changed", rv$load_error))
  session$setInputs(load_data = 5)
  stopifnot(!quant_only(), identical(rv$data$dda_evidence$mode, "full"), length(make_sets(1)) > 0)
})
cat("PASS: confirmation, cancellation, isolation and reload\n")
