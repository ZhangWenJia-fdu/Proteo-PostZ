# 从仓库根目录运行。两套丰度的排序、缺失位置和列顺序均不同。
Sys.setenv(R_USER_CACHE_DIR = tempdir())
setwd("app")
source("app.R", encoding = "UTF-8")
d <- tempfile()
dir.create(d)
report <- file.path(d, "report.tsv")
raw <- data.frame(PG.ProteinNames = c("P", "P", "Z"), PG.ProteinAccessions = c("K1", "K2", "K3"),
                  PG.Genes = c("X", "Y", "Z"), A.PG.Quantity = c(0, 9, 3), B.PG.Quantity = c(4, 2, NA),
                  B.PG.IBAQ = c(NA, 23, 17), A.PG.IBAQ = c(11, NA, 51))
data.table::fwrite(raw, report, sep = "\t")
csv <- file.path(d, "rank", "rank_abundance_data.csv")
pdf_path <- file.path(d, "rank", "rank_abundance.pdf")
manifest <- function() jsonlite::read_json(file.path(d, "analysis_manifest.json"), simplifyVector = TRUE)
shiny::testServer(server, {
  session$setInputs(outdir = d, file_path = report, input_family = "dia", dia_format = "auto",
                    row_id = "protein_name", rank_w_pt = 240, rank_h_pt = 240, rank_palette = "npg",
                    rank_export_csv = TRUE, rank_transform = "log2", load_data = 1)
  stopifnot(identical(rv$data$software, "Spectronaut"), grepl("PG.IBAQ", output$rank_metric_ui$html, fixed = TRUE))
  original <- rv$data
  session$setInputs(sample_name_1 = "Alpha", run_rank = 1)
  q <- data.table::fread(csv)
  stopifnot(grepl("PG.Quantity", pdftools::pdf_text(pdf_path), fixed = TRUE))
  stopifnot(identical(q$Raw_Abundance, c(9L, 3L, 0L, 4L, 2L)), all(q$Metric == "PG.Quantity"),
            manifest()$analysis$parameters$metric == "PG.Quantity", file.size(pdf_path) > 0)
  session$setInputs(rank_metric = "PG.IBAQ", run_rank = 2)
  z <- data.table::fread(csv)
  stopifnot(grepl("PG.IBAQ", pdftools::pdf_text(pdf_path), fixed = TRUE))
  stopifnot(identical(z$Raw_Abundance, c(51L, 11L, 23L, 17L)),
            identical(z$ProteinID, c("Z", "P", "P.1", "Z")), identical(z$Rank, c(1L, 2L, 1L, 2L)),
            identical(z$Sample, c("Alpha", "Alpha", "B", "B")),
            isTRUE(all.equal(z$Transformed_Abundance, log2(z$Raw_Abundance + 1))),
            all(z$Metric == "PG.IBAQ"), manifest()$analysis$parameters$metric == "PG.IBAQ",
            identical(rv$data, original), identical(original$qualitative, original$ibaq),
            length(rv$preview_files$rank) == 1L, file.exists(rv$preview_files$rank))
  session$setInputs(rank_metric = "PG.Quantity", run_rank = 3)
  stopifnot(identical(as.data.frame(data.table::fread(csv)), as.data.frame(q)))
  session$setInputs(rank_metric = "PG.IBAQ", rank_export_csv = FALSE, run_rank = 4)
  stopifnot(!file.exists(csv), grepl("PG.IBAQ", pdftools::pdf_text(pdf_path), fixed = TRUE))
  # 换成标准矩阵，即使浏览器仍发送旧选项也不能改变数据或导出结构。
  standard <- file.path(d, "standard.csv")
  write_matrix_csv(original$quantity, standard, id_col = "FeatureID")
  session$setInputs(input_family = "standard_matrix", standard_zero_mode = "zero_is_value",
                    file_path = standard, load_data = 2, rank_metric = "PG.IBAQ")
  session$setInputs(rank_export_csv = TRUE, run_rank = 5)
  other <- data.table::fread(csv)
  stopifnot(is.null(output$rank_metric_ui), is.null(rank_metric()), !"Metric" %in% names(other),
            identical(other$Raw_Abundance, q$Raw_Abundance), is.null(manifest()$analysis$parameters$metric))
})
cat("PASS: Spectronaut rank metric selection and isolation\n")
