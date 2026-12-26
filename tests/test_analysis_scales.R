# 从仓库根目录执行。对照普通 log2 和预转换输入，并独立复算统计量。
Sys.setenv(R_USER_CACHE_DIR = tempdir())
source("tests/helpers/synthetic_canonical_data.R", encoding = "UTF-8")
setwd("app")
source("app.R", encoding = "UTF-8")
set.seed(419)
d <- tempfile()
dir.create(d)
x <- matrix(2^rnorm(480), 40, dimnames = list(paste0("P", 1:40), paste0("S", 1:12)))
x[1, 1] <- 1
x[2, 2] <- NA
x[1:10, 7:12] <- 2 * x[1:10, 7:12]
y <- log2(x)
groups <- rep(c("A", "B"), each = 6)
g <- make_group_info(colnames(x), groups)
meta <- data.frame(original_name = colnames(x), display_name = colnames(x),
                   group_suffix = groups, group = groups, Subject = NA_character_)
close_num <- function(a, b) stopifnot(length(a) > 0, isTRUE(all.equal(unname(a), unname(b), tolerance = 1e-9)))
reject <- function(expr) stopifnot(inherits(try(expr, silent = TRUE), "try-error"))
for (mode in c("log2_raw", "already_log2")) {
  z <- if (mode == "log2_raw") x else y
  obs <- data.frame(AnalysisID = "P1", Group = groups, Quantity = z[1, ], Subject = rep(1:6, 2),
                    DisplayScale = mode, DisplayValue = protein_explorer_display_values(z[1, ], mode))
  for (paired in c(FALSE, TRUE)) {
    res <- if (paired) protein_explorer_paired_test(obs, "A", "B") else protein_explorer_unpaired_test(obs, "A", "B")
    close_num(res$P.Value, t.test(y[1, 7:12], y[1, 1:6], paired = paired)$p.value)
    stopifnot(is.na(res$RawLog2MeanRatio) == (mode == "already_log2"))
  }
  out <- file.path(d, "volcano.csv")
  volcano <- function(fc, method) run_volcano(z, g, "A", "B", file.path(d, "v.pdf"), out,
    fc_method = fc, test_method = method, abundance_mode = mode)
  volcano("log2_then_diff", "ttest")
  tab <- read.csv(out)
  close_num(tab$log2FC, rowMeans(y[, 7:12]) - rowMeans(y[, 1:6], na.rm = TRUE))
  close_num(tab$P.Value, apply(y, 1, function(v) t.test(v[7:12], v[1:6])$p.value))
  if (mode == "already_log2") {
    stopifnot(all(is.na(tab$MeanA_Raw)))
    reject(volcano("ratio_then_log2", "ttest"))
  } else {
    volcano("ratio_then_log2", "ttest")
    close_num(read.csv(out)$log2FC, log2(rowMeans(x[, 7:12]) / rowMeans(x[, 1:6], na.rm = TRUE)))
  }
  volcano("log2_then_diff", "limma")
  design <- build_group_design(meta, colnames(x), group_order = c("A", "B"))
  input <- prepare_da_input(z, meta, scale = if (mode == "log2_raw") "raw_log2" else mode, zero_mode = "zero_is_value")
  stopifnot(identical(input$fit_input, y), input$provenance$output_scale == "log2")
  fit <- fit_da_limma(input, design, list(da_pair_contrast(design, "B", "A", "C001")))
  oracle <- limma::eBayes(limma::lmFit(y, model.matrix(~factor(groups))))
  stopifnot(all(fit$results$EffectScale == "log2"))
  close_num(fit$results$Effect, oracle$coefficients[, 2])
  close_num(fit$results$P.Value, oracle$p.value[, 2])
  close_num(fit$results$adj.P.Val, p.adjust(oracle$p.value[, 2], "BH"))
  close_num(read.csv(out)$P.Value, oracle$p.value[, 2])
  folder <- file.path(d, paste0("da-", mode))
  dir.create(folder)
  da2_write_result_exports(fit, folder, "C001")
  result_file <- list.files(folder, "C001_results[.]csv$", full.names = TRUE)
  stopifnot(length(result_file) == 1, all(read.csv(result_file)$EffectScale == "log2"))
  close_num(read.csv(result_file)$Effect, oracle$coefficients[, 2])
}
reject(prepare_da_input(x * 0, meta, scale = "raw_log2", zero_mode = "zero_is_value"))
cat("PASS Explorer, Volcano, limma oracle\n")
f <- make_binary_ml_fixture(seed = 2026, n_features = 320, n_per_group = 12)
tr <- make_trajectory_fixture(seed = 404, n_features = 260, n_per_stage = 6)
# 原轨迹夹具含有效零，先验证阻断，再用严格正值的合成子集比较路径。
reject(run_slingshot_pseudotime(tr$quantity, tr$group_info, d, abundance_mode = "log2_raw"))
tr$quantity <- tr$quantity[rowSums(tr$quantity == 0, na.rm = TRUE) == 0, , drop = FALSE]
for (mode in c("log2_raw", "already_log2")) {
  folder <- file.path(d, mode)
  dir.create(folder)
  input <- function(z) if (mode == "log2_raw") z else log2(z)
  a <- run_feature_selection(input(f$quantity), f$group_info, folder, top_n = 20, rf_ntree = 40,
    seed = 2026, split_mode = "cross_validation_only", stability_repeats = 3,
    stability_top_var_n = 100, abundance_mode = mode)
  run_slingshot_pseudotime(input(tr$quantity), tr$group_info, folder, reduction = "PCA",
    start_group = "Stage1", end_group = "Stage4", top_n = 5, abundance_mode = mode)
  outputs <- list.files(folder, "stability_selection[.]csv$|combined_stability_scores[.]csv$|slingshot_sample_pseudotime[.]csv$", full.names = TRUE)
  stopifnot(length(outputs) >= 4)
  result <- list(a, lapply(outputs, read.csv))
  if (mode == "log2_raw") ref <- result else stopifnot(isTRUE(all.equal(result, ref)))
}
cat("PASS RF, L1, union, stability and Slingshot\n")
shiny::testServer(server, {
  session$setInputs(da2_engine = "limma", da2_scale = "raw_log2")
  stopifnot(grepl("raw_log2", output$da2_scale_control$html, fixed = TRUE))
  session$setInputs(da2_engine = "proDA")
  stopifnot(!grepl("raw_log2", output$da2_scale_control$html, fixed = TRUE))
  # 总清单使用完成运行的尺度，记录特征来源与覆盖选项。
  input_path <- file.path(d, "matrix.csv")
  write_matrix_csv(x, input_path, id_col = "FeatureID")
  session$setInputs(outdir = d, file_path = input_path, explorer_scale = "raw",
                    da2_engine = "limma", da2_scale = "raw_linear")
  rv$data <- read_standard_matrix(input_path, "zero_is_value")
  rv$groups <- setNames(groups, colnames(x))
  session$flushReact()
  rv$ml_results <- list(rf = "P1", l1 = "P2", rfl1 = NULL)
  rv$ml_modes <- list(rf = "log2_raw", l1 = "already_log2")
  session$setInputs(feature_hm_source = "rf", feature_hm_transform = "inherit",
                    feature_umap_source = "union", feature_umap_transform = "inherit")
  stopifnot(plot_mode("feature_hm") == "log2_raw")
  reject(plot_mode("feature_umap"))
  session$setInputs(feature_umap_transform = "already_log2")
  stopifnot(plot_mode("feature_umap") == "already_log2")
  rv$da2_result <- fit
  for (id in c("da2", "explorer", "feature_umap", "feature_hm")) {
    files <- write_analysis_manifest(id, file.path(d, "v.pdf"), out)
    prep <- jsonlite::read_json(files$json)$preprocessing
    stopifnot(any(grepl(prep$label, readLines(files$html), fixed = TRUE)))
    if (id %in% c("da2", "explorer")) stopifnot(prep$imputation == "none")
    if (id == "da2") stopifnot(prep$label == "Already log2")
    if (id == "explorer") stopifnot(prep$label == "Raw abundance")
    if (id == "feature_umap") stopifnot(prep$scale_choice == "already_log2",
      prep$selection_scales$rf == "log2_raw", prep$selection_scales$l1 == "already_log2")
    if (id == "feature_hm") stopifnot(prep$scale_choice == "inherit", prep$transformation == "log2_raw")
  }
})
cat("PASS feature scale inheritance and mixed union guard\n")
