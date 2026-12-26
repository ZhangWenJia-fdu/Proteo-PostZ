# 从仓库根目录运行，所有输出均写入本次 R 会话的临时目录。
Sys.setenv(R_USER_CACHE_DIR = tempdir())
setwd("app")
source("app.R", encoding = "UTF-8")
set.seed(321)
x <- matrix(2^runif(360, -7, 12), 30, dimnames = list(paste0("P", 1:30), paste0("S", 1:12)))
x[1:3, 1:6] <- NA
x[2, 7] <- NA
x[3, ] <- NA
x[4, 1] <- 1
g <- make_group_info(colnames(x), rep(c("A", "B"), each = 6))
d <- tempfile()
dir.create(d)
path <- function(name) file.path(d, name)
check_error <- function(expr, msg) {
  e <- tryCatch({force(expr); NULL}, error = identity)
  stopifnot(inherits(e, "error"), grepl(msg, conditionMessage(e), fixed = TRUE))
}
check_error(transform_abundance(c(0, NA), "log2_raw"), "Observed zeros: 1")
check_error(transform_abundance(-0.5), "Negative")
check_error(transform_abundance(-1, "log2_raw"), "Negative")
check_error(transform_abundance(1, "invalid"), "Unknown")
stopifnot(identical(transform_abundance(c(0, NA_real_)), c(0, NA_real_)))
modes <- c("log2p1", "log2_raw", "already_log2")
for (m in modes) {
  for (bad in c(Inf, -Inf, NaN)) check_error(transform_abundance(bad, m), "NaN or infinity")
  z <- if (m == "already_log2") log2(x) else x
  expected <- if (m == "log2p1") log2(x + 1) else log2(x)
  stopifnot(identical(transform_abundance(z, m), expected))
  for (fraction in c(0.3, 0.5, 0.75)) {
    used <- prepare_plot_expr(z, m, fraction)
    stopifnot(identical(used, preprocess_expr(expected, FALSE, fraction)))
    if (m == "log2p1") stopifnot(identical(used, preprocess_expr(x, TRUE, fraction)))
  }
  qc <- run_quantitative_qc(z, g, d, abundance_mode = m)
  stopifnot(identical(qc$qc$log2_mat, expected), identical(qc$qc$missing_matrix, is.na(x)),
            all(file.size(qc$files) > 0))
  rank <- plot_rank_abundance(z, g, path("r.pdf"), path("r.csv"),
                              transform = if (m == "log2p1") "log2" else m)
  idx <- cbind(match(rank$ProteinID, rownames(x)), match(rank$Sample, colnames(x)))
  stopifnot(nrow(rank) == sum(!is.na(x)), identical(rank$Transformed_Abundance, expected[idx]),
            all(rank$Transform == abundance_labels[[m]]))
  for (method in c("pearson", "spearman")) {
    cc <- plot_correlation_heatmap(z, g, path("c.pdf"), path("c.csv"), method, abundance_mode = m)
    paired <- expected[rowSums(!is.na(expected)) >= 2, , drop = FALSE]
    stopifnot(isTRUE(all.equal(cc, cor(paired, method = method, use = "pairwise.complete.obs"))))
    cc <- plot_correlation_heatmap(z, g, path("legacy_cor.pdf"), path("legacy_cor.csv"), method,
                                   abundance_mode = m, missing_mode = "legacy")
    stopifnot(isTRUE(all.equal(cc, cor(preprocess_expr(expected, FALSE, 0.3), method = method))))
  }
  plot_expression_heatmap(z, g, path("e.pdf"), path("e.csv"), abundance_mode = m)
  hm <- readLines(path("e.csv"))
  if (m == "log2p1") {
    plot_expression_heatmap(x, g, path("legacy.pdf"), path("legacy.csv"))
    stopifnot(identical(hm, readLines(path("legacy.csv"))))
  }
  sm <- t(prepare_plot_expr(z, m, 0.5))
  out <- list(hm, run_pca_core(sm)$coordinates, run_umap_core(sm, 4, 0.1)$coordinates,
              run_tsne_core(sm, 2, 250)$coordinates)
  if (m == "log2_raw") ref <- out
  if (m == "already_log2") stopifnot(isTRUE(all.equal(out, ref)))
  cat("PASS:", m, "\n")
}
html <- as.character(ui)
for (id in abundance_ids) stopifnot(grepl(paste0(id, "_transform"), html, fixed = TRUE))
input_path <- path("standard.csv")
fixture <- x
fixture[4, 1] <- 0
write_matrix_csv(fixture, input_path, id_col = "FeatureID")
as_missing <- read_standard_matrix(input_path, "zero_is_missing")
as_value <- read_standard_matrix(input_path, "zero_is_value")
stopifnot(is.na(transform_abundance(as_missing$quantity, "log2_raw")[4, 1]))
check_error(transform_abundance(as_value$quantity, "log2_raw"), "Observed zeros: 1")
shiny::testServer(server, {
  session$setInputs(outdir = d, file_path = input_path, pca_transform = "log2_raw", qc_transform = "already_log2",
                    rank_transform = "log2", pca_min_valid = 0.5)
  stopifnot(plot_mode("pca") == "log2_raw", plot_mode("qc") == "already_log2",
            plot_mode("rank") == "log2p1", plot_mode("cor") == "log2p1")
  rv$data <- as_missing
  rv$groups <- setNames(rep(c("1", "2"), each = 6), colnames(x))
  for (id in abundance_ids) {
    files <- write_analysis_manifest(id, path("r.pdf"), path("r.csv"))
    prep <- jsonlite::read_json(files$json)$preprocessing
    stopifnot(prep$transformation == plot_mode(id),
              any(grepl(abundance_labels[[plot_mode(id)]], readLines(files$html), fixed = TRUE)))
  }
})
cat("PASS: UI and independent input settings\n")
