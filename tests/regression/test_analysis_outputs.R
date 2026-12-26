test_analysis_outputs <- function(ctx) {
  f <- make_binary_ml_fixture(seed = 707, n_features = 80, n_per_group = 6)
  g <- f$group_info
  record_test("quantitative_correlation", {
    d <- file.path(ctx$outputs, "cor")
    dir.create(d, recursive = TRUE)
    for (mode in c("original", "group", "hclust")) {
      render <- function(style, numbers) {
        stem <- file.path(d, paste(mode, style, sep = "_"))
        mat <- plot_correlation_heatmap(f$quantity, g, paste0(stem, ".pdf"), paste0(stem, ".csv"),
                                        order_mode = mode, style = style, show_numbers = numbers, width = 4, height = 4)
        expect_file_nonempty(paste0(stem, ".pdf"))
        exported <- data.table::fread(paste0(stem, ".csv"), data.table = FALSE)
        expect_true(nrow(exported) >= 1, "Correlation output is empty")
        expect_equal(exported$Sample, rownames(mat), "Correlation order differs from CSV")
        list(matrix = mat, ordered = exported, long = data.table::fread(paste0(stem, "_long.csv"), data.table = FALSE))
      }
      expect_equal(render("clean", TRUE), render("classic", FALSE), "Style changed correlations or sample order")
    }
  })
  record_test("quantitative_rank_cv", {
    d <- file.path(ctx$outputs, "rankcv")
    dir.create(d, recursive = TRUE)
    plot_rank_abundance(f$quantity, g, file.path(d, "rank.pdf"), file.path(d, "rank.csv"), width = 3, height = 3)
    plot_cv_ridges(f$quantity, g, file.path(d, "cv.pdf"), file.path(d, "cv.csv"), width = 3, height = 3)
    expect_file_nonempty(file.path(d, "rank.pdf"))
    expect_file_nonempty(file.path(d, "cv.pdf"))
    cv <- data.table::fread(file.path(d, "cv.csv"), data.table = FALSE)
    med <- data.table::fread(file.path(d, "cv_median.csv"), data.table = FALSE)
    layers <- ggplot2::ggplot_build(cv_ridge_plot(cv, med, rev(levels(g$Group)), 60, "npg", 3, 3))$data
    expect_equal(layers[[3]]$x, med$MedianCV, "CV markers differ from exported medians")
    expect_equal(layers[[3]]$y, match(med$Group, levels(g$Group)) - 1, "CV markers do not follow groups")
    expect_true(all(layers[[3]]$yend >= layers[[3]]$y), "CV marker extends below baseline")
  })
  record_test("differential_limma", { d <- file.path(ctx$outputs, "volcano"); dir.create(d, recursive = TRUE); run_volcano(f$quantity, g, "A", "B", file.path(d, "volcano.pdf"), file.path(d, "volcano.csv"), test_method = "limma", width = 3, height = 3); expect_file_nonempty(file.path(d, "volcano.pdf")); x <- data.table::fread(file.path(d, "volcano.csv"), data.table = FALSE); expect_columns_include(x, c("ProteinID", "log2FC")) })
  record_test("heatmap_expression", { d <- file.path(ctx$outputs, "heatmap"); dir.create(d, recursive = TRUE); plot_expression_heatmap(f$quantity, g, file.path(d, "expression.pdf"), file.path(d, "expression.csv"), top_n = 20, row_cluster = "none", col_cluster = "none", width = 3, height = 3); expect_file_nonempty(file.path(d, "expression.pdf")) })
  record_test("annotation_offline", { d <- file.path(ctx$outputs, "annotation"); dir.create(d, recursive = TRUE); ann <- data.frame(Accession = rownames(f$quantity)[1:10], GRAVY = seq(-1, 1, length.out = 10), TM_helices = 0:9, MW = 50:59, pI = 6:15, Length = 100:109, Subcellular_class = rep(c("Cytosol", "Membrane"), 5)); af <- file.path(ctx$fixtures, "annotation.csv"); data.table::fwrite(ann, af); sets <- list(A = rownames(f$quantity)[1:10], B = rownames(f$quantity)[11:20]); run_physicochemical(sets, af, d, width = 3, height = 3); expect_true(length(list.files(d, pattern = "[.]pdf$")) > 0, "Annotation PDF missing") })
}
