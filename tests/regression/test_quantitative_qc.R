test_quantitative_qc <- function(ctx) {
  record_test("qc_group_specific_missingness", {
    q <- run_quantitative_qc(ctx$canonical$quantity, ctx$canonical$group_info, file.path(ctx$outputs, "qc"), heatmap_top_n = 20, width = 4, height = 3, heatmap_width = 5, heatmap_height = 6)
    pdfs <- q$files[grepl("[.]pdf$", q$files)]; csvs <- q$files[grepl("[.]csv$", q$files)]
    expect_equal(length(pdfs), 5, "Quantitative QC must create five PDFs")
    expect_equal(length(csvs), 3, "Quantitative QC must export sample, protein and group summaries")
    expect_columns_include(data.table::fread(q$files[[8]]), c("Group", "Valid_Samples", "Mean_of_Box_Medians", "SD_of_Box_Medians"))
    for (p in q$files) expect_file_nonempty(p)
    sample <- data.table::fread(q$files[[6]], data.table = FALSE)
    protein <- data.table::fread(q$files[[7]], data.table = FALSE)
    expect_columns_include(sample, c("Sample", "Group", "Total_Proteins", "Quantified_Proteins", "Missing_Values", "Missing_Percent", "Median_Log2_Abundance", "Mean_Log2_Abundance"))
    expect_columns_include(protein, c("ProteinID", "Total_Samples", "Quantified_Samples", "Missing_Samples", "Missing_Percent", "Median_Log2_Abundance", "Mean_Log2_Abundance"))
    expect_equal(protein$Missing_Samples[match("P001", protein$ProteinID)], 0, "All-zero legitimate feature should not be missing")
    expect_equal(protein$Missing_Samples[match("P006", protein$ProteinID)], 12, "All-missing feature count differs")
    qc_lines <- readLines("app/R/quantitative_qc.R")
    expect_true(!any(grepl("^[[:space:]]*preprocess_expr[[:space:]]*\\(", qc_lines)), "QC must not call preprocess_expr")
  })
  for (mode in c("zero_is_value", "zero_is_missing")) record_test(paste0("standard_zero_", mode), {
    f <- make_canonical_fixture(seed = 909, n_features = 8, n_samples = 12)
    path <- file.path(ctx$fixtures, paste0(mode, ".csv")); write_synthetic_standard(f, path)
    dat <- read_standard_matrix(path, mode)
    q <- run_quantitative_qc(dat$quantity, f$group_info, file.path(ctx$outputs, mode), heatmap_top_n = 20, width = 4, height = 3, heatmap_width = 5, heatmap_height = 6)
    if (mode == "zero_is_value") expect_true(all(dat$quantity[1, ] == 0), "Mode A changed legitimate zeros") else expect_true(all(is.na(dat$quantity[1, ])), "Mode B did not convert zeros to NA")
    expect_true(all(file.info(q$files)[["size"]] > 0), "Standard QC output contains empty files")
  })
  # 用可手算数据分别核对分析范围、缺失、零和不同的统计分母。
  x <- rbind(P1 = c(0, 1, 2, 3, 4, 5), P2 = c(1, 3, NA, 1, 2, 3),
             P3 = c(4, 6, 8, NA, 5, NA), P4 = rep(0, 6), P5 = rep(NA_real_, 6))
  colnames(x) <- paste0("S", 1:6)
  g <- make_group_info(colnames(x), rep(c("Z", "A"), each = 3))
  record_test("qc_boxplot_common_preserves_missingness", {
    old <- prepare_quantitative_qc(x, g)
    q <- prepare_quantitative_qc(x, g, box_scope = "common")
    expect_equal(q$sample_summary$Box_Proteins, rep(2, 6), "Wrong common set")
    expect_equal(q$sample_summary$Box_Median_Input, (0:5) / 2, "Input medians are incorrect")
    expect_equal(q$sample_summary$Box_Q1, log2(1:6) / 4, "Wrong first quartiles")
    expect_equal(q$sample_summary$Box_Q3, 3 * log2(1:6) / 4, "Wrong third quartiles")
    expect_equal(q$group_summary$Mean_of_Box_Medians[1], mean(log2(1:3) / 2), "Wrong sample-level summary")
    expect_equal(q$group_summary$SD_of_Box_Medians[1], sd(log2(1:3) / 2), "Wrong sample-level SD")
    expect_true(identical(old$protein_summary, q$protein_summary) && identical(old$missing_matrix, q$missing_matrix),
                "Boxplot filter leaked into missingness")
  })
  record_test("qc_subset_original_keys", {
    meta <- data.frame(original_name = colnames(x), display_name = rev(colnames(x)), group = g$Group)
    expect_equal(quant_sample_indices(meta, "both", "Z", c("S4", "S3", "S1")), c(1L, 3L), "Wrong key or order")
    for (sel in list(NULL, "S9", "S6"))
      expect_true(inherits(try(quant_sample_indices(meta, "both", "Z", sel), silent = TRUE), "try-error"),
                  "Invalid selection silently returned all samples")
  })
  record_test("cv_fixed_common_and_observed_only", local({
    # 每组仅用有效值；不完整蛋白不能通过 Common 或组内全齐筛选。
    m <- rbind(partial = c(10,20,30,NA, 10,20,NA, 10,20,NA,NA, 10,NA),
               full = rep(10, 13))
    colnames(m) <- paste0("S", seq_len(ncol(m)))
    g <- make_group_info(colnames(m), rep(LETTERS[1:4], c(4,3,4,2)))
    for (scope in c("common", "within")) {
      z <- cv_statistics(m, g, scope = scope, rule = "percent", min_percent = 50)
      expect_equal(z$values$ProteinID, rep("full", 4), "Incomplete data passed completeness filter")
    }
    z <- cv_statistics(m, g, rule = "count", min_count = 2)
    expect_equal(z$summary$Passed_Common, rep(1, 4), "Common count override")
    expect_equal(z$summary$N_required, rep(13, 4), "Common denominator")
    a <- cv_statistics(m, g, scope = "available", rule = "count")
    v <- a$values[a$values$ProteinID == "partial", ]
    expect_equal(v$N_valid, c(3,2,2), "Wrong effective sample size")
    expect_equal(v$CV, c(50, rep(100 * sqrt(50) / 15, 2)), "Observed-only CV differs")
    expect_equal(a$excluded$Reason, "Fewer than two observations", "Singleton must be excluded")
    for (pct in c(50,75,80,100)) {
      z <- cv_statistics(m, g, scope = "available", rule = "percent", min_percent = pct)
      expect_equal(z$summary$Included, 1 + as.integer(c(75, 200/3, 50, 0) >= pct), "Percentage boundary")
    }
  }))
  record_test("cv_joint_group_thresholds", local({
    m <- matrix(seq_len(30), 3, dimnames = list(letters[1:3], paste0("S", 1:10)))
    m[1, 3] <- m[2, 10] <- m[3, 9:10] <- NA_real_
    g <- make_group_info(colnames(m), rep(c("A", "B"), c(3, 7)))
    run <- function(...) cv_statistics(m, g, scope = "available", ...)
    z <- run()
    expect_equal(z$summary$N_required, c(3,6), "Joint default rounding")
    expect_equal(z$summary$Included, c(2,2), "Both limits must hold")
    expect_equal(run(min_count = 4, min_percent = 50)$summary$Included, c(0,3), "Count must not be capped")
    expect_equal(run(min_count = 2, min_percent = 60)$summary$Included, c(3,3), "Custom percentage")
    expect_equal(run(min_count = 2, min_percent = 100)$values, cv_statistics(m, g, scope = "within")$values, "Complete differs")
    for (bad in c(NA, 1.5, Inf, 0)) {
      expect_true(inherits(try(run(min_count = bad), silent = TRUE), "try-error"), "Invalid joint count")
      expect_true(inherits(try(run(min_percent = bad), silent = TRUE), "try-error"), "Invalid joint percentage")
    }
  }))
  record_test("cv_group_thresholds", local({
    m <- matrix(seq_len(27), 3, dimnames = list(letters[1:3], paste0("s", 1:9)))
    m[1, 4] <- m[2, 9] <- m[3, 8:9] <- NA_real_
    g <- make_group_info(colnames(m), rep(c("A", "B"), c(4, 5)))
    run <- function(...) cv_statistics(m, g, scope = "available", ...)
    p <- run(rule = "percent", min_percent = 75)
    expect_equal(p$summary$N_required, c(3, 4), "Group denominators or rounding incorrect")
    expect_equal(p$summary$Included, c(3L, 2L), "75% inclusion incorrect")
    expect_equal(run(rule = "percent", min_percent = 80)$summary$Included, c(2L, 2L), "80% inclusion incorrect")
    expect_equal(run(min_count = 4)$summary$Included, c(2L, 2L), "Count filter incorrect")
    expect_equal(run(rule = "percent", min_percent = 100)$values, cv_statistics(m, g, scope = "within")$values, "Within mismatch")
    expect_equal(cv_statistics(m, g)$summary$Included, c(0L, 0L), "Common leaked incomplete rows")
    expect_equal(run(min_count = 6)$summary$Included, c(0L, 0L), "Threshold silently capped")
    for (bad in c(1, 2.5, NA, Inf))
      expect_true(inherits(try(run(min_count = bad), silent = TRUE), "try-error"), "Invalid minimum accepted")
    for (bad in c(0, 101, NA))
      expect_true(inherits(try(run(rule = "percent", min_percent = bad), silent = TRUE), "try-error"), "Invalid percent accepted")
  }))
  record_test("cv_coverage_and_scale", {
    a <- cv_statistics(x, g, scope = "available", rule = "count")
    expect_equal(cv_statistics(x, g)$summary$Included, c(1L, 1L), "Common must be default")
    b <- cv_statistics(x, g, scope = "within")
    common <- cv_statistics(x, g, scope = "common")
    expect_equal(a$summary$Included, c(3L, 2L), "Available counts differ")
    expect_equal(b$summary$Included, c(2L, 2L), "Within-group counts differ")
    expect_equal(common$summary$Included, c(1L, 1L), "Common counts differ")
    expect_equal(a$values$CV[1], 100, "Valid zero was dropped")
    expect_equal(a$values$N_valid[2], 2, "Wrong replicate count")
    expect_true(any(a$excluded$Reason == "Non-positive mean"), "Zero mean not diagnosed")
    expect_true(inherits(try(cv_statistics(x, g, input_scale = "logged"), silent = TRUE), "try-error"), "Logged input accepted")
    expect_true(inherits(try(cv_statistics(-x, g), silent = TRUE), "try-error"), "Negative intensity accepted")
    expect_true(grepl("at least two", tryCatch(cv_statistics(x, make_group_info(colnames(x), colnames(x))),
               error = conditionMessage)), "Single-sample groups lack an actionable diagnostic")
  })
  record_test("cv_viewport_and_legacy", {
    v <- c(10, 20, 30, 80, 100)
    m <- cbind(A = 100 - v, B = 100, C = 100 + v)
    rownames(m) <- paste0("p", seq_along(v))
    groups <- make_group_info(colnames(m), rep("X", 3))
    a <- cv_statistics(m, groups)
    b <- cv_statistics(m, groups, 100)
    legacy <- cv_statistics(m, groups, range_mode = "legacy")
    expect_true(identical(a$values, b$values) && identical(a$medians, b$medians), "Viewport changed values")
    expect_equal(a$medians$MedianCV, 30, "Full median incorrect")
    expect_equal(legacy$medians$MedianCV, 20, "Legacy median changed")
    expect_equal(a$summary$Above_Plot_Max_Percent, 40, "Tail proportion incorrect")
    expect_equal(a$summary$CV_LE_20_Percent, 40, "Threshold proportion incorrect")
    expect_equal(legacy$summary$CV_LE_20_Percent, 200/3, "Legacy denominator incorrect")
  })
  record_test("correlation_observed_counts_and_legacy", {
    m <- cbind(A = c(1,3,7,15,31,63,127,255), B = c(1,7,3,15,NA,NA,NA,NA))
    paired <- correlation_data(m, "pearson", "log2p1", "pairwise", 3)
    legacy <- correlation_data(m, "pearson", "log2p1", "legacy", 3)
    expect_near(paired$r[1,2], .8)
    expect_near(legacy$r[1,2], 41/42)
    expect_equal(c(paired$n[1,2], legacy$n[1,2], legacy$shared[1,2]), c(4,8,4), "Imputed rows counted as observations")
    m <- cbind(m, C = c(1,2,3,NA,4,5,6,7), D = rep(2,8))
    common <- correlation_data(m, "spearman", "log2p1", "complete", 3)
    expect_equal(c(common$n[1,2], common$shared[1,2]), c(3,4), "Shared and used counts conflated")
    expect_true(is.na(common$r[1,4]) && nzchar(common$reason[1,4]), "Constant sample silently used")
    expect_true(is.na(correlation_data(m, "pearson", "log2p1", "pairwise", 5)$r[1,2]), "Threshold ignored")
    no_overlap <- correlation_data(cbind(a = c(1, NA), b = c(NA, 2)), "pearson", "log2p1", "pairwise", 3)
    expect_true(all(is.na(no_overlap$r)) && no_overlap$shared[1,2] == 0, "Zero overlap created a correlation")
    sparse <- diag(4)
    sparse[sparse == 0] <- NA
    colnames(sparse) <- LETTERS[1:4]
    empty <- correlation_data(sparse, "pearson", "log2p1", "legacy", 3)
    expect_true(identical(colnames(empty$r), colnames(sparse)) && all(is.na(empty$r)) && all(empty$n == 0),
                "Empty legacy filter lost samples or created values")
    info <- make_group_info(colnames(m), c("Z","A","Z","A"))
    d <- file.path(ctx$outputs, "shared")
    dir.create(d)
    z <- plot_correlation_heatmap(m, info, file.path(d,"a.pdf"), file.path(d,"a.csv"),
      order_mode = "group", return_details = TRUE)
    expect_equal(z$summary$N_Pairs, c(1L,1L), "Self or mirrored correlations counted")
    expect_equal(z$summary$N_Valid_Pairs, c(1L,0L), "Undefined pairs counted")
    shared <- data.table::fread(z$files[["shared"]], data.table = FALSE)
    expect_equal(shared$Sample, c("A","C","B","D"), "Group order lost")
    expect_equal(shared$B, c(4,3,4,4), "Pairwise N shifted relative to r")
    expect_true(inherits(try(plot_correlation_heatmap(m, info, file.path(d,"b.pdf"), file.path(d,"b.csv"),
      order_mode = "hclust"), silent = TRUE), "try-error"), "Invalid distances silently clustered")
  })
}
