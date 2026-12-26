# T4 focused design, contrast, limma, overall-test, E03, and legacy checks.

test_differential_limma_model <- function(ctx) {
  if (!requireNamespace("limma", quietly = TRUE)) stop("T4 requires limma; this is not an optional test.")
  expect_error <- function(expr, pattern, message) {
    caught <- tryCatch({ force(expr); NULL }, error = function(e) conditionMessage(e))
    expect_true(!is.null(caught) && grepl(pattern, caught, fixed = FALSE), message)
  }
  make_meta <- function(groups, subjects = NULL) {
    n <- length(groups)
    data.frame(
      original_name = paste0("SAMPLE", seq_len(n)), display_name = paste0("Shown", seq_len(n)),
      group_suffix = groups, group = groups, Subject = subjects %||% rep(NA_character_, n),
      stringsAsFactors = FALSE
    )
  }
  expect_design <- function(d, groups, subject = FALSE) {
    expect_true(isTRUE(d$valid), paste("design invalid:", d$failure_reason))
    expect_equal(d$group_order, groups, "Group order was not retained")
    expect_true(all(grepl("^G[0-9]{3}$", d$group_coefficient_map$InternalKey)), "Unsafe group coefficient key")
    if (subject) expect_true(all(grepl("^S[0-9]{3}$", d$subject_coefficient_map$InternalKey)), "Unsafe Subject coefficient key")
  }

  record_test("unpaired_design_labels_order_rank", {
    chinese_group <- "\u5904\u7406-\u7ec4"
    groups <- c("Group A", "Group A", chinese_group, chinese_group, "C group", "C group")
    meta <- make_meta(groups)
    d <- build_group_design(meta, meta$original_name, group_order = c(chinese_group, "Group A", "C group"))
    expect_design(d, c(chinese_group, "Group A", "C group"))
    expect_equal(colnames(d$design), c("G001", "G002", "G003"), "Safe coefficient order changed")
    expect_equal(unname(d$group_coefficient_map$Label), c(chinese_group, "Group A", "C group"), "Coefficient map labels changed")
    expect_equal(d$design_rank, 3L, "Unpaired design rank is incorrect")
  })

  record_test("subject_balanced_and_incomplete_designs", {
    groups <- rep(c("A", "B", "C"), times = 4)
    subjects <- rep(paste0("Subject", 1:4), each = 3)
    meta <- make_meta(groups, subjects)
    d <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"), subject_mode = TRUE)
    expect_design(d, c("A", "B", "C"), TRUE)
    expect_equal(d$design_nrow, 12L, "Balanced Subject design sample count changed")
    expect_equal(d$design_ncol, 6L, "Balanced Subject design dimensions changed")
    incomplete <- meta[-c(1, 2), , drop = FALSE]
    d2 <- build_group_design(incomplete, incomplete$original_name, group_order = c("A", "B", "C"), subject_mode = TRUE)
    expect_true(isTRUE(d2$valid), paste("Incomplete Subject design invalid:", d2$failure_reason))
    expect_true(nrow(d2$structural_exclusions) >= 1L, "Subject-only structural exclusions were not reported")
  })

  record_test("subject_invalid_structures_fail_before_fit", {
    groups <- c("A", "B", "A", "B", "A", "B")
    bad_duplicate <- make_meta(c("A", "A", "B", "B", "A", "B"), c("S1", "S1", "S1", "S1", "S2", "S2"))
    duplicate_design <- build_group_design(bad_duplicate, bad_duplicate$original_name, subject_mode = TRUE)
    expect_true(!isTRUE(duplicate_design$valid), "Duplicate Subject x Group was accepted")
    blank <- make_meta(groups, c("S1", "", "S2", "S2", "S3", "S3"))
    blank_design <- build_group_design(blank, blank$original_name, subject_mode = TRUE)
    expect_true(!isTRUE(blank_design$valid), "Blank Subject was accepted")
    disconnected <- make_meta(c("A", "A", "B", "B", "C", "C"), c("S1", "S1", "S2", "S2", "S3", "S3"))
    disconnected_design <- build_group_design(disconnected, disconnected$original_name, group_order = c("A", "B", "C"), subject_mode = TRUE)
    expect_true(!isTRUE(disconnected_design$valid), "Disconnected Subject incidence was accepted")
  })

  record_test("contrast_generation_direction_and_validation", {
    groups <- rep(c("A", "B", "C"), each = 2)
    meta <- make_meta(groups)
    d <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"))
    ref <- make_reference_contrasts(d, "A")
    expect_equal(vapply(ref, `[[`, character(1), "Label"), c("B - A", "C - A"), "Reference contrast direction changed")
    all_pairs <- make_all_pairwise_contrasts(d)
    expect_equal(vapply(all_pairs, `[[`, character(1), "Label"), c("B - A", "C - A", "C - B"), "All-pair contrast order changed")
    custom <- make_custom_group_contrast(d, c(A = -0.5, B = -0.5, C = 1), "C - (A + B)/2", "C010")
    expect_equal(unname(custom$Weights[c("G001", "G002", "G003")]), c(-0.5, -0.5, 1), "Custom weighted contrast changed")
    expect_error(make_custom_group_contrast(d, c(A = 1, B = 1), "bad", "C011"), "positive", "Invalid custom weights were accepted")
    reverse <- da_pair_contrast(d, "A", "B", "C012")
    duplicate_check <- validate_contrast_specs(d, list(ref[[1]], reverse))
    expect_true(!isTRUE(duplicate_check$valid), "Reverse duplicate contrast was not detected")
    duplicate_label <- ref[[2]]; duplicate_label$Label <- ref[[1]]$Label
    expect_true(!isTRUE(validate_contrast_specs(d, list(ref[[1]], duplicate_label))$valid), "Duplicate labels were accepted")
  })

  record_test("limma_standard_result_fdr_and_overall", {
    groups <- rep(c("A", "B", "C"), each = 4)
    meta <- make_meta(groups)
    d <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"))
    with_local_seed(1204, {
      y <- matrix(rnorm(5 * length(groups), mean = 4), nrow = 5, dimnames = list(paste0("P", 1:5), meta$original_name))
      y[1, groups == "C"] <- y[1, groups == "C"] + 3
      y[2, 1] <- NA_real_
      input <- list(fit_input = y, eligible_proteins = rownames(y), scale = "already_log2", provenance = list())
      contrasts <- make_reference_contrasts(d, "A")
      result <- fit_da_limma(input, d, contrasts, run_id = "RUN_T4")
      expect_equal(nrow(result$results), 10L, "Standard result row count is not protein x contrast")
      expect_equal(unique(result$results$AdjustmentScope), "proteins_within_contrast", "Contrast BH scope changed")
      expect_true(all(result$results$EligibleN == 5L), "Eligible universe was not fixed before BH")
      expect_true(all(result$results$TestedN <= result$results$EligibleN), "TestedN exceeds eligible universe")
      expect_true(nrow(result$overall) == 5L, "Overall group result is not one row per protein")
      expect_equal(unique(result$overall$StatisticType), "limma_moderated_F", "Overall statistic type is not native limma F")
      expect_true(all(is.na(result$overall$Effect)), "Overall test incorrectly has a directional effect")
      expect_true(all(is.na(result$overall$Regulation)), "Overall test incorrectly has volcano regulation")
      result_one <- fit_da_limma(input, d, contrasts[1], run_id = "RUN_T4")
      old <- result$results[result$results$ContrastID == contrasts[[1]]$ContrastID, c("ProteinID", "P.Value", "adj.P.Val")]
      new <- result_one$results[, c("ProteinID", "P.Value", "adj.P.Val")]
      expect_equal(old, new, "Adding a contrast changed an existing P/q result")
    })
  })

  record_test("protein_specific_missingness_and_not_testable", {
    groups <- rep(c("A", "B", "C"), each = 2)
    meta <- make_meta(groups)
    d <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"))
    y <- matrix(c(
      1, 2, 3, 4, 5, 6,
      1, NA, 3, NA, 5, 6,
      1, 2, NA, NA, 5, 6,
      1, 2, NA, NA, NA, NA
    ), nrow = 4, byrow = TRUE, dimnames = list(paste0("M", 1:4), meta$original_name))
    result <- fit_da_limma(list(fit_input = y, eligible_proteins = rownames(y), scale = "already_log2"), d, make_all_pairwise_contrasts(d))
    bad <- result$results[result$results$ProteinID == "M4", , drop = FALSE]
    expect_true(all(bad$Status == "NotTestable"), "A completely missing target group was reported as testable")
    expect_true(all(nzchar(bad$Reason)), "NotTestable rows lack explicit reasons")
  })

  manual_reparameterize <- function(x, contrast_matrix) {
    p <- ncol(x); q <- ncol(contrast_matrix)
    gram <- crossprod(contrast_matrix)
    eig <- eigen(tcrossprod(contrast_matrix), symmetric = TRUE)
    null_basis <- if (p > q) eig$vectors[, seq.int(q + 1L, p), drop = FALSE] else matrix(numeric(), nrow = p, ncol = 0L)
    transform <- cbind(contrast_matrix %*% solve(gram), null_basis)
    z <- x %*% transform
    target_names <- colnames(contrast_matrix) %||% paste0("T", seq_len(q))
    colnames(z) <- c(target_names, paste0("N", seq_len(ncol(transform) - q)))
    list(transform = transform, design = z, target_index = seq_len(q))
  }
  direct_oracle <- function(y, x, contrast_matrix) {
    param <- manual_reparameterize(x, contrast_matrix)
    fit <- limma::eBayes(limma::lmFit(y, param$design), trend = FALSE, robust = FALSE)
    target <- param$target_index
    testable <- vapply(seq_len(nrow(y)), function(i) {
      obs <- is.finite(y[i, ]); z <- param$design[obs, , drop = FALSE]
      if (!nrow(z) || nrow(z) - qr(z, tol = 1e-10)$rank <= 0L) return(FALSE)
      base_rank <- qr(z, tol = 1e-10)$rank
      all(vapply(target, function(j) { unit <- numeric(ncol(z)); unit[[j]] <- 1; qr(rbind(z, unit), tol = 1e-10)$rank == base_rank }, logical(1)))
    }, logical(1))
    mask <- matrix(testable, nrow = nrow(y), ncol = length(target))
    list(fit = fit, parameterization = param,
         testable = testable, effect = ifelse(mask, fit$coefficients[, target, drop = FALSE], NA_real_),
         se = ifelse(mask, fit$stdev.unscaled[, target, drop = FALSE] * sqrt(fit$s2.post), NA_real_),
         t = ifelse(mask, fit$t[, target, drop = FALSE], NA_real_), p = ifelse(mask, fit$p.value[, target, drop = FALSE], NA_real_))
  }
  compare_numeric <- function(actual, expected, label, log_p = FALSE) {
    actual <- as.numeric(actual); expected <- as.numeric(expected)
    expect_true(length(actual) == length(expected), paste(label, "length mismatch"))
    expect_true(all(is.finite(actual) == is.finite(expected)), paste(label, "testability mask mismatch"))
    ok <- is.finite(actual) & is.finite(expected)
    if (!any(ok)) return(0)
    delta <- abs(actual[ok] - expected[ok]); tol <- 1e-10 + 1e-8 * abs(expected[ok])
    bad <- delta > tol
    if (log_p) {
      tiny <- abs(expected[ok]) < 1e-12 & actual[ok] > 0 & expected[ok] > 0
      bad[tiny] <- abs(log(actual[ok][tiny]) - log(expected[ok][tiny])) > 1e-8
    }
    expect_true(!any(bad), paste0(label, " exceeds E03 tolerance; max absolute difference = ", max(delta)))
    max(delta)
  }
  make_e03_fixture <- function(n_features = 240L, seed = 771L) {
    groups <- rep(c("A", "B", "C"), times = 4)
    subjects <- rep(paste0("S", 1:4), each = 3)
    meta <- make_meta(groups, subjects)
    d <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"), subject_mode = TRUE)
    with_local_seed(seed, {
      y <- matrix(rnorm(n_features * nrow(d$design), mean = 5), nrow = n_features,
                  dimnames = list(paste0("E", seq_len(n_features)), rownames(d$design)))
    })
    y[, groups == "B"] <- y[, groups == "B"] + 0.35
    y[, groups == "C"] <- y[, groups == "C"] + 0.70
    y[2, c(2, 5)] <- NA_real_; y[3, c(1, 7, 9)] <- NA_real_; y[4, c(10, 11, 12)] <- NA_real_
    y[5, c(3, 6, 8, 12)] <- NA_real_; y[6, c(1, 2, 3, 4, 5)] <- NA_real_
    y[7, c(1, 4, 7, 10)] <- NA_real_; y[8, c(3, 6, 9, 12)] <- NA_real_
    list(groups = groups, subjects = subjects, meta = meta, design = d, y = y)
  }

  record_test("limma_approximate_negative_control", {
    groups <- rep(c("A", "B", "C"), times = 4)
    subjects <- rep(paste0("S", 1:4), each = 3)
    meta <- make_meta(groups, subjects)
    d <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"), subject_mode = TRUE)
    expect_true(isTRUE(d$valid), paste("E03 design invalid:", d$failure_reason))
    c_spec <- da_pair_contrast(d, "C", "A", "C001")
    c_vector <- da_contrast_matrix(d, list(c_spec))[, 1L]
    with_local_seed(3303, {
      y <- matrix(rnorm(3 * nrow(d$design), mean = 5), nrow = 3, dimnames = list(paste0("E", 1:3), rownames(d$design)))
      y[2, c(2, 5)] <- NA_real_
      y[3, c(1, 7, 9)] <- NA_real_
      standard <- limma::eBayes(limma::contrasts.fit(limma::lmFit(y, d$design), matrix(c_vector, ncol = 1, dimnames = list(names(c_vector), "target"))))
      # Direct-coefficient oracle for C-A: beta_C = gamma_A + gamma_target.
      # This keeps exactly the same model column space while making the target
      # contrast a native coefficient rather than a post-fit contrast.
      subject_keys <- d$subject_coefficient_map$InternalKey
      reparam_design <- cbind(d$design[, "G003"] , d$design[, "G001"] + d$design[, "G003"], d$design[, "G002"], d$design[, subject_keys, drop = FALSE])
      colnames(reparam_design) <- c("target", "Amean", "Bmean", subject_keys)
      if (qr(reparam_design)$rank != ncol(d$design)) stop("E03 reparameterization design was not full rank.")
      oracle <- limma::eBayes(limma::contrasts.fit(limma::lmFit(y, reparam_design), matrix(c(1, rep(0, ncol(reparam_design) - 1L)), ncol = 1, dimnames = list(colnames(reparam_design), "target"))))
      standard_se <- standard$stdev.unscaled[, 1] * sqrt(standard$s2.post)
      oracle_se <- oracle$stdev.unscaled[, 1] * sqrt(oracle$s2.post)
      discrepancies <- data.frame(
        ProteinID = rownames(y), EffectDiff = standard$coefficients[, 1] - oracle$coefficients[, 1],
        SEDiff = standard_se - oracle_se, PValueDiff = standard$p.value[, 1] - oracle$p.value[, 1],
        stringsAsFactors = FALSE
      )
      expect_true(max(abs(discrepancies$EffectDiff)) <= 1e-10, "Approximate and direct effects unexpectedly diverged")
      expect_true(all(abs(discrepancies$SEDiff[2:3]) > 1e-6), "Documented approximate SE discrepancy disappeared")
      expect_true(all(abs(discrepancies$PValueDiff[2:3]) > 1e-6), "Documented approximate P discrepancy disappeared")
      expect_true(all(c(2, 5) %in% which(is.na(y[2, ]))) && all(c(1, 7, 9) %in% which(is.na(y[3, ]))), "Negative-control missingness pattern changed")
    })
  })

  record_test("production_direct_coefficient_oracle_multiple_missingness", {
    f <- make_e03_fixture()
    c_spec <- da_pair_contrast(f$design, "C", "A", "C001")
    custom <- make_custom_group_contrast(f$design, c(A = -0.5, B = -0.5, C = 1), "C - (A + B)/2", "C002")
    result <- fit_da_limma(list(fit_input = f$y, eligible_proteins = rownames(f$y), scale = "already_log2"), f$design, list(c_spec, custom), run_id = "E03_DIRECT")
    expect_equal(unique(result$results$InferenceStrategy), "direct_coefficient_exact", "Subject-plus-missingness did not use direct coefficient routing")
    max_error <- 0
    for (spec in list(c_spec, custom)) {
      oracle <- direct_oracle(f$y, f$design$design, da_contrast_matrix(f$design, list(spec)))
      got <- result$results[result$results$ContrastID == spec$ContrastID, , drop = FALSE]
      got <- got[match(rownames(f$y), got$ProteinID), , drop = FALSE]
      max_error <- max(max_error, compare_numeric(got$Effect, oracle$effect[, 1], paste(spec$ContrastID, "Effect")))
      max_error <- max(max_error, compare_numeric(got$SE, oracle$se[, 1], paste(spec$ContrastID, "SE")))
      max_error <- max(max_error, compare_numeric(got$Statistic, oracle$t[, 1], paste(spec$ContrastID, "t")))
      max_error <- max(max_error, compare_numeric(got$P.Value, oracle$p[, 1], paste(spec$ContrastID, "P"), log_p = TRUE))
      expect_true(all(got$Status == ifelse(is.finite(oracle$effect[, 1]), "OK", "NotTestable")), paste(spec$ContrastID, "NotTestable state disagrees with direct oracle"))
    }
    expect_true(max_error <= 1e-8, "Direct-coefficient oracle discrepancy was not bounded")
    expect_true(any(result$results$Status == "NotTestable"), "Controlled non-estimable proteins were not retained as NotTestable")
    one <- fit_da_limma(list(fit_input = f$y, eligible_proteins = rownames(f$y), scale = "already_log2"), f$design, list(c_spec), run_id = "E03_DIRECT_ONE")
    both <- result$results[result$results$ContrastID == c_spec$ContrastID, ][order(match(result$results[result$results$ContrastID == c_spec$ContrastID, "ProteinID"], rownames(f$y))), ]
    one_rows <- one$results[order(match(one$results$ProteinID, rownames(f$y))), ]
    compare_numeric(both$Effect, one_rows$Effect, "Direct contrast-list Effect invariance")
    compare_numeric(both$P.Value, one_rows$P.Value, "Direct contrast-list P invariance", log_p = TRUE)
    compare_numeric(both$adj.P.Val, one_rows$adj.P.Val, "Direct per-contrast BH invariance", log_p = TRUE)
  })

  record_test("complete_subject_and_group_only_exact_controls", {
    groups <- rep(c("A", "B", "C"), times = 4); subjects <- rep(paste0("S", 1:4), each = 3); meta <- make_meta(groups, subjects)
    d_subject <- build_group_design(meta, meta$original_name, group_order = c("A", "B", "C"), subject_mode = TRUE)
    d_group <- build_group_design(make_meta(groups), meta$original_name, group_order = c("A", "B", "C"))
    with_local_seed(772, y <- matrix(rnorm(80 * 12, mean = 5), nrow = 80, dimnames = list(paste0("P", 1:80), meta$original_name)))
    subject_spec <- da_pair_contrast(d_subject, "C", "A", "C001")
    subject_result <- fit_da_limma(list(fit_input = y, eligible_proteins = rownames(y), scale = "already_log2"), d_subject, list(subject_spec))
    subject_oracle <- direct_oracle(y, d_subject$design, da_contrast_matrix(d_subject, list(subject_spec)))
    got_subject <- subject_result$results[order(match(subject_result$results$ProteinID, rownames(y))), ]
    compare_numeric(got_subject$Effect, subject_oracle$effect[, 1], "Complete Subject Effect")
    compare_numeric(got_subject$SE, subject_oracle$se[, 1], "Complete Subject SE")
    expect_equal(unique(subject_result$results$InferenceStrategy), "reused_exact_contrast", "Complete-data Subject route changed")
    group_spec <- da_pair_contrast(d_group, "C", "A", "C001")
    group_result <- fit_da_limma(list(fit_input = y, eligible_proteins = rownames(y), scale = "already_log2"), d_group, list(group_spec))
    old_fit <- limma::eBayes(limma::contrasts.fit(limma::lmFit(y, d_group$design), da_contrast_matrix(d_group, list(group_spec))), trend = FALSE, robust = FALSE)
    got_group <- group_result$results[order(match(group_result$results$ProteinID, rownames(y))), ]
    compare_numeric(got_group$Effect, old_fit$coefficients[, 1], "Group-only Effect")
    compare_numeric(got_group$SE, old_fit$stdev.unscaled[, 1] * sqrt(old_fit$s2.post), "Group-only SE")
    compare_numeric(got_group$Statistic, old_fit$t[, 1], "Group-only t")
    compare_numeric(got_group$P.Value, old_fit$p.value[, 1], "Group-only P", log_p = TRUE)
    expect_equal(unique(group_result$results$InferenceStrategy), "reused_exact_contrast", "Group-only exact route changed")
  })

  record_test("overall_covariance_rss_basis_df2", {
    f <- make_e03_fixture(); c_spec <- da_pair_contrast(f$design, "C", "A", "C001")
    result <- fit_da_limma(list(fit_input = f$y, eligible_proteins = rownames(f$y), scale = "already_log2"), f$design, list(c_spec), run_id = "E03_OVERALL")
    basis <- da_contrast_matrix(f$design, lapply(2:3, function(i) da_pair_contrast(f$design, f$design$group_order[[i]], f$design$group_order[[1]], sprintf("O%03d", i - 1L), "overall_basis")))
    oracle <- function(x, cmat) {
      param <- manual_reparameterize(x, cmat); fit <- limma::eBayes(limma::lmFit(f$y, param$design), trend = FALSE, robust = FALSE); q <- ncol(cmat)
      out <- data.frame(F = NA_real_, P = NA_real_, DF2 = NA_real_, Testable = FALSE)[rep(1, nrow(f$y)), , drop = FALSE]
      for (i in seq_len(nrow(f$y))) {
        obs <- is.finite(f$y[i, ]); z <- param$design[obs, , drop = FALSE]; yobs <- f$y[i, obs]
        if (nrow(z) <= q || qr(z[, seq_len(q), drop = FALSE])$rank < q) next
        base_rank <- qr(z, tol = 1e-10)$rank
        target_estimable <- all(vapply(seq_len(q), function(j) { unit <- numeric(ncol(z)); unit[[j]] <- 1; qr(rbind(z, unit), tol = 1e-10)$rank == base_rank }, logical(1)))
        if (!target_estimable || nrow(z) - base_rank <= 0L) next
        full <- stats::lm.fit(z, yobs); reduced <- stats::lm.fit(z[, -seq_len(q), drop = FALSE], yobs)
        rss_diff <- sum(reduced$residuals^2) - sum(full$residuals^2); nu <- fit$df.residual[i] + fit$df.prior[1]
        out$F[i] <- rss_diff / (q * fit$s2.post[i]); out$P[i] <- stats::pf(out$F[i], q, nu, lower.tail = FALSE); out$DF2[i] <- nu; out$Testable[i] <- is.finite(out$F[i]) && is.finite(out$P[i])
      }
      out
    }
    rss <- oracle(f$design$design, basis); got <- result$overall[order(match(result$overall$ProteinID, rownames(f$y))), ]
    compare_numeric(got$Statistic, rss$F, "Overall RSS F"); compare_numeric(got$P.Value, rss$P, "Overall RSS P", log_p = TRUE); compare_numeric(got$DF2, rss$DF2, "Overall DF2")
    expect_equal(got$Status == "OK", rss$Testable, "Overall NotTestable state disagrees with RSS oracle")
    p_value_from_df <- stats::pf(got$Statistic[got$Status == "OK"], got$DF1[got$Status == "OK"], got$DF2[got$Status == "OK"], lower.tail = FALSE)
    compare_numeric(got$P.Value[got$Status == "OK"], p_value_from_df, "Overall P/DF2 consistency", log_p = TRUE)
    alternate_basis <- basis %*% matrix(c(1, 1, 0, 1), nrow = 2); rss_alt <- oracle(f$design$design, alternate_basis)
    compare_numeric(rss$F, rss_alt$F, "Overall basis-invariant F"); compare_numeric(rss$P, rss_alt$P, "Overall basis-invariant P", log_p = TRUE)
    result_more <- fit_da_limma(list(fit_input = f$y, eligible_proteins = rownames(f$y), scale = "already_log2"), f$design, list(c_spec, make_custom_group_contrast(f$design, c(A = -0.5, B = -0.5, C = 1), "custom", "C002")))
    compare_numeric(result$overall$P.Value, result_more$overall$P.Value, "Overall contrast-list invariance", log_p = TRUE)
    group_design <- build_group_design(make_meta(f$groups), f$meta$original_name, group_order = c("A", "B", "C"))
    group_result <- fit_da_limma(list(fit_input = f$y, eligible_proteins = rownames(f$y), scale = "already_log2"), group_design, list(da_pair_contrast(group_design, "C", "A", "C001")))
    group_basis <- da_contrast_matrix(group_design, lapply(2:3, function(i) da_pair_contrast(group_design, group_design$group_order[[i]], group_design$group_order[[1]], sprintf("O%03d", i - 1L), "overall_basis")))
    group_rss <- oracle(group_design$design, group_basis)
    group_got <- group_result$overall[order(match(group_result$overall$ProteinID, rownames(f$y))), ]
    compare_numeric(group_got$Statistic, group_rss$F, "Group-only overall F")
    compare_numeric(group_got$P.Value, group_rss$P, "Group-only overall P", log_p = TRUE)
    expect_equal(unique(group_result$overall$OverallCovarianceSource), "protein_specific_observed_design_qr", "Group-only overall did not use local covariance")
  })

  record_test("legacy_numerical_oracle_complete_and_missing", {
    mat <- matrix(c(
      1, 2, 4, 8,
      2, 4, 8, 16,
      1, NA, 4, 8,
      0, 0, 2, 4
    ), nrow = 4, byrow = TRUE, dimnames = list(paste0("L", 1:4), paste0("S", 1:4)))
    group_info <- data.frame(Sample = colnames(mat), Group = c("A", "A", "B", "B"), stringsAsFactors = FALSE)
    out <- tempfile(fileext = ".csv"); pdf <- tempfile(fileext = ".pdf")
    run_volcano(mat, group_info, "A", "B", pdf, out, fc_method = "log2_then_diff", test_method = "ttest", sig_metric = "raw_p")
    x <- data.table::fread(out, data.table = FALSE)
    expected_fc <- c(1.453445297804262, 1.67524862354207, 1.74592654816484, 1.953445297804262)
    expect_near(x$log2FC, expected_fc, 1e-12, "Legacy transformed FC numerical oracle drifted")
    expected_p <- c(0.120886418358463, 0.109894103145695, NA_real_, 0.11869236379982)
    expect_true(all((is.na(x$P.Value) & is.na(expected_p)) | (!is.na(x$P.Value) & abs(x$P.Value - expected_p) <= 1e-10)), "Legacy Welch P numerical oracle drifted")
    expect_equal(colnames(x), c("ProteinID", "MeanA_Log2", "MeanB_Log2", "MeanA_Raw", "MeanB_Raw", "log2FC", "P.Value", "BH.Adjusted.P.Value", "FCMethod", "TestMethod", "PValueMethod", "AdjustedPValueMethod", "SignificanceMetric", "SignificanceValue", "Regulation"), "Legacy CSV columns changed")
    expected_ratio <- c(2, 2, 2.58496250072116, NA_real_)
    ratio_pdf <- tempfile(fileext = ".pdf"); ratio_csv <- tempfile(fileext = ".csv")
    run_volcano(mat, group_info, "A", "B", ratio_pdf, ratio_csv, fc_method = "ratio_then_log2", test_method = "ttest", sig_metric = "adj_p")
    ratio <- data.table::fread(ratio_csv, data.table = FALSE)
    expect_true(all((is.na(ratio$log2FC) & is.na(expected_ratio)) | (!is.na(ratio$log2FC) & abs(ratio$log2FC - expected_ratio) <= 1e-12)), "Legacy raw mean-ratio FC numerical oracle drifted")
    expect_near(ratio$SignificanceValue[!is.na(ratio$SignificanceValue)], rep(0.120886418358463, 3), 1e-10, "Legacy BH significance metric drifted")
    limma_pdf <- tempfile(fileext = ".pdf"); limma_csv <- tempfile(fileext = ".csv")
    run_volcano(mat, group_info, "A", "B", limma_pdf, limma_csv, fc_method = "log2_then_diff", test_method = "limma", sig_metric = "adj_p")
    limma_result <- data.table::fread(limma_csv, data.table = FALSE)
    expected_limma_p <- c(0.0699106650636803, 0.0432473195419826, 0.0742862115148459, 0.0239004175986669)
    expected_limma_q <- rep(0.0742862115148459, 4)
    expect_near(limma_result$P.Value, expected_limma_p, 1e-10, "Legacy limma P numerical oracle drifted")
    expect_near(limma_result$BH.Adjusted.P.Value, expected_limma_q, 1e-10, "Legacy limma BH numerical oracle drifted")
    limma_ratio_pdf <- tempfile(fileext = ".pdf"); limma_ratio_csv <- tempfile(fileext = ".csv")
    run_volcano(mat, group_info, "A", "B", limma_ratio_pdf, limma_ratio_csv, fc_method = "ratio_then_log2", test_method = "limma", sig_metric = "raw_p")
    limma_ratio <- data.table::fread(limma_ratio_csv, data.table = FALSE)
    expect_true(all((is.na(limma_ratio$log2FC) & is.na(expected_ratio)) | (!is.na(limma_ratio$log2FC) & abs(limma_ratio$log2FC - expected_ratio) <= 1e-12)), "Legacy limma raw mean-ratio FC drifted")
  })
  TRUE
}
