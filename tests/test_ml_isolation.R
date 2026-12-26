# 从仓库根运行。可选参数为修改前的 ml_analysis.R，仅用于数值对照。
for (file in c("dependencies", "preprocessing", "qualitative_analysis", "ml_analysis"))
  source(paste0("app/R/", file, ".R"), encoding = "UTF-8")
library(dplyr)
set.seed(20261225)
g <- make_group_info(paste0("S", 1:40), rep(c("A", "B"), each = 20))
x <- matrix(2^rnorm(3200), 80, dimnames = list(paste0("P", 1:80), g$Sample))
x[1:6, 21:40] <- x[1:6, 21:40] * 3
sp <- resolve_ml_training(g$Group, "auto", seed = 123)
z <- x
z[sample(length(z), 400)] <- NA
z[80, sp$train[1:16]] <- NA
z[80, sp$test] <- 10
altered <- z
altered[, sp$test] <- 1e8
altered[80, sp$test] <- NA
run <- function(mat, method = run_feature_selection, split = "auto", cap = 25, groups = g, small = FALSE) {
  d <- tempfile()
  dir.create(d)
  top <- method(mat, groups, d, top_n = 10, rf_ntree = 60, seed = 123, split_mode = split,
                stability_repeats = 5, stability_top_var_n = cap, allow_small_sample = small)
  files <- list.files(d, pattern = "[.]csv$")
  data <- setNames(lapply(file.path(d, files), read.csv, check.names = FALSE), files)
  list(top = top, data = data)
}
part <- ml_partition(cbind(A = c(1, NA, 3, NA), B = c(NA, 9, NA, NA)), cbind(A = NA_real_, B = 999))
stopifnot(identical(as.vector(part$train), c(1, 2, 3, 2)), part$test[1, 1] == 2)
v <- list(c(P = .5), c(P = .6), c(Q = 2), c(P = .4), c(P = .5))
stopifnot(isTRUE(all.equal(mean_rf_gini(v, c("P", "Q")), c(P = .4, Q = .4))),
          inherits(try(mean_rf_gini(list(c(P = NA_real_)), "P"), silent = TRUE), "try-error"))
a <- run(z)
b <- run(altered)
keys <- grep("_test_|quantity_matrix", names(a$data), invert = TRUE, value = TRUE)
stopifnot(identical(a$top, b$top), identical(a$data[keys], b$data[keys]),
          !identical(a$data$l1_test_summary_metrics.csv, b$data$l1_test_summary_metrics.csv))
for (id in c("l1", "random_forest")) {
  cv <- a$data[[paste0(id, "_cross_validation_predictions.csv")]]
  stopifnot(identical(cv$Sample, g$Sample[sp$train]), !anyNA(cv),
            all(abs(cv$A + cv$B - 1) < 1e-10))
}
s <- a$data$combined_stability_scores.csv
rf <- a$data$random_forest_stability_selection.csv
stopifnot(!anyNA(rf), !("P80" %in% a$data$random_forest_importance.csv$ProteinID),
          all(abs(with(s, StabilityScore - .35*RFTop20Frequency - .25*RFTop50Frequency -
                        .30*L1SelectionFrequency - .10*MeanDecreaseGiniScaled)) < 1e-10),
          identical(a$top, head(s$ProteinID, 10)),
          identical(names(a$data$top10_rf_l1_union_quantity_matrix.csv)[-1], g$Sample))
cat("PASS holdout perturbation,", length(keys), "unchanged files, CV rows", length(sp$train), "test", length(sp$test), "\n")
idx <- c(1:5, 21:25)
small <- run(x[, idx], groups = g[idx, ], small = TRUE)
stopifnot(!any(grepl("_test_", names(small$data))), nrow(small$data$l1_cross_validation_predictions.csv) == 10)
multi <- make_group_info(g$Sample[1:36], rep(LETTERS[1:3], each = 12))
m <- run(z[, 1:36], groups = multi)
stopifnot(nrow(m$data$l1_cross_validation_predictions.csv) == 27, !anyNA(m$data$l1_cross_validation_predictions.csv))
cat("PASS exploratory and three-class paths\n")
# 固定重采样计划，改变前置随机状态与建树种子，分别检验独立性和敏感性。
train <- t(log2(z[, sp$train] + 1))
labels <- g$Group[sp$train]
plan <- make_stability_split_plan(labels, 5, .8, 1123)
forest <- function(prior, seed, splits = plan, method = write_rf_stability) {
  set.seed(prior)
  method(train, labels, tempdir(), rf_ntree = 60, seed = seed, repeats = length(splits),
         top_var_n = 25, split_plan = splits)
}
fixed <- forest(8, 123)
stopifnot(identical(fixed, forest(9, 123)), !identical(fixed, forest(8, 77)),
          identical(fixed$ProteinID, rf$ProteinID),
          max(abs(fixed$StabilityScore - rf$StabilityScore)) < 1e-12)
# 直接从每轮非零系数重建频率，不依赖导出表的加权字段。
counts <- setNames(integer(ncol(train)), colnames(train))
for (i in seq_along(plan)) {
  idx <- plan[[i]]$train
  y <- labels[idx]
  folds <- make_stratified_foldid(y, 5, 123 + i)
  model <- fit_l1_cv(train[idx, ], y, 1, "lambda.1se", folds, grouped = FALSE, top_var_n = 25)
  co <- as.matrix(coef(model, s = "lambda.1se"))
  chosen <- setdiff(rownames(co)[co[, 1] != 0], "(Intercept)")
  counts[chosen] <- counts[chosen] + 1L
}
freq <- counts / length(plan)
check_score <- function(result, weight) {
  l1 <- result$data$l1_stability_selection.csv
  tab <- result$data$combined_stability_scores.csv
  raw <- freq[tab$ProteinID]
  expected <- .35*tab$RFTop20Frequency + .25*tab$RFTop50Frequency + weight*raw + .10*tab$MeanDecreaseGiniScaled
  stopifnot(any(raw > 0 & raw < 1), setequal(l1$ProteinID, names(freq)[freq > 0]),
            all(l1$SelectionFrequency == freq[l1$ProteinID]),
            all(l1$L1SelectionFrequency == l1$SelectionFrequency),
            all(abs(l1$StabilityScore - weight*l1$SelectionFrequency) < 1e-12),
            all(tab$L1SelectionFrequency == raw), max(abs(tab$StabilityScore - expected)) < 1e-12)
}
check_score(a, .30)
custom <- run(z, method = function(...) run_feature_selection(..., stability_l1_weight = .47))
check_score(custom, .47)
cat("PASS fixed RF plan, raw L1 counts and default/custom score; nonzero proteins", sum(counts > 0), "\n")

# 可选旧版基线。ML-4 改变稳定性建树随机序列与联合评分，主模型应不变。
args <- commandArgs(TRUE)
if (length(args)) {
  old <- new.env()
  sys.source(args[1], old)
  for (kind in c("complete_cv", "missing_split")) {
    ref <- if (kind == "complete_cv") run(x, old$run_feature_selection, "cross_validation_only", 200) else run(z, old$run_feature_selection)
    cur <- if (kind == "complete_cv") run(x, split = "cross_validation_only", cap = 200) else a
    common <- intersect(names(ref$data), names(cur$data))
    unchanged <- grep("cross_validation|_test_|random_forest_importance|l1_nonzero_coefficients|l1_feature_scores|l1_stability_resample", common, value = TRUE)
    stopifnot(setequal(names(ref$data), names(cur$data)),
              all(vapply(common, function(k) identical(names(ref$data[[k]]), names(cur$data[[k]])), logical(1))),
              identical(ref$data[unchanged], cur$data[unchanged]),
              identical(ref$data$l1_stability_selection.csv$SelectionFrequency, cur$data$l1_stability_selection.csv$SelectionFrequency))
    prev <- ref$data$combined_stability_scores.csv
    adj <- prev$StabilityScore + .70 * prev$L1SelectionFrequency
    corrected <- prev$ProteinID[order(-adj, -prev$RFTop20Frequency, -prev$RFTop50Frequency,
                                      -prev$L1SelectionFrequency, -prev$MeanDecreaseGiniScaled, prev$ProteinID)]
    cat(kind, "schemas", length(common), "unchanged model outputs", length(unchanged),
        "Top10 overlap weight-only", length(intersect(ref$top, head(corrected, 10))),
        "both", length(intersect(ref$top, cur$top)), "max weight-only delta", max(adj-prev$StabilityScore), "\n")
  }
}

# 独立复算内折分类误差。每折从原始训练行重新筛选、计算中位数和方差。
raw <- t(log2(z + 1))
fold <- make_stratified_foldid(g$Group, 5, 2026)
fit <- fit_l1_cv(raw, g$Group, 1, "lambda.min", fold, top_var_n = 25)
loss <- sapply(1:5, function(k) {
  train <- raw[fold != k, , drop = FALSE]
  valid <- raw[fold == k, , drop = FALSE]
  ids <- which(colMeans(!is.na(train)) >= 0.5)
  ids <- head(ids[order(apply(train[, ids], 2, var, na.rm = TRUE), decreasing = TRUE)], 25)
  fill <- apply(train[, ids], 2, median, na.rm = TRUE)
  for (j in ids) {
    train[is.na(train[, j]), j] <- fill[colnames(train)[j]]
    valid[is.na(valid[, j]), j] <- fill[colnames(train)[j]]
  }
  path <- glmnet::glmnet(train[, ids], g$Group[fold != k], family = "binomial")
  prob <- predict(path, valid[, ids], type = "response", s = fit$lambda)
  colMeans((prob > 0.5) != (g$Group[fold == k] == "B"))
})
risk <- rowMeans(loss)
se <- apply(loss, 1, sd) / sqrt(5)
best <- which.min(risk)
stopifnot(max(abs(risk - fit$cvm)) < 1e-12, max(abs(se - fit$cvsd)) < 1e-12,
          fit$lambda.min == fit$lambda[best],
          fit$lambda.1se == max(fit$lambda[risk <= risk[best] + se[best]]))
cat("PASS inner CV loss, SE and both lambda rules,", length(risk), "grid points\n")

# 弱信号下 L1 可以没有候选，联合结果仍应按原权重保留 RF 贡献及字符 ID。
set.seed(1)
noise <- matrix(2^rnorm(300), 30, dimnames = list(sprintf("%03d", 1:30), paste0("S", 1:10)))
d <- tempfile()
groups <- make_group_info(colnames(noise), rep(c("A", "B"), each = 5))
ids <- run_feature_selection(noise, groups, d, rf_ntree = 40, allow_small_sample = TRUE, stability_repeats = 2)
stopifnot(length(ids) > 0, all(ids %in% rownames(noise)),
          !nrow(read.csv(file.path(d, "l1_stability_selection.csv"))),
          all(read.csv(file.path(d, "combined_stability_scores.csv"))$L1SelectionFrequency == 0))
cat("PASS empty L1 and leading-zero IDs\n")
