timecourse_test_fixture <- function(conditions = c("control", "treated"), times = c(-2, 0, 8), n = 3L) {
  m <- expand.grid(Replicate = seq_len(n), Time = times, Condition = conditions, stringsAsFactors = FALSE)
  m$SampleID <- sprintf("Sample%03d", seq_len(nrow(m)))
  m$TimeUnit <- "h"
  y <- matrix(seq_len(2L * nrow(m)), 2L, dimnames = list(c("P01", "P02"), m$SampleID))
  data <- list(quantity = y, samples = m$SampleID, meta = data.frame(AnalysisID = rownames(y)))
  list(data = data, metadata = m, spec = list(reference_condition = conditions[1L]))
}

test_timecourse_design <- function(ctx) {
  f <- timecourse_test_fixture()
  check <- function(meta = f$metadata, spec = f$spec, data = f$data) validate_timecourse_design(data, meta, spec)
  expect_issue <- function(result, code) {
    expect_true(code %in% result$issues$Code, paste("Missing issue:", code, paste(result$issues$Code, collapse = " / ")))
  }
  target <- function(result, type) result$targets[result$targets$Type == type, , drop = FALSE]
  inputs <- list(
    standard = list(family = "standard_matrix", format = "standard_matrix", writer = write_synthetic_standard),
    diann = list(family = "dia", format = "diann", writer = write_synthetic_diann),
    spectronaut = list(family = "dia", format = "spectronaut", writer = write_synthetic_spectronaut),
    maxquant = list(family = "dda", format = "maxquant", writer = write_synthetic_maxquant)
  )
  for (name in names(inputs)) record_test(paste0("tc_d1_import_", name), {
    input <- inputs[[name]]
    p <- file.path(ctx$fixtures, paste0("tc_", name, if (name == "standard") ".csv" else ".tsv"))
    if (name == "standard") input$writer(ctx$canonical, p, ",") else input$writer(ctx$canonical, p)
    data <- load_input_dataset(p, input$family, input$format, standard_zero_mode = "zero_is_value")
    study <- timecourse_metadata_template(data)
    study$Time <- rep(c(-1, 0, 9), length.out = nrow(study))
    study$TimeUnit <- "h"
    before <- data$quantity
    res <- check(study[nrow(study):1L, ], list(single_condition = "Control"), data)
    expect_true(res$valid && res$ready_for_stage2, "Importer design not ready")
    expect_equal(res$aligned_metadata$SampleID, colnames(before))
    expect_equal(res$analysis_ids, rownames(before))
    expect_equal(res$axis$Time, c(-1, 0, 9))
    expect_true(identical(before, data$quantity), "Design changed imported quantity")
    if (name == "standard") {
      missing_data <- load_input_dataset(p, input$family, input$format, standard_zero_mode = "zero_is_missing")
      other <- check(study, list(single_condition = "Control"), missing_data)
      expect_true(other$valid, "Zero-as-missing did not preserve the design contract")
      expect_equal(res$design$matrix, other$design$matrix)
    }
  })
  record_test("tc_d1_exact_unicode_text_ids_and_mapping", {
    x <- timecourse_test_fixture("control", c(0, 4), 2L)
    ids <- c("001", "01", "A", "\u6837\u54c1")
    colnames(x$data$quantity) <- x$data$samples <- ids
    p <- file.path(ctx$fixtures, "tc_text_keys.csv")
    lines <- c('"Local ID","Visit","Arm"', paste(ids, x$metadata$Time, "Control", sep = ","))
    # Include a UTF-8 BOM as exported by some spreadsheet applications.
    lines[1] <- paste0("\ufeff", lines[1])
    writeLines(enc2utf8(lines), p, useBytes = TRUE)
    parsed <- read_timecourse_metadata(p)
    expect_equal(parsed[["Local ID"]], ids, "Quoted BOM header or exact text IDs were lost")
    result <- check(parsed[4:1, ], list(time_unit = "h", column_map = c(SampleID = "Local ID", Time = "Visit", Condition = "Arm")), x$data)
    expect_true(result$valid && result$ready_for_stage2, "Exact keys did not survive CSV mapping")
    expect_equal(result$aligned_metadata$SampleID, ids)
    expect_equal(result$sample_to_observation$MatrixColumn, 1:4)
    p2 <- file.path(ctx$fixtures, "tc_text_keys.tsv")
    writeLines(enc2utf8(c("Local ID\tVisit\tArm", paste(ids, x$metadata$Time, "Control", sep = "\t"))), p2, useBytes = TRUE)
    expect_equal(read_timecourse_metadata(p2), parsed, "TSV and CSV metadata disagree")
    parsed[["Local ID"]][3] <- "a"
    failed <- check(parsed, list(time_unit = "h", column_map = c(SampleID = "Local ID", Time = "Visit", Condition = "Arm")), x$data)
    expect_issue(failed, "missing_keys")
    expect_issue(failed, "unexpected_keys")
    expect_equal(failed$issues$Keys[failed$issues$Code == "missing_keys"][[1L]], "A")
  })
  record_test("tc_d1_missing_duplicate_wrong_keys_and_feature_axis", {
    m <- f$metadata
    m$SampleID[2] <- m$SampleID[1]
    expect_issue(check(m), "invalid_key")
    m$SampleID[2] <- NA_character_
    expect_issue(check(m), "invalid_key")
    expect_issue(check(f$metadata[-1, ]), "missing_keys")
    m <- f$metadata
    m$SampleID <- seq_len(nrow(m))
    expect_issue(check(m), "text_sample_key_required")
    broken <- f$data
    broken$meta$AnalysisID[2] <- "alien"
    expect_issue(check(data = broken), "unexpected_keys")
    broken <- f$data
    broken$sample_metadata <- data.frame(original_name = rev(f$data$samples))
    expect_true(check(data = broken)$valid, "Importer sample table should match by key")
    broken$sample_metadata$original_name[1] <- "alien"
    expect_issue(check(data = broken), "unexpected_keys")
  })
  record_test("tc_d1_reordered_matrix_and_metadata_structural_equivalence", {
    m <- f$metadata
    m$Batch <- ifelse(m$Replicate == 1, "B2", "B1")
    before <- check(m)
    x <- f$data
    x$quantity <- x$quantity[, rev(seq_len(ncol(x$quantity))), drop = FALSE]
    x$meta <- x$meta[2:1, , drop = FALSE]
    after <- check(m[c(2:nrow(m), 1), ], data = x)
    expect_equal(after$design$matrix[rownames(before$design$matrix), , drop = FALSE], before$design$matrix)
    expect_equal(before$targets, after$targets)
    expect_equal(after$design$batch_reference, "B1")
    expect_equal(after$aligned_metadata$SampleID, colnames(x$quantity))
  })
  record_test("tc_d2_irregular_time_units_baseline_and_condition", {
    spec <- c(f$spec, list(baseline = 0))
    result <- check(spec = spec)
    expect_equal(result$axis$Time, c(-2, 0, 8))
    expect_equal(result$axis$Time[result$axis$IsBaseline], 0)
    expect_equal(result$conditions$Condition, c("control", "treated"))
    expect_issue(check(spec = list()), "missing_reference_condition")
    expect_issue(check(spec = c(f$spec, list(baseline = 99))), "unknown_baseline")
    m <- f$metadata
    m$TimeUnit[2] <- "days"
    expect_issue(check(m), "mixed_time_units")
    m$TimeUnit <- NULL
    expect_issue(check(m), "missing_time_unit")
    expect_true(check(m, c(f$spec, list(time_unit = "h")))$valid)
    upstream <- check(m, c(f$spec, list(time_unit = "h", upstream_normalization = "Not normalized")))
    expect_equal(upstream$spec$upstream_normalization, "Not normalized")
    expect_equal(upstream$spec$additional_normalization, "None")
    m$Time[1] <- Inf
    expect_issue(check(m, c(f$spec, list(time_unit = "h"))), "invalid_time")
  })
  record_test("tc_d2_stage_explicit_nonlexical_order", {
    m <- f$metadata
    m$Stage <- c("Zygote", "Adult", "Larva")[match(m$Time, c(-2, 0, 8))]
    m$StageOrder <- c(1, 3, 2)[match(m$Stage, c("Zygote", "Adult", "Larva"))]
    s <- c(f$spec, list(axis = "stage", baseline = "Larva"))
    result <- check(m, s)
    expect_true(result$valid)
    expect_equal(result$axis$Stage, c("Zygote", "Larva", "Adult"))
    expect_true(all(is.na(result$axis$Time)), "Stage order became physical time")
    expect_equal(result$axis$Stage[result$axis$IsBaseline], "Larva")
    m$StageOrder[1] <- 2
    expect_issue(check(m, s), "inconsistent_stage_order")
    m$StageOrder[1] <- 1.1
    expect_issue(check(m, s), "invalid_stage")
  })
  record_test("tc_d2_inclusion_unbalance_and_empty_design_cell", {
    m <- f$metadata
    m$Include <- !(m$Condition == "treated" & m$Time == 8)
    m$Include[1] <- FALSE
    expect_issue(check(m), "missing_exclusion_reason")
    m$ExclusionReason <- ifelse(m$Include, NA_character_, "predeclared QC")
    result <- check(m)
    expect_true(result$valid && result$ready_for_stage2)
    expect_issue(result, "empty_design_cell")
    expect_equal(sort(result$cells$BiologicalN), c(0L, 2L, rep(3L, 4L)))
    expect_equal(sum(!result$sample_to_observation$Include), 4L)
    omnibus <- target(result, "overall_interaction")
    expect_equal(omnibus$BasisDF, 2L)
    expect_equal(omnibus$Reason, "missing_design_cell")
    expect_true(!omnibus$StructuralEstimable)
    expect_true(all(target(result, "overall_time")$Availability == c("EligibleForStage2", "Unsupported")))
  })
  record_test("tc_d2_batch_alias_targets_and_independent_did_weights", {
    m <- f$metadata
    m$Batch <- paste0("batch-", m$Condition)
    result <- check(m)
    expect_issue(result, "batch_confounding")
    expect_equal(result$design$batch_rank_increment, 0)
    expect_true(!any(target(result, "condition_at_time")$StructuralEstimable))
    expect_true(all(target(result, "difference_in_differences")$StructuralEstimable))
    did <- target(result, "difference_in_differences")
    coef <- setNames(ifelse(result$cells$Condition == "treated", 5 + 2 * result$axis$Time[match(result$cells$AxisID, result$axis$AxisID)], 1),
                    result$cells$CellID)
    weights <- result$design$target_weights[[did$TargetID[2]]]$cell_weights
    expect_near(as.numeric(weights %*% coef), 20)
    # Crossing Batch with the cells adds one estimable batch degree of freedom.
    m$Batch <- ifelse(m$Replicate == 1, "B1", "B2")
    crossed <- check(m)
    expect_equal(crossed$design$batch_rank_increment, 1)
    expect_true(all(crossed$targets$StructuralEstimable))
    m$Batch[1] <- NA_character_
    expect_issue(check(m), "missing_batch")
    expect_issue(check(m, c(f$spec, list(adjust_batch = FALSE))), "batch_not_modelled")
  })
  record_test("tc_d2_saturated_biological_units", {
    x <- timecourse_test_fixture("control", c(0, 4), 1L)
    res <- check(x$metadata, x$spec, x$data)
    expect_true(res$valid && !res$ready_for_stage2 && all(res$targets$StructuralEstimable))
    expect_true(all(res$targets$Reason == "no_residual_degrees_of_freedom"))
  })
  record_test("tc_d2_three_condition_complete_interaction_basis", {
    x <- timecourse_test_fixture(c("B", "A", "C"), c(0, 2, 7))
    res <- check(x$metadata, x$spec, x$data)
    omnibus <- target(res, "overall_interaction")
    expect_equal(res$conditions$Condition, c("B", "A", "C"))
    expect_equal(omnibus$BasisDF, 4L)
    expect_equal(omnibus$Availability, "EligibleForStage2")
    weights <- res$design$target_weights[[omnibus$TargetID]]$cell_weights
    expect_equal(qr(weights)$rank, 4)
  })
  record_test("tc_d3_repeated_subject_contract_and_legacy_da_guard", {
    m <- f$metadata
    m$Subject <- paste(m$Condition, m$Replicate)
    longitudinal <- check(m, c(f$spec, list(design = "repeated")))
    expect_true(longitudinal$valid && !longitudinal$inference_implemented && !longitudinal$ready_for_stage2)
    expect_true(all(longitudinal$subject_support$VisitN == 3L))
    expect_equal(target(longitudinal, "overall_interaction")$Availability, "DeferredLongitudinal")
    expect_true(all(target(longitudinal, "condition_at_time")$Reason == "condition_level_absorbed_by_subject"))
    expect_issue(check(m), "dependent_observations")
    old <- data.frame(original_name = m$SampleID, display_name = m$SampleID, group_suffix = m$Condition,
                      group = m$Condition, Subject = m$Subject)
    legacy <- validate_sample_metadata(old, matrix_sample_ids = colnames(f$data$quantity))
    expect_true(legacy$valid_for_unpaired && !legacy$valid_for_subject)
    expect_true("SubjectGroup" %in% legacy$issues$Check)
  })
  record_test("tc_d3_repeated_missing_subject_crossover_and_duplicate_visit", {
    s <- c(f$spec, list(design = "repeated"))
    m <- f$metadata
    m$Subject <- paste(m$Condition, m$Replicate)
    m$Subject[1] <- NA_character_
    expect_issue(check(m, s), "missing_subject")
    m$Subject <- as.character(m$Replicate)
    expect_issue(check(m, s), "crossover_not_supported")
    m$Subject <- paste(m$Condition, m$Replicate)
    m$Subject[2] <- m$Subject[1]
    expect_issue(check(m, s), "duplicate_subject_visit")
    m$Subject <- m$SampleID
    expect_issue(check(m, s), "no_repeated_subject")
    expect_issue(check(m, list(design = "crossover")), "unsupported_design")
  })
  record_test("tc_d3_disconnected_repeated_visits_and_singletons", {
    x <- timecourse_test_fixture("control", c(0, 2, 4, 8), 3L)
    m <- x$metadata
    m$Subject <- paste(ifelse(m$Time < 4, "early", "late"), m$Replicate)
    s <- c(x$spec, list(design = "repeated"))
    res <- check(m, s, x$data)
    expect_true(res$valid && !target(res, "overall_time")$StructuralEstimable)
    by_visit <- target(res, "adjacent_contrast")
    expect_equal(by_visit$StructuralEstimable, c(TRUE, FALSE, TRUE))
    expect_equal(by_visit$Reason[2], "aliased_or_disconnected_target")
    m$Subject[1] <- "single-visit"
    expect_issue(check(m, s, x$data), "singleton_subject")
  })
  record_test("tc_d3_confirmed_technical_runs_and_observation_counts", {
    m <- f$metadata
    m$ObservationID <- m$SampleID
    m$ObservationID[1:2] <- "O-tech"
    m$RunID <- paste0("Run-", seq_len(nrow(m)))
    expect_issue(check(m), "unconfirmed_technical_group")
    expect_issue(check(m, c(f$spec, list(aggregate_technical = TRUE))), "unconfirmed_technical_group")
    s <- c(f$spec, list(aggregate_technical = TRUE, technical_confirmed = TRUE))
    x <- f$data
    x$quantity[1, 1] <- NA_real_
    res <- check(m, s, x)
    expect_true(res$valid && res$ready_for_stage2)
    expect_equal(sum(res$cells$BiologicalN), nrow(m) - 1L)
    expect_equal(res$observations$TechnicalRunN[res$observations$ObservationID == "O-tech"], 2L)
    expect_equal(sum(res$sample_to_observation$ObservationID == "O-tech"), 2L)
    expect_equal(res$spec$technical_rule, "mean_finite_on_analysis_scale_planned")
    expect_issue(res, "unequal_technical_run_counts")
    m$RunID[2] <- m$RunID[1]
    expect_issue(check(m, s), "duplicate_run")
    m$RunID <- NULL
    expect_issue(check(m, s), "technical_run_identity_required")
    m$TechnicalReplicate <- c("1", "2", rep(NA_character_, nrow(m) - 2L))
    m$Batch <- c("different", rep("B1", nrow(m) - 1L))
    expect_issue(check(m, s), "inconsistent_technical_group")
    m$Batch <- NULL
    m$Fraction <- c("f1", "f2", rep(NA_character_, nrow(m) - 2L))
    expect_issue(check(m, s), "fraction_input_not_supported")
    m$Fraction <- NULL
    m$ObservationID <- NULL
    expect_issue(check(m, s), "missing_technical_observation")
  })
  record_test("tc_d3_biological_replicate_within_cell_and_distinct_conditions", {
    m <- f$metadata
    m$BiologicalReplicate <- as.character(m$Replicate)
    expect_true(check(m)$valid, "Replicate labels may restart in distinct cells")
    m$BiologicalReplicate[2] <- m$BiologicalReplicate[1]
    expect_issue(check(m), "duplicate_biological_unit")
  })
  record_test("tc_review_excluded_run_identity_and_observation_contribution", {
    m <- f$metadata
    m$ObservationID <- m$SampleID
    m$ObservationID[1:2] <- "A"
    m$ObservationID[4:5] <- "B"
    m$TechnicalReplicate <- NA_character_
    m$TechnicalReplicate[c(1, 2, 4, 5)] <- c("1", "2", "1", "2")
    m$RunID <- paste0("Run", seq_len(nrow(m)))
    s <- c(f$spec, list(aggregate_technical = TRUE, technical_confirmed = TRUE))
    expect_true(check(m, s)$valid)
    m$Include <- !seq_len(nrow(m)) %in% c(1, 4, 5)
    m$ExclusionReason <- ifelse(m$Include, NA_character_, "QC")
    res <- check(m, s)
    expect_true(res$valid)
    expect_equal(res$observations$TechnicalRunN[res$observations$ObservationID == "A"], 1L)
    expect_true(!"B" %in% res$observations$ObservationID)
    expect_equal(sum(res$cells$BiologicalN), sum(m$Include))
    m$RunID[1] <- m$RunID[3]
    expect_issue(check(m, s), "conflicting_run_observation")
    broken <- f$data
    names(broken$meta) <- "AnalysisID_other"
    expect_issue(check(data = broken), "invalid_key")
    broken <- f$data
    broken$sample_metadata <- data.frame(original_name_other = broken$samples)
    expect_issue(check(data = broken), "invalid_key")
  })
  record_test("tc_review_svd_batch_and_full_interaction_target_space", {
    x <- timecourse_test_fixture(c("A", "B", "C"), c(0, 2, 7))
    m <- x$metadata
    projection <- function(z) {
      dec <- svd(z, nu = 0)
      basis <- dec$v[, dec$d > 1e-9, drop = FALSE]
      tcrossprod(basis)
    }
    a <- check(m, x$spec, x$data)
    b <- check(m, list(reference_condition = "C", baseline = 2), x$data)
    full <- function(d) d$design$target_weights[[target(d, "overall_interaction")$TargetID]]$cell_weights
    reference <- kronecker(rbind(c(-1, 1, 0), c(-1, 0, 1)), rbind(c(-1, 1, 0), c(-1, 0, 1)))
    cells_b <- match(paste(a$cells$Condition, a$cells$AxisID), paste(b$cells$Condition, b$cells$AxisID))
    expect_near(projection(full(a)), projection(reference))
    expect_near(projection(full(b)[, cells_b]), projection(reference))
    for (batch in list(m$Time == 7, m$Condition == "C", m$Time == 7 & m$Condition == "C")) {
      m$Batch <- ifelse(batch, "B2", "B1")
      m$Include <- !(m$Condition == "B" & m$Time == 2)
      m$ExclusionReason <- ifelse(m$Include, NA_character_, "QC")
      d <- check(m, x$spec, x$data)
      z <- cbind(outer(paste(m$Condition[m$Include], m$Time[m$Include]),
                       paste(a$cells$Condition, rep(c(0, 2, 7), 3)), "==") * 1, batch[m$Include])
      expected <- vapply(d$design$target_weights, function(w) {
        l <- cbind(w$cell_weights, 0)
        max(abs(l - l %*% projection(z))) < 1e-9
      }, logical(1))
      expect_equal(d$targets$StructuralEstimable, unname(expected))
      expect_true(!target(d, "overall_interaction")$StructuralEstimable && any(expected))
    }
    m$Include <- m$Time != 7
    m$ExclusionReason <- ifelse(m$Include, NA_character_, "QC")
    d <- check(m, x$spec, x$data)
    expect_equal(d$axis$Time, c(0, 2))
    expect_equal(target(d, "overall_interaction")$BasisDF, 2L)
  })
  record_test("tc_review_subject_missing_visits_against_full_fixed_design", {
    m <- f$metadata
    m$Subject <- paste(m$Condition, m$Replicate)
    m$Include <- !seq_len(nrow(m)) %in% c(1, 6, 15)
    m$ExclusionReason <- ifelse(m$Include, NA_character_, "absent visit")
    d <- check(m, c(f$spec, list(design = "repeated")))
    included <- m[m$Include, ]
    z <- cbind(outer(included$Subject, unique(included$Subject), "==") * 1,
               outer(paste(included$Condition, included$Time),
                     paste(d$cells$Condition, rep(c(-2, 0, 8), 2)), "==") * 1)
    dec <- svd(z, nu = 0)
    basis <- dec$v[, dec$d > 1e-9, drop = FALSE]
    expected <- vapply(d$design$target_weights, function(w) {
      l <- cbind(matrix(0, nrow(w$cell_weights), length(unique(included$Subject))), w$cell_weights)
      max(abs(l - (l %*% basis) %*% t(basis))) < 1e-9
    }, logical(1))
    expect_equal(d$targets$StructuralEstimable, unname(expected))
    expect_true(all(!expected[d$targets$Type == "condition_at_time"]))
    expect_true(all(expected[d$targets$Type == "overall_time"]))
  })
}
