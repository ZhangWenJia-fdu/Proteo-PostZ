# T2 Protein Explorer core tests.  All values and identifiers are synthetic.

test_protein_explorer <- function(ctx) {
  meta <- data.frame(
    AnalysisID = c("P1", "P2", "P3", "P4", "P5", "P6"),
    ProteinName = c("Protein alpha", "Protein beta", "Protein gamma", "Protein delta", "Protein epsilon", "Protein zeta"),
    GeneName = c("GENE1", "GENE2", "DUPGENE", "DUPGENE", "GENE5", NA),
    Accession = c("ACC1", "ACC2", "ACC3", "ACC4", "ACC5", NA),
    SourceProteinGroup = c("PG1", "PG2", "PG3;PG3_MEMBER", "PG4", "PG5", NA),
    SourceAccessions = c("ACC1", "ACC2", "ACC3;ACC3B", "ACC4", "sp|P12345|ALPHA;ACC5", NA),
    SourceGenes = c("GENE1", "GENE2", "DUPGENE;OTHER3", "DUPGENE", "GENE5", NA),
    stringsAsFactors = FALSE, check.names = FALSE
  )
  samples <- c("S1", "S2", "S3", "S4", "S5", "S6")
  mat <- matrix(c(
    1, 2, 3, 4, 5, 6,
    2, NA, 4, NA, 6, 8,
    1, 2, NA, 4, 5, NA,
    NA, NA, NA, NA, NA, NA,
    0, 0, 0, 0, 0, 0,
    -2, -1, 0, 1, 2, 3
  ), nrow = 6, byrow = TRUE, dimnames = list(meta$AnalysisID, samples))
  sample_meta <- data.frame(original_name = samples, display_name = paste0("Shown", 1:6),
    group_suffix = c("A", "A", "A", "B", "B", "B"), group = c("GroupA", "GroupA", "GroupA", "GroupB", "GroupB", "GroupB"),
    Subject = c("S01", "S02", "S03", "S01", "S02", "S03"), stringsAsFactors = FALSE)
  source_data <- list(quantity = mat, meta = meta, samples = samples, sample_metadata = sample_meta, input_source = "diann", software = "DIANN")
  index <- build_protein_explorer_index(source_data)

  record_test("t2_lookup_exact_analysis_id", {
    r <- resolve_protein_explorer_lookup(index, " P2 ", "AnalysisID")
    expect_equal(r$status, "exact_unique", "Exact AnalysisID lookup did not resolve uniquely")
    expect_equal(r$selected_analysis_id, "P2", "Exact AnalysisID resolved to the wrong quantified row")
  })
  record_test("t2_lookup_exact_gene_accession_group", {
    expect_equal(resolve_protein_explorer_lookup(index, "GENE1", "Gene")$selected_analysis_id, "P1", "Gene lookup failed")
    expect_equal(resolve_protein_explorer_lookup(index, "ACC1", "Accession")$selected_analysis_id, "P1", "Accession lookup failed")
    expect_equal(resolve_protein_explorer_lookup(index, "PG1", "ProteinGroup")$selected_analysis_id, "P1", "Whole protein-group lookup failed")
    member <- resolve_protein_explorer_lookup(index, "ACC3B", "Accession")
    expect_equal(member$status, "exact_unique", "Known semicolon member accession did not resolve")
    expect_true(any(member$resolution$MatchType == "member"), "Member accession evidence was not retained")
    pipe <- resolve_protein_explorer_lookup(index, "P12345", "SourceAccessions")
    expect_equal(pipe$selected_analysis_id, "P5", "Recognized UniProt envelope was not safely resolved")
  })
  record_test("t2_lookup_ambiguous_unavailable_not_found_case", {
    amb <- resolve_protein_explorer_lookup(index, "DUPGENE", "Gene")
    expect_equal(amb$status, "exact_ambiguous", "Duplicate gene did not remain ambiguous")
    expect_equal(sort(unique(amb$candidates$AnalysisID)), c("P3", "P4"), "Ambiguous candidates were collapsed or changed")
    expect_true(is.na(amb$selected_analysis_id), "Ambiguous lookup selected a first candidate automatically")
    chosen <- select_protein_explorer_candidate(amb, "P4")
    expect_equal(chosen$selected_analysis_id, "P4", "Explicit candidate selection did not retain the chosen AnalysisID")
    expect_true(all(chosen$resolution$Selected[chosen$resolution$AnalysisID == "P4"]), "Explicit candidate selection was not recorded")
    expect_equal(resolve_protein_explorer_lookup(index, "GENE1", "FeatureID")$status, "field_unavailable", "Unavailable field was confused with not found")
    expect_equal(resolve_protein_explorer_lookup(index, "NO_SUCH_ID", "Gene")$status, "not_found", "Not-found status was not explicit")
    expect_equal(resolve_protein_explorer_lookup(index, "gene1", "Gene")$status, "not_found", "Canonical lookup was not case-sensitive")
  })
  record_test("t2_lookup_no_merge_and_auto_evidence", {
    auto <- resolve_protein_explorer_lookup(index, "DUPGENE", "Auto")
    expect_equal(auto$status, "exact_ambiguous", "Auto lookup did not preserve biological ambiguity")
    expect_equal(length(unique(auto$candidates$AnalysisID)), 2L, "Auto lookup merged duplicate quantified rows")
    expect_true(all(auto$candidates$SourceEvidence != ""), "Lookup source evidence was not exportable")
    expect_true(all(c("Query", "MatchedField", "MatchType", "AnalysisID", "AmbiguityStatus") %in% colnames(auto$resolution)), "Lookup resolution schema is incomplete")
  })

  before <- source_data$quantity
  long <- protein_explorer_long_data(source_data, "P2", display_scale = "log2p1")
  record_test("t2_long_single_protein_na_preserving", {
    expect_equal(nrow(long), ncol(mat), "Single-protein long data has the wrong number of sample rows")
    expect_equal(sum(long$Missing), 2L, "NA mask was not retained in long data")
    expect_true(is.na(long$DisplayValue[2]) && is.na(long$DisplayValue[4]), "Missing quantities were not preserved as NA")
    expect_equal(long$SampleID, samples, "Immutable sample identities were not retained")
    expect_equal(long$Sample, sample_meta$display_name, "Display sample names were not aligned")
    expect_equal(source_data$quantity, before, "Long-data construction mutated the source matrix")
  })
  record_test("t2_long_multiple_all_missing_zero_and_already_log2", {
    multi <- protein_explorer_long_data(source_data, c("P1", "P4", "P5"), display_scale = "log2p1")
    expect_equal(nrow(multi), 18L, "Multiple selected proteins did not preserve one row per sample")
    zero <- multi[multi$AnalysisID == "P5", , drop = FALSE]
    expect_true(all(!zero$Missing) && all(zero$Quantity == 0), "Observed zero was converted to missing")
    all_missing <- multi[multi$AnalysisID == "P4", , drop = FALSE]
    expect_true(all(all_missing$Missing) && all(is.na(all_missing$DisplayValue)), "All-missing protein was not represented explicitly")
    logged <- protein_explorer_long_data(source_data, "P6", display_scale = "already_log2")
    expect_equal(logged$DisplayValue, as.numeric(mat["P6", ]), "Explicit already-log2 data was transformed")
  })
  summaries <- protein_explorer_group_summaries(long)
  record_test("t2_summary_n0_n1_n2_mean_sd_sem_detection", {
    all_missing <- protein_explorer_group_summaries(protein_explorer_long_data(source_data, "P4"))[1, ]
    expect_equal(all_missing$Observed_N, 0L, "n=0 observed count is wrong")
    expect_true(is.na(all_missing$Mean) && is.na(all_missing$SD) && is.na(all_missing$SEM), "n=0 summaries were not NA")
    n2 <- summaries[summaries$Group == "GroupA", , drop = FALSE]
    expect_equal(n2$Observed_N, 2L, "Known group n was wrong")
    expect_near(n2$Mean, mean(log2(c(3, 5))), message = "Known mean is wrong")
    expect_near(n2$SD, stats::sd(log2(c(3, 5))), message = "Known sample SD is wrong")
    expect_near(n2$SEM, stats::sd(log2(c(3, 5))) / sqrt(2), message = "Known SEM is wrong")
    expect_equal(n2$Missing_N, 1L, "Missing count is wrong")
    expect_near(n2$Detection_Percent, 200 / 3, message = "Detection percentage is wrong")
    one_data <- protein_explorer_long_data(source_data, "P1")
    one_data <- one_data[one_data$SampleID == "S1", , drop = FALSE]
    one <- protein_explorer_group_summaries(one_data)[1, ]
    expect_true(is.na(one$SD) && is.na(one$SEM), "n=1 SD/SEM should be NA")
  })

  record_test("t2_plot_modes_and_violin_safety", {
    for (mode in c("boxplot", "violin", "points", "boxplot_points", "violin_points")) {
      p <- protein_explorer_plot(long, mode = mode)
      expect_true(inherits(p, "ggplot"), paste(mode, "did not return a ggplot object"))
    }
    safe <- protein_explorer_plot(protein_explorer_long_data(source_data, "P1"), mode = "violin")
    expect_true(length(attr(safe, "protein_explorer_notes")) == 0L, "Adequate violin data was incorrectly suppressed")
    sparse <- protein_explorer_plot(protein_explorer_long_data(source_data, "P2"), mode = "violin")
    expect_true(any(grepl("Violin density unavailable", attr(sparse, "protein_explorer_notes"))), "Sparse violin reason was not returned")
    constant <- protein_explorer_plot(protein_explorer_long_data(source_data, "P5"), mode = "violin")
    expect_true(any(grepl("2 distinct", attr(constant, "protein_explorer_notes"))), "Constant violin reason was not returned")
    built <- ggplot2::ggplot_build(sparse)
    expect_true(length(built$data) >= 1L, "Sparse violin plot lost its fallback point layer")
  })
  record_test("t2_exploratory_welch_and_pairing", {
    welch_data <- data.frame(AnalysisID = "P1", Group = c(rep("A", 3), rep("B", 3)), Subject = NA_character_,
      Quantity = c(1, 2, 3, 4, 6, 8), DisplayValue = c(1, 2, 3, 4, 6, 8), DisplayScale = "raw", Missing = FALSE, stringsAsFactors = FALSE)
    got <- protein_explorer_unpaired_test(welch_data, "A", "B")
    oracle <- stats::t.test(c(4, 6, 8), c(1, 2, 3), var.equal = FALSE)
    expect_near(got$P.Value, oracle$p.value, message = "Welch P-value differs from oracle")
    expect_near(got$Effect, 4, message = "Welch effect differs from oracle")
    insufficient <- protein_explorer_unpaired_test(welch_data[1:3, ], "A", "B")
    expect_equal(insufficient$Status, "not_testable", "Insufficient unpaired n did not return explicit status")
    paired <- protein_explorer_long_data(source_data, "P1", display_scale = "log2p1")
    paired$Group <- as.character(paired$Group); paired$Group[paired$Group == "GroupA"] <- "A"; paired$Group[paired$Group == "GroupB"] <- "B"
    paired$Quantity[paired$Subject == "S02" & paired$Group == "B"] <- NA_real_; paired$DisplayValue[paired$Subject == "S02" & paired$Group == "B"] <- NA_real_
    paired_result <- protein_explorer_paired_test(paired, "A", "B")
    expect_equal(paired_result$Status, "not_testable", "Incomplete paired observations incorrectly produced a test with fewer than 3 pairs")
    complete <- paired; complete$Quantity[complete$Subject == "S02" & complete$Group == "B"] <- 4; complete$DisplayValue[complete$Subject == "S02" & complete$Group == "B"] <- log2(5)
    complete_result <- protein_explorer_paired_test(complete, "A", "B")
    expect_equal(complete_result$Status, "ok", "Complete true paired observations were not testable")
    expect_equal(complete_result$CompletePairN, 3L, "Complete paired count is wrong")
    duplicate <- rbind(complete, complete[complete$Subject == "S01" & complete$Group == "A", , drop = FALSE])
    expect_equal(protein_explorer_paired_test(duplicate, "A", "B")$Status, "not_testable", "Duplicate Subject x Group was not rejected")
    blank <- complete; blank$Subject[1] <- NA_character_
    expect_equal(protein_explorer_paired_test(blank, "A", "B")$Status, "not_testable", "Blank Subject was not rejected")
  })
  record_test("t2_pair_constant_and_raw_ratio_guards", {
    constant <- data.frame(AnalysisID = "P1", Group = c(rep("A", 3), rep("B", 3)), Subject = rep(c("S1", "S2", "S3"), 2),
      Quantity = 2, DisplayValue = 1, DisplayScale = "already_log2", Missing = FALSE, stringsAsFactors = FALSE)
    result <- protein_explorer_paired_test(constant, "A", "B")
    expect_equal(result$Status, "not_testable", "Constant paired differences were not marked not-testable")
    invalid_ratio <- protein_explorer_unpaired_test(data.frame(AnalysisID = "P1", Group = c("A", "A", "B", "B"), Subject = NA_character_, Quantity = c(0, 0, 1, 2), DisplayValue = c(0, 0, 1, 2), DisplayScale = "raw", Missing = FALSE, stringsAsFactors = FALSE), "A", "B")
    expect_true(is.na(invalid_ratio$RawLog2MeanRatio) && nzchar(invalid_ratio$Reason), "Invalid raw mean ratio did not return NA plus a reason")
  })
  record_test("t2_panel_bh_selected_family", {
    tests <- data.frame(AnalysisID = c("P1", "P2", "P3"), P.Value = c(0.01, NA, 0.04), stringsAsFactors = FALSE)
    adjusted <- protein_explorer_panel_bh(tests, c("P1", "P2", "P3"), "A", "B")
    expect_equal(adjusted$TestedN[[1L]], 2L, "Panel BH tested count includes invalid P-values")
    expect_near(adjusted$Panel_BH_P.Value[c(1, 3)], c(0.02, 0.04), message = "Panel BH did not use valid selected P-values")
    expect_true(all(is.na(adjusted$Panel_BH_P.Value[2])), "Invalid P-value received a fabricated q-value")
    expect_equal(adjusted$AdjustmentScope[[1L]], "selected_proteins_within_comparison", "Panel BH scope was not explicit")
  })
  TRUE
}
