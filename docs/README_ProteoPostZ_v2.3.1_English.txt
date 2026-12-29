ProteoPostZ V2.3.1  |  User guide

1. Choose a workflow

ProteoPostZ is a native Windows desktop application for downstream proteomics data analysis. It supports local analysis of protein-level results from DIA and DDA workflows and user-defined quantitative matrices. Start on Input. Choose Qualitative plots for identification and count summaries, Quantitative plots for quality control (QC), group comparisons, feature selection or inferred pseudotime, Protein Explorer to inspect named proteins, and Time-course to analyze known times or ordered stages.

For a time series, a practical sequence is to check import and missingness, apply the study metadata, inspect the statistical results, and then choose patterns or clusters to investigate. Enrichment is optional. Keep the original matrix and your metadata with the analysis record.

2. Install and start

Download ProteoPostZ_v2.3.1_windows_x64_release.zip from the V2.3.1 Release page. We recommend verifying the ZIP against the separate SHA256SUMS.txt file. Extract the entire ZIP and run ProteoPostZ_v2.3.1_windows_x64_setup.exe as administrator to install the desktop application. Start ProteoPostZ as a standard user. For detailed installation, upgrade and uninstallation instructions, see docs/INSTALL_UNINSTALL.md in the application installation directory or the source repository.

Use native Windows x64 with the machine-wide Microsoft WebView2 Evergreen Runtime x64, version 142.0.3595.80 or later. For offline installation, obtain the Evergreen Standalone Installer x64 in advance if required. R, the R libraries and the .NET runtime are included. The first start may take longer while dependencies are checked. Downloading additional online resources requires internet access.

3. Import data

On Input, use Browse to choose the result file. Select Input category and check Software format. If automatic detection is unclear, choose the correct importer explicitly. For software reports, Accessions is the default row identifier. Protein or gene names can help with display, but names may be missing or shared. Keep the AnalysisID mapping for downstream comparisons.

DIA-NN. Use a protein-group pg_matrix table. The sample quantity columns also supply count evidence. Spectronaut. Include both PG.Quantity for quantification and PG.IBAQ for identification with matching sample names. Check for repeated names after removal of run-specific text. Observed numeric zeros in these DIA inputs are retained.

FragPipe/MSFragger. Use combined_protein.tsv with sample MaxLFQ Intensity for quantity and Spectral Count > 0 for identification. MaxQuant. Use proteinGroups.txt with sample LFQ intensity. Reverse, contaminant and only-identified-by-site entries are filtered. Identification requires MS/MS count > 0 for the matching sample (new in V2.3.1). Pooled counts are ignored. If sample evidence cannot be paired, you can confirm quantification only. Identification-based plots then remain unavailable. Quantity zeros in these formats are missing.

PEAKS. Supply one protein table. DB uses Area <sample> and sample Coverage(%) > 0. LFQ uses <sample> Area, excluding group areas, ratios and profiles. LFQ has no independent sample identification count. The DB layout takes precedence if both are recognized. The first Top == TRUE entry represents each protein group. Area zero is missing.

Standard matrix. Use CSV or TSV with unique row IDs in the first column and one numeric column per sample. Select whether zero is valid or missing. Blanks, NA and NaN are missing. A sample cannot become entirely missing. For Time-course enrichment only, enable First column contains UniProt accessions before loading if every row carries a suitable accession. Otherwise leave it off and supply an ID mapping later.

Choose a new, empty Output directory and click Load data. Inspect the detected format, sample and protein counts, and a few known values. In Sample groups, enter suffixes such as A and B for GroupA and GroupB. Keep display names unique. Enter Subject only for a genuine repeated individual. Group membership, Subject and Time-course metadata serve different purposes.

4. Check coverage and quantitative quality

Qualitative plots offers protein counts, Venn, UpSet and physicochemical distributions. Check whether a count represents identification or quantification. In property plots, review annotation coverage and units. The MW and Length square-root option changes the axis display. Sparse groups may have points but no density curve.

Physicochemical analysis · What's new in V2.3.1

Transmembrane region statistics now distinguish valid zeros from missing or unparseable annotations. Other/Unknown has been split into Other and Unknown, with the original priority of the first four categories preserved. A Windows launcher can now generate UniProt tables for additional organisms.

Choosing an annotation source

• Use the built-in reviewed tables for human and mouse or the all-entry table for C. elegans.
• For other organisms or a different review filter, use the UniProt generator below.
• For private databases, skip to Custom annotation table preparation.

Generating UniProt annotation tables

You can generate an annotation table without installing or starting ProteoPostZ. The generator requires internet access and R. Keep Generate_UniProt_Annotations.cmd and fetch_uniprot_annotations_v2.3.1.R together in the writable UniProt_Annotation_Tool folder. The CMD launcher runs the R script in that folder.

• If ProteoPostZ is installed, the launcher first looks for its bundled Portable R. No additional R installation or packages are needed. If detection fails, drag the installation folder containing the portable subfolder onto the CMD icon.
• If ProteoPostZ is not installed, follow “Standalone R setup” below. Once R is ready, you can also use the launcher without typing any commands.

1. Open the extracted UniProt_Annotation_Tool folder and double-click Generate_UniProt_Annotations.cmd.
2. Search UniProt Taxonomy (https://www.uniprot.org/taxonomy) by scientific name. Verify the name and taxonomic rank, then enter the numeric Taxonomy ID. The query includes descendant taxa. Large queries may require substantial memory.
3. Press Enter or type 1 for reviewed entries only. Type 2 for all entries, including unreviewed records.
4. Press Enter or type Y to retain Sequence, SubcellularLocation and Transmembrane. N omits only those three columns. Calculations, classification and version records are unchanged.
5. Check the entry count, release and path displayed on completion. The CSV is saved beside the scripts, for example uniprot_reviewed_taxid559292_annotations.csv. Existing names receive a suffix such as _1 or _2. Each page gets up to four attempts. If release headers conflict, the query stops. Try again later.

Standalone R setup (skip if using the R bundled with ProteoPostZ)

Use R 4.1 or later. Check that Rscript --version works in Windows Command Prompt. If the command is not found, add the folder containing Rscript.exe to PATH and reopen Command Prompt. The required packages are data.table, httr and Peptides. If needed, install them in the R console with the following command.

install.packages(c("data.table", "httr", "Peptides"))

Optional command-line usage

You can also run the R script directly from Command Prompt in the script folder. The last two arguments select the entry filter and whether to include raw fields (defaults reviewed and yes). Quote paths containing spaces.

Rscript fetch_uniprot_annotations_v2.3.1.R --help
Rscript fetch_uniprot_annotations_v2.3.1.R 559292 yeast_reviewed.csv reviewed yes
Rscript fetch_uniprot_annotations_v2.3.1.R 559292 yeast_all.csv all no

Custom annotation table preparation

In ProteoPostZ, open Qualitative plots, select Custom annotation path below and enter the local path to the generated CSV or your own UTF-8 CSV or TSV file. If you generated the table on another computer, copy it to the analysis computer first. Private databases need only the seven columns below. No UniProt account, download or script is required. Use the exact case shown. Column order is flexible. Start with annotation_template.csv or annotation_template.tsv. The example values are synthetic.

Accession           Text, unique and nonblank. Match the imported protein accession exactly, including case and isoform suffix. For Standard matrix use the first-column ID directly. Preserve leading zeros.
GRAVY               Numeric, mean residue hydropathy.
TM_helices          Nonnegative integer, number of annotated transmembrane regions.
Subcellular_class   Text, one category per protein. Custom labels are accepted.
MW                  Positive number, molecular weight in Da.
pI                  Numeric, predicted isoelectric point (0–14).
Length              Positive integer, sequence length in amino acids.

Use a decimal point without thousands separators. Leave missing values blank or use NA. Each distribution uses its own available values. Review annotation_mapping_coverage.csv for the fraction of distinct IDs matched per group. If coverage is low, check species and identifiers. No matches across all groups stops the analysis. Unmatched IDs remain in the long table and enter neither proportion.

Interpretation and limitations

TM_helices counts UniProt annotations in generated tables. It does not predict helices or establish experimentally verified topology. A valid entry with no annotated region counts as 0. Missing and unparseable counts are excluded. The TM plot groups valid counts into 0, 1, 2 and ≥3. Groups without valid counts have no TM estimate. All matched proteins enter localization fractions, including Unknown. Missing labels become Unknown. Custom tables using the older Other/Unknown label retain that category without automatic splitting. The generator uses the first matching category in this order:
Mitochondria (mitochondrial), Nucleus (nuclear or nucleolar), Cytoplasm (cytoplasmic or cytosolic), Membrane (membrane text or positive TM count), Other (remaining localization text), Unknown (no usable information).

Optional columns include raw Sequence, SubcellularLocation and Transmembrane. Calculations use the 20 standard residues after cleaning, Kyte–Doolittle GRAVY, average sequence MW and EMBOSS pK values for pI. TMStatus, when present, admits only valid counts. missing and parse_failed are excluded. Legacy AnnotationStatus=not_found_in_uniprot marks unmatched records. OrganismID, ReviewedOnly and Query describe the request. UniProtRelease and UniProtReleaseDate come from response headers when available. Unknown denotes unavailable provenance, including historical built-in releases. BuildDate is the local build date and cannot identify a release.


Quantitative plots → Page 1. Compare missingness and abundance distributions before testing a biological hypothesis. Quantitative QC boxplots can use all quantified proteins or only those common to the selected samples. Check sample and group filters before comparing runs. Rank-abundance plots help identify changes in dynamic range. For Spectronaut, choose PG.Quantity (default) or PG.IBAQ for the rank plot and its data (new in V2.3.1). Other quantitative analyses use PG.Quantity.

Correlation defaults to Pearson and Pairwise complete (no imputation), with at least 3 shared observations. Each pair may use a different protein set. Inspect shared counts. Spearman compares ranks. Complete across selected samples holds the protein set constant. For older analyses choose Legacy: 30% + median imputation and match the previous sample set and scale. Undefined correlations remain missing. If clustering lacks finite distances, use Original or By group.

CV ridgeline requires linear abundance. CV (%) = 100 × sample SD / mean, with at least two finite values and a positive mean. Common, the default, requires observations in every selected sample. Complete within each group requires completeness separately in each group. Available filters within each group. Its default requires both 3 values and 75%, rounded up. A group of five therefore needs four values. The count-only and percentage-only options apply separately.

All eligible values retains CVs above the axis maximum in the statistics and CSV. The default 60% limit sets the view. Legacy: exclude values above axis max also truncates statistics. To reconstruct an earlier within-group analysis, match its coverage rule as well as its range, zero convention and groups. A change in included proteins can shift the median.

5. Explore samples and compare groups

Page 2 offers PCA, UMAP and t-SNE. Match Abundance transformation to each input. Where available, log2(x+1) is for nonnegative data, log2(x) requires positive observations, and Already log2 prevents repeated transformation. Choose filtering before inspecting group separation. UMAP starts at 10 neighbors and min_dist 0.1. t-SNE starts with automatic perplexity and 1,000 iterations. Inspect sample labels and batch patterns. An embedding alone provides no test of a group effect.

Page 3. Volcano provides the legacy two-group limma or Welch workflow. Check the selected scale and whether the effect is a mean difference on that scale or the log2 ratio of raw means. Expression heatmap displays abundance with independent row and column clustering. The Effect heatmap below displays fitted contrasts.

Page 3. Differential Analysis 2.0 fits the selected groups together. Choose the engine, groups, reference, scale and contrast direction. Minimum observed fraction defaults to 0. Optional Subject fixed effects require valid IDs and an estimable design. Inspect confounding and residual degrees of freedom. This setting is separate from the paired t-test in Protein Explorer and the repeated-measures restriction in Time-course.

limma is the default. Raw linear input defaults to log2(x+1). Positive raw values can use log2(x). Already-log2 values remain on their input scale. With proDA, supply data without conventional pre-imputation. Raw data must be positive and use log2(x). The proDA workflow rejects an exact observed zero on the model scale, including raw 1, logged 0 or a zero created by optional median normalization. That normalization is off by default. Do not add a constant or recode real observations as missing to bypass a check.

Effect = comparison − reference. Reference vs others compares each other group with the reference. Selected pairwise uses the directed pair. All pairwise uses each unordered pair once, later minus earlier in the selected order. For a weighted comparison such as Combo − (A + B)/2, enter +1, −0.5 and −0.5. Positive weights sum to +1 and negative weights to −1. Verify labels before running.

For three or more groups, the overall group test is available. It has its own Benjamini–Hochberg (BH) family. Each directed contrast has its own adjustment across tested proteins. Overall significance does not gate the contrasts. At the default thresholds, Up and Down require q < 0.05 and |Effect| ≥ 1 with the appropriate sign. NotSig indicates a valid test that did not meet both criteria. NotTestable indicates no valid test.

Multi-contrast summary reuses stored results. Inspect directional counts and the AnalysisID × ContrastID Effect heatmap. Choose the significant union, explicit IDs or all eligible proteins. The union includes proteins passing any selected contrast and has no single global FDR. The display limit can omit rows. Missing effects remain NA. Clustering changes the display order only.

6. Known time or stage order

Time-course → Study Design. Start from Download metadata template. Keep the SampleID column aligned with the loaded matrix. Use one TimeUnit for numeric Time or pair each Stage with an integer StageOrder. Specify Condition, the reference for multiple conditions, and the baseline if it differs from the first point. Review Batch and biological units. Technical runs from the same observation need an explicit ObservationID and confirmation. Click Apply metadata and inspect Validation Issues.

Independent assumes that biological units (such as patients or experimental animals) are independent of one another and each contributes one sample across the entire study. Repeated measures means sampling the same individual at multiple times. Keep the same Subject ID across visits. V2.3.1 continues to support time-course inference only for independent samples. Repeated measures support only design prechecks and export of those results. Do not treat visits as independent samples. In some simulations, the longitudinal model we tested did not reliably control the false discovery rate, particularly with individual differences in response, temporal autocorrelation or unequal variances. We may evaluate linear mixed-effects models in a future version. Declare the scale, including any upstream transformation. Save CSV preserves the metadata draft. Apply it again after editing.

Statistics. Click Run Analysis. Start with the overall test for each condition. Examine baseline or adjacent differences to locate changes. For treatment effects, inspect the interaction and compare changes against the reference condition at the same time. Read pointwise intervals, coverage and diagnostic plots together.

Patterns and Clustering. Run Patterns to distinguish early, late, internal step, monotonic, peak, valley and complex profiles. Check SelectionPass separately. For clustering choose a condition and population. Compare K-means, hierarchical or fuzzy C-means profiles. Row standardization emphasizes shape. A fuzzy membership value indicates relative affinity and is not a P-value.

Enrichment. Select a compatible resource, protein mapping, query and background. Click Preview mapping & background before Run Enrichment. Species and protein matching are separate checks. Compare mapped query and background counts, then read hit counts, fold enrichment and term FDR. Record the resource release and whether it uses orthology inference.

Export current tab saves one tab at a time. Select Full results for detailed reuse, Summary results for a concise overview, Current selection for the displayed view or Custom export for specific tables. Keep manifest.json. The detailed guide includes single-condition, multi-condition and ordered-stage examples.

7. Select features, infer pseudotime and inspect proteins

Quantitative plots → Page 4. Choose RF, L1 or RF + L1. Check the actual split, training sample counts, seed and stability settings. V2.3.0 applies the L1 weight once in combined scoring. Feature UMAP and Feature Heatmap reuse selections in the current session. A separation plot based on selected proteins cannot serve as independent validation.

Quantitative plots → Page 5. Slingshot uses PCA or UMAP with group information. Choose a biologically justified start and, if needed, an end group. Interpret pseudotime as an inferred ordering. Use Time-course when elapsed time or stage order is known.

Protein Explorer. Enter one exact identifier per line and Resolve queries. Select ambiguous candidates explicitly, verify the panel and click Generate panel. Optional comparisons use Welch or a Subject-paired test. Connecting lines do not select a test. BH correction covers the chosen panel for one comparison.

8. Keep a reproducible record

Use Exported files to inspect the current output directory. Keep PDFs with their CSV tables, settings, analysis_manifest.json, analysis_summary.html and module-specific manifests when produced. Reusing a directory can overwrite some files while retaining unrelated earlier results. After interruption, rerun in a fresh empty directory. Before sharing, review sample names, paths and study identifiers in your own outputs.

Detailed bilingual guides in the distribution

README_Time-course_parameters_v2.3.1_Bilingual.txt

README_Protein_Explorer_parameters_v2.3.1_Bilingual.txt

README_ML_parameters_v2.3.1_Bilingual.txt

Developed and maintained by Wenjia Zhang. This product includes software developed by the Delft University of Technology.
