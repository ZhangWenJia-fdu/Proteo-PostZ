# ProteoPostZ V2.3.1

Annotation tools · [Windows launcher](tools/Generate_UniProt_Annotations.cmd) · [UniProt generator](tools/fetch_uniprot_annotations_v2.3.1.R) · [CSV](docs/annotation_template.csv) · [TSV](docs/annotation_template.tsv)

ProteoPostZ is a Windows desktop application for local analysis of protein-level DIA and DDA results and user-prepared quantitative matrices. It combines quality control, protein inspection, statistical comparisons, time-course analysis and figure export.

**[Download for Windows x64](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.3.1)** · [Release notes](RELEASE_NOTES_v2.3.1.md) · [English guide](docs/README_ProteoPostZ_v2.3.1_English.txt) · [中文说明](docs/README_ProteoPostZ_v2.3.1_中文说明.txt)

For a hands-on introduction, download [ProteoPostZ_v2.3.1_examples.zip](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/download/v2.3.1/ProteoPostZ_v2.3.1_examples.zip). The bilingual walkthrough covers two synthetic datasets in both Standard matrix and Spectronaut formats.

## Time-course

Use a known sampling schedule or ordered biological stages to ask when proteins change and whether the response differs between conditions. The workflow supports independent biological samples at equally or unequally spaced times.

| Step | What to do | What to check |
| --- | --- | --- |
| Study Design | Download the sample template, enter Time and TimeUnit or Stage and StageOrder, then apply metadata. | Sample matching, independent units, technical runs, batch and baseline |
| Statistics | Fit a limma model and examine overall tests, baseline and adjacent contrasts, same-time comparisons and interactions. | Direction, estimates, pointwise intervals, testability and FDR |
| Patterns | Classify fitted profiles by timing and shape. | Amplitude, tolerance and SelectionPass |
| Clustering | Explore K-means, hierarchical clustering or fuzzy C-means. | Selected population, standardized trajectories, memberships and diagnostics |
| Enrichment | Compare a query with an explicit background using Gene Ontology, Reactome or a compatible local resource. | Taxonomy, identifier coverage, term sizes, hits and adjusted P values |

For example, compare treated and control samples at 0, 2, 8 and 24 h. A change in the treatment group alone cannot establish a treatment-specific time response. Examine the interaction, then inspect a difference-in-differences contrast for the time of interest.

**Independent** assumes that biological units (such as patients or experimental animals) are independent of one another and each contributes one sample across the entire study. **Repeated measures** means sampling the same individual at multiple times. Keep the same Subject ID across visits. V2.3.1 supports inference only for Independent and allows design checks and export only for Repeated measures. Do not treat visits as independent samples. In some simulations, the longitudinal model we tested did not reliably control the false discovery rate, particularly with individual differences in response, temporal autocorrelation or unequal variances. We may evaluate linear mixed-effects models in a future version. Slingshot remains available for exploratory pseudotime.

The Windows package includes 12 offline annotation bundles for human, mouse and *C. elegans*. Mouse and worm Reactome annotations use orthology inference. Select a resource explicitly and preview the mapping and background before testing. Optional downloads require a connection.

[Time-course parameters, worked examples and export options](README_Time-course_parameters_v2.3.1_Bilingual.txt)

## Installation

1. Open the [V2.3.1 release](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.3.1) and download `ProteoPostZ_v2.3.1_windows_x64_release.zip`. The GitHub source archives contain code only.
2. We recommend [verifying the ZIP](docs/INSTALL_UNINSTALL.md) against the separate `SHA256SUMS.txt` file. Extract the entire ZIP and run `ProteoPostZ_v2.3.1_windows_x64_setup.exe` as administrator to install the desktop application.
3. Start ProteoPostZ as a normal user. Select a new empty output directory for each analysis.

Use native Windows x64 with a machine-wide [Microsoft WebView2 Evergreen Runtime x64](https://developer.microsoft.com/en-us/microsoft-edge/webview2/) version 142.0.3595.80 or later. The package includes Portable R 4.5.1, fixed R libraries and a self-contained .NET runtime. No separate R, RStudio or .NET SDK installation is needed. The installer is unsigned. Keep Windows security enabled.

## Supported input

| Source | Protein-level input | Interpretation |
| --- | --- | --- |
| DIA-NN | `pg_matrix` | Sample quantities also supply count evidence. |
| Spectronaut | Protein report | Match `PG.Quantity` for abundance with `PG.IBAQ` for identification. |
| FragPipe/MSFragger | `combined_protein.tsv` | MaxLFQ Intensity for abundance and Spectral Count for identification |
| PEAKS DB or LFQ | Protein table | Sample areas, with separate coverage evidence for DB |
| MaxQuant | `proteinGroups.txt` | LFQ intensity for abundance and sample MS/MS count > 0 for identification |
| Standard matrix | CSV or TSV | Unique first-column IDs and one numeric column per sample |

MaxQuant, FragPipe and PEAKS DB match sample names exactly after removing field labels and surrounding whitespace. Column order may differ. Positive sample MS/MS counts, Spectral Counts or DB Coverage (%) determine identification independently of abundance. Counts must be nonnegative integers and coverage must be between 0 and 100. Pooled fields are ignored. A zero abundance is missing for quantification.

If identification evidence is incomplete, ambiguous or invalid, cancel or explicitly continue with all quantitative samples in a separate output subfolder. Identification counts are unavailable, and identification matrices, set plots and physicochemical analyses are disabled. Invalid quantitative data or ambiguous quantitative sample names prevent import.

Choose the correct zero convention for a standard matrix. If the first column contains UniProt accessions, enable the corresponding option before loading to use those IDs for Time-course enrichment. For other identifiers, supply a mapping. Keep the original AnalysisID when joining results.

## Other workflows

- **Qualitative plots** shows counts, overlaps and physicochemical distributions.
- **Quantitative plots** covers missingness, abundance, sample correlation, CV, rank, PCA, UMAP, t-SNE and expression heatmaps.
  - Page 3 · **Differential Analysis 2.0** provides limma or proDA, optional Subject fixed effects, directed contrasts (comparison − reference), overall group tests and multi-contrast summaries. BH adjustment is separate for each contrast and the overall test. Missing effects remain missing.
  - Page 4 · **[Machine learning](README_ML_parameters_v2.3.1_Bilingual.txt)** ranks proteins with Random Forest, L1 or combined stability scores. Use independent samples to validate a selected panel.
  - Page 5 · Slingshot estimates pseudotime.
- **[Protein Explorer](README_Protein_Explorer_parameters_v2.3.1_Bilingual.txt)** resolves exact identifiers and displays observed protein values. Optional Welch and paired comparisons use panel-level adjustment.

### Comparing with earlier analyses

Correlation now defaults to pairwise observed proteins without imputation. CV defaults to proteins quantified in every selected sample and includes eligible values beyond the plot limit in its statistics. For historical comparisons, check the legacy options, group coverage, abundance scale and sample set. The combined RF + L1 score now applies the L1 weight once. Recompute older rankings before comparing scores.

## Output and reproducibility

Keep the matching PDF, CSV and run metadata together. In Time-course use **Export current tab** for each required result. A display filter can affect the selected export. Use **Full results** for complete tables. Interrupted runs can leave partial output. Choose a fresh directory and rerun before sharing results.

## 中文简介

ProteoPostZ 用于 Windows 本地蛋白组学下游分析，支持 DIA、DDA 蛋白水平结果及自备定量矩阵。V2.3.0 新增基于已知采样时间或有序阶段的分析，可进行独立样本统计、时序模式识别、聚类及离线功能富集。Independent（独立样本）要求各生物学单位（如患者或实验动物）相互独立，每个单位在整个研究中只贡献一个样本。Repeated measures（重复测量）指在多个时间点对同一个体采样，各次采样须使用同一 Subject 编号。V2.3.1 仅对独立样本提供时序推断，重复测量仅支持设计预检及结果导出。请勿将多次访视视为独立样本。

从发布页下载 Windows x64 发行 ZIP，建议先核对校验值。完整解压后，以管理员权限运行 `ProteoPostZ_v2.3.1_windows_x64_setup.exe` 安装桌面程序。首次分析请先核实定量尺度、零值含义和样本对应关系，再选择新的空输出目录。详见[中文使用说明](docs/README_ProteoPostZ_v2.3.1_中文说明.txt)及上方三份双语参数指南。

## Licenses and source

Developed and maintained by Wenjia Zhang. ProteoPostZ is an independent personal software project. The original R/Shiny application is licensed under GPL-3.0-or-later and the independent C# desktop host under MIT. Third-party material retains its own terms. **Rtsne (t-SNE).** This product includes software developed by the Delft University of Technology.

[Software licenses](docs/SOFTWARE_LICENSE.md) · [Third-party notices](docs/THIRD_PARTY_NOTICES.md) · [Source availability](docs/SOURCE_AVAILABILITY.md) · [Dependencies](DEPENDENCIES_v2.3.1.md) · [Earlier releases](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases)
