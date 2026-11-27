# ProteoPostZ V2.2.1

ProteoPostZ is a local application for downstream analysis of protein-level DIA and DDA proteomics results and user-prepared standard quantitative matrices.

ProteoPostZ V2.2.1 is the native Windows desktop edition of V2.2.0, retaining all scientific analysis functions, data processing procedures, and statistical methods. V2.2.0 introduced the V2.2 scientific workflows through a local browser-based Shiny interface. V2.2.1 adds a Windows Forms/WebView2 window, native file and folder selection, a Documents-based output default, faster repeated startup, and more reliable startup and shutdown.

ProteoPostZ V2.2.1 supports Windows x64 and has been verified on Windows 11. Windows 10 and installation on a fresh Windows environment have not been tested.

The Windows x64 installer includes a self-contained .NET runtime, fixed Portable R/Rlibs and offline annotation data. Installation requires administrator permission. Start the application as a normal user. No separate installation of R, RStudio or the .NET SDK is required. The installer is unsigned. Verify its source and SHA256 before running it.

Setup requires a machine-wide Microsoft WebView2 Evergreen Runtime x64 (version 142.0.3595.80 or later). If the Runtime is missing or too old, [download it from Microsoft](https://developer.microsoft.com/en-us/microsoft-edge/webview2/), install it with administrator permission, and rerun Setup. For offline deployment, download the Evergreen Standalone Installer x64 in advance. A computer with a compatible Runtime can install and run ProteoPostZ offline.

See [V2.2.1 release notes](RELEASE_NOTES_v2.2.1.md), the
[English guide](docs/README_ProteoPostZ_v2.2.1_English.txt),
[Chinese guide](docs/README_ProteoPostZ_v2.2.1_中文说明.txt).

**Latest release** · [ProteoPostZ V2.2.1](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.2.1) ·
[Windows x64 installer ZIP](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/download/v2.2.1/ProteoPostZ_v2.2.1_windows_x64_release.zip) ·
[SHA256 checksums](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/download/v2.2.1/SHA256SUMS.txt).

Developer and maintainer: **Wenjia Zhang**. ProteoPostZ is an independent personal
software project, freely available for proteomics data analysis. Copyright © 2026
Wenjia Zhang applies to original portions for which the developer holds the rights.
Original software is licensed by component. See [software licenses](docs/SOFTWARE_LICENSE.md),
[third-party notices](docs/THIRD_PARTY_NOTICES.md) and [source availability](docs/SOURCE_AVAILABILITY.md).
Release history: [GitHub Releases](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases).

## Major additions in V2.2 compared with V2.1

The V2.2 series expands protein-level exploration and differential-analysis workflows while preserving the V2.1 quantitative, visualization, machine-learning, and trajectory modules.

- **Protein Explorer.** A new top-level workflow supports exact identifier lookup, ambiguity-aware candidate selection, single- and multi-protein abundance visualization, optional Subject connecting lines, missingness summaries, and lightweight exploratory Welch or true Subject-paired comparisons.
- **Differential Analysis 2.0.** A new multi-group differential-analysis workflow fits selected groups in one model, supports directed contrasts, optional Subject fixed-effect adjustment, overall group tests, and both limma and validated proDA engines.
- **Validated proDA integration.** proDA is available as an explicit alternative statistical engine with non-imputed input handling, explicit scale declaration, optional native median normalization, fixed-effect Subject adjustment, directed and weighted contrasts, and separate overall inference. ProteoPostZ does not automatically fall back from proDA to limma.
- **Multi-contrast summaries.** Completed DA 2.0 results can be summarized across contrasts using Up/Down/NotSig/NotTestable counts and AnalysisID × ContrastID Effect heatmaps. Missing or non-testable Effect cells remain `NA`, never zero-filled.
- **Improved GUI and output presentation.** V2.2 standardizes preview behavior, Output summary presentation, responsive layouts, and result navigation while retaining vector-PDF and CSV export workflows.

The V2.1.0 machine-learning parameter framework remains applicable in V2.2. See [README_ML_parameters_v2.1.0_Bilingual.txt](README_ML_parameters_v2.1.0_Bilingual.txt).

See [RELEASE_NOTES_v2.2.0.md](RELEASE_NOTES_v2.2.0.md) for the V2.2.0 change record. The V2.2.1 guides retain the established scientific-method descriptions.

## Supported inputs

ProteoPostZ converts accepted files into a shared internal protein quantitative representation while preserving source-specific zero and missing-value semantics. The recommended default row identifier is **accession**, because offline physicochemical annotation is accession-based and gene names are not universally unique.

### DIA protein-level results

- **DIA-NN** `pg_matrix` tables.
- **Spectronaut** protein-level report tables. The current importer requires both `PG.Quantity` quantitative columns and `PG.IBAQ` identification columns, with matching sample names.

### DDA protein-level results

- **FragPipe/MSFragger:** protein-level `MaxLFQ intensity` values.
- **PEAKS DB/LFQ:** one protein file, detected by column schema rather than filename; DB uses `Area <sample>` and sample-specific `Coverage(%)`, LFQ uses `<sample> Area` excluding group Area and ratio/profile fields. DB takes precedence for mixed supported schemas. PEAKS LFQ has no independent sample-level identification count; quantified counts remain available.
- **MaxQuant:** protein-level `LFQ intensity` values.

### Standard quantitative matrix

- The first column is the protein/feature identifier and remaining columns are samples.
- Users explicitly choose whether zero is a valid quantitative value or represents missing/unquantified data.
- `NA`, `NaN`, blank, and empty cells are treated as missing.
- Sample names and biological groups can be edited after loading.

ProteoPostZ does not impose one universal zero rule across all importers and workflows.

## Output directories and interrupted analyses

Use a new, empty output directory for each analysis run, especially when changing parameters or repeating an interrupted analysis. Existing output filenames can be overwritten as an analysis progresses; files from earlier runs that are not rewritten remain in the directory. An interrupted run can therefore leave incomplete results mixed with older files. Closing the application preserves files already written, but does not certify that the directory contains a complete, consistent run. Keep interrupted outputs separate and rerun into a new directory before interpreting or sharing results.

Future user-guide editions should include this limitation in the output-management and interrupted-run recovery sections. Automatic per-run isolation and completion tracking remain future improvements.

## Subject metadata

`Subject` is optional.

Leave Subject blank for independent samples. Use the same Subject ID only when measurements are genuinely matched or repeated observations from the same biological unit.

V2.2 uses Subject for:

- Protein Explorer true paired exploratory comparisons and Subject connecting lines.
- Differential Analysis 2.0 optional **Adjust for Subject (fixed effects)** modeling.

Subject is not inferred from sample names. The V2.2 Subject model is a fixed-effect blocking adjustment; it is not a random-effects, mixed-effects, longitudinal time-course, or nested single-cell model.

## Main analysis features

### Protein Explorer

Protein Explorer operates on imported non-imputed quantitative observations and supports:

- exact lookup by supported protein identifiers
- explicit resolution of ambiguous matches
- preservation of `AnalysisID` as the quantified/statistical row identity
- single- and multi-protein abundance panels
- optional Subject connecting lines
- free or shared panel y-axis behavior
- group summaries and missingness reporting
- exploratory Welch comparisons
- true Subject-paired comparisons when valid Subject metadata are available
- vector-PDF and CSV outputs

Protein-group members identify their quantified group row and are not split into artificial quantitative rows.

### Qualitative analysis

- Sample protein-count summaries
- Venn diagrams
- UpSet plots
- Physicochemical-property analysis using accession-based offline annotations

### Quantitative QC

Quantitative QC describes the current imported protein × sample matrix before downstream quantitative analysis. It provides sample missingness, protein missingness distribution, missingness heatmap, missingness versus abundance, sample abundance distribution, and sample/protein summary CSVs.

The QC workflow does not add normalization, imputation, batch correction, or automatic sample/protein filtering.

### Quantitative overview and dimension reduction

- Sample correlation heatmap
- Rank-abundance plot
- Within-group CV ridgeline
- PCA
- UMAP
- t-SNE. This product includes software developed by the Delft University of Technology.

### Legacy differential analysis

The original **Volcano plot** workflow remains available for V2.1-compatible two-group limma/Welch analysis and existing output behavior.

### Differential Analysis 2.0

Differential Analysis 2.0 is the new multi-group differential workflow.

Core features include:

- one validated group-mean model for selected groups
- limma as the default statistical engine
- proDA as an explicit alternative
- directed contrasts defined as **comparison − reference**
- reference-vs-others contrasts
- selected pairwise contrasts
- all unordered pairwise contrasts
- validated zero-sum weighted group contrasts
- optional Subject fixed-effect adjustment
- separate overall multi-group inference
- explicit input-scale declaration
- standardized result and export structure

For raw-linear input:

- limma DA 2.0 uses its validated `log2(x + 1)` behavior
- proDA uses explicit `log2(x)` and does not use `log2(x + 1)`

Already-log2 data are not logged again; explicitly enabled proDA median normalization can still apply.

#### Multiple-testing scope

Per-contrast BH adjustment is performed **within each contrast** over that contrast's predetermined tested protein family. Overall-test BH adjustment is a separate family.

ProteoPostZ does not apply a global BH correction across multiple contrasts, and overall significance does not gate directed contrast results.

#### proDA compatibility boundary

The validated V2.2.0 portable runtime uses proDA 1.22.1.

For proDA:

- conventional pre-imputed input is not accepted
- raw-linear values must be positive before `log2(x)`
- an exact observed zero on the model log2 scale is rejected
- therefore raw value exactly `1` is rejected because `log2(1) = 0`
- already-log2 exact observed zero is rejected
- exact zero created by optional proDA median normalization is rejected
- ProteoPostZ does not replace zero with `NA`, add epsilon, translate the matrix, or automatically switch to limma

Native proDA median normalization is optional and OFF by default; it ignores missing values and assumes most normalization protein rows are unchanged.

These checks are proDA compatibility safeguards; zero remains a legitimate quantitative value in ProteoPostZ workflows where selected input semantics define it as such.

### Multi-contrast summary

Multi-contrast summary consumes completed standardized DA 2.0 results and does not refit the statistical model or recalculate P values/BH adjustments.

It provides:

- Up / Down / NotSig / NotTestable counts by directed contrast
- AnalysisID × ContrastID Effect matrices
- Effect heatmaps with `NA` preserved
- significant-union, explicit-AnalysisID, and all-eligible heatmap selections
- optional clustering based only on complete finite Effect rows
- standardized CSV/PDF exports

The **significant union** means proteins classified Up or Down in at least one selected contrast according to that contrast's stored classification. It is not a single global cross-contrast FDR result.

Overall tests remain separate and non-directional.

### Expression heatmap

Expression heatmap supports variable-protein selection, row-wise display scaling, independent row/column clustering choices, annotation palettes, and vector-PDF output.

### Machine-learning feature selection

V2.2 retains the V2.1.0 Random forest, L1, and RF + L1 workflows and parameter framework, including training-only variance filtering, training-derived imputation, reproducible stability-selection/CV behavior, and downstream Feature-protein UMAP/heatmap source selection.

The detailed V2.1.0 bilingual ML parameter guide remains applicable.

### Slingshot pseudotime

Slingshot pseudotime retains the V2.1 workflow using the current protein quantitative matrix and user-assigned groups, with PCA or UMAP trajectory representation and optional start/end group control.

It should be interpreted as pseudotime/trajectory visualization, not as a dedicated bulk longitudinal repeated-measures model.

## Output, traceability, reproducibility, and offline use

Applicable modules export vector PDF figures and corresponding CSV data.

ProteoPostZ records run/output summaries and traceability information, including:

- `analysis_manifest.json`
- `analysis_summary.html`
- module-specific provenance and mapping files where required

The V2.2.1 Windows x64 installer bundles the intended R runtime and required libraries for ordinary local use. A separate system R installation is not required.

Normal application use is offline.

## Release notes

### ProteoPostZ Formal

- [ProteoPostZ V2.2.1](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.2.1)
- [ProteoPostZ V2.2.0](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.2.0)
- [ProteoPostZ Formal Release V2.1.0](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.1.0)
- [ProteoPostZ Formal Release V2.0.3](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.0.3)
- [ProteoPostZ Formal Release V2.0.2](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.0.2)
- [ProteoPostZ Formal Release V2.0.1](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.0.1)
- [ProteoPostZ Formal Release V2.0](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.0.0)

### ProteoDIAPostZ Formal

- [ProteoDIAPostZ Formal Release V1.4](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v1.4.0)
- [ProteoDIAPostZ Formal Release V1.3](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v1.3.0)

> **Version lineage:** ProteoPostZ is the continuation of ProteoDIAPostZ. The product was renamed beginning with V2.0 when support expanded from DIA-focused workflows to DIA, DDA, and user-prepared standard quantitative matrices.

## 中文简要说明

ProteoPostZ 是一款用于蛋白质组学数据后处理的本地分析软件，支持对 DIA、DDA 蛋白水平结果以及用户整理的标准定量矩阵进行下游分析。

ProteoPostZ V2.2.1 是 V2.2.0 的原生 Windows 桌面版本，完整保留 V2.2.0 的科研分析功能、数据处理逻辑和统计方法。

V2.2 在 V2.1 的基础上重点增加 **Protein Explorer** 和 **Differential Analysis 2.0**。Protein Explorer 用于按蛋白标识符查询并查看单个或多个蛋白在不同样品/分组中的定量分布、缺失情况及可选的 Subject 配对关系。Differential Analysis 2.0 支持多组统一建模、limma/proDA 双统计引擎、comparison − reference 有向 contrast、可选 Subject 固定效应调整、overall 多组检验以及 Multi-contrast 结果汇总和 Effect heatmap。

V2.2 保留 V2.1.0 的 Quantitative QC、相关性热图、PCA/UMAP/t-SNE、原有 Volcano、表达热图、RF/L1/RF+L1、Feature-protein 分析、理化性质分析和 Slingshot 等模块。V2.1.0 的机器学习参数说明继续适用于 V2.2。

软件支持本地离线运行、矢量 PDF、CSV、运行摘要、manifest 和分析溯源输出。
