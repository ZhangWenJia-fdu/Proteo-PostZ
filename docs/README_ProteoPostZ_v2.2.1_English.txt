# ProteoPostZ V2.2.1 English User Guide

Developed by Wenjia Zhang

## 1. Overview

ProteoPostZ is a local application for downstream analysis of protein-level DIA and DDA proteomics results and user-prepared standard quantitative matrices.

ProteoPostZ V2.2.1 is the native Windows desktop edition of V2.2.0, retaining all scientific analysis functions, data processing procedures, and statistical methods. Compared with V2.2.0, V2.2.1 focuses on desktop integration, offline installation, native file and folder selection, startup performance, and operational reliability.

V2.2.0 first introduced the V2.2 analysis workflows through a local browser-based Shiny interface. The scientific analysis descriptions in this guide apply to V2.2.0 and V2.2.1, collectively the V2.2 series. The installation, startup, and desktop operation instructions are specific to V2.2.1.

### Major additions in V2.2 compared with V2.1

- Protein Explorer
- Differential Analysis 2.0
- limma / proDA statistical engines
- multi-group modeling and directed contrasts
- optional Subject fixed-effect adjustment
- overall multi-group inference
- Multi-contrast regulation summaries
- AnalysisID × ContrastID Effect heatmaps
- improved preview and Output summary consistency

Existing V2.1 workflows remain available.

## 2. Installing and starting ProteoPostZ

ProteoPostZ V2.2.1 supports Windows x64 and has been verified on Windows 11. Windows 10 and installation on a fresh Windows environment have not been tested.

This V2.2.1 Windows x64 package contains the native desktop application,
self-contained .NET runtime, Portable R 4.5.1, the fixed R libraries and offline
annotation tables. System R, RStudio and the .NET SDK are not required.

Run `ProteoPostZ_v2.2.1_windows_x64_setup.exe`. Administrator permission is required
for installation. The default location is `C:\Program Files\ProteoPostZ`; another
location may be selected. Setup creates a Start menu entry and offers an optional
desktop shortcut. Close ProteoPostZ normally before installation, upgrade or uninstall.

Start ProteoPostZ from its shortcut as a normal user. The application uses an
embedded WebView2 window and a dynamic loopback port. No browser address needs to
be entered.

Setup requires a machine-wide Microsoft WebView2 Evergreen Runtime x64 (version 142.0.3595.80 or later). If the Runtime is missing or too old, download it from Microsoft (https://developer.microsoft.com/en-us/microsoft-edge/webview2/), install it with administrator permission, and rerun Setup. For offline deployment, download the Evergreen Standalone Installer x64 in advance. A computer with a compatible Runtime can install and run ProteoPostZ offline.

The V2.2.1 release page provides downloads, source code and checksums.
https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.2.1

Use About to view product, developer and license information. Input and
output Browse buttons select local paths; file selection does not automatically
load data. Click Load data explicitly. The default output location is your Windows
Documents folder under `ProteoPostZ\outputs`; choose a writable folder if unavailable.

Use a **new empty output folder for every analysis**. Aborted analysis may leave
incomplete files. Reusing an old directory can mix old and new results. After an
abort, select a new empty directory and rerun. Closing during analysis asks for
confirmation (No by default). Yes stops this instance and preserves files already
written, which must not be interpreted as a complete analysis.

The first launch and launches after an application/runtime/path change perform a
full dependency check. Subsequent normal launches may use a validated per-user
cache. For a forced full check, use the Start menu dependency diagnostic shortcut
or `desktop\ProteoPostZ.exe --diagnose-dependencies`. Diagnostics and the WebView2
profile are under `%LOCALAPPDATA%\ProteoPostZ`. Do not repair missing packages by
installing arbitrary package versions; use the official complete distribution.

Uninstall through Windows Installed apps. Installed product files and shortcuts
are removed; research output, per-user logs/configuration/cache, shared WebView2,
system R and RStudio are retained. No recursive output-directory deletion is used.

The installer is unsigned. Windows may show an unknown-publisher/SmartScreen
warning; verify the SHA256 and source, and do not disable Windows protection.

## 3. Supported input

### DIA

- DIA-NN
- Spectronaut

### DDA

- FragPipe/MSFragger
- PEAKS DB/LFQ
- MaxQuant

### Standard quantitative matrix

A standard CSV/TSV matrix should contain:

- protein/feature identifier in the first column
- sample quantitative values in the remaining columns

Users explicitly declare whether:

- zero is a valid quantitative value, or
- zero represents missing/unquantified data

`NA`, `NaN`, blank, and empty values are missing.

ProteoPostZ does not impose one universal zero rule across all input types.


### Format-specific import details

| Input | Implemented interpretation |
|---|---|
| DIA-NN | Protein quantity matrix (`pg_matrix`); Bruker `.d` and Thermo `.raw` sample columns are supported. The quantity matrix also supplies identification/count evidence. Observed numeric zero is retained. |
| Spectronaut | Both `PG.Quantity` quantitative columns and `PG.IBAQ` identification columns are required, with matching sample names. Observed numeric zero is retained. |
| FragPipe/MSFragger | `combined_protein.tsv`: sample `MaxLFQ Intensity` supplies quantity; sample `Spectral Count > 0` supplies identification. Quantity zero is treated as missing. |
| PEAKS DB | One protein file; `Area <sample>` supplies quantity and sample-specific `Coverage(%) > 0` supplies identification. Area zero is treated as missing. |
| PEAKS LFQ | One protein file; `<sample> Area` supplies quantity. `Group N Area` and ratio/profile fields are excluded from sample quantity. Zero is treated as missing. Independent sample-level identification evidence is unavailable: `Identified_Protein_Count` is unavailable, while `Quantified_Protein_Count` remains available. |
| MaxQuant | `proteinGroups.txt`: `LFQ intensity <sample>` supplies quantity; reverse, contaminant and only-identified-by-site rows are filtered. Zero is treated as missing. Identification counts are an approximation from non-missing LFQ values. |

PEAKS DB/LFQ is detected from column structure, not the filename; DB takes precedence when both supported schemas are present. The importer retains one quantitative row per Protein Group using the first `Top == TRUE` row.

Where available, row identifiers can be Protein name, Gene name, or Accession. Accession is recommended for accession-based offline annotation; gene names need not be unique. Standard matrices use their first column as the row identifier. Check the detected format, sample names, groups and count summary after loading.

## 4. Sample, Group, and Subject

### Sample

The sample is the identity of each quantitative column.

### Group

Group represents the biological/experimental condition. Identical Group text means the same group.

### Subject

Subject is **optional**.

Leave it blank for independent samples.

Use the same Subject ID only for genuinely matched or repeated observations from the same biological unit.

Subject is used by:

- Protein Explorer Subject connecting lines
- Protein Explorer true paired exploratory comparison
- Differential Analysis 2.0 `Adjust for Subject (fixed effects)`

Subject is not inferred from sample names.

The DA 2.0 Subject model is a fixed-effect blocking adjustment. It is not a random-effects, mixed-effects, general longitudinal, or nested single-cell model.

## 5. Protein Explorer

Protein Explorer is a top-level workflow introduced in V2.2 for direct inspection of one or more proteins.

### Identifier lookup

Select an identifier field or use Auto.

Enter one query per line and click:

`Resolve queries`

Exact unique matches can be selected directly.

Ambiguous matches require explicit candidate resolution.

`AnalysisID` remains the quantitative/statistical row identity. Protein-group members are not split into artificial quantitative rows.

### Visualization

Protein Explorer can display:

- one or multiple proteins
- group distributions
- individual observations
- optional Subject connecting lines
- optional mean overlays
- free/shared panel y-axis behavior

Protein Explorer uses imported non-imputed quantitative observations. Display scale is specific to this workflow; it does not define a shared processed matrix for downstream modules. Subject connecting lines are visual aids and do not imply a time trajectory.

Missing values remain missing and are not plotted as zero.

### Exploratory statistics

Protein Explorer provides lightweight:

- Welch comparisons for independent groups
- true Subject-paired comparisons when valid matched Subject metadata are available

These exploratory tests do not replace the full Differential Analysis 2.0 multiple-testing workflow.


The default analysis/display scale is `log2(x + 1)`; raw and explicitly already-log2 modes are also available. Optional panel z-scores affect visualization only and are not used for P values or effects. The selected scale is recorded in exported summaries.

Optional tests are off by default and use one selected directed two-group comparison for the panel. Welch testing requires at least two finite observations per group; true paired testing requires at least three complete observed Subject pairs, with one observation per Subject per group. Missing pairs are excluded without imputation; invalid pairing does not fall back to Welch. Panel BH uses valid P values for the selected unique AnalysisIDs and that one comparison. It is exploratory, not whole-proteome FDR control, and does not remove bias from selecting proteins after inspecting the data.

### Outputs

Explorer outputs include, where applicable:

- panel PDF
- lookup resolution
- observations
- group summaries
- missingness summaries
- Subject-pairing details
- run/output traceability files

## 6. Differential Analysis 2.0

Differential Analysis 2.0 is a new workflow independent of the legacy V2.1-compatible Volcano card.

### Statistical engines

#### limma

Default engine.

Supports the validated multi-group model, directed contrasts, optional Subject fixed effects, and overall testing.

#### proDA

Explicit alternative engine.

The validated portable runtime uses proDA 1.22.1.

ProteoPostZ does not automatically fall back to limma when a proDA compatibility condition fails.

## 7. Groups and reference direction

Select the groups included in the model. All selected groups are modeled together in the same group-mean model, with optional Subject fixed effects. Directed contrasts are questions about that model; DA 2.0 is not repeated fitting of separate two-group subsets.

The direction of a contrast is:

**comparison − reference**

Therefore:

- positive Effect = higher abundance in the comparison group
- negative Effect = lower abundance in the comparison group

## 8. Input scale

Users explicitly declare the input scale.

### Raw linear abundance

For DA 2.0 limma:

`log2(x + 1)`

For proDA:

`log2(x)`

proDA does not use `log2(x + 1)`.

### Already log2 abundance

Already-log2 values are not logged again. They are used as supplied before any explicitly enabled proDA median normalization. Raw-linear limma Effect is a modeled `log2(x + 1)` difference, not the log2 ratio of raw arithmetic group means. Finite negative already-log2 values are valid; the proDA-specific exact-zero restriction still applies.

## 9. proDA compatibility safeguards

ProteoPostZ preserves imported missingness/zero semantics and does not silently rewrite observed values for proDA.

These exact-log2-zero checks are compatibility safeguards for validated proDA 1.22.1, not a universal rule that zero is invalid or missing. The checks apply to the selected model data at the declared-input, transformation and optional normalization stages.

For the validated proDA 1.22.1 adapter:

- raw-linear zero is rejected
- raw-linear negative values are rejected
- raw value exactly `1` is rejected because `log2(1) = 0`
- exact observed zero in already-log2 input is rejected
- exact zero produced by optional proDA median normalization is rejected
- conventional pre-imputed input is not accepted

In the proDA adapter, ProteoPostZ does not:

- convert zero to `NA`
- add epsilon
- translate the whole matrix
- create artificial missing values
- silently switch to limma

A compatibility violation stops the proDA run explicitly. Users must confirm that upstream conventional imputation has not been applied; the application cannot establish that history from numerical values alone.

## 10. proDA median normalization

Native proDA median normalization is optional and off by default.

The method ignores missing values when estimating sample offsets and assumes that most protein rows used for normalization have not changed. Widespread changes in one direction can violate this assumption. Ignoring missing values does not impute them or establish that missingness is random. Offsets and the normalization protein set are recorded for traceability.

Do not assume it should always be enabled.

## 11. Subject fixed-effect adjustment

When valid Subject metadata are present, users can enable:

`Adjust for Subject (fixed effects)`

This controls for Subject-specific baseline differences as nuisance fixed effects.

It is not a paired t-test and is not a random-effects model.

For independent samples, leave Subject blank and keep this option off.


Selected Subject-adjusted samples must have nonblank Subject IDs and no duplicate Subject × Group entries; technical replicates are not automatically aggregated. At least three retained Subjects are required. Two-group designs retain structurally matched Subjects. Multi-group designs can retain incomplete blocks, but each retained Subject must span at least two selected groups, each group must occur in at least two retained Subjects, and the design must be connected and estimable. Review the included/excluded sample table.

For two-group Subject-adjusted limma, each protein needs at least three complete observed pairs. Multi-group limma checks protein-specific estimability. proDA instead preserves missing observations for its dropout model after structural validation; its missing-data behavior need not match limma or Explorer. The adjustment does not fit Subject × Group interactions or time-dependent effects.

## 12. Contrast generation

DA 2.0 supports:

- Reference vs others
- Selected pairwise
- All pairwise
- validated weighted group contrasts

Weighted contrasts represent a linear combination of group means.

Example:

`Combo - (DrugA + DrugB)/2`

can be represented by weights:

- Combo +1
- DrugA -0.5
- DrugB -0.5
- CTRL 0

Reference vs others generates each non-reference group minus the reference. Selected pairwise uses the chosen comparison minus reference. All pairwise generates each unordered pair once, later minus earlier in the selected group order. Check the generated labels before running.

Enter numeric group weights in the supported GUI: weights must be finite, sum to zero, have positive weights summing to +1 and negative weights summing to -1. The example compares Combo with the equally weighted mean of DrugA and DrugB. CTRL has zero contrast weight but remains in the model if selected. Arbitrary R expressions are not evaluated; there is no `eval(parse())` input workflow.

## 13. Overall group test

For three or more groups, an overall group test can be requested.

It asks whether there is evidence of any selected-group effect overall.

The overall test:

- is non-directional
- has no Up/Down label
- does not represent one pairwise logFC
- does not gate directed contrast results
- uses a separate BH testing family

## 14. Multiple-testing interpretation

For each directed contrast, BH adjustment is performed **within that contrast** over the predetermined tested protein family.

There is no global cross-contrast BH correction.

The overall test has its own separate BH adjustment.

## 15. Regulation and NotTestable

Directed results use:

- Up
- Down
- NotSig
- NotTestable

Up/Down require the stored within-contrast BH q value to be below the chosen q cutoff and the Effect to reach the positive/negative Effect cutoff (defaults: q < 0.05 and |Effect| ≥ 1). With a zero Effect cutoff, the sign must still be positive/negative. NotSig means a valid result does not meet these combined criteria; it does not prove no biological effect. NotTestable means a valid test could not be obtained and is distinct from NotSig.

Unavailable Effect/P/q values remain `NA`.

They are not changed to zero for plotting.

## 16. Multi-contrast summary

Multi-contrast summary consumes completed standardized DA 2.0 results.

It does not refit limma/proDA and does not recalculate P values or BH adjustment.

### Regulation summary

Shows counts of:

- Up
- Down
- NotSig
- NotTestable

by directed contrast.

### Effect heatmap

Rows:

`AnalysisID`

Columns:

`ContrastID`

Cells:

stored Effect from the standardized result schema; “standardized” does not mean z-scored.

NotTestable/missing cells remain `NA`.

### Protein selection

Heatmap selection supports:

- Significant union
- Explicit AnalysisIDs
- All eligible

`Explicit AnalysisIDs` controls heatmap inclusion only; it is not a Volcano-labeling control.

The significant union means proteins classified Up or Down in at least one selected contrast using that contrast's stored classification. It is not a single global FDR result.

The heatmap also follows the chosen protein limit, so it need not display the entire Significant union.

### Clustering

Clustering changes heatmap display order only.

It uses complete finite Effect rows and does not impute missing Effect cells.

## 17. Legacy Volcano

The established V2.1-compatible two-group Volcano workflow remains available.

Users who require the previous limma/Welch behavior can continue using it.

DA 2.0 is an additional workflow rather than a forced replacement.

## 18. Other quantitative workflows

V2.2 retains:

- Quantitative QC
- Sample correlation heatmap
- Rank-abundance plot
- Within-group CV ridgeline
- PCA
- UMAP
- t-SNE
- Expression heatmap

Analysis-specific preprocessing remains intentional; V2.2 does not introduce one universal processed matrix for every module.


Qualitative protein-count, Venn, UpSet and accession-based offline physicochemical-property analyses also remain available. `Minimum replicates detected in group` controls group-level sets.

Quantitative QC describes the imported matrix directly, with missingness/abundance plots and sample/protein summary CSVs; it adds no normalization, imputation, batch correction or automatic filtering. Rank-abundance supports `log2(abundance + 1)` (default) and `log10(abundance + 1)` display scales, excludes missing values and retains legitimate quantitative zeros.

PCA retains its own valid-fraction filtering, `log2(x + 1)` transformation and within-protein median imputation, followed by exclusion of constant features before scaled PCA. This does not change the imported observations used by QC, Explorer or DA 2.0. Choose each module's settings explicitly; declaring already-log2 for DA 2.0 does not globally change the legacy preprocessing paths.

## 19. Machine learning

The V2.1.0 RF, L1, and RF + L1 parameter framework remains applicable in V2.2.

Use:

`README_ML_parameters_v2.1.0_Bilingual.txt`

for detailed ML parameter definitions and practical recommendations.

ML stability repeats retain training-only variance filtering and training-derived imputation. Feature-protein UMAP and Feature-protein heatmap can use final RF, L1, RF + L1 results or the union of currently available final results in this session. RF + L1 internal components do not count as completed standalone RF/L1 runs. The combined workflow retains selected-feature and corresponding quantity-matrix export.

## 20. Slingshot pseudotime

The existing Slingshot workflow remains available using sample-level PCA or UMAP coordinates derived from the quantitative matrix and user-assigned groups as cluster labels. Start group and optional end group controls remain available. Outputs include `slingshot_sample_pseudotime.csv` and `slingshot_pseudotime_trajectory.pdf`.

It is a pseudotime/trajectory workflow, not a dedicated bulk longitudinal repeated-measures model.

## 21. Output summary and files

V2.2 standardizes `Output summary` presentation across analysis modules.

The GUI summary identifies the run/output location and principal generated files.

Applicable modules may write:

- vector PDF
- CSV
- `analysis_summary.html`
- `analysis_manifest.json`
- module-specific provenance/mapping files

The output directory is the authoritative location for detailed result tables. On V2.2.1 the default is `ProteoPostZ\outputs` under Windows Documents. Use Browse to select a different writable folder. Module/run subdirectories are reported in Output summary. Preserve the manifest and summary with the results: they record input format, grouping, parameters, software/runtime and generated files. DA 2.0 also exports contrast results such as `da2_C001_results.csv`, optional `da2_overall_results.csv`, and provenance. Re-run after changing input/design settings; do not interpret a stale preview as a new result.

## 22. Offline operation

The V2.2.1 Windows x64 installer bundles Portable R 4.5.1, the fixed R libraries and offline annotation tables for use on computers with a compatible WebView2 Runtime.

Internet access is not required for ordinary analysis.

## 23. Common questions

### Is Subject required?

No. Leave it blank for independent samples.

### Why can proDA be slower than limma?

The engines use different model-fitting procedures. With thousands of proteins and many samples, proDA can take noticeably longer.

### Why can all adjusted P values be close to 1?

When raw P values are not sufficiently small relative to the number of tested proteins, BH-adjusted q values may all become close to 1. Effects can still vary and remain nonzero.

### Why does proDA reject exact log2 zero?

This is a compatibility safeguard for the validated proDA 1.22.1 runtime. It does not redefine zero as missing in ProteoPostZ generally.

### Why are some Effect heatmap cells blank?

NotTestable or unavailable Effects remain `NA`; they are not filled with zero.
