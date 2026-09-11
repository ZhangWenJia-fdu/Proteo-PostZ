# ProteoPostZ V2.2.0 Release Notes

ProteoPostZ V2.2.0 is a major workflow update focused on **protein-level exploration, multi-group differential analysis, validated proDA support, multi-contrast interpretation, and GUI/output consistency**, while preserving the established V2.1 quantitative, visualization, machine-learning, and trajectory workflows.

## Highlights

### Protein Explorer

V2.2.0 introduces a new top-level **Protein Explorer** for direct protein-level inspection of the imported quantitative data.

The workflow supports:

- exact identifier lookup
- ambiguity-aware candidate selection
- preservation of `AnalysisID` as the quantified/statistical row identity
- single- and multi-protein abundance visualization
- optional Subject connecting lines
- group summaries and missingness reporting
- exploratory Welch comparisons
- true Subject-paired comparisons when valid matched Subject metadata are available
- PDF and CSV export

Protein Explorer operates on imported non-imputed quantitative observations. Missing values remain missing and are not plotted as zero.

### Differential Analysis 2.0

V2.2.0 adds a new **Differential Analysis 2.0** workflow alongside the legacy V2.1-compatible Volcano analysis.

DA 2.0 supports:

- multi-group modeling in one validated group-mean model
- limma as the default engine
- proDA as an explicit alternative
- comparison − reference directed contrasts
- reference-vs-others, selected pairwise, all-pairwise, and validated weighted contrasts
- optional Subject fixed-effect adjustment
- separate overall multi-group inference
- explicit input-scale declaration
- standardized result schemas and exports

The legacy Volcano workflow remains available for established V2.1-compatible two-group limma/Welch output.

### Validated proDA integration

V2.2.0 adds validated support for **proDA 1.22.1** in the portable R 4.5.1 / Bioconductor 3.21 environment.

The proDA adapter preserves ProteoPostZ input semantics and does not perform conventional imputation.

Important compatibility behavior:

- raw-linear proDA input uses explicit `log2(x)`
- raw zero or negative values are rejected
- a raw value of exactly `1` is rejected because `log2(1) = 0`
- already-log2 exact observed zero is rejected
- exact zero produced by optional native median normalization is rejected
- ProteoPostZ does not convert observed zero to `NA`, add epsilon, translate the matrix, or silently switch to limma
- incompatible scale/zero/imputation states stop the proDA run explicitly

Exact-log2-zero rejection is a compatibility safeguard for validated proDA 1.22.1, not a universal ProteoPostZ zero-is-missing rule. The proDA adapter does not introduce artificial NA values.

Optional native proDA median normalization is OFF by default. It ignores missing values and assumes most protein rows used for normalization are unchanged; widespread directional changes can violate that assumption.

### Subject-aware analysis

`Subject` is optional metadata in V2.2.0.

Independent samples can leave Subject blank.

When genuine matched/repeated measurements exist, the same Subject ID can be assigned to observations from the same biological unit.

Subject information is used for:

- Protein Explorer paired/connected exploratory views
- optional **Adjust for Subject (fixed effects)** modeling in DA 2.0

In DA 2.0 this is a fixed-effect blocking adjustment, not a paired t-test, random-effects/mixed-effects or general longitudinal model. Subject is not inferred from sample names. Explorer connecting lines are visualization only and do not imply a time trajectory.

### Multi-contrast summary

Completed DA 2.0 runs can be summarized across directed contrasts without refitting the statistical engine.

The workflow provides:

- Up / Down / NotSig / NotTestable protein counts
- AnalysisID × ContrastID Effect matrices
- multi-contrast regulation summaries
- Effect heatmaps
- significant-union, explicit-ID, and all-eligible heatmap selections
- optional clustering using complete finite Effect rows
- standardized PDF/CSV exports

NotTestable/missing Effect cells remain `NA` and are never replaced with zero.

BH adjustment is performed independently within each directed contrast over its own predetermined tested protein family; there is no global/cross-contrast BH correction. Significant union means proteins classified Up or Down in at least one selected contrast using that contrast’s stored classification. Multi-contrast summaries reuse stored results without recalculating P values or BH. Overall inference is a separate testing family and does not gate the directed contrasts.

### GUI and output refinements

V2.2.0 also includes usability refinements across new and existing modules:

- safer/lazy preview rendering
- responsive plot previews
- improved Protein Explorer multi-protein layouts
- simplified DA 2.0 result presentation
- clearer run/design and Multi-contrast sections
- consistent `Output summary` presentation
- reduced technical/internal wording in the GUI
- improved Input and analysis-panel layout behavior

These changes are presentation/usability refinements and do not alter established statistical contracts.

## Existing V2.1 workflows retained

V2.2.0 retains the V2.1 analysis set, including:

- DIA-NN, Spectronaut, FragPipe/MSFragger, PEAKS DB/LFQ, MaxQuant, and standard quantitative matrix input
- qualitative protein-count, Venn, UpSet, and physicochemical-property workflows
- Quantitative QC
- sample correlation heatmap
- rank-abundance plots
- within-group CV distributions
- PCA, UMAP, and t-SNE
- legacy Volcano analysis
- expression heatmaps
- Random forest, L1, and RF + L1
- Feature-protein UMAP and heatmap
- Slingshot pseudotime

The V2.1.0 machine-learning parameter framework remains unchanged and the V2.1.0 bilingual ML parameter guide remains applicable.

## Missing values, zero semantics, and preprocessing

ProteoPostZ continues to preserve workflow-specific missingness and zero semantics.

- Standard matrices require an explicit zero-is-value or zero-is-missing choice.
- `NA`, `NaN`, blanks, and empty cells are missing.
- There is no universal processed matrix shared by all analyses.
- Protein Explorer uses imported non-imputed quantitative observations.
- proDA uses non-imputed data and its validated scale/zero guard.
- PCA and machine-learning workflows retain their own established preprocessing where applicable.

## Validation

V2.2.0 underwent automated, source-runtime, GUI, and portable-runtime acceptance covering the documented workflows. Internal validation details are maintained in local development records rather than public release notes.

## Compatibility

ProteoPostZ V2.2.0 remains a local Windows/R Shiny application.

The portable Windows package is intended to include the validated bundled runtime and required R libraries so that ordinary users do not need a separate system R installation.

For detailed usage, see the bundled Chinese and English V2.2.0 guides.

For machine-learning settings, see `README_ML_parameters_v2.1.0_Bilingual.txt`.
