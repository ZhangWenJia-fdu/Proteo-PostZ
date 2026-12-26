# ProteoPostZ V2.3.0 Release Notes

## Time-course and ordered-stage analysis

ProteoPostZ V2.3.0 adds a workflow for protein-level studies with known sampling times or ordered biological stages. It supports independent samples from one or more conditions, including studies with unequal time intervals.

- **Study Design** creates a metadata template from the loaded matrix. Enter or import sample information, specify the baseline and reference condition, and check biological observations, technical runs and batch effects before fitting a model.
- **Statistics** uses limma to test changes over time or stage. Inspect overall tests, baseline and adjacent contrasts, condition differences, interactions and differences in changes from baseline. Results include estimated profiles, pointwise confidence intervals and multiple-testing adjustments.
- **Patterns** identifies early, late, stepwise, monotonic, peak, valley and complex changes. Review the shape label alongside the statistical evidence and amplitude threshold.
- **Clustering** compares standardized profiles using K-means, hierarchical clustering or fuzzy C-means. Inspect individual trajectories, cluster centers, membership values and diagnostic plots.
- **Enrichment** tests selected protein sets against an explicit background. Review identifier mapping and annotation coverage before interpreting enriched terms.

Repeated measurements from the same subject can be checked in Study Design. Longitudinal inference is disabled for these data. See the [Time-course guide](README_Time-course_parameters_v2.3.0_Bilingual.txt) for examples and limitations.

## Offline resources and export

The Windows package includes Gene Ontology and Reactome resources for human, mouse and *C. elegans*. Mouse and worm Reactome annotations are inferred through orthology. The Resource Manager also supports optional downloads and local resource imports.

Export a complete result, a summary, the current selection or selected tables from each analysis tab. Full clustering exports include figures for every cluster. Full enrichment exports include dot and bar plots for each query.

## Other updates

- Revised analysis workspaces, plot previews and figure layouts.
- Added transformation choices for selected workflows, including explicit use of already-log2 data.
- Sample correlation now defaults to pairwise observed values. CV defaults to proteins measured in every selected sample. The plot limit no longer excludes eligible CV values from the default statistics.
- Corrected the RF + L1 stability score so the L1 selection frequency is weighted once. Rankings may differ from earlier versions.

## Installation and use

Download the [Windows x64 release ZIP](https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.3.0), verify its SHA-256 checksum and extract it before running Setup. Installation requires administrator permission and a machine-wide Microsoft WebView2 Evergreen Runtime x64 version 142.0.3595.80 or later. The installer is unsigned. No separate R or .NET SDK installation is required.

Use a new empty directory for each run. See [installation instructions](docs/INSTALL_UNINSTALL.md), [software licenses](docs/SOFTWARE_LICENSE.md), [third-party notices](docs/THIRD_PARTY_NOTICES.md) and [source availability](docs/SOURCE_AVAILABILITY.md).
