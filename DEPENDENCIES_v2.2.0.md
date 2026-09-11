# ProteoPostZ V2.2.0 source dependencies

This record describes the validated portable runtime used for source-runtime
validation. The portable R runtime and Rlibs are distribution assets, not
source files to commit. This document and `renv.lock` support reproducibility.

## Runtime

- ProteoPostZ: V2.2.0
- R: 4.5.1 (2025-06-13 ucrt)
- Platform: x86_64-w64-mingw32
- Portable runtime: `portable/R-4.5.1`
- Portable library: `portable/Rlibs`
- Bioconductor: 3.21
- renv: not activated; no `.Rprofile` or automatic restore is required

## R packages

Versions below were read from the installed portable library with
`packageVersion()` and `find.package()`.

| Package | Version | Source |
|---|---:|---|
| data.table | 1.18.2.1 | CRAN |
| dplyr | 1.1.4 | CRAN |
| tidyr | 1.3.1 | CRAN |
| ggplot2 | 4.0.1 | CRAN |
| pheatmap | 1.0.13 | CRAN |
| RColorBrewer | 1.1.3 | CRAN |
| VennDiagram | 1.8.2 | CRAN |
| UpSetR | 1.4.0 | CRAN |
| ggridges | 0.5.7 | CRAN |
| uwot | 0.2.4 | CRAN |
| randomForest | 4.7.1.2 | CRAN |
| glmnet | 4.1.10 | CRAN |
| Peptides | 2.4.6 | CRAN |
| pdftools | 3.9.0 | CRAN |
| tibble | 3.3.0 | CRAN |
| shiny | 1.14.0 | CRAN |
| bslib | 0.9.0 | CRAN |
| DT | 0.34.0 | CRAN |
| rjson | 0.2.23 | CRAN |
| jsonlite | 2.0.0 | CRAN |
| htmltools | 0.5.8.1 | CRAN |
| plotly | 4.11.0 | CRAN |
| Rtsne | 0.17 | CRAN |
| fastICA | 1.2.7 | CRAN |
| princurve | 2.1.6 | CRAN |
| slingshot | 2.16.0 | Bioconductor |
| SingleCellExperiment | 1.30.1 | Bioconductor |
| S4Vectors | 0.46.0 | Bioconductor |
| limma | 3.64.3 | Bioconductor |
| proDA | 1.22.1 | Bioconductor |
| extraDistr | 1.10.0.5 | CRAN |
| Rcpp | 1.1.0 | CRAN |
| RcppArmadillo | 15.0.2.2 | CRAN |
| grid | 4.5.1 | base/recommended R |
| grDevices | 4.5.1 | base/recommended R |
| graphics | 4.5.1 | base/recommended R |
| stats | 4.5.1 | base/recommended R |
| utils | 4.5.1 | base/recommended R |
| tools | 4.5.1 | base/recommended R |

The validated source-runtime result does not establish that a future portable
ZIP contains these assets; package acceptance is a separate release gate.
