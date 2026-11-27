# Regression tests

Run the reusable, version-independent synthetic regression suite from the repository root:

```text
Rscript tests/run_all_regression.R
```

The suite creates canonical synthetic fixtures in `tempdir()` and does not require files from a developer-local external test directory, network access, `renv::restore()`, or a packaged runtime. It covers supported importer shapes, Standard matrix zero semantics, quantitative QC, preprocessing and dimension reduction, core analysis outputs, offline annotation, ML paths, and trajectory safeguards. Optional analyses are reported as `SKIP` when their package is unavailable; required failures return a non-zero exit status.

Generated PDFs and CSVs are temporary by default. Set `PROTEOPOSTZ_KEEP_TEST_ARTIFACTS=1` to retain them for inspection. The suite checks output existence, schemas, dimensions, finite values, and deterministic results; it is not a replacement for manual Shiny visual checks or real-data validation. The separate importer tools accept explicitly supplied data files.

The fixture and test names are deliberately version-agnostic so this suite can be reused by later releases without renaming its infrastructure.

To use the frozen Windows R 4.5.1 and Rlibs listed in the
[dependency guide](../DEPENDENCIES_v2.2.1.md), run from the checkout root:

```powershell
$env:R_LIBS_USER = (Resolve-Path './portable/Rlibs').Path
& './portable/R-4.5.1/bin/x64/Rscript.exe' --vanilla ./tests/run_all_regression.R
```

For daily development, use the standard suite above. Before a release, enable the slower high-fidelity ML validation from PowerShell:

```powershell
$env:PROTEOPOSTZ_HIGH_FIDELITY="1"
Rscript tests/run_all_regression.R
Remove-Item Env:PROTEOPOSTZ_HIGH_FIDELITY
```

This mode adds deterministic 320-protein/24-sample binary and 320-protein/30-sample multiclass ML checks, including full ranking invariance, score formulas, fold fields, seed sensitivity, and repeated-run reproducibility. Its seed `2026` is validation-only; production GUI and function defaults remain `123`.
