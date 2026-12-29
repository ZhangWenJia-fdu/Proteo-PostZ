# Regression tests

Run the reusable, version-independent synthetic regression suite from the repository root:

```text
Rscript tests/run_all_regression.R
```

The suite creates canonical synthetic fixtures in `tempdir()` and does not require files from a developer-local external test directory, network access, `renv::restore()`, or a packaged runtime. It covers supported importer shapes, Standard matrix zero semantics, quantitative QC, preprocessing and dimension reduction, core analysis outputs, offline annotation, ML paths, and trajectory safeguards. Optional analyses are reported as `SKIP` when their package is unavailable; required failures return a non-zero exit status.

Generated PDFs and CSVs are temporary by default. Set `PROTEOPOSTZ_KEEP_TEST_ARTIFACTS=1` to retain them for inspection. The suite checks output existence, schemas, dimensions, finite values, and deterministic results; it is not a replacement for manual Shiny visual checks or real-data validation. The separate importer tools accept explicitly supplied data files.

The fixture and test names are deliberately version-agnostic so this suite can be reused by later releases without renaming its infrastructure.

To use the frozen Windows R 4.5.1 and Rlibs listed in the
[dependency guide](../DEPENDENCIES_v2.3.1.md), run from the checkout root:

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

## 按改动选择验证

| 影响范围 | 对应验证 |
|---|---|
| 导入、轴对齐、身份、zero/NA | 统一 runner 的 importers、legacy golden、数据契约和相关下游回归；对新契约增加具备已知 ground truth 的夹具。 |
| DA 与统计模型 | limma/proDA、contrast、多重检验、不可估与缺失条件对应的回归组。模型变化需单独核对假设和预期结果。 |
| ML | 标准 ML 回归，排序、折分、种子与重现性相关改动追加 `PROTEOPOSTZ_HIGH_FIDELITY=1`。该开关仅追加高保真 ML 组。 |
| Shiny GUI、响应式、导出 | 统一 runner 的 GUI follow-up、响应式与输出检查，按风险再验收实际界面和文件。 |
| Windows 宿主 | [C# 桌面测试](desktop/README.md)，实际 Browse、WebView2、进程和关闭问题按变化进行桌面复核。 |
| 安装、卸载、不同电脑 | 验证候选安装生命周期，并按 [第二台 PC 验收说明](../installer/SECOND_PC_ACCEPTANCE.md) 记录实际环境与结果。 |
| 正式发布 | 按 [安装构建说明](../installer/README.md) 核对实际载荷、隐私、许可证及对应源码、SHA-256 和 manifest。 |

记录提交和工作树、命令、环境、失败、跳过与验证范围。独立测试可显式使用已验证且只读的本地 Rlibs；完整桌面及安装验证仍须使用目标载荷。
