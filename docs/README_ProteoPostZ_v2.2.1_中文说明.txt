# ProteoPostZ V2.2.1 中文详细使用说明

Developed by Wenjia Zhang

## 1. 软件简介

ProteoPostZ 是一款用于蛋白质组学数据后处理的本地分析软件，支持对 DIA、DDA 蛋白水平结果以及用户整理的标准定量矩阵进行下游分析。

ProteoPostZ V2.2.1 是 V2.2.0 的原生 Windows 桌面版本，完整保留 V2.2.0 的科研分析功能、数据处理逻辑和统计方法。 V2.2.1 的主要改进集中于独立桌面窗口、离线安装部署、文件及文件夹选择、启动效率和运行可靠性。

V2.2.0 是 V2.2 系列的首个版本，采用浏览器式本地 Shiny 界面。V2.2.0 和 V2.2.1 统称为 V2.2 系列，本指南中的科研分析功能说明适用于两个版本，安装、启动和桌面操作说明适用于 V2.2.1。

### V2.2 相较于 V2.1 的主要新增功能

- Protein Explorer
- Differential Analysis 2.0
- limma / proDA 双统计引擎
- 多组统一建模与多 contrast 分析
- 可选 Subject 固定效应调整
- overall 多组检验
- Multi-contrast regulation summary
- AnalysisID × ContrastID Effect heatmap
- 新模块的统一 Output summary 和更稳定的预览界面

V2.1.0 已有的定性分析、Quantitative QC、相关性热图、PCA/UMAP/t-SNE、原有 Volcano、表达热图、机器学习、Feature-protein 分析、理化性质分析和 Slingshot 等功能继续保留。

## 2. 安装与启动

ProteoPostZ V2.2.1 支持 Windows x64，已在 Windows 11 上验证。Windows 10 和全新 Windows 环境尚未实测。

V2.2.1 Windows x64 安装包包含原生桌面程序、self-contained .NET runtime、
Portable R 4.5.1、固定版本 Rlibs 和离线注释表；普通使用不需要系统 R、RStudio 或 .NET SDK。

运行 `ProteoPostZ_v2.2.1_windows_x64_setup.exe`，安装需要管理员授权。
默认目录为 `C:\Program Files\ProteoPostZ`，允许选择其他目录。
提供开始菜单入口和可选桌面快捷方式。安装、覆盖升级或卸载前请正常关闭 ProteoPostZ。

安装后从快捷方式以普通用户权限启动。软件在独立 WebView2 窗口中运行，使用动态 loopback 端口，无需输入浏览器地址。

安装需要计算机级别的 Microsoft WebView2 Evergreen Runtime x64（142.0.3595.80 或更高版本）。如果缺少 Runtime 或版本过低，请从微软官网下载并以管理员权限安装，然后重新运行 ProteoPostZ 安装程序。
https://developer.microsoft.com/en-us/microsoft-edge/webview2/
如需离线部署，请提前下载 Evergreen Standalone Installer x64。已具备兼容 Runtime 的电脑可以完全离线安装和运行 ProteoPostZ。

V2.2.1 发行页提供安装包、源码和校验值。
https://github.com/ZhangWenJia-fdu/Proteo-PostZ/releases/tag/v2.2.1

About 入口显示软件、开发者及许可信息。输入文件及输出目录可用 Browse 选择，也可手动输入；
选择文件后仍需点击 Load data。默认输出为 Windows Documents 下 `ProteoPostZ\outputs`，
不可写时请选择其他可写目录。

**每轮分析建议选择新的空输出目录。** 中止分析可能留下不完整文件；重复使用旧目录可能
产生新旧结果混合。中止后应选择新的空目录重新运行。分析中关闭窗口会要求确认，默认 No；
Yes 会停止本实例并保留已写文件，这些文件不能视为完整分析结果。

首次启动以及软件、运行环境或路径变化后执行完整依赖检查；后续普通启动可能使用经过验证
的用户级缓存。开始菜单 dependency diagnostic 入口或
`desktop\ProteoPostZ.exe --diagnose-dependencies` 可强制完整诊断。
日志和 WebView2 profile 位于 `%LOCALAPPDATA%\ProteoPostZ`。
缺包时请恢复官方完整发行环境，不要自行安装不固定版本的 R 包。

通过 Windows 已安装应用入口卸载。仅删除登记的本产品文件与快捷方式，保留科研输出、
用户级日志/配置/缓存、共享 WebView2、系统 R 和 RStudio；不递归清理输出目录。

安装器未进行代码签名，Windows 可能显示未知发布者或 SmartScreen 提示；请核对 SHA256
与来源，不要关闭 Windows 安全保护。

## 3. 支持的输入

### 3.1 DIA

支持蛋白水平结果：

- DIA-NN
- Spectronaut

### 3.2 DDA

支持蛋白水平结果：

- FragPipe/MSFragger
- PEAKS DB/LFQ
- MaxQuant

### 3.3 标准定量矩阵

标准 CSV/TSV 定量矩阵应满足：

- 第一列为蛋白/feature 标识符
- 后续各列为样品定量值

导入时必须明确选择零值语义：

1. **0 is a valid quantitative value**：0 是有效定量值
2. **0 represents missing/unquantified data**：0 代表缺失/未定量

`NA`、`NaN`、空格和空单元格按缺失值处理。

ProteoPostZ 不对所有输入强制使用统一的 0/NA 规则。


### 3.4 各格式的实际导入规则

| 输入 | 当前实现的含义 |
|---|---|
| DIA-NN | 使用蛋白 quantity matrix（`pg_matrix`），支持 Bruker `.d` 和 Thermo `.raw` 样品列。quantity matrix 同时提供鉴定/计数依据；保留观测数值 0。 |
| Spectronaut | 必须同时有 `PG.Quantity` 定量列与 `PG.IBAQ` 鉴定列，两者样品名必须匹配；保留观测数值 0。 |
| FragPipe/MSFragger | `combined_protein.tsv`：样品 `MaxLFQ Intensity` 用于定量，样品 `Spectral Count > 0` 用于鉴定；定量 0 按缺失处理。 |
| PEAKS DB | 上传一个 protein 文件；`Area <sample>` 用于定量，样品特异性 `Coverage(%) > 0` 用于鉴定；Area 0 按缺失处理。 |
| PEAKS LFQ | 上传一个 protein 文件；`<sample> Area` 用于定量，排除 `Group N Area` 和 ratio/profile 等非样品定量列；0 按缺失处理。缺少独立的样品级鉴定证据，因此 `Identified_Protein_Count` 不可用，但 `Quantified_Protein_Count` 仍可生成。 |
| MaxQuant | `proteinGroups.txt`：使用 `LFQ intensity <sample>`，过滤 reverse、contaminant、only-identified-by-site 行；0 按缺失处理。鉴定计数由非缺失 LFQ 值近似得到。 |

PEAKS 根据内部列结构而非文件名识别 DB/LFQ；两种受支持结构同时存在时优先 DB。每个 Protein Group 保留首个 `Top == TRUE` 行作为定量行。

在相应格式提供字段时，Row ID 可选 Protein name、Gene name 或 Accession。离线注释基于 accession，建议使用 Accession；Gene name 不保证唯一。标准矩阵使用第一列作为行标识。加载后检查识别格式、样品名、分组和计数摘要。

## 4. Sample、Group 与 Subject

### Sample

Sample 是每个定量列对应的样品身份。

### Group

Group 表示实验条件/生物学分组。相同 Group 文本代表同一组。

### Subject

Subject 是**可选信息**，用于表示真正的配对或重复测量来源。

独立样品可将 Subject 留空；不要把 Subject 理解为必须给每个独立生物样品再填写一个独立编号。

只有当多个样品可以明确归属于同一个生物学单位，并且存在跨组/跨条件配对或重复测量关系时，才填写相同的 Subject ID。

例如：

| Sample | Group | Subject |
|---|---|---|
| Patient01_Pre | Pre | Patient01 |
| Patient01_Post | Post | Patient01 |
| Patient02_Pre | Pre | Patient02 |
| Patient02_Post | Post | Patient02 |

Subject 不会从 sample name 自动推断。

V2.2 中 Subject 用于：

- Protein Explorer 的 Subject connecting lines
- Protein Explorer 的 true paired exploratory comparison
- Differential Analysis 2.0 的 `Adjust for Subject (fixed effects)`

DA 2.0 的 Subject 模型是固定效应 blocking adjustment，不是随机效应、混合效应或完整 longitudinal/time-course 模型。对于复杂的单细胞嵌套、donor/cell 层级或多因素时间序列设计，不应把该 Subject 功能理解为专门的单细胞/纵向统计框架。

## 5. Protein Explorer

Protein Explorer 是 V2.2 新增的顶层模块，用于直接查看一个或多个目标蛋白在当前导入数据中的定量表现。

### 5.1 选择蛋白

可选择支持的 Identifier field，或使用 Auto。

在 Protein queries 中每行输入一个目标标识符，然后点击：

`Resolve queries`

软件会进行精确匹配。

如果一个 query 出现多个候选，必须由用户明确选择，不会自动把多个候选合并成一个蛋白。

`AnalysisID` 始终是当前定量/统计行的核心身份。蛋白组成员不会被拆成假的独立定量行。

### 5.2 图形

Protein Explorer 可显示一个或多个蛋白。

图中可包含：

- 各组分布
- individual points
- 可选 Subject connecting lines
- 可选 mean overlay
- free/shared y-axis

多蛋白时以多 panel 方式显示。

### 5.3 Display scale

Protein Explorer 使用当前导入的非插补定量观测。

Display scale 只用于 Explorer 图形显示，不代表重新定义所有下游模块共同使用的统一预处理矩阵。

缺失值保持缺失，不会为了绘图而填成 0。

### 5.4 Subject connecting lines

只有具有真实 Subject 配对关系时才应启用。

连接线用于帮助观察同一 Subject 在不同组中的变化，不应被解释为时间轨迹。

### 5.5 Exploratory statistics

Protein Explorer 提供轻量探索性比较：

- Welch comparison：适合独立样品
- true Subject-paired comparison：需要有效的配对 Subject

这些是目标蛋白探索工具，不替代 Differential Analysis 2.0 的正式全蛋白多重检验流程。


默认分析/显示尺度为 `log2(x + 1)`，也可选择 raw 或显式声明 already-log2。可选 panel z-score 仅影响显示，不用于 P 值或 Effect；导出摘要记录所用尺度。

可选检验默认关闭；一次 panel 只使用一个选定的有向两组比较。Welch 要求每组至少两个有限观测；true paired 要求至少三对完整观测，且每个 Subject 在每组仅一个观测。缺失配对不插补，配对无效时不退回 Welch。Panel BH 仅针对本次选定的唯一 AnalysisID 集合、同一比较中的有效 P 值；属于探索性调整，不是全蛋白 FDR，也不能消除先看数据再选蛋白造成的选择偏倚。

### 5.6 输出

Protein Explorer 会输出当前版本定义的 panel PDF、lookup resolution、observations、group summary、missingness、Subject-pairing details（当适用）以及运行/溯源文件。

GUI 的 `Output summary` 用于提示 output directory 和主要文件；完整数据以 output 目录中的文件为准。

## 6. Differential Analysis 2.0

Differential Analysis 2.0 是 V2.2 的核心新增分析模块。

原有 V2.1-compatible Volcano workflow 继续保留；DA 2.0 是独立的新模型流程。

### 6.1 统计引擎

#### limma

默认引擎。

用于 V2.2 的多组 group-mean 模型、contrast、可选 Subject fixed effects 和 overall test。

#### proDA

可选统计引擎。

经验证的运行环境使用 proDA 1.22.1。

proDA 不会在失败后自动切换到 limma；如果数据不满足兼容性要求，分析会明确停止。

## 7. Groups 与 Reference group

`Groups` 中选择本次模型使用的组。全部选中组共同进入同一个 group-mean 模型，可加入 Subject 固定效应；各 contrast 是对该模型提出的比较，不是反复抽取两个组分别建模。

`Reference group` 决定自动 contrast 的参考方向。

ProteoPostZ 的有向 Effect 定义为：

**comparison − reference**

因此：

- Effect > 0：comparison 组丰度高于 reference
- Effect < 0：comparison 组丰度低于 reference

例如：

`DrugA - CTRL`

Effect 为正表示 DrugA 相对 CTRL 升高。

## 8. Input scale

DA 2.0 要求显式声明输入尺度。

### Raw linear abundance

#### limma

V2.2 limma DA 2.0 raw-linear 路径使用：

`log2(x + 1)`

#### proDA

proDA raw-linear 路径使用：

`log2(x)`

不会使用 `log2(x + 1)`。

### Already log2 abundance

如果数据已经是 log2 尺度，应选择：

`Already log2 abundance -> use as supplied`

软件不会再次 log2 转换；如显式开启 proDA median normalization，仍会执行该可选步骤。Raw-linear limma Effect 是模型的 `log2(x + 1)` 差值，不是原始组算术均值之比的 log2。有限的负 already-log2 值有效；proDA 专属的精确零限制仍适用。

## 9. proDA 的零值与插补限制

这是 V2.2 中重要的兼容性边界。

ProteoPostZ 本身并不认为所有 zero 都是 missing；zero 是否有效由导入模式决定。

但经验证的 proDA 1.22.1 对 log2 scale 上的 exact observed zero 存在不一致处理，因此 V2.2 proDA adapter 采用明确拒绝策略，而不是偷偷修改数据。

proDA 路径中：

- raw-linear 0：拒绝
- raw-linear 负值：拒绝
- raw-linear 恰好为 1：拒绝，因为 `log2(1)=0`
- already-log2 exact zero：拒绝
- native proDA median normalization 后产生 exact zero：拒绝
- conventional pre-imputed input：不接受

在 proDA 适配流程中，ProteoPostZ 不会：

- 把 zero 改成 `NA`
- 添加 epsilon
- 平移整个矩阵
- 制造假的 NA
- 自动退回 limma

如果遇到兼容性问题，软件会停止 proDA 分析并给出说明。用户必须确认上游没有进行常规插补；软件不能仅从数值证明上游插补历史。

## 10. proDA median normalization

`Use proDA median normalization` 为可选项，默认关闭。

它使用 proDA 原生 median normalization。

该方法估计样品偏移量时忽略缺失值，并假设参与归一化的多数蛋白行没有变化。广泛同向生物学变化可能违反这一假设。忽略缺失值不等于插补，也不证明缺失是随机的。输出溯源记录偏移量和归一化蛋白集合。不能因为该选项存在就默认认为所有实验都应该启用。

## 11. Subject fixed-effect adjustment

如果存在有效 Subject metadata，可启用：

`Adjust for Subject (fixed effects)`

其目的是把 Subject 间的基线差异作为 nuisance fixed effects 纳入模型。

它不是 paired t-test，也不是 random-effects model。

如果样品相互独立，Subject 应留空并关闭该选项。


选入 Subject 调整的样品不能有空 Subject 或重复 Subject × Group；技术重复不会自动聚合。至少需要三个保留 Subject。两组设计保留结构完整的配对 Subject；多组允许不完整区组，但每个保留 Subject 至少跨两个选中组，每组至少来自两个保留 Subject，且设计必须连通、可估。请检查纳入/排除样品表。

两组 Subject 调整的 limma 对每个蛋白要求至少三对完整观测；多组 limma 检查逐蛋白可估性。proDA 在结构验证后保留缺失观测用于 dropout model，其缺失处理不必与 limma 或 Explorer 相同。该调整不拟合 Subject × Group 交互或随时间变化的效应。

## 12. Contrast generation

DA 2.0 支持：

- Reference vs others
- Selected pairwise
- All pairwise
- validated weighted group contrasts

Weighted contrast 表示明确的组均值线性组合。

例如：

`Combo - (DrugA + DrugB)/2`

可表示为：

- Combo = +1
- DrugA = -0.5
- DrugB = -0.5
- CTRL = 0

Reference vs others 生成各非参考组减参考组；Selected pairwise 使用指定 comparison 减 reference；All pairwise 按选中组顺序每个无序组对只生成一次，后者减前者。运行前检查生成标签。

使用 GUI 数值权重表；权重须有限、总和为 0，正权重和为 +1，负权重和为 -1。例子比较 Combo 与 DrugA、DrugB 的等权均值。CTRL 的 contrast 权重为 0，但只要被选中仍参与模型。软件不执行任意 R 表达式，不提供 `eval(parse())` 输入流程。

## 13. Overall group test

当选择 3 个或更多组时，可请求 overall group test。

overall test 回答的是：

> 是否存在任意选中组的总体差异证据？

它：

- 没有 Up/Down 方向
- 不对应单一 logFC
- 不用于筛选/决定 pairwise contrast 是否允许显著
- 使用独立 BH family

因此 overall 与 directed contrasts 应分别解释。

## 14. P、q 与多重检验

每个 contrast 的 BH 调整只在该 contrast 自己预先定义的 tested protein family 内进行。

GUI 中常见表述：

`BH-adjusted q (within contrast)`

不要把多个 contrast 的 q 值理解为一次全局 cross-contrast FDR。

overall test 也有自己的单独 BH family。

## 15. Regulation 与 NotTestable

每个 directed contrast 的标准化结果可分为：

- Up
- Down
- NotSig
- NotTestable

Up/Down 要求该 contrast 的 BH q 小于所选 q 阈值，并达到正/负 Effect 阈值（默认 q < 0.05、|Effect| ≥ 1）；Effect 阈值为 0 时仍要求相应的正/负方向。NotSig 表示有效检验未同时满足这些条件，不证明不存在生物学效应。`NotTestable` 不等于 `NotSig`。

NotTestable 表示该蛋白在当前 contrast/model 下无法形成有效检验结果，因此相关 P/q/Effect 可能为 `NA`。

软件不会为了画图而把 NotTestable 的 `NA` Effect 填成 0。

## 16. Multi-contrast summary

Multi-contrast summary 使用已经完成的 DA 2.0 标准化结果。

它不会：

- 重新拟合 limma/proDA
- 重新计算 P value
- 重新计算 BH

### Regulation summary

按每个 contrast 汇总：

- Up
- Down
- NotSig
- NotTestable

### Effect heatmap

行：

`AnalysisID`

列：

`ContrastID`

单元格：

该 contrast 在标准结果结构中保存的 Effect；“标准化”指结果字段统一，不表示进行了 z-score。

缺失/NotTestable 单元格保留 `NA`。

### Heatmap protein selection

支持：

- Significant union
- Explicit AnalysisIDs
- All eligible

`Explicit AnalysisIDs` 仅用于指定哪些蛋白进入 Effect heatmap，不是 Volcano 蛋白高亮工具。

`Significant union` 表示在至少一个当前选中 contrast 中，按照该 contrast 自己保存的 classification 被判定为 Up 或 Down 的蛋白并集。它不是跨所有 contrast 做一次全局 FDR 后得到的蛋白集合。

热图还受所选蛋白数量上限控制，因此显示的蛋白不一定覆盖整个 Significant union。

### Clustering

聚类只用于 heatmap 显示顺序。

仅使用具有完整 finite Effect 的行进行 clustering，不对 `NA` 插补。

## 17. Legacy Volcano

V2.1 原有 Volcano 继续保留，用于 established two-group limma/Welch workflow。

如果需要保持既有 V2.1 工作方式，可继续使用该模块。

DA 2.0 是新增流程，不强制替代旧 Volcano。

## 18. 其他定量分析模块

V2.2 继续保留：

- Quantitative QC
- Sample correlation heatmap
- Rank-abundance plot
- Within-group CV ridgeline
- PCA
- UMAP
- t-SNE
- Expression heatmap

各模块继续遵循自身经验证的预处理/显示逻辑，不存在一个强制覆盖所有分析的统一处理后矩阵。


定性蛋白计数、Venn、UpSet 和基于 accession 离线注释的理化性质分析继续保留。`Minimum replicates detected in group` 控制组水平集合。

Quantitative QC 直接描述导入矩阵，提供缺失/丰度图及样品/蛋白摘要 CSV；不增加 normalization、imputation、batch correction 或自动过滤。Rank-abundance 支持 `log2(abundance + 1)`（默认）及 `log10(abundance + 1)` 显示，排除缺失值并保留合法定量 0。

PCA 保留自身的有效比例过滤、`log2(x + 1)` 转换和逐蛋白中位数插补，并在 scaled PCA 前排除常数特征。这不改写 QC、Explorer 或 DA 2.0 使用的导入观测。应分别确认各模块设置；在 DA 2.0 声明 already-log2 不会全局改变旧模块的预处理路径。

## 19. 机器学习

当前 V2.2 保留 V2.1.0 的 RF、L1、RF + L1 参数框架。

因此 V2.1.0 双语机器学习参数说明继续适用：

`README_ML_parameters_v2.1.0_Bilingual.txt`

ML 稳定性重复保留仅训练集方差筛选和训练集确定的插补。Feature-protein UMAP 与 Feature-protein heatmap 可使用本 session 已完成的最终 RF、L1、RF + L1 结果或其 union。RF + L1 内部组件不等于已完成独立 RF/L1 分析；联合流程保留所选特征及对应定量矩阵导出。

## 20. Slingshot pseudotime

Slingshot 使用当前蛋白定量矩阵和用户分组作为 cluster 信息，可选择 PCA 或 UMAP 表示。

使用样品水平 PCA/UMAP 坐标，保留 start group 和可选 end group。输出包括 `slingshot_sample_pseudotime.csv` 和 `slingshot_pseudotime_trajectory.pdf`。

它是 pseudotime/trajectory 分析，不应解释为针对 bulk repeated-measures/time-course 的正式纵向模型。

## 21. Output summary 与导出文件

V2.2 统一优化多个模块的 `Output summary` 显示。

GUI 中 Output summary 主要用于说明：

- 当前 run/output 状态
- output directory
- 主要 PDF/CSV 输出

完整结果以 output directory 中实际文件为准。

适用模块可输出：

- vector PDF
- CSV
- `analysis_summary.html`
- `analysis_manifest.json`
- module-specific provenance / mapping files

V2.2.1 默认输出目录是 Windows Documents 下的 `ProteoPostZ\outputs`。可用 Browse 选择其他可写目录。具体模块或运行子目录以 Output summary 为准。请连同结果保存 manifest 和 summary，其中记录输入格式、分组、参数、软件/runtime 及文件清单。DA 2.0 还导出如 `da2_C001_results.csv`、可选 `da2_overall_results.csv` 和 provenance。修改输入/设计后应重新运行，不要把旧预览当作新结果。

DA 2.0 的技术/模型信息主要保留在标准结果与 provenance 文件中，而不是全部堆叠在 GUI 表格中。

## 22. 本地离线运行

V2.2.1 Windows x64 安装包内置 Portable R 4.5.1、固定版本 Rlibs、离线注释表。已安装兼容 WebView2 Runtime 的电脑可离线安装和运行。

正常使用不要求互联网连接。

只有在主动更新 annotation 或开发环境中安装/更新依赖时才可能需要网络。

## 23. 常见问题

### Subject 没填是否是错误？

不是。独立样品应留空；只有真实配对/重复测量设计才需要填写。

### 为什么 proDA 比 limma 慢？

两种引擎的模型与计算流程不同。对数千蛋白和较多样品，proDA 运行时间明显长于 limma 是可能的。

### 为什么某个 contrast 的所有 q 都接近 1？

当 raw P values 不够小且同时检验大量蛋白时，BH-adjusted q 可以大量或全部接近 1。NotSig 蛋白仍保留实际 Effect。

### 为什么 proDA 不接受 log2 值 0？

这是 V2.2 对经验证 proDA 1.22.1 runtime 的兼容性保护，不表示 ProteoPostZ 把 0 定义成缺失。

### 为什么 Multi-contrast heatmap 中有空白？

NotTestable 或缺失 Effect 保留为 `NA`，不会人工填成 0。
