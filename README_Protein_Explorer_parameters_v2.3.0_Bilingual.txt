ProteoPostZ V2.3.0  |  Protein Explorer parameters and workflow
Protein Explorer 参数与操作指南

English
=======

Quick start with synthetic data

Extract ProteoPostZ_v2.3.0_examples.zip and open 01_Two_group_analysis. Use one input per run. Both files contain the same synthetic abundances for 200 human UniProt accessions. The IDs are real, but the values and group effects are simulated. Never combine the two files as additional samples.

On Input, choose a new empty output folder. For Protein_abundance.csv, select Standard quantitative matrix, choose 0 represents missing or unquantified and check First column contains UniProt accessions. For Spectronaut_PG.tsv, select DIA result → Spectronaut → Accessions. Click Load data. Leave sample names unchanged. If you switch formats, reload the file and repeat the setup.

Check 40 independent samples against Sample_metadata.csv. This file is a reference for manual entry. In Group suffix, keep 1 for C01–C20 (Control) and enter 2 for T01–T20 (Treatment). Check Group1 and Group2 have 20 samples each. Leave Subject blank.

Open Protein Explorer. Paste all four lines of Protein_queries.txt into the query box. Click Resolve queries and verify four unique matches. Keep Log2(x + 1), enable exploratory statistics, use Welch with Group1 as reference and Group2 as comparison, enable CSV export and click Generate panel.

Under explorer/run_001 (or the next run folder), open the panel PDF and protein_explorer_exploratory_statistics.csv. Group2 minus Group1 is approximately +1.118 for P49721 and −0.932 for P0CF51. O95674 has 19 observed values per group. Missing values are left blank. These groups are independent, so leave pairing off.

1. From an identifier to a quantified row

Load a protein-level file on Input. Check sample names, groups and, for paired observations, Subject. Open Protein Explorer. The panel uses imported observations without filling missing quantities. A protein group remains a single quantified row even if several genes or accessions match it.

Identifier field defaults to Auto. Paste one identifier per line under Protein queries and click Resolve queries. Matching is exact and case-sensitive after trimming outer spaces. Try AnalysisID to locate a known row directly. Other fields can include Gene, GeneName, SourceGenes, Accession, SourceAccessions, ProteinName, ProteinGroup, SourceProteinGroup and FeatureID, depending on the importer and available annotation.

For an exact unique match, verify the selected AnalysisID. For multiple matches, compare the source evidence and choose Add explicit candidate for each intended row. No rows are averaged. For no match, verify the field, spelling, isoform suffix and source annotation. A standard matrix may contain only its first-column identifiers. Selecting a gene field cannot create missing annotations.

Review the whole selection after each search. New unique hits can be added to the existing panel. Remove an unwanted row using Remove selected AnalysisID → Remove selected protein. Duplicate queries do not create extra biological observations. Choose Generate panel after changing the selection, groups or settings.

2. Display and comparison

Plot mode defaults to Boxplot + individual sample points. Other options are Boxplot, Violin, Individual sample points and Violin + individual sample points. Violin density needs ≥3 finite values with at least two distinct values in the protein/group combination. For sparse or constant groups inspect individual points and the missingness table.

Display and test scale determines the plotted values and the values used for optional tests. The default log2(x + 1) accepts nonnegative linear abundance. Log2(x) requires positive observations. Raw imported abundance keeps nonnegative linear values. Already-log2 keeps a previously transformed scale, including negative values. Valid zeros and missing observations are distinct. Return to Input if the zero convention is wrong.

Panel y-axis defaults to Free y per protein. This helps inspect patterns across a wide abundance range. Choose Common y across panel to compare levels on the same axis. Display-only per-protein z-score rescales each protein for plotting and leaves the test scale unchanged. If a standard deviation is unavailable or zero, check the note for a facet retaining its original scale.

Mean overlay defaults to None. Mean, Mean ± SD and Mean ± SEM are available. SD describes sample dispersion. SEM = SD / √n uses the number of observed values. Error bars need at least two observations. Individual point size defaults to 1.8 (0.2–6). Choose a palette that keeps groups distinguishable. Adjust PDF dimensions under Plot & export. The panel may expand to fit multiple proteins.

3. Subject lines and paired observations

Subject connecting lines default to on when structurally valid. Use one stable Subject code for the same individual at different visits. Lines connect valid observed pairs between adjacent displayed groups. They cannot establish pairing by sample order or run name. A line does not enable a paired test.

Open Pairing and missingness. A structural pair has exactly one sample for the subject in each group. An observed pair also requires a finite value on both sides for the protein. Distinguish absent visits, missing quantities and duplicated Subject × Group cells. The adjacent-group display report and the chosen test comparison may cover different groups.

4. Optional comparison

Comparison is off by default. Enable it, select Reference group (A) and comparison group (B), and choose the same directed comparison for the entire panel. Effect is B − A on the selected test scale. A positive result means a higher mean in B on that scale. Use the underlying table for sample counts, status, test statistic, degrees of freedom and P-value.

Unpaired Welch t-test is the default. Use it for independent groups. It needs at least two finite observations per group and estimable variability. True paired comparison (Subject) uses the mean of complete within-subject B − A differences and requires at least three observed pairs. Missing Subject codes or duplicate Subject × Group cells invalidate the paired test. Unmatched or incomplete pairs cannot contribute a difference. There is no unpaired fallback.

RawLog2MeanRatio is a separate log2(mean raw B / mean raw A) when both raw means are positive and available. Do not substitute it for the mean difference of log-transformed values. Panel_BH_P.Value uses the Benjamini–Hochberg procedure over valid tests for this one comparison across the selected panel, including multiple PDF pages. Check AdjustmentN. This correction does not cover the full proteome or other panels selected after inspecting results.

5. Example and export

Suppose four subjects S01–S04 provide paired A and B samples. Assign Subject codes on Input. Resolve two protein IDs, check the selected rows, enable the paired comparison and generate the panel. If S04 lacks protein X in B, protein X has three complete pairs. A second missing B value leaves two pairs and makes this test unavailable. Another protein may still have four pairs.

Each PDF page holds up to 12 proteins, beginning with protein_explorer_page_001.pdf. Enable CSV export for the supporting tables. All file stems below start with protein_explorer_.

lookup_resolution.csv links queries to rows. observations_long.csv contains observations and display values. matrix.csv holds imported quantities. group_summary.csv and missingness.csv explain the counts. subject_pair_report.csv and subject_pair_detail.csv describe pairing where applicable. exploratory_statistics.csv contains the optional comparisons. Keep the matching run together and regenerate after changing inputs.

简体中文
========

使用合成数据快速上手

解压 ProteoPostZ_v2.3.0_examples.zip，打开 01_Two_group_analysis。每次只加载一种格式。两份文件包含相同的 200 个人类 UniProt 登录号和模拟丰度。标识符真实，丰度和分组效应均为模拟值。不要把两种格式合并为额外样本。

在 Input 选择新的空输出目录。使用 Protein_abundance.csv 时选 Standard quantitative matrix、0 represents missing or unquantified，并勾选 First column contains UniProt accessions。使用 Spectronaut_PG.tsv 时选 DIA result → Spectronaut → Accessions。点击 Load data，保留原样本名。切换格式后重新加载并设置。

按 Sample_metadata.csv 核对 40 个独立样本，该表供手动分组时查阅。Group suffix 中 C01–C20（Control）保留 1，T01–T20（Treatment）填 2。确认 Group1 和 Group2 各 20 个样本，Subject 留空。

进入 Protein Explorer，粘贴 Protein_queries.txt 的全部四行，点击 Resolve queries 并确认唯一匹配到 4 个蛋白。保留 Log2(x + 1)，开启探索性统计，使用 Welch 检验，Group1 为参照，Group2 为比较组。启用 CSV 导出，点击 Generate panel。

打开 explorer/run_001（或新生成的运行目录）中的面板 PDF 和 protein_explorer_exploratory_statistics.csv。Group2 减 Group1 的效应在 P49721 约为 +1.118，在 P0CF51 约为 −0.932。O95674 每组各有 19 个观测值。缺失值留空。两组独立，请勿开启配对。

1. 从查询标识符定位定量行

在 Input 加载蛋白水平文件，核对样本名、分组及配对所需的 Subject。打开 Protein Explorer。面板使用导入的观测值，不填补缺失丰度。即使蛋白组匹配多个基因或 accession，该组仍对应一条定量行。

Identifier field 默认 Auto。在 Protein queries 内每行输入一个标识符，点击 Resolve queries。去除首尾空白后按大小写精确匹配。已知定量行标识时直接选 AnalysisID。其他可用字段取决于导入格式和注释，包括 Gene、GeneName、SourceGenes、Accession、SourceAccessions、ProteinName、ProteinGroup、SourceProteinGroup 及 FeatureID。

唯一精确匹配后，核实所选 AnalysisID。多重匹配时对照来源信息，为每个需要的定量行单独点击 Add explicit candidate。不会合并行或取平均。未命中时检查字段、拼写、异构体后缀和源注释。标准矩阵可能只有首列编号，切换到基因字段无法补充原本没有的注释。

每次查询后核对完整列表，新的唯一匹配可追加到原面板。用 Remove selected AnalysisID → Remove selected protein 删除不需要的行。重复查询不会增加生物学观测。更改所选蛋白、分组或参数后，重新点击 Generate panel。

2. 显示与比较

Plot mode 默认 Boxplot + individual sample points（箱线图叠加样本点）。也可选箱线图、小提琴图、单独样本点或小提琴图叠加样本点。每个蛋白在每组至少需 3 个有限值且至少有 2 个不同值，才能估计小提琴密度。稀疏组或常量组请查看样本点和缺失表。

Display and test scale 同时决定作图和可选检验所用数值。默认 log2(x + 1) 接受非负线性丰度。Log2(x) 要求观测值为正。Raw imported abundance 保留非负线性值。Already-log2 保留已转换数值，包括负数。有效零和缺失观测含义不同。零值约定有误时返回 Input 重新加载。

Panel y-axis 默认 Free y per protein，各蛋白使用独立纵轴，方便观察丰度差距很大时的组间趋势。比较绝对水平时选 Common y across panel 统一纵轴。Display-only per-protein z-score 只为作图逐蛋白标准化，检验尺度保持不变。标准差缺失或为零时，查看哪些分面保留了原始显示尺度。

Mean overlay 默认 None，可叠加均值、均值 ± SD 或均值 ± SEM。SD 表示样本离散程度。SEM = SD / √n，n 为有效观测数。误差线至少需要两个观测值。Individual point size 默认 1.8（0.2–6）。选择便于区分分组的配色。在 Plot & export 调整 PDF 尺寸，多蛋白面板可能自动放大以容纳分面。

3. Subject 连线与配对观测

结构允许时默认开启 Subject 连线。同一个体的不同访次必须填写相同且稳定的 Subject 编号。连线仅连接相邻显示组中有效的配对观测。样本顺序或运行名称不能确定配对关系。显示连线不会自动启用配对检验。

打开 Pairing and missingness。结构完整配对要求同一个体在两组各恰有一个样本。有效观测配对还要求该蛋白两侧均有有限值。应区分缺访、定量缺失和 Subject × Group 重复。相邻组连线报告与所选统计比较可能涉及不同组别。

4. 可选比较

比较默认关闭。开启后指定 Reference group (A) 和比较组 (B)，整组蛋白使用同一个有方向的对比。Effect 为所选检验尺度上的 B − A。正值表示 B 组在该尺度上的均值更高。样本数、状态、检验统计量、自由度及 P 值见结果表。

默认 Unpaired Welch t-test 用于独立组，每组至少两个有限值，并要求变异可估计。True paired comparison (Subject) 使用完整配对中个体内 B − A 差值的均值，至少需要三对有效观测。Subject 编号缺失或 Subject × Group 重复会使配对检验无效。不匹配或不完整的配对不能提供差值，也不会自动转为非配对检验。

RawLog2MeanRatio 单独给出 log2(B 组原始均值 / A 组原始均值)，要求两个原始均值均可用且为正。它与对数转换后组均值之差含义不同。Panel_BH_P.Value 对所选面板中同一比较的全部有效检验进行 Benjamini–Hochberg 校正，覆盖所有 PDF 分页。检查 AdjustmentN。校正范围不包括全蛋白组，也不包括查看结果后另行筛选的其他面板。

5. 示例与导出

假设 S01–S04 四名个体均提供 A、B 两组样本。在 Input 填 Subject 编号，查询两个蛋白并核对定量行，开启配对比较后生成面板。若 S04 在 B 组缺少蛋白 X 的定量值，X 剩三对有效观测。若 B 组再缺一个，则仅剩两对，无法检验。另一个蛋白仍可能有四对。

每页 PDF 最多含 12 个蛋白，第一页为 protein_explorer_page_001.pdf。开启 CSV 导出以保存配套表格。下列文件名均以 protein_explorer_ 开头。

lookup_resolution.csv 记录查询与定量行的对应关系。observations_long.csv 含观测值和显示值。matrix.csv 为导入定量值。group_summary.csv 和 missingness.csv 用于核对计数。可用时，subject_pair_report.csv 及 subject_pair_detail.csv 记录配对情况。exploratory_statistics.csv 保存可选比较。请保留同一次运行的整套文件，更改输入后重新生成。
