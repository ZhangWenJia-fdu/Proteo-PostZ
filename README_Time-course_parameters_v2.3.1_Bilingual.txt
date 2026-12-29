ProteoPostZ V2.3.1  |  Time-course parameters and workflow
时序分析参数与操作指南

English
-------

Quick start with synthetic data

Extract ProteoPostZ_v2.3.1_examples.zip and open 02_Time_course. Use one input per run. Both files contain the same synthetic abundances for 200 human UniProt accessions. The IDs are real, but the values and group effects are simulated. Never combine the two files as additional samples.

On Input, choose a new empty output folder. For Protein_abundance.csv, select Standard quantitative matrix, choose 0 represents missing or unquantified and check First column contains UniProt accessions. For Spectronaut_PG.tsv, select DIA result → Spectronaut → Accessions. Click Load data. Leave sample names unchanged. If you switch formats, reload the file and repeat the setup.

In Time-course → Study Design, select Time and Independent. Set Reference condition to Control, input scale to Raw log2(x) and upstream normalization to Not normalized. Keep the earliest baseline (0 h). Click Import metadata file, select Study_design.csv, check the column mapping and click Apply metadata. Confirm six cells of four independent samples each (Control and Treatment at 0, 6 and 24 h). Leave technical aggregation off.

In Statistics click Run Analysis. Check 24 samples and 200 proteins. In Patterns click Run Patterns with defaults. In Treatment, 40 proteins pass as Monotonic increase, 40 as Monotonic decrease, 20 as Peak and 20 as Valley. In Clustering choose Treatment, FDR and amplitude, K-means and k = 4. Click Run Clustering. Expect 120 assigned proteins in groups of 40, 40, 20 and 20. Cluster numbers may vary.

In Enrichment choose the built-in human GO Biological Process bundle (go-2026-08-05-9606-bp), enter taxonomy 9606 and use automatic accession mapping. Select Treatment and Patterns. Wait for the list to refresh, then select only Monotonic increase. Keep Require SelectionPass and All eligible proteins. Click Preview mapping & background. Check n = 40 and N = 200 before Run Enrichment. For GO:0006412, expect 20 hits versus 4 expected (5-fold enrichment). The example deliberately groups translation proteins (GO:0006412) to illustrate enrichment. It cannot establish a biological response.

After each analysis finishes, use Full results → Export current tab before proceeding. Wait for Ready and follow the displayed path to figures.pdf and the relevant table (overall.csv, counts.csv, clusters.csv or term_statistics.csv).

1. Choose the study design

Use Time-course when sampling times or stage order are known. A typical question is whether the treatment response changes over time. For one condition, test whether mean abundance changes at any visit. For multiple conditions, test whether changes from baseline differ. Use Slingshot separately to explore inferred pseudotime.

Independent is the default. Independent assumes that biological units (such as patients or experimental animals) are independent of one another and each contributes one sample across the entire study. Repeated measures means sampling the same individual at multiple times. Keep the same Subject ID across visits. V2.3.1 supports inference only for Independent and allows design checks and export only for Repeated measures. Do not treat visits as independent samples. In some simulations, the longitudinal model we tested did not reliably control the false discovery rate, particularly with individual differences in response, temporal autocorrelation or unequal variances. We may evaluate linear mixed-effects models in a future version. Choose Repeated measures (Preflight only) to check visits and export Study Design tables. Longitudinal inference and its downstream analyses are disabled. Never remove Subject to force an independent analysis.

2. Input → Time-course → Study Design

Load the protein matrix first. Choose Download metadata template for the loaded matrix. Keep one row per imported SampleID, including exclusions. Preserve case, leading zeros and punctuation. Edit metadata in app accepts pasting in visible column order. Alternatively, use Import metadata file with a UTF-8 CSV or TSV. Map the columns and inspect the preview. Save CSV saves your edits. Click Apply metadata to validate and use them. Apply again after editing and rerun affected tabs.

Research axis defaults to Time. Enter numeric Time and the same TimeUnit for all included samples, e.g. 0, 2, 8 and 24 with h. Unequal intervals are allowed. Stage requires a label and an integer StageOrder in one-to-one correspondence. TimeUnit is optional for Stage. At least two distinct axis levels are needed for the design and at least three for shape classification. The model treats levels as categories. A larger time gap does not imply a proportionally larger fitted change.

Condition identifies the experimental group. If the whole column is absent or blank, supply Label if Condition is absent. For multiple conditions, enter the exact Reference condition. Baseline time or stage defaults to the earliest included point. Override with an included numeric time or the stage name, not its order number. Verify both references before interpreting signs.

Include defaults to TRUE. Use FALSE with an ExclusionReason to exclude a sample. BiologicalReplicate identifies distinct units within a cell (one condition at one axis level). Subject identifies the same individual across visits. Batch describes a technical batch. Adjust for Batch is on by default and uses an additive effect when multiple batches are present. Complete missing batch labels if adjusting. Inspect confounding and unsupported targets. No statistical adjustment can separate perfectly confounded effects.

Technical runs. Leave Aggregate technical runs off for one run per observation. Otherwise give comparable runs the same ObservationID, distinguish them by unique RunID or TechnicalReplicate within the observation, align biological fields and confirm comparability. Unequal numbers of included runs trigger a design warning. The program averages finite values after transformation with equal weights. A protein is excluded from inference if its effective run counts differ across observed units. Integrate fractions upstream and leave Fraction blank.

Input scale and transform requires a choice. Already log2 keeps supplied values. Raw log2(x) needs positive observations. Raw log2(x+1) accepts nonnegative observations, including valid zeros. Decide at import whether zeros represent missing values. The +1 changes low-abundance differences. Upstream normalization defaults to Unknown. Normalized and Not normalized describe previous processing and do not perform normalization.

Check Validation Issues, cell sizes, axis order, sample-to-observation assignments and target availability. Review empty cells, too few independent observations and batch overlap before continuing. A valid design can still contain untestable proteins.

3. Statistics → Run Analysis

Minimum observed fraction defaults to 0 (0–1). It is the fraction of included biological observations with a value for the protein after technical aggregation. Zero removes the additional fraction cutoff. All-missing proteins, non-estimable contrasts and insufficient residual information can still prevent testing. Missing values are not filled for inference.

FDR threshold defaults to 0.05 (0.001–1). Pointwise confidence level defaults to 0.95 (0.01–0.999). limma fits cell means with optional batch adjustment and moderates residual variances across proteins. Benjamini–Hochberg (BH) adjustment uses testable proteins separately for each target. A 95% pointwise interval does not jointly cover all proteins or times. Examine coverage and residual diagnostics, especially with small groups, unequal variability or abundance-dependent missingness.

Read overall.csv first. A significant overall time test identifies evidence of change somewhere in that condition. Use contrast_statistics.csv to locate a change. Baseline contrasts subtract baseline. Adjacent contrasts subtract the preceding point. A condition contrast subtracts the reference at the same point. Check interaction.csv for the overall interaction and the contrast labels for difference-in-differences (DID). A significant change in only one group does not establish an interaction.

DID = (treated at t − treated at baseline) − (reference at t − reference at baseline). If the two fitted changes are +1.2 and +0.4, DID is +0.8 on the analysis scale. Under log2(x+1), interpret this as a difference between changes on that shifted scale. Preserve missing estimates and distinguish an untestable result from a tested result above the FDR cutoff.

Choose AnalysisID for Protein profile, Overall condition for the FDR/amplitude plot and Contrast for the volcano. Baseline-center profile shows deviations from baseline. Review model_estimated_profiles.csv for numerical estimates. Preview DPI (96, 120 or 144) changes screen rendering.

4. Patterns → Run Patterns

Start with Model-estimated, Overall FDR 0.05 (0–1), Minimum amplitude A = log2(1.5) ≈ 0.585 and Tolerance τ = 0.20. Amplitude is the largest fitted value minus the smallest within a condition. Use A > 0 and 0 ≤ τ < A. Tolerance is an absolute allowance on the analysis scale. Baseline-centered subtracts the baseline. With log2(x+1), explicitly confirm the scale when prompted. A value of 0.585 then refers to the ratio of shifted abundances.

Early and Late changes occur at the first or last transition with a plateau on the other side. Internal Step separates two plateaus with at least two points each. An applicable step takes precedence over a monotonic trend. Peak and Valley have an interior turning region. Complex captures at least three alternating changes of sufficient size when simpler rules fail.

LowAmplitude indicates insufficient range. Ambiguous indicates competing shapes. Unclassified has no matching rule. NotTestable includes incomplete profiles, fewer than three points or an unavailable overall test. Check classification.csv and counts.csv. SelectionPass requires eligibility, the FDR and amplitude criteria, and a selected pattern type. A shape label alone does not imply statistical significance.

Advanced · Eligible pattern types defaults to all candidate types. Changing it requires a new run. Pattern filter and Display conditions affect the view. Protein detail shows all conditions. Profiles and Heatmap display up to 100 proteins. Use full tables to count proteins.

5. Clustering → Run Clustering

Choose one condition. Eligible profiles require at least three axis points and must be testable, complete and nonconstant. Selection defaults to FDR and amplitude (0.05 and log2(1.5)). Alternatives are All eligible, Patterns or Custom AnalysisIDs, one per line. In Patterns mode, Require SelectionPass from Patterns is off and Also apply Clustering FDR and amplitude is on by default. Enabling both takes their intersection. Recheck selected counts before fitting.

Clustering uses row-wise Z-scores to compare shape. Small variations can appear large after scaling. Display scale can switch back to model estimates without refitting. Number of clusters k defaults to 4, minimum 2. Choose fewer clusters than distinct eligible trajectories. Additional candidate k (2–8) provides diagnostics. Inspect profiles, sizes and stability before naming clusters.

K-means defaults to Hartigan-Wong, 50 starts, 100 iterations and seed 123. Lloyd and MacQueen are available. Hierarchical uses Euclidean distance and complete linkage with up to 2,000 trajectories. Exact silhouette is on within the 2,000-profile limit for hard clustering. Larger silhouette suggests better separation. Within-cluster sum of squares usually falls as k increases.

Fuzzy C-means (FCM) uses 10 starts, 300 iterations and seed 123. Starts and iteration limits are positive integers. Use a nonnegative integer seed. Manual m defaults to 2 and must exceed 1. Larger m softens membership. Automatic estimation requires ≥100 selected profiles, ≥3 axis points and an estimate in (1, 5]. If unavailable, choose a justified manual m. Dmin is the minimum center distance. Examine convergence and close centers before interpreting a solution.

In membership.csv, hard assignments for FCM follow maximum membership. Check membership_matrix.csv for all memberships. The core threshold defaults to 0.60 in (0, 1]. A protein may qualify for several cores at a low threshold, or none. Membership measures relative affinity. Neither high membership nor a stable partition proves a discrete biological class.

6. Enrichment → Resource Manager

Start with Built-in or scanned bundle and select a resource. The offline collection contains Gene Ontology (GO, 2026-08-05) biological process, molecular function and cellular component for human (9606), mouse (10090) and C. elegans (6239), plus Reactome v96 for the same species. Mouse and worm Reactome sets are inferred through orthology. Report that distinction. A collection is never inferred from a gene name.

Official download requires a connection. Select rat GO (10116, choose BP, MF or CC) or human Reactome v97 and click Download and build resource. Under Managed local resource, refresh the catalog, filter by release, select the entry, Verify integrity and Save offline ZIP for transfer or backup. On another computer use Offline bundle (.zip) and Validate and save uploaded resource. Before using Remove from cache, verify your saved copy and confirm the selected entry.

For Custom CSV / TSV / GMT upload, use the templates in Resource Manager. Supply positive term-to-entity associations, matching identifiers and the required manifest. Record species, namespace, release, terms of use and file checksums. Use the resource mapping to connect Accession to EntityID if needed. KEGG data must be supplied by the user under applicable terms.

Protein ID Mapping links quantified rows to the resource. Supply the study taxonomy when known. A matching taxonomy does not establish ID coverage. On a Standard matrix with one UniProt accession per row, enable First column contains UniProt accessions before Load data. It is off by default and preserves isoform suffixes. Reload after changing it. Otherwise upload a CSV or TSV with AnalysisID, Accession and optionally TaxonomyID. For example, if the matrix row is row_17 and EXAMPLE_ACCESSION stands for its verified human accession, a CSV row under AnalysisID,Accession,TaxonomyID would read row_17,EXAMPLE_ACCESSION,9606. Replace both identifiers with your own matched values. Include the background as well as query rows. Upload replaces all automatic keys. Clear protein mapping restores them.

Choose a condition and Query source. Patterns requires SelectionPass by default. Clusters can use maximum-membership assignment or a membership threshold for FCM. Threshold sets can overlap. Dynamic proteins uses overall FDR and amplitude (0.05 and log2(1.5)). Custom AnalysisIDs takes one per line. Analyze multiple sets separately by default or combine them into one union. The union answers a different question and can conceal opposite directions.

Background defaults to All eligible proteins. Use All selected temporal for the original passing patterns, selected clustering pool or dynamic selection, depending on the query source, All assigned cluster members for a cluster population, or Custom background AnalysisIDs for an explicit universe. Check that the query is a subset. Click Preview mapping & background. Review lost, ambiguous and unannotated IDs and confirm the actual N and n before Run Enrichment. A small mapped fraction changes the population represented.

ORA counts each unambiguously mapped, annotated entity once per set, without membership weights. Term size defaults to 5–500 background entities, with positive integer limits. For N background entities, n query entities, K background members of a term and k hits, expected hits = nK/N and fold enrichment = kN/(nK). The one-sided hypergeometric test evaluates excess hits. Within each query, BH includes all eligible terms, even zero-hit terms. Term FDR threshold defaults to 0.05 (0–1).

Check term_statistics.csv, mapping tables and Term details together. Dot and bar plots show terms with hits. Top terms defaults to 15 (1–40). Color represents −log10(FDR) and dot size represents hit count. An enriched term cannot establish pathway activation. For example, 5 hits with N = 200, n = 20 and K = 10 give 1 expected hit and 5-fold enrichment. Significance still depends on the test and correction.

7. Export current tab

Export each result tab you need. Full results is the default for the current tab. Summary results keeps selected summary tables and figures. Current selection follows the selected table and plot. Custom export lets you select tables and include or omit PDF figures. Study Design provides tables without plots. Retain manifest.json with the CSV files and figures.pdf when present. PDF width and height default to 9 × 6 inches, each 3–30. Worker timeout defaults to 300 s (15–3600). If you use Cancel running task or a task times out, rerun and verify completion.

Full Clustering exports one profile plot and one heatmap per cluster, followed by available global plots once. Member plots display up to 100 proteins. Full Enrichment exports a dot plot and bar plot for every query. PDFs respect display filters and Top terms where applicable. Current selection in Enrichment includes filtered statistics and hits for the selected term. Use full CSV tables for complete counts.

8. Worked examples with synthetic sample labels

A. One condition. Use four time points (0, 2, 8, 24 h), each with three different biological units. For sample T2_1, enter SampleID = T2_1, Time = 2, TimeUnit = h, Condition = Treatment, BiologicalReplicate = 1, Include = TRUE. Repeat for all 12 samples. Leave baseline blank for 0 h. Apply, run Statistics and examine 24 h versus 0 h. Run Patterns and inspect individual profiles before clustering.

B. Two conditions. Add 12 independent Control samples at the same four times. Set Reference condition to Control. Inspect the overall interaction and the 24 h DID. For enrichment, analyze increasing and decreasing patterns separately, confirm the species, preview the background and compare the two hit tables.

C. Ordered stages. Select Stage, label stages Early, Middle and Late, and enter StageOrder 1, 2 and 3. Use independent units at each stage and baseline Early. Verify the fitted order and compare Late against Early. Stage order alone provides no elapsed time for a rate estimate.

If a tab has no current result, check Apply metadata and rerun the required upstream analysis. If no protein passes, inspect testability, the chosen condition, amplitude scale and active filters. For an empty ORA preview, check accession coverage before changing thresholds. The example counts illustrate data entry only and provide no sample-size or power recommendation.

简体中文
========

使用合成数据快速上手

解压 ProteoPostZ_v2.3.1_examples.zip，打开 02_Time_course。每次只加载一种格式。两份文件包含相同的 200 个人类 UniProt 登录号和模拟丰度。标识符真实，丰度和分组效应均为模拟值。不要把两种格式合并为额外样本。

在 Input 选择新的空输出目录。使用 Protein_abundance.csv 时选 Standard quantitative matrix、0 represents missing or unquantified，并勾选 First column contains UniProt accessions。使用 Spectronaut_PG.tsv 时选 DIA result → Spectronaut → Accessions。点击 Load data，保留原样本名。切换格式后重新加载并设置。

在 Time-course → Study Design 选择 Time 和 Independent。Reference condition 填 Control，输入尺度选 Raw log2(x)，上游归一化选 Not normalized。保留最早时间点 0 h 为基线。点击 Import metadata file，选择 Study_design.csv，核对列映射后点击 Apply metadata。确认 Control 和 Treatment 在 0、6、24 h 共 6 个组合，每个组合 4 个独立样本。不开启技术重复合并。

在 Statistics 点击 Run Analysis，核对 24 个样本和 200 个蛋白。在 Patterns 使用默认参数点击 Run Patterns。Treatment 中通过筛选的 Monotonic increase 和 Monotonic decrease 各 40 个，Peak 和 Valley 各 20 个。在 Clustering 选择 Treatment、FDR and amplitude、K-means 和 k = 4，点击 Run Clustering。应有 120 个蛋白分入四簇，簇大小为 40、40、20、20，编号可能不同。

在 Enrichment 选择内置人类 GO Biological Process 资源（go-2026-08-05-9606-bp），物种编号填 9606，使用自动登录号映射。选择 Treatment 和 Patterns，等待集合列表更新后仅选 Monotonic increase。保留 Require SelectionPass 和 All eligible proteins。点击 Preview mapping & background，确认 n = 40、N = 200，再点击 Run Enrichment。GO:0006412 命中 20 个，期望 4 个，富集倍数为 5。示例特意将翻译相关蛋白（GO:0006412）安排在同一趋势中以演示富集，不能据此推断生物学响应。

每页计算完成后选择 Full results，点击 Export current tab，等到 Ready 再进入下一页。按界面显示的路径查看 figures.pdf 和相应表格（overall.csv、counts.csv、clusters.csv 或 term_statistics.csv）。

1. 选择研究设计

采样时间或阶段顺序已知时使用 Time-course。例如，处理效应是否随时间改变？单条件分析可检验各时间点的均值是否存在差异。多条件分析可检验相对基线的变化在条件间是否不同。若需探索由数据推断的拟时序，请另用 Slingshot。

默认为 Independent。Independent（独立样本）要求各生物学单位（如患者或实验动物）相互独立，每个单位在整个研究中只贡献一个样本。Repeated measures（重复测量）指在多个时间点对同一个体采样，各次采样须使用同一 Subject 编号。V2.3.1 仅对独立样本提供时序推断，重复测量仅支持设计预检及结果导出。请勿将多次访视视为独立样本。在部分模拟中，受测纵向模型未能可靠控制错误发现率（FDR），尤其是在个体响应存在差异、时间序列存在自相关或方差不齐时。后续版本可能评估线性混合效应模型。选择 Repeated measures (Preflight only) 核查访次并导出 Study Design 表。当前版本不提供纵向推断及其下游分析。不要删除 Subject 来强行运行独立样本分析。

2. 导入数据并填写 Study Design

先加载蛋白定量矩阵，再用 Download metadata template 下载与当前矩阵对应的模板。每个导入的 SampleID 恰好一行，被排除的样本也要保留。注意大小写、前导零和标点。可点 Edit metadata in app，按可见列顺序粘贴，或用 Import metadata file 导入 UTF-8 CSV 或 TSV，核对列映射和预览。Save CSV 保存编辑内容。点击 Apply metadata 才会校验并应用。修改后重新应用并重跑受影响的页面。

Research axis 默认 Time。填写数值型 Time，所有纳入样本使用同一 TimeUnit，例如 0、2、8、24，单位 h。允许不等间隔。选择 Stage 时，填写阶段名称和与其一一对应的整数 StageOrder，TimeUnit 可空。研究设计至少需要两个轴水平，模式判定至少需要三个。模型按分类水平拟合，时间间隔增大并不意味着拟合变化等比例增大。

Condition 表示实验条件。整列缺失或为空时，在 Label if Condition is absent 中指定单条件名称。多条件时，Reference condition 必须与参照条件名称完全一致。Baseline time or stage 留空时使用最早纳入的点，也可指定已纳入的时间数值或阶段名称，阶段请勿填序号。解释正负方向前核对两种参照。

Include 默认 TRUE。排除样本时填 FALSE 并给出 ExclusionReason。BiologicalReplicate 区分同一条件、同一时间或阶段内的生物学重复。Subject 标识跨访次的同一个体。Batch 表示技术批次。Adjust for Batch 默认开启，存在多个批次时按加性效应调整。调整时须补齐批次标签。查看混杂及不支持的检验目标，完全混杂的效应无法通过统计调整分离。

技术重复。每个观测一次运行时保持 Aggregate technical runs 关闭。合并时，来自同一观测且可比的运行共用 ObservationID，用唯一的 RunID 或观测内不同的 TechnicalReplicate 区分，确保生物学字段一致，并勾选可比性确认。各观测纳入的运行数不等时，预检会发出警告。软件在转换后对有限值等权取均值。某蛋白在各有效观测中的实际运行数不等时，该蛋白不进入统计推断。分级数据请先在上游整合，Fraction 留空。

Input scale and transform 必须明确选择。Already log2 保留输入，Raw log2(x) 要求观测值为正，Raw log2(x+1) 接受非负值，包括有效零。导入时先确定零是否代表缺失。加 1 会改变低丰度差值。Upstream normalization 默认 Unknown，Normalized 和 Not normalized 记录上游状态，不会在此执行归一化。

检查 Validation Issues、各单元样本数、时间或阶段顺序、样本与观测对应关系及检验可用性。先核查空单元、独立观测不足和批次重叠情况。设计通过预检后，仍可能有个别蛋白无法检验。

3. Statistics → Run Analysis

Minimum observed fraction 默认 0（0–1）。分母为纳入的生物学观测数，分子为技术重复合并后该蛋白有值的观测数。0 表示不额外按比例过滤。全缺失、对比不可估计或残差信息不足仍可能导致无法检验。统计推断不填补缺失值。

FDR threshold 默认 0.05（0.001–1）。Pointwise confidence level 默认 0.95（0.01–0.999）。limma 拟合各条件与时间或阶段组合的均值，可调整批次，并在蛋白间借用信息调节残差方差。每个检验目标分别对可检验蛋白做 Benjamini–Hochberg（BH）校正。95% 逐点置信区间不保证同时覆盖所有蛋白和时间点。小样本、变异不均或缺失与丰度相关时，尤其需要检查覆盖率及残差诊断。

先读 overall.csv。某条件总体时间检验显著，说明存在变化证据。再用 contrast_statistics.csv 定位变化。基线对比为当前点减基线，相邻对比为后一点减前一点，条件对比为同一时间点目标条件减参照条件。查看 interaction.csv 中的总体交互检验及对比标签中的双重差分（DID）。仅一组显著不能证明存在交互作用。

DID =（处理组当前点 − 处理组基线）−（参照组当前点 − 参照组基线）。例如两组拟合变化为 +1.2 和 +0.4，则 DID 为分析尺度上的 +0.8。若用 log2(x+1)，应解释为加 1 后对数尺度上的变化之差。保留缺失估计，区分无法检验与已检验但未达 FDR 阈值。

Protein profile 按 AnalysisID 选蛋白，FDR 与振幅图按 Overall condition 选条件，火山图按 Contrast 选对比。Baseline-center profile 显示相对基线的偏差。拟合值见 model_estimated_profiles.csv。Preview DPI 可选 96、120 或 144，仅调整屏幕预览。

4. Patterns → Run Patterns

默认使用 Model-estimated，Overall FDR 为 0.05（0–1），Minimum amplitude 设为 A = log2(1.5) ≈ 0.585，Tolerance 设为 τ = 0.20。振幅为同一条件内拟合最大值减最小值。要求 A > 0 且 0 ≤ τ < A。容差为分析尺度上的绝对量。Baseline-centered 会减去基线。若使用 log2(x+1)，按提示确认尺度，此时 0.585 对应加 1 后丰度的比值。

Early 和 Late 分别表示首段或末段变化，另一侧呈平台。Internal Step 连接两个各至少含两点的平台。符合阶跃规则时优先于单调升降。Peak 和 Valley 表示内部存在峰区或谷区。简单规则无法归类且至少出现三段足够大的交替变化时可归为 Complex。

LowAmplitude 表示振幅不足，Ambiguous 表示规则存在竞争，Unclassified 表示无匹配规则。NotTestable 包括曲线不完整、少于三个点或总体检验不可用。查看 classification.csv 和 counts.csv。SelectionPass 要求同时满足可判定条件、FDR、振幅及指定模式类别。仅凭形状标签不能判断显著性。

Advanced · Eligible pattern types 默认包含全部候选类型，改变后须重新运行。Pattern filter 和 Display conditions 只筛选展示内容。Protein detail 显示全部条件。Profiles 与 Heatmap 最多展示 100 个蛋白。计数请使用完整表格。

5. Clustering → Run Clustering

选择一个条件。参与聚类的曲线至少需要三个轴点，须可检验、完整且非常量。Selection 默认 FDR and amplitude（0.05 和 log2(1.5)）。也可选 All eligible、Patterns 或 Custom AnalysisIDs，每行一个编号。Patterns 模式下，默认不要求原 SelectionPass，默认应用聚类自己的 FDR 和振幅阈值。两项同时选中时取交集。运行前核对入选数。

聚类按行计算 Z 分数以比较形状，微小波动可能被放大。Display scale 可切回拟合表达量，无需重新聚类。簇数 k 默认 4，最小 2。建议小于有效且互异的曲线数。Additional candidate k 可选 2–8 进行诊断。命名簇之前检查曲线、簇大小与稳定性。

K-means 默认 Hartigan-Wong，50 次初始化，迭代上限 100，种子 123。也可选 Lloyd 和 MacQueen。Hierarchical 使用欧氏距离和完全连接法，最多 2,000 条曲线。硬聚类在 2,000 条以内默认计算精确轮廓系数。轮廓系数较高提示分离较好，簇内平方和通常随 k 增大而下降。

Fuzzy C-means（FCM，模糊 C 均值）默认 10 次初始化，迭代上限 300，种子 123。初始化次数和迭代上限取正整数，种子取非负整数。手动 m 默认 2，必须大于 1。m 较大时隶属度趋于分散。自动估算要求至少 100 条入选曲线、至少 3 个轴点，估计值在 (1, 5] 内。无法自动估算时，依据研究目的指定 m。Dmin 为最小中心间距。解释结果前先检查收敛及中心是否过近。

membership.csv 中 FCM 的单一归属取最大隶属度，完整数值见 membership_matrix.csv。核心阈值默认 0.60，范围 (0, 1]。降低阈值后，一个蛋白可属于多个核心集合，也可能不属于任何核心集合。隶属度表示相对亲近程度。高隶属度或稳定分群均不能证明存在离散生物学类别。

6. Enrichment → Resource Manager（富集资源管理）

从 Built-in or scanned bundle 开始，主动选择资源。离线资源含人（9606）、小鼠（10090）及秀丽隐杆线虫（6239）的 Gene Ontology（GO，2026-08-05）生物过程、分子功能和细胞组分，以及三种物种的 Reactome v96。小鼠和线虫的 Reactome 集合由同源关系推断，报告时应注明。软件不会根据基因名称推断所需资源。

Official download 需要联网。选择大鼠 GO（10116，选 BP、MF 或 CC）或人 Reactome v97，点击 Download and build resource。在 Managed local resource 中刷新目录，按版本筛选并选中条目，点击 Verify integrity，再用 Save offline ZIP 迁移或备份。在另一台电脑选择 Offline bundle (.zip)，然后点 Validate and save uploaded resource。点击 Remove from cache 前先核实备份并确认所选条目。

使用 Custom CSV / TSV / GMT upload 时，先下载资源管理中的模板。准备正向条目与实体关系、匹配的标识符及所需清单。注明物种、标识符体系、版本、使用条款和文件校验值。需要时，用资源映射表连接 Accession 和 EntityID。KEGG 数据由用户按适用条款自行提供。

Protein ID Mapping 连接定量行与资源。已知研究物种时请填分类编号。物种匹配不等于蛋白已映射。若 Standard matrix 首列每行一个 UniProt accession，在 Load data 前勾选 First column contains UniProt accessions。默认关闭，保留异构体后缀，更改后须重新加载。也可上传含 AnalysisID、Accession 及可选 TaxonomyID 的 CSV 或 TSV，覆盖背景及查询行。例如，某定量行 row_17 对应已核实的人蛋白编号（以 EXAMPLE_ACCESSION 代指），则在表头 AnalysisID,Accession,TaxonomyID 下填 row_17,EXAMPLE_ACCESSION,9606。使用时替换为自己核实的对应关系。上传会整体替换自动映射，用 Clear protein mapping 恢复。

选择条件和 Query source。Patterns 默认要求 SelectionPass。Clusters 对 FCM 可按最大隶属度归属或按隶属度阈值建集合，阈值集合可重叠。Dynamic proteins 默认按总体 FDR 0.05 和振幅 log2(1.5) 筛选。Custom AnalysisIDs 每行一个。多个集合默认分别检验，也可合为一个并集。合并后研究问题会改变，还可能掩盖相反的变化方向。

Background 默认 All eligible proteins。All selected temporal 按查询来源分别采用通过原模式筛选的蛋白、聚类入选总体或动态筛选总体。聚类总体可用 All assigned cluster members。自行指定时选 Custom background AnalysisIDs。查询必须是背景的子集。先点 Preview mapping & background，检查未映射、歧义和无注释的编号，核对实际 N、n，再点 Run Enrichment。映射率低会改变结果可代表的总体。

过度代表分析（ORA）在每个集合中对明确映射且有注释的实体只计一次，不按隶属度加权。条目大小按背景实体数计算，默认 5–500，上下限均为正整数。背景数 N、查询数 n、背景中该条目成员数 K、命中数 k，则期望命中数为 nK/N，富集倍数为 kN/(nK)。单侧超几何检验评估命中是否偏多。每个查询内对全部合格条目做 BH 校正，包括零命中条目。Term FDR threshold 默认 0.05（0–1）。

结合 term_statistics.csv、映射表及 Term details 阅读。点图和条形图展示有命中的条目。Top terms 默认 15（1–40）。颜色表示 −log10(FDR)，点大小表示命中数。富集不能证明通路被激活。例如 N = 200、n = 20、K = 10、命中 5 个时，期望命中 1 个，富集 5 倍。是否显著仍须查看检验及校正结果。

7. 导出当前页面

每个需要的页面都要分别导出。Full results 默认导出当前页完整结果。Summary results 保留摘要表和图。Current selection 随当前所选表和图变化。Custom export 可选表，并决定是否附 PDF。Study Design 仅提供表格。将 manifest.json 与 CSV 及生成的 figures.pdf 一并保留。PDF 默认宽高 9 × 6 英寸，各可设 3–30。后台任务超时默认 300 秒（15–3600）。取消或超时后请重新运行并确认完成。

Clustering 完整导出为每簇各一张轨迹图和热图，全局图各一次。成员图最多展示 100 个蛋白。Enrichment 完整导出为每个查询各一张点图和条形图。PDF 保留适用的显示筛选及 Top terms 设置。富集的 Current selection 包含筛选后的统计结果及选中条目的命中记录。完整计数请以全量 CSV 为准。

8. 使用模拟样本名的操作示例

A. 单条件。0、2、8、24 h 各使用三个不同的生物学单位。样本 T2_1 填 SampleID = T2_1、Time = 2、TimeUnit = h、Condition = Treatment、BiologicalReplicate = 1、Include = TRUE。补齐全部 12 行。基线留空即 0 h。应用后运行 Statistics，检查 24 h 相对 0 h 的变化。再运行 Patterns，聚类前先查看单条曲线。

B. 双条件。在相同时间点增加 12 个独立 Control 样本。Reference condition 填 Control。查看总体交互及 24 h 的 DID。富集时将升高和降低模式分开，确认物种，预览背景，再比较两个命中表。

C. 有序阶段。选 Stage，填 Early、Middle、Late，StageOrder 分别为 1、2、3。各阶段使用独立单位，基线填 Early。核对拟合顺序并比较 Late 和 Early。阶段序号不提供估算变化速率所需的时间间隔。

若页面没有当前结果，先核对 Apply metadata，再重跑所需的上游分析。无蛋白入选时，检查可检验性、所选条件、振幅尺度和已启用的筛选。富集预览为空时，先检查 accession 覆盖情况，再考虑阈值。示例中的样本数仅示范录入，不构成样本量或统计功效建议。
