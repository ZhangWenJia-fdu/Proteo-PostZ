ProteoPostZ V2.3.1  |  Machine-learning parameters and workflow
机器学习参数与操作指南

English
-------

Quick start with synthetic data

Extract ProteoPostZ_v2.3.1_examples.zip and open 01_Two_group_analysis. Use one input per run. Both files contain the same synthetic abundances for 200 human UniProt accessions. The IDs are real, but the values and group effects are simulated. Never combine the two files as additional samples.

On Input, choose a new empty output folder. For Protein_abundance.csv, select Standard quantitative matrix, choose 0 represents missing or unquantified and check First column contains UniProt accessions. For Spectronaut_PG.tsv, select DIA result → Spectronaut → Accessions. Click Load data. Leave sample names unchanged. If you switch formats, reload the file and repeat the setup.

Check 40 independent samples against Sample_metadata.csv. This file is a reference for manual entry. In Group suffix, keep 1 for C01–C20 (Control) and enter 2 for T01–T20 (Treatment). Check Group1 and Group2 have 20 samples each. Leave Subject blank.

Open Quantitative plots → Page 4 → RF + L1. Keep Log2(x + 1), Auto split, training proportion 0.70 and seed 123. Set Top features to 10, RF trees (ntree) to 100 and Repeats to 5. Leave other settings unchanged. Enable CSV export and click Generate combined features.

Check rfl1/combined_feature_summary.csv for 10 ranked proteins. In the V2.3.0 example run, P49721 ranked first. Check combined_stability_scores.csv and the PDF in the same folder. The split uses 14 training and 6 test samples per group. Five repeats are for a quick demonstration only. Do not use this ranking or test performance as evidence for a biomarker.

1. Start with the prediction question

On Input, check that each sample has the intended group and a unique name. Use independent biological units and at least two classes. A class-stratified split does not keep repeated visits, technical runs from one specimen or samples from one center together. If these dependencies matter, prepare a design that separates units before interpreting prediction accuracy.

Open Quantitative plots → Page 4. Choose Random Forest for tree-based importance, L1 for penalized classification, or RF + L1 to rank candidates using both. The combined workflow produces a feature ranking. Its RF and L1 evaluation files describe the component classifiers. They do not measure a separate combined classifier.

2. Common settings

Abundance transformation defaults to Log2(x + 1) for nonnegative linear values. Choose Log2(x) only for strictly positive observations. Choose Already log2 for previously transformed values. Decide how to handle zeros at import. Use the same scale when comparing methods and avoid transforming twice.

Train/test split mode defaults to Auto. Standard analysis requires at least 6 samples per class. Auto attempts a stratified holdout if every class has ≥8 samples and the split is feasible. Otherwise it uses Cross-validation only. Train/test split explicitly requests a holdout and stops if it cannot be formed. Check SplitMode and the actual group counts in the settings output.

Training proportion defaults to 0.70 (0.10–0.95). The interface uses this fraction both for the initial split, when enabled, and for each stability resample within the available training data. Counts round up within class and are limited to preserve training and test observations. With 20 samples per class, a 70% split gives 14 training and 6 held out per class. A stability repeat then uses 10 of those 14 per class for fitting.

Allow small-sample exploratory ML defaults to off. Enabling it forces CV-only evaluation. The initial checks allow RF from 2 and L1 from 4 samples per class. These are entry checks. Stability splits need at least 2 training observations and 1 withheld per class, and each L1 tuning step needs at least 4 usable folds. A smaller inner partition may still stop the run. Reusing a subject as multiple samples cannot solve this limitation.

Random seed defaults to 123 (positive integer). Keep sample order, group labels, data, version, seed and settings together. Top features defaults to 50 (minimum 5) and limits the final list to the available candidates. It does not set the RF top-20 and top-50 frequency cutoffs.

3. Preprocessing and evaluation

Each fitted training partition retains proteins observed in at least half its samples, rounded up. Missing entries are filled with the protein median learned there. The same features and medians are used for its evaluation samples. Filtering and imputation are fitted again inside folds and stability resamples. An outer test set, if present, remains outside stability selection and CV. Avoid selecting proteins on the full labeled dataset before running ML.

Read *_cross_validation_* and *_test_* files separately. Confusion matrices put actual classes in rows. Accuracy is the fraction correct. Inspect per-class recall (sensitivity), specificity and balanced accuracy for imbalanced groups. For binary ROC/AUC, verify which class is positive (by default the second class level). Evaluate any final biomarker panel in independent samples. Tuning weights after viewing the test set compromises its independence.

4. Random Forest → Generate RF selection

RF trees (ntree) defaults to 500, minimum 50. RF mtry defaults to Auto and controls the number of variables sampled at a split. Enter a positive integer for manual control. During stability fitting it cannot exceed the available features. More trees increase computation. Check random_forest_importance.csv for main-model importance and random_forest_stability_selection.csv for repeat-based rankings.

Repeats defaults to 50 (1–1000). Top variance features defaults to 200 (minimum 10) and limits the high-variance candidates in stability fitting. Increasing repeats reduces sampling noise at additional cost. For repeat i starting at 1 the stability forest seed is (RandomSeed + 3000 + i − 1) modulo 2147483647. The split and the forest use separate randomization.

F20 and F50 are fractions of all repeats in which a protein ranks among the first 20 or 50 by Gini importance. F20 is included in F50. MeanDecreaseGini averages across repeats, counting an absent protein as zero in that repeat. G is the min–max scaled mean, set to zero when the range is zero. The default RF-only score is 0.35 F20 + 0.25 F50 + 0.10 G. RF SelectionFrequency denotes F50.

5. L1 → Generate L1 feature plot

L1 alpha defaults to 1 (LASSO). Values between 0 and 1 mix L1 and L2 penalties. At 0 the ridge penalty generally leaves dense coefficients, which limits the usefulness of nonzero frequency. CV folds defaults to Auto, up to 5 and no more than the smallest training class. A requested integer is capped by that class size. At least 4 effective folds are required, including for tuning within outer CV folds.

Lambda selection defaults to lambda.1se, the largest penalty within one standard error of the minimum CV classification error. lambda.min selects the minimum-error solution. Inspect l1_nonzero_coefficients.csv and l1_feature_scores.csv for the main fit. In each stability repeat a protein counts once if any relevant non-intercept coefficient is nonzero. l1_stability_selection.csv ranks by selection frequency.

6. RF + L1 → Generate combined features

RF and L1 share the stability splits. At least two RF candidates are required to continue. Scores are aligned by ProteinID, with absent method components contributing zero. The default formula is StabilityScore = 0.35 × RFTop20Frequency + 0.25 × RFTop50Frequency + 0.30 × L1SelectionFrequency + 0.10 × MeanDecreaseGiniScaled. Each weight can be set from 0 to 1. Check the displayed total. The weighted sum is a ranking score, not a probability.

V2.3.0 corrects duplicate L1 weighting. L1SelectionFrequency = selection count / repeats. The L1 weight is applied once. For 30 selections in 50 repeats, F(L1) = 0.60 and its contribution is 0.18. If F20 = 0.40, F50 = 0.80 and G = 0.50, the combined score is 0.57. Recalculate older rankings from original inputs before comparing versions.

Read combined_stability_scores.csv for the full score components and combined_feature_summary.csv for final ranks. Ties are resolved by descending F20, F50, L1 frequency and G, then ProteinID. The top list can change with sample composition, feature availability or weights. Read *_ml_settings.csv and *_stability_resample_performance.csv alongside the rankings.

7. Display selected proteins

Run a selector in the same session before opening Feature UMAP or Feature Heatmap. Selected feature source defaults to RF. Choose L1, RF + L1 or the union of available lists if appropriate. Union removes duplicate IDs in list order before taking Top features (default 50). It does not recompute the combined score. Use feature selection scale is the default. If source scales differ, choose a consistent explicit scale.

For UMAP, Minimum valid fraction defaults to 0.50 (0–1), n_neighbors to 10 (≥2), and min_dist to 0.10 (0–1). Run Generate UMAP and check feature_UMAP_selected_proteins.csv against the coordinates. For the heatmap, set row and column clustering separately, confirm the displayed labels and use Generate heatmap. Check feature_heatmap_values.csv. Both views need at least two usable proteins. Separation after supervised selection is exploratory.

简体中文
========

使用合成数据快速上手

解压 ProteoPostZ_v2.3.1_examples.zip，打开 01_Two_group_analysis。每次只加载一种格式。两份文件包含相同的 200 个人类 UniProt 登录号和模拟丰度。标识符真实，丰度和分组效应均为模拟值。不要把两种格式合并为额外样本。

在 Input 选择新的空输出目录。使用 Protein_abundance.csv 时选 Standard quantitative matrix、0 represents missing or unquantified，并勾选 First column contains UniProt accessions。使用 Spectronaut_PG.tsv 时选 DIA result → Spectronaut → Accessions。点击 Load data，保留原样本名。切换格式后重新加载并设置。

按 Sample_metadata.csv 核对 40 个独立样本，该表供手动分组时查阅。Group suffix 中 C01–C20（Control）保留 1，T01–T20（Treatment）填 2。确认 Group1 和 Group2 各 20 个样本，Subject 留空。

进入 Quantitative plots → Page 4 → RF + L1。保留 Log2(x + 1)、Auto 拆分、训练比例 0.70 和种子 123。将 Top features 设为 10、RF trees (ntree) 设为 100、Repeats 设为 5，其他参数保持默认。启用 CSV 导出，点击 Generate combined features。

检查 rfl1/combined_feature_summary.csv 中的 10 个蛋白。V2.3.0 示例实跑中 P49721 排名第一。同目录可查看 combined_stability_scores.csv 和 PDF。每组 14 个样本用于训练，6 个用于测试。5 次重复仅用于快速演示，不能据此认定生物标志物或评价实际预测能力。

1. 先明确预测问题

在 Input 中核对样本名称唯一、分组正确。至少需要两个类别，并使用独立生物学单位。按类别分层拆分并不保证同一个体的多个访次、同一样品的技术重复或同一中心的样本始终在同一侧。若存在这些依赖关系，应先设计能分离相应单位的验证方案，再解释预测准确率。

打开 Quantitative plots → Page 4。Random Forest 用于基于树的重要性评估，L1 用于惩罚分类，RF + L1 综合两种方法对候选蛋白排序。联合流程输出特征排名。RF 和 L1 评价文件分别描述各自的分类器，不能当作另一个联合分类器的性能。

2. 通用设置

Abundance transformation 默认为 Log2(x + 1)，用于非负线性丰度。Log2(x) 要求所有观测值严格为正。输入已取对数时选 Already log2。导入时先明确零值含义。比较方法时保持尺度一致，避免重复转换。

Train/test split mode 默认 Auto。常规分析每类至少 6 个样本。每类至少 8 个且能有效拆分时，Auto 尝试分层留出测试集，否则使用 Cross-validation only。明确选 Train/test split 后，若拆分不可行则停止。以设置文件中的 SplitMode 和实际分组计数为准。

Training proportion 默认 0.70（0.10–0.95）。界面将该比例同时用于启用留出时的首次拆分，以及训练数据内部每次稳定性重采样。各类分别向上取整，并保留必要的训练和测试观测。每类 20 个样本时，70% 对应每类 14 个训练、6 个留出。稳定性重采样再从每类 14 个中取 10 个拟合。

Allow small-sample exploratory ML 默认关闭。开启后强制仅用交叉验证（CV）。入口检查允许 RF 每类至少 2 个、L1 每类至少 4 个样本。这些仅为入口条件。稳定性拆分每类至少要留下 2 个训练和 1 个留出观测，L1 每次调参均需要至少 4 个有效折。内部子集过小时仍会停止。不能通过重复计入同一个体解决这个问题。

Random seed 默认 123（正整数）。复现时保留样本顺序、分组、数据、版本、种子和设置。Top features 默认 50（最小 5），决定最终列表长度上限，实际数量受候选数限制。它不会改变 RF 前 20 和前 50 的频率定义。

3. 预处理与评价

每次拟合使用的训练子集要求蛋白至少在其中一半样本中有观测值，所需个数向上取整。缺失值用该训练子集的蛋白中位数填补，评价样本沿用同一特征集合和中位数。各折和稳定性重采样均重新估计。若有外层留出测试集，它不参与稳定性筛选及 CV。运行前避免先在全体带标签样本上筛蛋白。

分别查看 *_cross_validation_* 和 *_test_* 文件。混淆矩阵按行列出真实类别。准确率为正确预测比例。类别不均衡时结合各类召回率（灵敏度）、特异度及平衡准确率。二分类 ROC/AUC 要核对阳性类，默认取类别水平中的第二个。最终标志物组合应在独立样本中验证。查看测试结果后再调整权重会破坏其独立性。

4. Random Forest → Generate RF selection

RF trees (ntree) 默认 500，最小 50。RF mtry 默认 Auto，控制每次节点分裂抽取的候选变量数，可填正整数。稳定性拟合时不会超过可用特征数。增加树数会延长计算。主模型重要性见 random_forest_importance.csv，按重复结果形成的排名见 random_forest_stability_selection.csv。

Repeats 默认 50（1–1000）。Top variance features 默认 200（最小 10），限制稳定性拟合中保留的高方差候选数。增加重复次数通常可降低抽样波动，但会增加耗时。第 i 次重复从 1 起算，稳定性森林种子为 (RandomSeed + 3000 + i − 1) 对 2147483647 取模。拆分与建树分别设置随机状态。

F20、F50 分别是蛋白按 Gini 重要性进入前 20、前 50 的次数占总重复数的比例。前 20 同时计入前 50。MeanDecreaseGini 对全部重复取均值，某次未进入拟合的蛋白在该次贡献为零。G 为均值的最小–最大缩放值，极差为零时取零。单独 RF 默认分数为 0.35 F20 + 0.25 F50 + 0.10 G。RF 的 SelectionFrequency 指 F50。

5. L1 → Generate L1 feature plot

L1 alpha 默认 1（LASSO）。0 到 1 之间混合 L1 和 L2 惩罚。取 0 时为岭惩罚，通常留下大量非零系数，限制了非零频率的筛选价值。CV folds 默认 Auto，最多 5 折且不超过训练集中最小类别样本数。手动整数也受最小类别数限制。有效折数至少为 4，包括外层 CV 内的调参步骤。

Lambda selection 默认 lambda.1se，在最低 CV 分类误差的一个标准误范围内选择最大的惩罚值。lambda.min 对应最低误差解。主拟合见 l1_nonzero_coefficients.csv 和 l1_feature_scores.csv。每次稳定性重复中，只要该蛋白在任一相关类别的非截距系数非零，即计入一次。l1_stability_selection.csv 按入选频率排序。

6. RF + L1 → Generate combined features

RF 与 L1 共用稳定性拆分。至少需要两个 RF 候选才能继续。按 ProteinID 对齐，某一方法缺少的分量记零。默认公式为 StabilityScore = 0.35 × RFTop20Frequency + 0.25 × RFTop50Frequency + 0.30 × L1SelectionFrequency + 0.10 × MeanDecreaseGiniScaled。各权重范围 0–1，请核对界面显示的总和。加权和用于排序，不代表概率。

V2.3.0 修复了 L1 重复加权问题。L1SelectionFrequency = 入选次数 / 重复次数。L1 权重只应用一次。例如 50 次入选 30 次，频率为 0.60，贡献为 0.18。若 F20 = 0.40、F50 = 0.80、G = 0.50，联合得分为 0.57。跨版本比较时建议用原始输入重新计算旧排名。

完整分量见 combined_stability_scores.csv，最终排名见 combined_feature_summary.csv。同分时依次按 F20、F50、L1 频率及 G 降序，再按 ProteinID 排序。样本组成、特征可用性及权重均可能改变前列名单。结合 *_ml_settings.csv 和 *_stability_resample_performance.csv 阅读排名。

7. 展示入选蛋白

先在同一会话完成特征筛选，再打开 Feature UMAP 或 Feature Heatmap。Selected feature source 默认 RF，也可选 L1、RF + L1 或已有列表的并集。并集按列表顺序去重后取 Top features（默认 50），不会重新计算联合评分。尺度默认 Use feature selection scale。来源尺度不一致时，请明确选择一致的尺度。

UMAP 的 Minimum valid fraction 默认 0.50（0–1），n_neighbors 默认 10（≥2），min_dist 默认 0.10（0–1）。点 Generate UMAP，将 feature_UMAP_selected_proteins.csv 与坐标结果配套核对。热图可分别设置行列聚类，确认显示标签后点 Generate heatmap，查看 feature_heatmap_values.csv。两种展示均至少需要两个可用蛋白。监督筛选后的分离现象仅供探索。
