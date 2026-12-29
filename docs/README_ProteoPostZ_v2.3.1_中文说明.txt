ProteoPostZ V2.3.1  |  中文使用说明

1. 根据研究问题选择分析入口

ProteoPostZ 是一款用于蛋白质组学数据下游分析的 Windows 原生桌面软件，支持在本地分析 DIA、DDA 蛋白水平结果及用户自定义定量矩阵。从 Input 开始。鉴定与计数汇总进入 Qualitative plots，质量控制（QC）、组间比较、特征筛选及拟时序进入 Quantitative plots，指定蛋白查询进入 Protein Explorer，已知时间或阶段顺序的分析进入 Time-course。

时序研究可先检查导入和缺失情况，应用研究设计信息，查看统计结果，再根据问题选择模式或聚类进行探索。富集分析按需进行。请将原始矩阵、样本信息和分析记录一并保存。

2. 安装与启动

从 V2.3.1 发布页下载 ProteoPostZ_v2.3.1_windows_x64_release.zip。建议使用另附的 SHA256SUMS.txt 核对校验值。完整解压后，以管理员权限运行 ProteoPostZ_v2.3.1_windows_x64_setup.exe 安装桌面程序。日常使用按普通用户身份启动。详细的安装、升级及卸载操作请参阅软件安装目录或项目源码中的 docs/INSTALL_UNINSTALL.md。

使用原生 Windows x64，需全机安装 Microsoft WebView2 Evergreen Runtime x64，版本至少为 142.0.3595.80。离线部署时如有需要，提前准备 Evergreen Standalone Installer x64。软件包含 R、所需 R 包和 .NET 运行时。首次启动需检查依赖，可能较慢。下载额外在线资源时需联网。

3. 导入数据

在 Input 用 Browse 选择文件，指定 Input category 并核实 Software format。自动识别不明确时手动指定。软件报告默认按 Accessions 标识定量行。蛋白名或基因名便于阅读，但可能缺失或不唯一。下游比较请保留 AnalysisID 映射。

DIA-NN 使用蛋白组 pg_matrix 表，样本定量列也提供计数依据。Spectronaut 需同时提供定量用 PG.Quantity 和鉴定用 PG.IBAQ，两套列的样本名须一一对应。注意清理运行标记后是否重名。这两类 DIA 输入保留观测到的数值零。

FragPipe/MSFragger 使用 combined_protein.tsv，按样本 MaxLFQ Intensity 定量，以 Spectral Count > 0 判断鉴定。MaxQuant 使用 proteinGroups.txt 的样本 LFQ intensity，过滤反向、污染物及仅靠位点鉴定的条目，以同名样本 MS/MS count > 0 作为鉴定判据（V2.3.1 新增），忽略汇总计数。样本证据无法配对时可确认仅定量，此时不可运行依赖鉴定的图。上述格式的定量零作为缺失。

PEAKS 使用单个蛋白表。DB 按 Area <sample> 定量，按样本 Coverage(%) > 0 判断鉴定。LFQ 使用 <sample> Area，排除组汇总、比值及 profile 列，无独立的样本鉴定计数。两种格式均符合时优先 DB。每个蛋白组选取首条 Top == TRUE 的记录。Area 为零视为缺失。

Standard matrix 使用 CSV 或 TSV，首列为唯一行标识，之后每列对应一个样本的数值。明确选择零是有效值还是缺失值。空白、NA、NaN 均视为缺失。样本列不能全为缺失。若每行首列均为可用的 UniProt accession，可在加载前勾选 First column contains UniProt accessions，此声明仅用于时序富集。否则保持关闭，后续提供映射表。

选择新的空白 Output directory，点击 Load data。核对识别格式、样本与蛋白数量，并抽查已知数值。在 Sample groups 中输入 A、B 这样的后缀，得到 GroupA、GroupB。显示名须唯一。仅在确有对应个体时填写 Subject。分组、Subject 和 Time-course 样本信息各有用途。

4. 检查覆盖率与定量质量

Qualitative plots 提供蛋白计数、Venn、UpSet 和理化性质分布。先确认显示鉴定数还是定量数。理化性质图需结合注释覆盖率和单位解读。MW 和 Length 的平方根选项改变坐标轴显示。稀疏组可能只有观测点而无密度曲线。

理化性质分析 · V2.3.1 主要改动

跨膜区域统计现已区分有效零值、缺失注释和解析失败。原有的 Other/Unknown 拆分为 Other 和 Unknown，前四类定位的判断顺序不变。新增 Windows 双击工具，可为其他物种生成 UniProt 注释表。

选择注释来源

• Human 和 Mouse 可直接使用内置已审阅表，C. elegans 可使用内置全部条目表。
• 其他物种或需要更改收录范围时，使用下方 UniProt 生成工具。
• 私有数据库用户可直接跳到“自定义注释表准备”。

生成 UniProt 注释表

生成注释表无须安装或启动 ProteoPostZ。生成工具需要联网，并通过 R 运行。请将 UniProt_Annotation_Tool 文件夹中的 Generate_UniProt_Annotations.cmd 和 fetch_uniprot_annotations_v2.3.1.R 保留在同一可写目录中。双击 CMD 即可调用同目录的 R 脚本。

• 已安装 ProteoPostZ 时，CMD 优先使用软件自带的 Portable R，无须另装 R 或依赖包。若未找到安装位置，可将含 portable 子目录的安装文件夹拖到 CMD 图标上。
• 未安装 ProteoPostZ 时，请先按下方“独立 R 环境”准备 R 和依赖包。准备好后同样可以双击 CMD，无须手动输入命令。

1. 打开解压后的 UniProt_Annotation_Tool 文件夹，双击 Generate_UniProt_Annotations.cmd。
2. 在 UniProt Taxonomy（https://www.uniprot.org/taxonomy）按物种学名检索，核对名称及分类层级，输入对应的数字 Taxonomy ID。查询包含该分类的下级分类。范围过大可能占用较多内存。
3. 按 Enter 或输入 1 仅获取已审阅条目（reviewed），输入 2 获取全部条目（all，含未审阅条目）。
4. 按 Enter 或输入 Y 保留 Sequence、SubcellularLocation 和 Transmembrane。输入 N 仅省略这三列，计算、分类及版本记录不变。
5. 完成后核对窗口中的条目数、Release 和保存路径。CSV 默认保存在脚本目录，如 uniprot_reviewed_taxid559292_annotations.csv。重名时自动追加 _1、_2 等序号。每页最多尝试四次，分页版本冲突时停止，请稍后重试。

独立 R 环境（使用 ProteoPostZ 自带的 R 时可跳过）

使用 R 4.1 或更高版本，并确保在 Windows 命令提示符中可以运行 Rscript --version。若找不到该命令，请将 Rscript.exe 所在目录加入 PATH，重新打开命令提示符。所需的 R 包为 data.table、httr 和 Peptides。若尚未安装，可在 R 控制台运行以下命令。

install.packages(c("data.table", "httr", "Peptides"))

可选命令行方式

也可以在脚本目录中打开命令提示符，直接运行 R 脚本。最后两个参数分别控制筛选模式和是否输出原始字段，默认值为 reviewed 和 yes。含空格的路径请加双引号。

Rscript fetch_uniprot_annotations_v2.3.1.R --help
Rscript fetch_uniprot_annotations_v2.3.1.R 559292 yeast_reviewed.csv reviewed yes
Rscript fetch_uniprot_annotations_v2.3.1.R 559292 yeast_all.csv all no

自定义注释表准备（Custom annotation table preparation）

使用注释表时，在 ProteoPostZ 的 Qualitative plots 中选择 Custom annotation path below，填写工具生成的 CSV 或自行准备的 UTF-8 CSV/TSV 文件的本地路径。若在另一台电脑上生成，请先将文件复制到分析用电脑。私有数据库只需准备以下七列，无须下载 UniProt 数据或运行脚本。列名区分大小写，顺序不限。可直接复制 annotation_template.csv 或 annotation_template.tsv，示例数值为模拟数据。

Accession           文本，唯一且非空。与实验数据导入后的蛋白 accession 完全一致，注意大小写、异构体后缀和前导零。Standard matrix 直接匹配第一列 ID。
GRAVY               数值，氨基酸残基平均疏水性。
TM_helices          非负整数，已注释跨膜区域数量。
Subcellular_class   文本，每个蛋白一个定位类别，可自定义分类。
MW                  正数，分子量（Da）。
pI                  数值，预测等电点（0–14）。
Length              正整数，序列长度（氨基酸残基数）。

使用小数点，不加千分位分隔符。缺失值留空或写 NA。各分布图分别使用本指标的有效值。在 annotation_mapping_coverage.csv 检查各组去重 ID 匹配率。覆盖率低时核对物种和标识符。所有组均无匹配时分析停止。未匹配 ID 保留在长表中，不进入两种比例的分母。

结果解读及局限性

生成表中的 TM_helices 统计 UniProt 已注释的跨膜区域，不能用来独立预测螺旋或证明实验验证的膜拓扑。有效条目无已注释区域时计 0，缺失及解析失败不进入分母。跨膜图按 0、1、2、≥3 分组，无有效计数的组不估计比例。定位比例以组内全部匹配蛋白为分母，包含 Unknown。空类别归入 Unknown，使用旧版分类的自定义注释表保留原有的 Other/Unknown 标签，不自动拆分。生成器按下列顺序取首个匹配类别。
Mitochondria（线粒体）、Nucleus（细胞核或核仁）、Cytoplasm（细胞质或胞质溶胶）、Membrane（膜定位文本或跨膜计数为正）、Other（其余有效定位文本）、Unknown（缺少有效信息）。

可选列包括原始 Sequence、SubcellularLocation 和 Transmembrane。计算时清洗序列，仅保留 20 种标准氨基酸，据此计算长度、Kyte–Doolittle GRAVY、平均分子量和基于 EMBOSS pK 的 pI。若含 TMStatus，仅 valid 的有效数值参与统计，排除 missing 和 parse_failed。旧表 AnnotationStatus=not_found_in_uniprot 按未匹配处理。OrganismID、ReviewedOnly 和 Query 记录查询条件。UniProtRelease 和 UniProtReleaseDate 来自响应头，无法获得时记为 Unknown，内置历史快照的版本亦为 Unknown。BuildDate 为本地建表日期，不能据此推断发布版本。


Quantitative plots → Page 1。检验生物学假设前，先比较缺失情况及丰度分布。Quantitative QC 箱线图可用全部定量蛋白，或使用所选样本共同定量的蛋白。不同运行之间比较前先核对样本和分组筛选。Rank-abundance 图可辅助观察动态范围变化。Spectronaut 的 Rank-abundance 图及其数据可选 PG.Quantity（默认）或 PG.IBAQ（V2.3.1 新增），其他定量仍用 PG.Quantity。

相关性默认 Pearson 和 Pairwise complete (no imputation)，每对样本至少 3 个共同观测。不同样本对使用的蛋白集合可能不同，请核对共同数。Spearman 比较秩次。Complete across selected samples 固定所有样本共同的蛋白集合。复现旧分析可选 Legacy: 30% + median imputation，并保持原样本范围和尺度。无法计算的相关性保留为缺失。缺少有效聚类距离时可选 Original 或 By group。

CV ridgeline 要求线性丰度。CV (%) = 100 × 样本标准差 / 均值，至少两个有限值且均值为正。默认 Common 要求全部所选样本都有观测。Complete within each group 分别要求各组内全齐。Available 按组筛选，默认同时满足至少 3 个和至少 75%，比例向上取整，例如 5 个样本需 4 个有效值。也可选择只按数量或只按比例筛选。

All eligible values 在统计和 CSV 中保留超过坐标上限的 CV，默认 60% 只控制视窗。Legacy: exclude values above axis max 会同时截断统计范围。复现以前的组内分析时，还需匹配原覆盖规则、范围、零值约定和分组。纳入蛋白集合改变会影响中位数。

5. 样本探索及组间比较

Page 2 提供 PCA、UMAP 和 t-SNE。按各模块输入选择 Abundance transformation。适用时，log2(x+1) 用于非负值，log2(x) 要求观测值为正，Already log2 避免再次转换。先确定筛选规则，再观察分组分离。UMAP 默认 10 个邻居和 min_dist 0.1。t-SNE 默认自动选择 perplexity，迭代 1,000 次。检查样本标签及批次分布，降维图本身不检验组间效应。

Page 3。Volcano 保留两组 limma 或 Welch 流程。核对尺度及效应定义，区分所选尺度上的均值差与原始均值比的 log2 值。Expression heatmap 展示丰度，行列可独立聚类。下文 Effect heatmap 展示拟合对比的效应值。

Page 3。Differential Analysis 2.0 联合拟合所选组。依次选择引擎、分组、参照、尺度和对比方向。Minimum observed fraction 默认 0。可选 Subject 固定效应要求标识完整、设计可估计。请检查混杂及残差自由度。此设置与 Protein Explorer 的配对 t 检验及 Time-course 的重复测量限制分别适用。

默认引擎 limma 对原始线性数据默认使用 log2(x+1)，正值数据另可选 log2(x)。已取 log2 的数据保留原尺度。选 proDA 时不要输入已常规填补的数据。原始值须为正，使用 log2(x)。proDA 流程拒绝模型尺度上的观测零，包括原始值 1、对数值 0 或可选中位数归一化产生的零。归一化默认关闭。请勿为绕过检查而加常数或将真实观测改为缺失。

Effect = 比较组 − 参照组。Reference vs others 将其余各组与参照组比较。Selected pairwise 按指定方向比较。All pairwise 每对仅一次，按所选组顺序后者减前者。加权对比如 Combo − (A + B)/2，权重填 +1、−0.5、−0.5。正权重之和为 +1，负权重之和为 −1。运行前核对标签。

至少三组时可做总体组间检验。总体检验单独做 Benjamini–Hochberg（BH）校正，每个有向对比也分别在可检验蛋白内校正。对比结果不以总体显著为前提。默认 Up 或 Down 需 q < 0.05、|Effect| ≥ 1 且方向相符。NotSig 表示有效检验未同时满足条件，NotTestable 表示未获得有效检验。

Multi-contrast summary 直接使用已保存结果。查看各方向数量及 AnalysisID × ContrastID 效应热图。可选择显著并集、明确指定的编号或全部合格蛋白。显著并集包含在任一所选对比中达标的蛋白，没有统一的全局 FDR。展示上限可能限制行数。缺失效应保留 NA。聚类只改变展示顺序。

6. 已知时间或阶段顺序

Time-course → Study Design。先用 Download metadata template 获取模板。SampleID 必须与加载矩阵对应。数值型 Time 使用统一 TimeUnit，Stage 须逐一对应整数 StageOrder。填写 Condition，多条件时指定参照，基线不是首点时明确填写。核查 Batch 和生物学单位。同一观测的技术重复需要明确的 ObservationID 及合并确认。点击 Apply metadata 并检查 Validation Issues。

Independent（独立样本）要求各生物学单位（如患者或实验动物）相互独立，每个单位在整个研究中只贡献一个样本。Repeated measures（重复测量）指在多个时间点对同一个体采样，各次采样须使用同一 Subject 编号。V2.3.1 仍然仅对独立样本提供时序推断，重复测量仅支持设计预检及结果导出。请勿将多次访视视为独立样本。在部分模拟中，受测纵向模型未能可靠控制错误发现率（FDR），尤其是在个体响应存在差异、时间序列存在自相关或方差不齐时。后续版本可能评估线性混合效应模型。声明输入尺度及上游转换。Save CSV 保存样本信息草稿，编辑后还须重新应用。

Statistics。点击 Run Analysis。先查看每个条件的总体检验，再用基线或相邻对比定位变化。研究处理效应时查看交互作用，比较两组在同一时点相对基线的变化。结合逐点置信区间、覆盖率及诊断图解读。

Patterns 与 Clustering。用 Run Patterns 识别早期、晚期、内部阶跃、单调、峰形、谷形及复杂曲线。另行检查 SelectionPass。聚类时选择条件及蛋白总体，可用 K-means、层次聚类或模糊 C 均值。按行标准化突出曲线形状。模糊隶属度反映相对亲近程度，不是 P 值。

Enrichment。依次选择匹配的资源、蛋白映射、查询集合和背景。在 Run Enrichment 前先点 Preview mapping & background。物种匹配与蛋白映射须分别检查。核对映射后的查询和背景数量，再解读命中数、富集倍数和条目 FDR。记录数据库版本及是否采用同源推断。

Export current tab 每次保存一个页面。详细复用选 Full results，概览选 Summary results，保存当前视图选 Current selection，指定表格选 Custom export。保留 manifest.json。详细指南含单条件、多条件和有序阶段示例。

7. 特征筛选、拟时序与蛋白查询

Quantitative plots → Page 4。选择 RF、L1 或 RF + L1。检查实际拆分、训练样本数、随机种子和稳定性参数。V2.3.0 联合评分只应用一次 L1 权重。Feature UMAP 和 Feature Heatmap 复用当前会话的筛选结果。基于已筛选蛋白的分离图不能充当独立验证。

Quantitative plots → Page 5。Slingshot 结合分组信息使用 PCA 或 UMAP。按生物学依据指定起始组，必要时指定终止组。拟时序反映推断顺序。若实际时间或阶段顺序已知，使用 Time-course。

Protein Explorer。每行填一个精确编号，点击 Resolve queries。多重匹配时明确选择候选，核对面板后点 Generate panel。可选 Welch 或基于 Subject 的配对检验。显示连线不会选择检验方法。BH 校正范围为当前面板内同一比较的有效检验。

8. 保存可复现记录

用 Exported files 核对当前输出目录。保留 PDF、对应 CSV、参数及生成的 analysis_manifest.json、analysis_summary.html 和模块专用清单。复用目录时可能只覆盖部分文件并混入旧结果。中断后请换新空目录重跑。分享前检查个人输出中的样本名、路径和研究标识。

发行材料中的双语详解

README_Time-course_parameters_v2.3.1_Bilingual.txt

README_Protein_Explorer_parameters_v2.3.1_Bilingual.txt

README_ML_parameters_v2.3.1_Bilingual.txt

作者及维护者为 Wenjia Zhang。This product includes software developed by the Delft University of Technology.
