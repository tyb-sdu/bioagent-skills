---
name: bioagent-trajectory
description: 用 BioAgent 在指定主机验证分子对接，演示轨迹分析、转录组质控与差异表达、GEO 导入和复现、人类基因注释，查询结果或查阅转录组安装指引。
---

# BioAgent 分析与软件指引

先核对 `list_workflows` 中的 `connector_input_modes`。空列表表示本连接无权提交该工作流。登记的工作流仍需在计算主机提交时检查依赖。按 `get_job` 的实际状态回复，完成后给出关键数值、单位及 `figure_package.url` 和报告链接。未返回图件包时只提供已有文件。区分教学数据和用户数据，避免把计算主机名当作 GPU 使用记录。

调用已连接的 BioAgent MCP 工具。先按请求选择入口：

- 人源 Hsp90 2XHT 案例用 `prepare_hsp90_case`。返回网页确认链接，再用 `get_job` 获取共晶接触、已知配体 C0Y 重对接摘要与报告下载链接。
- 用户要求验证分子对接的多结构复现能力时，调用无参数的 `prepare_docking_benchmark`。固定使用 2XHT、3MXF、1M17 和 1IEP，无需上传。默认返回 `review_url` 供用户确认。用户已要求运行且连接器支持教学提交时，调用 `submit_teaching_analysis`。用同一个编号调用 `get_job`，按 `summary.cases` 给出分母，分别报告 `top1_success` 和 `best_pose_success`，从 `case_results` 读取各结构 RMSD（Å）。有 `delivery.links` 时保留接收器返回的链接。该结果只反映已知共晶构象的复现。

- 教学轨迹用 `prepare_trajectory_analysis`，教学表达计数质控用 `prepare_expression_qc`，教学差异表达用 `prepare_bulk_differential_expression`。用户要求运行时，用 `submit_teaching_analysis` 提交计划返回的 `job_id`。提交工具不可用时提供 `review_url`。
- GEO 导入和基因注释演示分别用 `prepare_geo_import_demo`、`prepare_gene_annotation_demo`。真实 GSE 和自己的 CSV/TSV 在工作台选择对应工作流。导入后先核对样本标签、分组和原始测量单位。注释结果可按 `feature_id` 或 `input_row` 关联回原表，同一行出现多条匹配时保留各条记录。
- 用 `prepare_geo_reproduction_demo` 演示 GEO 复现报告，并用 `submit_teaching_analysis` 提交。真实 GEO 报告从工作台的导入任务继续，查看样本标题后选择比较组和参考组。复现包保留选定矩阵、图表和运行记录。报告使用哪种统计方法以任务模式为准。
- 用 `prepare_singlecell_qc_demo` 演示单细胞质控和 UMAP，然后用 `submit_teaching_analysis` 执行。真实数据在工作台提交已去标识的人类单细胞 RNA 原始计数 `.h5ad`，并核对计数位置和样本列。结果按样本汇总，并保留排除原因。
- 用 `prepare_singlecell_clustering` 演示 Leiden 聚类、标记和候选细胞类型。默认审阅连接可传入已完成的真实单细胞质控任务编号 `source_job_id`，并用返回的网页链接确认。仅在外周血样本采用 `panel="pbmc"`。其他组织按来源提供标记面板。报告中保留证据不足或不明确的群。
- 用 `prepare_singlecell_pseudobulk` 演示或准备真实伪批量分析。真实任务需要已完成的聚类编号、目标群、样本分组和比较方向。经网页确认后运行，摘要中的样本数代表生物学样本数，配对设计按完整的供体配对分析。
- 用 `prepare_spatial_qc_demo` 演示空间转录组切片质控，再用 `submit_teaching_analysis` 执行。真实数据在工作台提交带 `obsm/spatial` 的去标识人类 `.h5ad`，并核对切片列与坐标方向。结果包包含逐点位质控及逐切片图。
- 用 `prepare_spatial_expression` 演示表达图与逐切片的 Moran’s I 筛查。默认审阅连接可引用已完成的真实空间质控任务 `source_job_id`，可选传入最多六个绘图基因，并用网页链接确认。结果中的检验和 FDR 按切片计算。
- 用 `prepare_spatial_region_comparison` 汇总两个组织区域。默认审阅连接可引用已完成的真实空间质控任务，并用网页链接确认。提供切片与供体映射可做配对差异分析，同一供体的合格切片合并计数。
- 用 `prepare_proteomics_qc_demo` 演示定量蛋白组质控，再用 `submit_teaching_analysis` 执行。上传真实丰度 TSV 时，先确认输入是线性强度还是已取 log₂。按报告中的共同观测数和完整观测蛋白数解读相关性和 PCA。
- 用 `prepare_proteomics_differential` 比较两组蛋白丰度。默认审阅连接可引用已完成的真实蛋白组质控任务。提供样本分组 TSV 和比较方向，网页确认后执行。配对设计在分组表中增加 `pair_id`，报告按蛋白统计完整配对数。
- 用 `prepare_metabolomics_qc_demo` 演示混合 QC 重复性与进样顺序图。真实数据在工作台上传线性峰面积 TSV 和进样 TSV。仅将同一混合样本的重复进样标为 `pooled_qc`。
- 用 `prepare_metabolomics_differential` 比较两组代谢组峰面积。默认审阅连接可引用已完成的真实峰面积质控任务，提供分组 TSV 与比较方向，再经网页确认。下载逐特征结果、火山图和热图。
- 用 `prepare_microbiome_overview` 汇总微生物组组成、α 和 β 多样性。默认审阅连接可提交小型丰度和分组表，经网页确认后执行。样本相互独立且可交换时可选全局 PERMANOVA。
- 用 `prepare_fastq_qc` 查看单份 Phred+33 FASTQ 的读长、GC、Q20/Q30 和逐位置质量。默认审阅连接支持小型 FASTQ 文本或 gzip Base64，经网页确认后下载结果。
- 用 `prepare_fastq_cleaning` 为单端或双端 FASTQ 去接头并过滤低质量读段。填写各端 3′ 接头并在网页确认，从结果包下载清洗后的 FASTQ.gz 及前后质控对比。
- 用 `prepare_read_alignment` 引用已完成的 FASTQ 清洗任务并指定参考 FASTA 或计算主机索引编号。网页确认后，用 `get_job` 读取比对率和排序 BAM、BAI 链接。
- 用 `prepare_bam_coverage` 引用已完成的短读段比对任务。确认运行后，通过 `get_job` 查看平均深度、覆盖比例和逐参考序列统计表链接。
- 用 `prepare_germline_variants` 引用已完成的人类 DNA 比对任务，生成常染色体 SNP 和短 INDEL 的 VCF、索引及报告。
- 用 `prepare_sequencing_batch` 提交计算主机样本清单。用 `get_job` 查看逐样本状态，通过 `prepare_failed_batch_retry` 仅重试失败样本。
- 用 `prepare_rna_gene_counts` 引用已完成的 bulk RNA-seq FASTQ 清洗任务，指定对应参考和文库链方向，确认后用 `get_job` 下载单样本原始基因计数。
- 用 `prepare_rna_count_matrix` 合并已完成的单样本计数任务。通过 `prepare_bulk_differential_expression` 提交合并任务编号、样本分组和比较方向，可接续两组差异表达。
- 用 `prepare_coexpression` 从已归一化的基因表达矩阵中排序目标基因的正负相关候选。可以先运行教学示例，也可以提交小型表格文本和目标基因，经网页确认后下载结果。
- 用 `prepare_multiomics_overview` 按编号匹配转录组与蛋白组丰度表。默认审阅连接可提交两张小型基因级表，在网页确认后下载共同变化候选和联合报告。
- 用 `prepare_cnv_overview` 汇总人类 log₂ 拷贝数分段。默认审阅连接支持 SEG 表格文本和可选阈值，网页确认后下载分段分类及覆盖统计。
- 用 `prepare_gwas_overview` 读取人类 GWAS 汇总表，生成 Manhattan 图和 Q–Q 图。默认审阅连接支持表格文本和可选 P 值阈值，经网页确认后下载阈值内位点和报告。
- 用 `prepare_interval_overlap` 比较同一参考组装的两组 BED 区间。默认审阅连接可从 BED 文本准备任务，经网页确认后获取交集 BED、逐区间覆盖率和 Jaccard。
- 用 `prepare_survival_analysis` 生成 Kaplan–Meier 曲线及总体 log-rank 检验。默认审阅连接可传入随访表和分组表，在网页确认后通过 `get_job` 获取摘要和报告。
- 用 `prepare_methylation_qc_demo` 演示人类 DNA 甲基化芯片的 β 值分布、缺失和检测筛查。真实数据在工作台上传已处理的 β 值 TSV，可附同一样本和探针的检测 p 值 TSV。
- 用 `prepare_splicing_qc_demo` 演示剪接事件的 PSI 分布、支持量和样本一致性。真实数据在工作台上传一份 rMATS JC/JCEC 结果或事件 PSI TSV。同组样本对用于检查重复一致性。
- 用 `prepare_scatac_qc_demo` 演示单细胞 ATAC 的片段数、FRiP、TSS 富集与缺失指标。真实数据在工作台上传 Cell Ranger ATAC singlecell.csv 或标准逐细胞指标表。逐细胞 TSS 富集从上游计算后随标准表上传。
- 用 `prepare_vcf_overview` 汇总人类 VCF 的染色体分布、变异类型和样本基因型缺失率。默认审阅连接支持小型公开 `vcf_text`，自有或压缩文件从工作台上传。按需设置 `pass_only` 与 `min_qual`，网页确认后执行。
- 用 `prepare_chipseq_peaks` 引用 GRCh38 的 ChIP 和 Input 比对任务，经网页确认后下载 narrowPeak。
- 用 `prepare_bulk_atac_peaks` 引用已完成的 GRCh38 双端 ATAC-seq 比对任务，输出开放染色质候选峰和片段质控。
- 用 `prepare_atac_consensus` 合并多个已完成的 bulk ATAC-seq 峰任务。输出共识峰、峰 × 样本原始计数矩阵与样本统计。
- 用 `prepare_atac_differential` 引用已完成的 ATAC-seq 共识峰任务并填写分组 TSV、比较组和参考组，生成差异峰表、火山图和报告。
- 用 `prepare_peak_annotation` 注释 GRCh38（hg38）的 ATAC-seq 或 ChIP-seq 峰。可引用已完成的窄峰任务，提交小型 `bed_text`，或在工作台上传峰文件。网页确认后取得位置分类、最近 TSS 和基因名。
- 用 `prepare_pathway_enrichment` 选择 `ora` 或 `prerank`，以及 GO 分支和 Reactome。省略表格为教学计划。对于默认审阅连接，先由用户明确指定完整差异表或完整排序，再传入表格文本创建待确认的富集任务并提供网页确认链接。大表可在网页上传。
- 用户尚无 GSE 编号时，打开工作台「GEO 人类表达矩阵导入」中的主题检索，按主题、测定类型和样本数筛选候选研究。
- 用 `find_transcriptomics_tools` 查看软件用途和安装指引。只查询能力或安装方案时，调用读取工具。任务目录以 `list_workflows` 返回为准。

以后用 `get_job` 查询同一编号。正在排队或运行时报告实际状态和编号。完成后按 `summary` 报告计算主机和结果。轨迹指标用 Å，表达质控用样本数、特征数和原始计数总量，差异表达须报告比较方向、FDR 阈值及上调和下调数。以工具返回为准。

自带文件在网页选择和确认。差异表达须另提供分组 TSV，并明确比较组和参考组。两个条件各测一次的配对在分组表填写 `pair_id`。需要校正且有记录的批次填写 `batch`。输入来源不明确时先问清楚。对公开 GEO 人类 RNA-seq 的通路富集，引导用户在复现报告中选 NCBI 原始计数模式，再打开工作台报告或下载 `study.zip`。
