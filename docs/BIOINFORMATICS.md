# 生信能力清单

「安装指引」「自动安装」和「分析任务」在 BioAgent 里分别登记。`bioinstall coverage` 查看软件安装范围。WorkBuddy 中用 `list_workflows` 查看实际可执行的分析，用 `find_transcriptomics_tools` 查看转录组安装指引。

| 用户任务 | 当前入口 | 所需数据 |
| --- | --- | --- |
| 表达计数矩阵质控 | 教学数据可在 WorkBuddy 提交。自带数据在网页提交。 | 表达计数 TSV |
| 已有轨迹几何分析 | 教学数据可在 WorkBuddy 提交。自带数据在网页提交。 | 原子排列匹配的 PDB 与 DCD |
| 两组批量 RNA-seq 差异表达 | 网页支持独立、配对、批次和可估计的配对加批次模型。WorkBuddy 可提交独立设计教学样例。 | 原始基因计数 TSV、样本分组 TSV、比较方向。按设计填写 `pair_id` 和 `batch` |
| 科研表格绘图 | 教学图可在 WorkBuddy 提交。自带 CSV、TSV 在网页选择列并绘图。 | 有表头的 CSV 或 TSV |
| GEO 公开人类矩阵导入 | 网页输入 GSE，必要时填 GPL。WorkBuddy 可演示。 | 公开的、含表达值的 GEO Series Matrix |
| 人类基因 ID 注释 | 网页上传基因表或差异表达结果。WorkBuddy 可演示。 | 含人类 ENSG `feature_id` 列的 CSV 或 TSV |
| GEO 人类转录组复现报告 | GEO 导入完成后选择样本分组，交付统计、样本 PCA、聚类热图和复跑包。WorkBuddy 可演示。 | 已导入的公开 GEO 人类样本及提交者矩阵或 NCBI 原始基因计数 |
| 人类单细胞表达质控与 UMAP | 网页上传矩阵，输出逐细胞和逐样本质控、过滤汇总及 UMAP。WorkBuddy 可演示。 | 去标识的人类单细胞 RNA 原始计数 `.h5ad` 及样本标签 |
| 人类单细胞 RNA 聚类、标记基因与细胞注释 | 网页输出 Leiden 群、标记与候选注释。默认 MCP 可引用已完成的人类单细胞质控任务，经网页确认后运行。 | 去标识的人类单细胞 RNA 原始计数 `.h5ad`，可选 PBMC 或自定义标记面板 |
| 人类单细胞 RNA 伪批量差异表达 | 网页按生物学样本汇总同一细胞类型并比较两组。默认 MCP 可引用已完成的聚类任务，经网页确认后运行。 | 原始计数 H5AD 与样本分组 TSV，可提供 `pair_id` 和 `batch` |
| 人类空间转录组质控 | 网页按切片生成点位指标图、筛选状态图和质控表。WorkBuddy 可演示。 | 去标识的人类组织内空间 RNA 原始计数 `.h5ad`、切片标签及空间坐标 |
| 空间基因表达与空间变异基因 | 网页按切片绘制表达图并做 Moran’s I 筛查。默认 MCP 可引用已完成的空间质控任务。 | 去标识的原始计数 H5AD、切片标签、空间坐标和可选绘图基因 |
| 空间转录组组织区域比较 | 网页按切片汇总两个区域的表达，可做供体配对差异分析。默认 MCP 可引用已完成的空间质控任务。 | 带区域标注的空间 H5AD，差异分析另需切片与供体映射 TSV |
| 人类定量蛋白组质控 | 网页生成样本缺失率、强度分布、两两相关性、PCA 和逐蛋白缺失表。WorkBuddy 可演示。 | 蛋白组丰度 TSV、明确的强度尺度和可选的样本分组 TSV |
| 定量蛋白组差异丰度 | 网页执行独立组或配对分析，交付逐蛋白统计和火山图。默认 MCP 可引用已完成的蛋白组质控任务。 | 蛋白丰度 TSV、强度尺度及两组分组 TSV，可加 `pair_id` |
| 非靶向代谢组峰面积质控 | 网页按批次生成混合 QC 检出率、RSD 和进样顺序信号图。WorkBuddy 可演示。 | 线性峰面积 TSV、包含批次及顺序的进样 TSV |
| 人类 DNA 甲基化芯片质控 | 网页生成逐样本 β 值分布和逐样本、逐探针的缺失及检测统计。WorkBuddy 可演示。 | 已处理的 β 值 TSV、可选检测 p 值 TSV |
| bulk RNA-seq 剪接事件质控 | 网页查看 PSI 分布、事件可用性、rMATS 支持量和样本对一致性。WorkBuddy 可演示。 | 单个 rMATS JC/JCEC 结果，或事件 PSI TSV 与可选分组表 |
| 人类单细胞 ATAC-seq 质控 | 网页生成片段数、FRiP 和可用的 TSS 富集报告，并按用户选定的阈值标记细胞。WorkBuddy 可演示。 | Cell Ranger ATAC singlecell.csv，或标准逐细胞质控 CSV/TSV |
| 人类 GO（BP、MF、CC）和 Reactome 富集、预排序 GSEA | 独立网页工作流支持上传分析。默认 MCP 连接可以从表格文本创建待确认计划。GEO 原始计数复现继续输出原有 ORA 报告。 | 人类全量差异表达表，或基因排名 CSV、TSV、RNK |
| 人类 VCF 变异概览 | 网页统计染色体、变异类型和样本基因型缺失率，输出按 PASS 或 QUAL 筛选的变异表。MCP 可演示或准备小型公开 VCF 的分析。 | 人类 `.vcf` 或 `.vcf.gz` |
| 人类 ATAC-seq 和 ChIP-seq 峰注释 | 网页输出启动子、基因体及基因间分类、最近 TSS 和基因名。MCP 可准备教学或小型 BED 任务。 | GRCh38 BED、narrowPeak、broadPeak 或相应 gzip 文件 |

通用能力可继续增加多面板排版、统一图例、可重跑的批量图表和含运行记录的报告模板。 [现有安装目录](COVERAGE.md) · [分析部署说明](REMOTE_ANALYSIS.md)
