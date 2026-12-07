# 生信能力清单

「安装指引」「自动安装」和「分析任务」在 BioAgent 里分别登记。`bioinstall coverage` 查看软件安装范围。WorkBuddy 中用 `list_workflows` 查看实际可执行的分析，用 `find_transcriptomics_tools` 查看转录组安装指引。

| 用户任务 | 当前入口 | 所需数据 |
| --- | --- | --- |
| 表达计数矩阵质控 | 教学数据可在 WorkBuddy 提交。自带数据在网页提交。 | 表达计数 TSV |
| 已有轨迹几何分析 | 教学数据可在 WorkBuddy 提交。自带数据在网页提交。 | 原子排列匹配的 PDB 与 DCD |
| 两组批量 RNA-seq 差异表达 | 教学数据可在 WorkBuddy 提交。自带数据在网页核对方向后提交。软件目录另有 DESeq2、PyDESeq2 和 limma 安装指引。 | 原始基因计数 TSV、样本分组 TSV、比较组和参考组 |
| 科研表格绘图 | 教学图可在 WorkBuddy 提交。自带 CSV、TSV 在网页选择列并绘图。 | 有表头的 CSV 或 TSV |
| GEO 公开人类矩阵导入 | 网页输入 GSE，必要时填 GPL。WorkBuddy 可演示。 | 公开的、含表达值的 GEO Series Matrix |
| 人类基因 ID 注释 | 网页上传基因表或差异表达结果。WorkBuddy 可演示。 | 含人类 ENSG `feature_id` 列的 CSV 或 TSV |
| GEO 人类转录组复现报告 | GEO 导入完成后选择样本分组，交付统计、样本 PCA、聚类热图和复跑包。WorkBuddy 可演示。 | 已导入的公开 GEO 人类样本及提交者矩阵或 NCBI 原始基因计数 |
| 单细胞表达分析 | Scanpy 和 Seurat 安装指引 | 正式工作流还需支持稀疏矩阵、细胞及样本注释 |
| 人类 GO 生物过程和 Reactome 富集 | GEO 复现报告的原始计数模式自动生成富集表、背景及显著结果图。GSEApy 有安装指引。 | 公开 GEO 人类 RNA-seq 的有效两组差异结果 |

## 待扩展的工作流

| 优先顺序 | 功能 | 输入与交付 |
| --- | --- | --- |
| 1 | 人类单细胞表达质控与概览 | 接收带样本标注的 `.h5ad`，输出各样本的细胞数、计数、检测基因数和 UMAP 概览。按样本汇总过滤结果。 |
| 2 | 配对与批次因素下的差异表达 | 校验配对、重复测量或批次字段与设计矩阵，导出对比定义和模型诊断。 |

通用能力可继续增加多面板排版、统一图例、可重跑的批量图表和含运行记录的报告模板。 [现有安装目录](COVERAGE.md) · [分析部署说明](REMOTE_ANALYSIS.md)
