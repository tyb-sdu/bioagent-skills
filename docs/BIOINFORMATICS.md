# 生信能力清单

「安装指引」「自动安装」和「分析任务」在 BioAgent 里分别登记。`bioinstall coverage` 查看软件安装范围。WorkBuddy 中用 `list_workflows` 查看实际可执行的分析，用 `find_transcriptomics_tools` 查看转录组安装指引。

| 用户任务 | 当前入口 | 所需数据 |
| --- | --- | --- |
| 表达计数矩阵质控 | 教学数据可在 WorkBuddy 提交。自带数据在网页提交。 | 表达计数 TSV |
| 已有轨迹几何分析 | 教学数据可在 WorkBuddy 提交。自带数据在网页提交。 | 原子排列匹配的 PDB 与 DCD |
| 两组批量 RNA-seq 差异表达 | 教学数据可在 WorkBuddy 提交。自带数据在网页核对方向后提交。软件目录另有 DESeq2、PyDESeq2 和 limma 安装指引。 | 原始基因计数 TSV、样本分组 TSV、比较组和参考组 |
| 单细胞表达分析 | Scanpy 和 Seurat 安装指引 | 正式工作流还需支持稀疏矩阵、细胞及样本注释 |
| 通路或基因集富集 | GSEApy 安装指引 | 正式工作流还需确认物种、基因 ID、基因集版本及参考背景 |

后续方向包括单细胞表达矩阵的样本与细胞质控，以及使用本地基因集的富集报告。每条工作流单独记录输入格式、版本、参数、输出文件和验收样例。 [现有安装目录](COVERAGE.md) · [分析部署说明](REMOTE_ANALYSIS.md)
