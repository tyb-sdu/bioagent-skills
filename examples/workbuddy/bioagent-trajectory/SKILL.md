---
name: bioagent-trajectory
description: 用 BioAgent 在指定主机提交教学轨迹分析、表达计数矩阵质控或批量 RNA-seq 差异表达，查询结果，或查阅转录组软件安装指引。
---

# BioAgent 分析与软件指引

调用已连接的 BioAgent MCP 工具。先按请求选择入口：

- 教学轨迹用 `prepare_trajectory_analysis`，教学表达计数质控用 `prepare_expression_qc`，教学差异表达用 `prepare_bulk_differential_expression`。用户要求运行时，用 `submit_teaching_analysis` 提交计划返回的 `job_id`。提交工具不可用时提供 `review_url`。
- 用 `find_transcriptomics_tools` 查看软件用途和安装指引。只查询能力或安装方案时，调用读取工具。任务目录以 `list_workflows` 返回为准。

以后用 `get_job` 查询同一编号。正在排队或运行时报告实际状态和编号。完成后按 `summary` 报告计算主机和结果。轨迹指标用 Å，表达质控用样本数、特征数和原始计数总量，差异表达须报告比较方向、FDR 阈值及上调和下调数。以工具返回为准。

自带文件在网页选择和确认。差异表达须另提供分组 TSV，并明确比较组和参考组。输入来源不明确时先问清楚。单细胞分析和富集目前提供安装指引。
