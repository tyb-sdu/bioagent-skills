---
name: bioagent-scientific-plot
description: 用 BioAgent 科研绘图工作流把 CSV 或 TSV 的观测值、分组或时间序列绘制为散点图、折线图、箱线图或直方图，并导出 SVG、PDF 和 PNG。适用于论文草图、幻灯片及已有分析结果的复绘。
license: MIT
compatibility: 需要连接 BioAgent MCP 或访问 BioAgent 网页工作台。绘图由配置好的计算主机运行。
---

# 科研表格绘图

根据用户要看什么选图。两列数值的关联用散点图，按时间或其他连续坐标观察变化用折线图，比较各组分布用叠加观测的箱线图，查看一列数值的频数用直方图。明确坐标含义和单位。不能从表头确认单位时沿用列名。论文草图用 `paper`，演示用 `slides`。

- **教学示例**用 `prepare_table_plot` 建立计划。`chart` 取 `scatter`、`line`、`box` 或 `histogram`。用户请求运行时调用 `submit_teaching_analysis`，然后通过 `get_job` 查同一任务。提交工具不可用时提供 `review_url`。
- **自带表格**在授权网页工作台选择「科研表格绘图」，上传 UTF-8 CSV 或 TSV，核对图形、版式和列名，预览后提交。直方图只用 X 数值列；箱线图用 X 类别列和 Y 数值列。散点、折线可选分组。折线要求组内 X 值唯一并保留完整观测。其他图可显式跳过空白或 `NA`，预览中核对跳过行数。

完成后提供 PNG 预览、SVG 或 PDF 矢量图及 `run.json`。保留原始观测单位。用运行记录核对表格校验值、分组和绘图设置。图形只呈现观测数据，用户另有统计问题时需要匹配研究设计的分析方法。
