---
name: bioagent-trajectory
description: 使用 BioAgent 连接器在指定计算主机运行内置教学轨迹的 RMSD 与几何回转半径分析，并在聊天中查询任务和报告。适用于已有轨迹分析的教学试跑或查看 BioAgent 任务。
---

# BioAgent 轨迹分析

调用已连接的 BioAgent MCP 工具。用户说「运行教学轨迹分析」时，先用 `prepare_trajectory_analysis` 生成内置示例计划，再用 `submit_teaching_analysis` 提交返回的 `job_id`。仅查询、查看计划或询问功能时，调用相应的读取或计划工具。提交工具不在列表里时，给出计划中的 `review_url` 供用户在网页上确认。

用 `get_job` 按任务编号查询。提交后若仍在排队或运行，告知任务编号和实际状态。完成后用 `summary` 里的计算主机、帧数、原子数和带 Å 单位的数值报告结果，有可访问的结果链接再提供下载入口。以工具返回的状态和数值为准。

自带 PDB 与 DCD 的请求走 BioAgent 网页的数据选择流程。用户未指定教学样例，也没有提供可用输入时，先问清轨迹来源。分子对接、新建模拟和任意命令不属于这个工作流。
