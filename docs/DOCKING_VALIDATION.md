# BioAgent 0.75.0 公开共晶重对接验证

[网页与 MCP 使用方法](REMOTE_ANALYSIS.md#公开蛋白-小分子多结构重对接基准) · [方法和判据](METHODS.md#公开蛋白-小分子多结构重对接基准) · [原始结构与配体](../scripts/docking_data/NOTICE.md)

四个共晶中，有三个的第一名构象复现了实验位置。把范围放宽到全部 31 个返回构象，仍有一个结构未命中。每个结构只计一次。命中要求**同一构象**在蛋白坐标系下的配体重原子 RMSD ≤ 2.0 Å，且通过 PoseBusters 的其余检查。

| 共晶 / 配体 | 蛋白 | 第一名 RMSD (Å) | 最低 RMSD (Å) | 最接近共晶的名次 | 通过其余检查的构象数 | 第一名命中 |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| 2XHT / C0Y | 人 Hsp90α | 0.426 | 0.426 | 1 | 9 / 9 | 是 |
| 3MXF / JQ1 | 人 BRD4 | 5.010 | 5.010 | 1 | 9 / 9 | 否 |
| 1M17 / AQ4 | 人 EGFR | 1.733 | 1.393 | 2 | 9 / 9 | 是 |
| 1IEP / STI | 小鼠 c-Abl | 0.775 | 0.775 | 1 | 4 / 4 | 是 |

![四个结构的逐构象重原子 RMSD，蓝色菱形为第一名，绿色阴影为 2 Å 以内](docking-validation/preview.png)

**3MXF 的 9 个候选都在阈值外。** 这组候选即使重新排序也无法命中。通过分子几何和碰撞等检查，仍可能放错位置。1M17 的第二名离实验位置更近，第一名也已满足两项判据。只有知道实验答案后，才能选出 RMSD 最低的构象。

## 如何复核

- 打开[逐结构原始数值](docking-validation/benchmark.csv)和[矢量图](docking-validation/plot.pdf)。在下方 GitHub Actions 的 `docking-benchmark-results` 中下载 `docking-benchmark.zip`，按 `cases/<结构编号>_<配体编号>/` 查看共晶配体、返回构象、分数和逐项检查。
- [对照检查](../tests/check_docking_controls.py)覆盖原子顺序变化、整体平移 5 Å 和输入文件被改动的情况。[端到端验证](../tests/check_docking_benchmark.py)直接从下载的 SDF 枚举原子对应，独立重算 RMSD，核对逐构象判定，并逐字节比较网页和 WorkBuddy 文件接收器保存的结果。

## 两次运行的结果

[首轮](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52114802985)和[复测](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52115437110)分别在 GitHub Actions 的独立容器中执行。两轮逐结构候选数、第一名与最低 RMSD、最近构象名次和命中判定一致。上表与图取自[复测版本 5d8021d](https://github.com/tyb-sdu/bioagent-skills/tree/5d8021d81f791c72dee8b3cbb90dd25796296dbc)。

复测中，31 个构象的独立重算结果与报告值最大绝对差小于 0.000001 Å。浏览器在断网状态下成功打开报告，网页和 WorkBuddy 文件接收器保存的六个文件逐字节一致。重建容器后仍能查询原任务。[自动验证记录](docking-validation/validation.json)覆盖 MCP 标准输入输出连接和接收器，WorkBuddy 桌面客户端与用户的服务器未参与本次测试。

两次运行固定使用相同的参考结构、共晶口袋位置和随机种子。结果一致说明这些设置下可以复现。两轮共用同一组四个样本，无法评估不同随机种子下的稳定性，也不能估计未知口袋、新配体筛选或实验结合活性的预测准确率。
