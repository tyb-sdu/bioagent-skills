# BioAgent 0.76.0 公开共晶重对接验证

[网页与 MCP 使用方法](REMOTE_ANALYSIS.md#公开蛋白-小分子多结构重对接基准) · [方法和判据](METHODS.md#公开蛋白-小分子多结构重对接基准) · [原始结构与配体](../scripts/docking_data/NOTICE.md)

## 独立人源盲测

[预注册协议](../tests/holdout/PROTOCOL.md)从 PoseBusters 论文作者公布的 308 个结构标识符中，仅用人源、UniProt 和结构兼容性元数据冻结 16 个新案例。预测作业只接收受体、CCD 理想配体和共晶配体重原子质心，答案文件在全部预测完成后才交给评分作业。选择记录和校验文件保存在 [GitHub Actions 查询工件](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52235512608/artifacts/18026566051) 中。

在 [GitHub Actions 盲测运行](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52235512608) 中，16 个案例全部完成预测。排名第一的构象有 13 个同时满足重原子 RMSD ≤ 2.0 Å 和全部非 RMSD PoseBusters redock 检查，命中率为 81.25%，Wilson 95% 区间为 56.99%–93.41%。允许查看答案后在返回构象中挑选最近构象时，15 个案例有至少一个命中。这个后者只作诊断，不能替代排名第一的主要终点。

| 结构 / 配体 | 目标 | 第一名 RMSD (Å) | 最佳构象名次 | 第一名命中 |
| --- | --- | ---: | ---: | --- |
| 5SIS / JSM | PDE10A | 8.614 | 3 | 否 |
| 7XFA / D9J | Galectin-3 | 6.462 | 4 | 否 |
| 7USH / 82V | BRD2 | 7.475 | 6 | 否 |

其余 13 个案例排名第一即命中。7XFA 和 7USH 在返回构象中分别于第 4 和第 6 名恢复，5SIS 的 9 个构象均未达到阈值。完整英文 HTML、CSV、逐构象结果和 JSON 摘要可从 [盲测结果工件](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52235512608/artifacts/18026631529) 下载。

这组结果只衡量已知口袋中的姿势复现，不能外推到亲和力、活性、盲口袋发现或未见靶点。16 个案例来自预先固定的兼容子集，失败和不可评分案例按主要终点计入分母。该结果用于发现短板和建立回归控制，不能作为经过该数据集调参后的无偏性能估计。

**3MXF 的第一名重原子 RMSD 从 5.010 Å 降到 0.574 Å。** 另外三个结构的第一名和最小 RMSD 与 0.75.0 逐项一致。四例均在 Vina 排名第一时同时达到重原子 RMSD ≤ 2.0 Å 和 PoseBusters 其余检查全部通过的要求。判定使用未取整数值。[四结构验收](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52124552496) · [逐项比较 CSV](docking-validation/jq1/comparison.csv)

| 共晶 / 配体 | 蛋白 | 原第一名 (Å) | 新第一名 (Å) | 新最低值 (Å) | 最接近共晶的名次 |
| --- | --- | ---: | ---: | ---: | ---: |
| 2XHT / C0Y | 人 Hsp90α | 0.426 | 0.426 | 0.426 | 1 |
| 3MXF / JQ1 | 人 BRD4 | 5.010 | 0.574 | 0.574 | 1 |
| 1M17 / AQ4 | 人 EGFR | 1.733 | 1.733 | 1.393 | 2 |
| 1IEP / STI | 小鼠 c-Abl | 0.775 | 0.775 | 0.775 | 1 |

![左图为原预测，右图为修正后的预测。两图的灰色空心点均为实验重原子位置。](docking-validation/jq1/jq1-preview.png)

两图均显示 JQ1 排名第一的预测构象，使用同一蛋白坐标系、视角和比例尺。灰色空心圆为 [3MXF 共晶](https://www.rcsb.org/structure/3MXF)的重原子，橙色和蓝色实心点分别为旧版和新版预测。图为二维投影，RMSD 使用三维坐标计算，未对预测配体重新叠合。[PDF](docking-validation/jq1/jq1.pdf) · [SVG](docking-validation/jq1/jq1.svg) · [两轮全部 18 个姿势](docking-validation/jq1/jq1-source.csv) · [原始预测 SDF](docking-validation/jq1/ccd.sdf) · [新版预测 SDF](docking-validation/jq1/relaxed.sdf) · [远端绘图及审核](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52125491987)

## 3MXF 起始构象对照

我们固定受体、口袋中心、Vina 搜索参数及排序规则，分别改变起始构象和形式电荷。表中报告第一名 RMSD，单位为 Å。[四组配对对照](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52124699837)

| JQ1 处理 | 保留 CCD 理想坐标 | 显式氢、ETKDGv3 和 MMFF94s |
| --- | ---: | ---: |
| [CCD 记录的 +1 形式](https://www.rcsb.org/ligand/JQ1) | 5.010 | **0.574** |
| [中性形式，仅作对照](https://pubchem.ncbi.nlm.nih.gov/compound/46907787) | 5.012 | 0.445 |

在这四组实验中，单独改为中性仍未命中。两种形式在重新生成起点后都能命中。正式流程保留 CCD 记录的电荷和立体化学，清空配体坐标，用显式氢生成并优化 32 个构象，按配体自身能量选取已收敛的最低能构象。共晶位置用于确定搜索框和事后评分，未用于选择起点或改排 Vina 的结果。电荷对照无法确定实际结合时的质子化状态。

在[优化前移除显式氢的试验](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52118816470)中，最近构象仅排第四，第一名偏差 7.061 Å，未通过回归验收。把显式氢预处理用于[全部四例](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52124552437)时，2XHT 的第一名 RMSD 增至 0.772 Å。正式版因此只调整 3MXF/JQ1，不改变其余结构和用户上传任务的处理方式。

## 重复搜索与验证边界

固定同一份 JQ1 起始配体和构象生成种子，依次将 Vina 种子设为 20261222 至 20261226。五次第一名均命中，RMSD 依次为 0.574、0.556、0.557、0.571、0.580 Å。第四次有一个非首位构象未通过合理性检查。[五次搜索记录与起点校验值](docking-validation/jq1/jq1-seeds.csv)

这五次搜索重复使用同一共晶。3MXF 参与了方法调整，四个已知口袋的结果仅用于回归验收，不能据此估计新配体、未知口袋或独立数据集的命中率。

![0.76.0 四个结构的全部候选，蓝色菱形为第一名](docking-validation/jq1/preview.png)

[受测版本 93f89fc](https://github.com/tyb-sdu/bioagent-skills/tree/93f89fc6cda09c8fbd02cdd14bd4d24eed2048be)在 GitHub Actions 上从导出的 31 个构象独立重算 RMSD，最大绝对差小于 0.000001 Å。网页、MCP 和 WorkBuddy 文件接收器通过测试，六个文件逐字节一致。测试还覆盖报告离线打开和重建容器后查询原任务。[自动验证记录](docking-validation/jq1/validation.json) · [四结构结果](docking-validation/jq1/benchmark.csv) · [四结构矢量图](docking-validation/jq1/plot.pdf)

## 0.75.0 历史基线

四个共晶中，有三个的第一名构象复现了实验位置。把范围放宽到全部 31 个返回构象，仍有一个结构未命中。每个结构只计一次。命中要求**同一构象**在蛋白坐标系下的配体重原子 RMSD ≤ 2.0 Å，且通过 PoseBusters 的其余检查。

| 共晶 / 配体 | 蛋白 | 第一名 RMSD (Å) | 最低 RMSD (Å) | 最接近共晶的名次 | 通过其余检查的构象数 | 第一名命中 |
| --- | --- | ---: | ---: | ---: | ---: | --- |
| 2XHT / C0Y | 人 Hsp90α | 0.426 | 0.426 | 1 | 9 / 9 | 是 |
| 3MXF / JQ1 | 人 BRD4 | 5.010 | 5.010 | 1 | 9 / 9 | 否 |
| 1M17 / AQ4 | 人 EGFR | 1.733 | 1.393 | 2 | 9 / 9 | 是 |
| 1IEP / STI | 小鼠 c-Abl | 0.775 | 0.775 | 1 | 4 / 4 | 是 |

![四个结构的逐构象重原子 RMSD，蓝色菱形为第一名，绿色阴影为 2 Å 以内](docking-validation/preview.png)

**3MXF 的 9 个候选都在阈值外。** 这组候选即使重新排序也无法命中。通过分子几何和碰撞等检查，仍可能放错位置。1M17 的第二名离实验位置更近，第一名也已满足两项判据。只有知道实验答案后，才能选出 RMSD 最低的构象。

### 如何复核历史基线

- 打开[逐结构原始数值](docking-validation/benchmark.csv)和[矢量图](docking-validation/plot.pdf)。在下方 GitHub Actions 的 `docking-benchmark-results` 中下载 `docking-benchmark.zip`，按 `cases/<结构编号>_<配体编号>/` 查看共晶配体、返回构象、分数和逐项检查。
- [对照检查](../tests/check_docking_controls.py)覆盖原子顺序变化、整体平移 5 Å 和输入文件被改动的情况。[端到端验证](../tests/check_docking_benchmark.py)直接从下载的 SDF 枚举原子对应，独立重算 RMSD，核对逐构象判定，并逐字节比较网页和 WorkBuddy 文件接收器保存的结果。

### 0.75.0 两次运行的结果

[首轮](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52114802985)和[复测](https://github.com/tyb-sdu/bioagent-skills/actions/runs/52115437110)分别在 GitHub Actions 的独立容器中执行。两轮逐结构候选数、第一名与最低 RMSD、最近构象名次和命中判定一致。上表与图取自[复测版本 5d8021d](https://github.com/tyb-sdu/bioagent-skills/tree/5d8021d81f791c72dee8b3cbb90dd25796296dbc)。

复测中，31 个构象的独立重算结果与报告值最大绝对差小于 0.000001 Å。浏览器在断网状态下成功打开报告，网页和 WorkBuddy 文件接收器保存的六个文件逐字节一致。重建容器后仍能查询原任务。[自动验证记录](docking-validation/validation.json)覆盖 MCP 标准输入输出连接和接收器，WorkBuddy 桌面客户端与用户的服务器未参与本次测试。

两次运行固定使用相同的参考结构、共晶口袋位置和随机种子。结果一致说明这些设置下可以复现。两轮共用同一组四个样本，无法评估不同随机种子下的稳定性，也不能估计未知口袋、新配体筛选或实验结合活性的预测准确率。
