# 远端生物数据分析

BioAgent 可以在指定计算主机上完成轨迹分析、表达计数质控、两组批量 RNA-seq 差异表达、科研表格绘图、GEO 人类表达数据导入和人类基因注释。浏览器与 MCP 共用任务记录。各流程使用计算主机的 CPU。

## 公开蛋白-小分子多结构重对接基准

**网页**　在装有 `.[hsp90,mcp]` 的计算主机上使用[自托管工作台](../deploy/hsp90/README.md)。选择「公开蛋白-小分子多结构重对接基准」，生成方案并确认。任务按 2XHT、3MXF、1M17、1IEP 顺序运行。参考结构随包提供，无需上传或联网取数。

**WorkBuddy MCP**　先用 `list_workflows` 确认能看到 `protein-ligand-docking-benchmark`。发送下面这段话即可准备任务。

> 调用 BioAgent 的 prepare_docking_benchmark。按连接器的确认方式提交，用同一个任务编号调用 get_job 查看进度。完成后列出每个结构首位和最低 RMSD、通过检查的构象数，给我英文报告、图和完整结果包。

默认连接器会返回 `review_url`，在网页确认后运行。管理员已启用教学任务提交时，可用 `submit_teaching_analysis(job_id=…)`。启用 [WorkBuddy 文件接收器](../examples/workbuddy/receive.py) 后，完成时的 `get_job` 会接收任务文件。重复下载只需查询原任务编号。

`summary.cases` 是结构总数，`summary.case_results` 是逐结构结果。先看首位联合命中数 `top1_success`，再看所有返回姿势中至少有一个命中的结构数 `best_pose_success`。每个命中都要求同一个构象通过 2 Å 和 PoseBusters 检查。具体判定与局限见[方法说明](METHODS.md#公开蛋白-小分子多结构重对接基准)。

| 结果 | 内容 |
| --- | --- |
| `report.html`、`plot.png` | 可离线打开的英文报告与逐姿势图 |
| `benchmark.csv`、`run.json` | 四个结构的对照表、输入校验值、参数及软件版本 |
| `figures.zip` | PNG、PDF、可编辑 SVG 和英文读图说明 |
| `docking-benchmark.zip` | 报告、图、汇总表和每个结构的原始输入、起始配体、预测 SDF、接触表、逐姿势评分与检查结果 |

0.76.0 只调整 3MXF/JQ1 的起始构象。解压后，在 `cases/3MXF_JQ1/` 内对照 `ideal-ligand.sdf`（CCD 原始理想构象）、`starting-ligand.sdf`（实际起点）、`poses.sdf`（Vina 返回的构象）和 `crystal-ligand.sdf`（实验参考）。`run.json` 的 `starting_ligand` 记录了选取依据。详见[复测记录](DOCKING_VALIDATION.md)。

## 启动计算主机

下列命令在**已获授权的计算主机**上执行。准备 Python 3.12，在项目目录创建独立环境。将工作台访问口令保存到运行账户的私有目录里，使用下例生成随机口令。请为工作台单独生成口令。

Linux

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: '.[trajectory,expression,bulk,plots,study,singlecell,spatial,pathways,singlecell-cluster]'
umask 077
.venv/bin/python -c 'import secrets; from pathlib import Path; p = Path.home() / ".bioagent-web-token"; p.open("x").write(secrets.token_urlsafe(32) + "\n")'
.venv/bin/bioagent-web --compute-host --no-browser --access-token-file "$HOME/.bioagent-web-token"
```

Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: ".[trajectory,expression,bulk,plots,study,singlecell,spatial,pathways,singlecell-cluster]"
.\.venv\Scripts\python.exe -c 'import secrets; from pathlib import Path; p = Path.home() / ".bioagent-web-token"; p.open("x").write(secrets.token_urlsafe(32) + "\n")'
.\.venv\Scripts\bioagent-web.exe --compute-host --no-browser --access-token-file "$env:USERPROFILE\.bioagent-web-token"
```

应用绑定计算主机的 `127.0.0.1:8765`。`--compute-host` 在前述计算主机上启用任务提交，默认启动方式提供预览。每个作业目录同一时间只执行一项任务，执行进程限制主要数值库使用一个线程。该服务用于单用户或受信任同一小组。共享服务前需要按用户隔离作业、输入与凭据，并限制每个用户的磁盘和计算资源。

## 连接网页

先配置指向获授权计算主机的 SSH 别名，例如 `bioagent-5090`。已有转发时，SSH 配置应指向实际的转发地址和端口。下面的命令在使用者电脑上执行，两端端口保持一致。

```bash
ssh -NT -o ExitOnForwardFailure=yes -L 127.0.0.1:8765:127.0.0.1:8765 bioagent-5090
```

打开 [本机入口](http://127.0.0.1:8765/)，浏览器提示登录时使用 `bioagent` 和口令文件里的值。先用内置教学坐标检查从提交到下载的流程。使用已有轨迹时，选取与 DCD 的原子数、原子排序均一致的单模型 PDB。文件通过 SSH 转发到计算主机。首版允许 PDB 至多 4 MiB、DCD 至多 12 MiB，3–20,000 个原子、2–1,000 帧。进入分析前应已处理周期边界并保证分子完整。分析按全部原子等权计算，逐帧对齐第一帧后取 RMSD，并报告几何回转半径。报告的横轴是帧编号。 [MDAnalysis DCD 格式说明](https://docs.mdanalysis.org/2.10.0/documentation_pages/coordinates/DCD.html)

选择「表达计数矩阵质控」可使用教学矩阵，也可以上传去标识化的 UTF-8 TSV。首列为 `feature_id`，后续各列是一份样本。输入原始非负整数计数。上限为 4 MiB、64 个样本、50,000 个特征以及 100 万个计数。每份输入至少有两个样本、两个特征。

```tsv
feature_id	Sample_1	Sample_2
Gene_A	12	5
Gene_B	0	8
Gene_C	3	10
```

报告包含每样本总计数、非零特征数和零值比例，以及基于 `log1p(CPM)` 的 Pearson 样本相关图和完整相关矩阵 CSV。零总计数或归一化后恒定的样本以灰色显示未定义相关系数，在表中记为 `NA`。这项流程用于初步质量检查。 [NumPy Pearson 相关](https://numpy.org/doc/stable/reference/generated/numpy.corrcoef.html) · [DESeq2 包文档](https://bioconductor.org/packages/release/bioc/html/DESeq2.html)

### 两组批量 RNA-seq 差异表达

内置教学样例可直接提交。自带数据请使用去标识的人类 RNA 原始计数。计数表为 UTF-8 TSV，首列 `feature_id` 使用人类 Ensembl 基因编号（可附版本号），其余列为样本，单元格为原始非负整数计数。样本分组表必须有 `sample_id` 和 `group`，样本 ID 与计数表一一对应。两个文件上限为 4 MiB 和 16 KiB。流程接收 6–32 个样本和 20–20,000 个基因。

| 分组表中的可选列 | 模型 | 样本要求 |
| --- | --- | --- |
| 无 | `~condition` | 每组至少 3 个独立生物学重复 |
| `pair_id` | `~pair_id + condition` | 至少 3 个完整配对，每对各有 1 个参考组和比较组样本 |
| `batch` | `~batch + condition` | 至少 2 个已知批次，且分组与批次能够独立估计 |
| `pair_id` 和 `batch` | `~pair_id + batch + condition` | 至少 3 个完整配对，且两个固定效应能够独立估计 |

在网页明确填写比较组与参考组。系统按分组表的列选择模型，建立任务前校验完整配对、矩阵秩和剩余自由度。批次在每对内恒定时，配对项已经吸收该批次差异，可以只保留 `pair_id`。支持两个条件的加性固定效应。正的 log₂ 倍数变化表示比较组表达较高。流程先预筛低计数并做双侧 Wald 检验，再按标准化平均计数进行独立过滤，对保留的有效 p 值做 BH 校正。差异表同时提供未收缩的 `log2FoldChange` 和 apeGLM 自适应 Cauchy 收缩的 `log2FoldChange_shrunk`，标准误和判定方向对应原始估计。火山图在全部绘图项有可用收缩值且显著项方向一致时使用收缩列，否则整图沿用原始估计。收缩可能低估真实小效应，缺失的收缩估计记为 `NA`。[apeglm 方法](https://doi.org/10.1093/bioinformatics/bty895)。独立过滤而不进入 BH 家族的特征标记为 `independent_filtered`，不会被误报为阴性。火山图和 `differential.csv` 交付结果，`run.json` 包含实际设计矩阵、对比向量、逐样本大小因子、离散度拟合方式、过滤数量和收缩状态。 [PyDESeq2 实现](https://pydeseq2.readthedocs.io/en/v0.7.0/generated/pydeseq2.dds.DeseqDataSet.html) · [DESeq2 模型与配对设计](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html) · [DESeq2 方法论文](https://doi.org/10.1186/s13059-014-0550-8)

### 科研表格绘图

在网页选择「科研表格绘图」，上传含表头的 UTF-8 CSV 或 TSV。文件上限 2 MiB，支持至多 5,000 行、48 列和 6 组。散点和折线使用两个数值列，可增选类别列。箱线图用一个类别和一个数值，展示中位数、四分位数、1.5 倍四分位距内的最远观测及叠加的原始点。直方图用一列数值和等宽区间，记录每箱边界和频数。可把轨迹 `metrics.csv` 的帧编号和 RMSD 列画为折线，或从 `differential.csv` 选择平均计数和 log₂ 倍数变化列画散点。选择跳过缺失时，计划和报告都会记录跳过数量。

绘图版式有「论文」和「演示」。论文版默认 183 mm 宽、450 dpi，演示版 300 dpi。每项绘图任务提供 PNG、SVG、PDF、HTML 预览和含输入 SHA-256、列名、绘图参数及 Matplotlib 版本的 `run.json`。SVG 保留文字，打开时需要相应字体。PDF 嵌入所用字形。中文标题和标签需要计算主机安装适用字体，例如 Noto Sans CJK SC。 [Matplotlib 导出文档](https://matplotlib.org/stable/api/_as_gen/matplotlib.pyplot.savefig.html) · [科研图中的原始观测展示](https://doi.org/10.1371/journal.pbio.1002128)

绘图工作流借鉴了两个开源 Skill 的设计原则。K-Dense Scientific Visualization（MIT）强调记录数据选择和缺失值，以及颜色和点形配合使用。Nature Figure（Apache-2.0）提供了按用途选版式和审查导出文件的思路。BioAgent 的指令和渲染器独立实现，沿用项目的 MIT 许可。 [K-Dense Scientific Visualization](https://github.com/K-Dense-AI/scientific-agent-skills/tree/main/skills/scientific-visualization) · [Nature Skills](https://github.com/Yuan1z0825/nature-skills)

### GEO 人类表达矩阵导入

选择「GEO 人类表达矩阵导入」和「公开数据库」，输入 `GSE` 编号。若 GEO 给同一系列发布了按平台拆分的矩阵，请填对应 `GPL` 编号。工作台会预览编号，确认后由计算主机从 NCBI 获取单个平台的公开 Series Matrix。支持 2–512 个样本、最多 60,000 个特征及 1,800 万个数值。压缩文件上限 28 MiB，解压读取上限 144 MiB。

输出包含 `expression.tsv`、`samples.tsv`、可供填写的 `groups.tsv`、HTML 导入报告及记录来源 URL 和表格校验值的 `run.json`。Series Matrix 可能含芯片探针或处理后的表达量，先按 GEO 实验记录确认单位、预处理方式与样本分组。 [NCBI GEO 数据下载](https://www.ncbi.nlm.nih.gov/geo/info/download.html)

### 公开人类转录组复现报告

已有 GSE 时可直接填编号。还没选数据集时，在 GEO 导入页打开「按主题查找公开人类研究」，选择主题、测定类型和样本数范围。从候选结果查看 NCBI 条目，再点击「填入导入表单」。候选主题目前覆盖六类常见人类研究。样本数为系列公布的总数，导入时还会核对选定平台及样本。 [NCBI GEO DataSets 检索](https://www.ncbi.nlm.nih.gov/geo/info/qqtutorial.html) · [NCBI GEO 程序接口](https://www.ncbi.nlm.nih.gov/geo/info/geo_paccess.html)

GEO 导入完成后，在任务详情打开「生成复现报告」。根据样本标题和来源注释选择参考组、比较组及不纳入的样本。选择模式后，点击「确认分组并生成报告」。报告方向始终为比较组相对参考组。网页也接受只有元数据的 RNA-seq Series Matrix，以便按样本选组后尝试获取单独发布的原始计数。

- **描述性比较**使用发布的 Series Matrix，按原数值尺度计算每个特征的组均值与均值差，并记录有效观测数。样本点图展示每个样本的表达中位数。
- **原始计数差异表达**尝试从 NCBI 获取该系列独立发布的 `GRCh38.p13` 原始基因计数。每组须至少 3 个独立生物学重复，合计最多 32 个样本。出于与现有 Ensembl 流程兼容的需要，只对在 HGNC 指定快照中有唯一 Entrez–Ensembl 映射并通过低计数过滤的基因做分析。每步排除数量写入运行记录。该模式交付质控、注释后的差异结果和火山图，适合无配对和额外批次因素的两组设计。 [NCBI 预计算计数](https://www.ncbi.nlm.nih.gov/geo/info/rnaseqcounts.html) · [HGNC 快照](https://www.genenames.org/download/archive/)

下载 `study.zip` 可保留选定矩阵、样本分组、来源与校验值、统计、图和版本记录。复跑原始计数模式时，可把包内的 `matrix.tsv` 和 `groups.tsv` 交给现有两组差异表达流程，并填 `comparison` 与 `reference`。WorkBuddy 的教学入口为 `prepare_geo_reproduction_demo`。

报告中的 **样本 PCA 与聚类热图**用于探索样本差异。Series Matrix 沿用发布者的数值尺度。原始计数以报告所用基因的样本总计数为分母，计算 `log1p(CPM)` 供可视化，差异表达使用整数计数。诊断排除任一样本有缺失或方差为零的特征。PCA 使用至多 500 个方差最高的特征，保存坐标和解释方差比例。热图在其中至多 40 个特征上使用逐行 z-score，以欧氏距离和平均连接对样本与特征聚类。`study.zip` 还包括 PNG、SVG、PCA 坐标、热图矩阵和特征清单。 [DESeq2 样本诊断](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html#data-quality-assessment-by-sample-clustering-and-visualization) · [SciPy 聚类方法](https://docs.scipy.org/doc/scipy/reference/generated/scipy.cluster.hierarchy.linkage.html)

在原始计数模式中，报告用基因 FDR ≤ 0.05 的上调或下调基因分别计算 **GO 生物过程和 Reactome 富集**。使用 Bader Lab 的人类 Entrez Gene 归档 `November_01_2026` 中的两个集合。GO 使用该归档排除 IEA、ND 与 RCA 注释的版本。每个集合以本次有有效差异表达结果且在该集合有注释的基因为背景。仅检验与背景交集为 10 至 500 个基因的条目，使用单侧超几何检验。两个集合、两个方向的全部有效检验合并做 BH 校正，零命中条目也参与校正。 [GO 富集说明](https://geneontology.org/docs/go-enrichment-analysis/) · [Bader Lab 归档](https://download.baderlab.org/EM_Genesets/November_01_2026/Human/entrezgene/) · [同行评议分析指南](https://doi.org/10.1038/s41596-018-0103-9) · [BH 原始论文](https://doi.org/10.1111/j.2517-6161.1995.tb02031.x)

`study.zip` 中的 `enrichment.csv` 提供每个条目的基因数、命中 Entrez ID、富集倍数、p 值和 FDR。`enrichment-background.tsv` 提供背景和基因方向。`run.json` 记录注释归档及 SHA-256。显著条目按 FDR 最多展示 12 项，图随包提供 PNG 和 SVG。没有差异基因或引用文件暂不可用时，报告会标明原因并保留差异表达结果。

### 人类基因 ID 注释

选择「人类基因 ID 注释」，上传含 `feature_id` 的 UTF-8 CSV 或 TSV，可直接上传本工作台的 `differential.csv`。最多 30,000 行、4 MiB。接受 `ENSG` 基因编号及其版本后缀。计算主机读取固定的 HGNC 2026-12-01 快照，以基础 ENSG 编号查询获批基因符号、HGNC 和 Entrez ID。`annotations.tsv` 保留原编号和输入数据行序号，并区分唯一匹配、一对多、未匹配。每条映射占一行。可以按原编号或输入行序号关联回源表。 [HGNC 官方快照及字段说明](https://www.genenames.org/download/archive/)

已有 WorkBuddy 连接器重连后，可用 `prepare_geo_import_demo` 和 `prepare_gene_annotation_demo` 查看合成教学示例。真实公共数据和自带表格从网页提交。

## 人类单细胞 RNA 表达质控

在工作台选择「人类单细胞 RNA 表达质控」。上传去标识的 `.h5ad`，最多 16 MiB、10,000 个细胞、40,000 个基因和 20 个样本。选择位于 `layers/counts` 或 `X` 的原始非负整数计数。支持 AnnData 的 CSR、CSC 稀疏矩阵及至多 400 万个元素的稠密矩阵。用 `obs` 中的字符串或字符串分类列标明样本，例如 `sample_id`，样本标签使用 `S01` 这类编码。基因符号可来自 `var` 索引或指定的符号列。已有归一化值、表达嵌入、原始细胞条码及额外元数据不会用于分析或写入结果。 [AnnData 格式](https://anndata.scverse.org/en/stable/fileformat-prose.html)

逐细胞报告计数深度、检测到的基因数、可用的线粒体计数百分比和排除原因。默认只排除零计数细胞。可以指定最低检测基因数和最高线粒体计数百分比。线粒体比例基于人类 `MT-` 基因符号，缺少对应符号时比例留空。最终报告按样本汇总筛选前的指标中位数和保留、排除数。 [同行评议单细胞最佳实践](https://doi.org/10.1038/s41576-023-00586-w)

保留细胞按每细胞 10,000 总计数归一化后做 `log1p`。选用至少在 3 个保留细胞中检测到、方差最高的至多 1,000 个基因，采用最多 30 个主成分和固定随机种子计算 UMAP。保留细胞不足 12 个或有效基因不足时仍输出质控报告。下载 `singlecell.zip` 可获得报告、PNG/SVG、CSV、可用的 UMAP 坐标、输入校验值和运行参数。WorkBuddy 可调用 `prepare_singlecell_qc_demo` 运行合成教学示例。 [UMAP 方法](https://doi.org/10.21105/joss.00861)

## 人类单细胞 RNA 聚类与细胞注释

**稀有细胞复核**　选择人类 PBMC 面板后自动检查原先待查的血小板类候选。`pbmc-recovered.csv` 列出新找回者，`pre_recovery_candidate` 保留首轮结果。MCP 的 `reference_recovered` 已包含在 `reference_supported` 之中。没有找回者时文件仅有表头。其他类型、原始未定和冲突细胞维持原判。[标记与混杂检查](METHODS.md#找回血小板类候选)

**复核顺序**　解压后先看 `pbmc-reference.csv` 的 `reviewed_candidate`，原始逐细胞候选保留在 `reference_candidate`。查看 `pbmc-needs-review.csv` 可找到暂时搁置的候选及其邻居支持数、权重占比和原因。原本就没有候选的细胞只保留在全表中。MCP 的 `get_job` 分别用 `reference_supported`、`reference_withheld`、`reference_unassigned` 返回通过、待查和初始未定数。这三项之和等于质控保留数。[复核规则及局限](METHODS.md#怎样看待查细胞)

**人类 PBMC 参考注释。** 网页选择「人类外周血 PBMC 标记与逐细胞参考注释」。MCP 使用 `prepare_singlecell_clustering(source_job_id="已完成的质控任务编号", panel="pbmc")`。完成后在 `cell-clustering.zip` 里查看 `pbmc-reference.csv` 和同名图。用 `cell_index` 对齐原始行，`comparison` 标识两种候选是否一致。未给出候选时查看 `decision`。匹配基因不足会跳过参考注释并在报告中说明。原群标签、标记复核与逐细胞参考三个来源不能直接相加。[参考集与判定规则](METHODS.md#pbmc-逐细胞参考候选)

在工作台选择「人类单细胞 RNA 聚类与细胞注释」。上传去标识的原始计数 H5AD，确认计数、样本标签和基因符号的位置，设置与原质控入口相同。每次最多 16 MiB、10,000 个细胞、40,000 个基因和 20 个样本。若 `var` 索引使用 Ensembl 编号，请为注释选择实际保存基因符号的 `var` 列。允许个别基因符号缺失，样本标签和基因编号须完整。可在界面调整 Leiden 分辨率（0.1–2，默认 0.6）。 [AnnData 文件规范](https://anndata.scverse.org/en/stable/fileformat-prose.html) · [单细胞分析最佳实践](https://doi.org/10.1038/s41576-023-00586-w) · [Leiden 方法论文](https://doi.org/10.1038/s41598-019-41695-z)

- **聚类与标记。** 对质控保留细胞进行每细胞 10,000 计数归一化及 `log1p`。使用最多 1,000 个非线粒体高方差基因做 PCA，在 UMAP 使用的加权近邻图上做 Leiden。每群与其余保留细胞比较，当两边各至少有 5 个细胞时，最多报告 25 个平均表达与检出率均升高的非线粒体标记。结果表提供两个群体的表达均值和检测率，适合探索性标记和样本构成检查。用于条件间推断时需另按生物学样本建模。 [Scanpy 聚类与标记说明](https://scanpy.readthedocs.io/en/stable/tutorials/basics/clustering.html)
- **候选细胞类型。** 人类外周血可选择 PBMC 标记面板。其他组织可上传 UTF-8 TSV（64 KiB 内），包含 `cell_type` 和 `gene_symbol` 两列，每类至少两个不同标记。按群内外检出率差进行候选评分。每群至少 10 个细胞，至少两个唯一匹配的基因同时满足群内检出率 ≥ 15% 且相较群外增加 ≥ 10 个百分点。平均检出率差至少 8 个百分点。前两位合格候选相差不足 7 个百分点时默认保持未定。逐群证据表记录匹配、缺失、重复符号和支持标记。 [Seurat PBMC 参考标记](https://satijalab.org/seurat/articles/pbmc3k_tutorial) · [Scanpy PBMC3k](https://scanpy.scverse.org/en/latest/tutorials/basics/clustering-2017.html)

内置 PBMC 面板有一条探索性复核规则。仅当 T 与 NK 是仅有的两个合格候选，且 T 领先不足 7 个百分点时才启动。要求 CD3D、CD3E、CD8B 均达到上述单基因支持标准，至少 15% 群内细胞同时检出 CD3D 和 CD8B，且 GNLY 在群外有检出、群内检出率增幅低于 10 个百分点。四个符号必须唯一匹配。通过后仅保留 T 大类候选，不推断亚型。自定义面板、并列或证据不全均不使用这条规则。依据可在 `annotation-decisions.csv` 和 `annotation-evidence.csv` 核对。分差不代表概率。

参考 [Allen Institute 的 T 细胞标记说明](https://apps.allenimmunology.org/aifi/resources/imm-health-atlas/cell-type-descriptions/cd8-t-cells-gdt-cells-and-mait-cells/)。上述阈值为项目规则。GitHub Actions 以相同条形码关联 [Scanpy PBMC3k 教学注释](https://scanpy.scverse.org/en/stable/generated/scanpy.datasets.pbmc3k_processed.html)，同时列出旧规则与当前规则的大类一致率、覆盖率和混淆表。这里使用同一供者数据，没有独立队列的准确率证据。

结果包包含质控表、逐细胞 UMAP 坐标及群号、逐群和逐样本构成、标记基因、候选标签及依据、HTML 和可编辑 SVG。逐细胞行号可与 H5AD 原始行序对齐。PBMC 模式附带 `pbmc-markers.csv` 以及前 16 个最大群的标记表达气泡图。点面积表示检出率，颜色表示平均 log1p 表达。灰列表示未匹配或不唯一。未形成独立候选群的类型仍可能在样本中存在。计算主机可安装 `.[singlecell-cluster]`。

选择 PBMC 后，若有可用聚类，结果包还包含 `pbmc-review.csv` 和独立的信号分布图。用 `cell_index` 对照原始行号和 `cell-clusters.csv`。新表只列质控保留细胞。复核沿用原邻接图、群号和 UMAP，不修改标签，也不改变下游伪批量分析分组。

`rare-cell-rescue.csv` 单独给出扩展复核建议。树突状细胞候选须满足保守规则或在同一细胞内检出两个不同的面板标记。血小板候选要求至少两个标记合计占原始计数的 1% 或以上。两种信号重合时标记 `Conflict`。两份复核表有重叠，不能相加。`high` 仅代表也符合保守规则。

| 信号 | 筛查条件 |
| --- | --- |
| `dc` | CD1C、CLEC10A、FCER1A 中至少两个可唯一匹配，细胞自身检出至少一个。删除自环，至少两个检出任一标记的邻居合计占邻边权重的 25% 或以上，并通过下述整体背景检查。 |
| `platelet` | PPBP、PF4、GNG11、TUBB1、GP9 中至少两个在同一细胞检出，唯一匹配的面板基因合计占该细胞全部原始计数的 2% 或以上。 |
| `conflict` | 同时满足两项，单列复核。两类着色和计数都不含此类细胞。 |

树突状细胞的初筛状态记录在 `dc_preliminary`。存在初筛命中时，固定邻接图，在每个样本内打乱标记阳性状态 199 次并复算命中数。只有观测总数超过打乱结果的第 95 百分位（向上取整到观测顺序统计量）才突出显示。冲突按初筛判定并保留。图和标记来自同一表达矩阵，打乱结果用于整体背景诊断，不能解读为逐细胞 p 值。

标记参考 [Azimuth 人类 PBMC 图谱](https://azimuth.hubmapconsortium.org/references/human_pbmc/)。阈值为项目探索性规则。树突状细胞标记偏向 cDC2。血小板信号不能区分巨核细胞、血小板黏附及环境 RNA。跨样本邻接图可能有批次效应。无标记的细胞也可能属于该类型。使用 [Seurat IFNB 示例](https://satijalab.org/seurat/articles/integration_introduction.html) 分别检查两种条件，标签只用于计算一致和不一致数。两个条件来自同一研究。

MCP 调用 `prepare_singlecell_clustering`。省略 `source_job_id` 会创建教学示例。默认审阅连接可以引用已完成且使用自带 H5AD 的单细胞质控任务，继承其原始计数位置、样本列、符号列和质控阈值。传 `panel="pbmc"` 开启外周血注释，或传 `panel="custom"` 和 `marker_table` 文本。通过 `review_url` 在网页确认后运行，使用 `get_job` 获取摘要和下载链接。复核运行后，摘要中的 `dc_flags`、`platelet_flags`、`conflicting_flags` 表示待检查的细胞数。

## 单细胞 RNA 伪批量差异表达

在网页选择「单细胞 RNA 伪批量差异表达」。上传一份 16 MiB 内的原始计数 H5AD，填写 `obs` 的样本列、细胞类型列和目标类型的准确名称。使用唯一的 Ensembl 基因编号或基因符号作为 `var` 索引。可设置检测基因数和线粒体比例质控阈值。每项任务分析一个细胞类型及一个两组对比。 [单细胞生物学重复研究](https://doi.org/10.1038/s41467-021-25960-2) · [muscat 多样本分析](https://bioconductor.org/packages/release/bioc/vignettes/muscat/inst/doc/analysis.html)

分组 TSV 包含 `sample_id` 和 `group`，可附加 `pair_id` 和 `batch`。表中出现的样本进入评估，每组至少须保留 3 个生物学样本，配对设计至少须保留 3 个完整配对。用同一供体在不同条件下的样本编号区分两份计数，用相同 `pair_id` 指定配对。样本默认至少需要 20 个通过质控的目标细胞，可调整阈值。配对样本一侧不足时整对排除，并重新校验剩余设计。 [DESeq2 配对和批次设计](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)

流程按样本对原始计数求和，用 PyDESeq2 的负二项模型、Wald 检验和 BH 校正。正 log₂ 倍数变化代表比较组表达较高。结果包包含伪批量计数矩阵、纳入样本分组、样本排除表、差异结果、火山图、模型及校验值。差异结果可直接上传到独立通路富集。计算主机安装 `.[singlecell,bulk]`。

MCP 调用 `prepare_singlecell_pseudobulk`。省略参数可创建配对教学示例。默认审阅连接中提供 `source_job_id`（已完成的真实单细胞聚类任务）、`cluster`（例如 `C01`）、`groups_tsv`、`comparison` 和 `reference`。通过 `review_url` 在网页确认，随后通过 `get_job` 查看摘要和下载链接。该入口复用源 H5AD、质控参数和指定群的细胞成员。

## 人类通路富集分析

在工作台选择「人类通路富集分析」。可选 Reactome，GO 的生物过程（BP）、分子功能（MF）、细胞组分（CC），也可同时选择全部。主表使用 UTF-8，每次最多 30,000 个基因、12 MiB。基因列可用 `gene_id`、`feature_id`、`entrez_id`、`gene_symbol` 或 `gene`。接受人类 Entrez、可带版本号的 Ensembl 基因编号和 HGNC 现行符号。未映射或一对多的编号会记录并排除，多行映射到同一个 Entrez ID 时任务会提示去重。 [HGNC 归档](https://www.genenames.org/download/archive/) · [Bader Lab GeneSets](https://www.baderlab.org/GeneSets)

- **过度富集（ORA）**上传包含全部受检基因的差异结果，需有基因列、`padj` 和 `log2FoldChange`。也接受 limma 的 `adj.P.Val` 和 `logFC`。BioAgent 的差异表达 CSV 可直接上传。默认 FDR ≤ 0.05，并可选最小绝对 log₂ 倍数变化。按数据库取有有效差异统计且有注释的基因为背景，对上下调分别做单侧超几何检验，再对所选数据库与方向的全部有效检验合并做 BH 校正。 [GO 富集说明](https://geneontology.org/docs/go-enrichment-analysis/)
- **预排序 GSEA**上传两列无表头 `RNK`，或带基因列的 CSV/TSV。依次寻找 `score`、`stat`、`log2FoldChange`、`logFC` 作为排序分数。优先使用有方向的检验统计量，提交完整排序。使用 GSEApy 加权统计量、1,000 次基因集置换和固定随机种子。若有并列分数，则按数字 Entrez ID 定序，并在报告标出并列规模。ES、NES、名义 p 值、GSEA 的经验 FDR 和 leading-edge 基因写入 CSV。 [GSEA Preranked 指南](https://gsea-msigdb.github.io/gseapreranked-gpmodule/v7/) · [GSEApy 论文](https://doi.org/10.1093/bioinformatics/btac757)

两种方法均使用经过校验的 Bader Lab 人类基因集快照。基因集与实际背景或排序交集的大小范围为 10–500。结果包提供完整统计、可编辑 SVG、ID 映射、实际背景或排序、参考版本和 SHA-256。计算主机安装 `.[pathways]`。

MCP 调用 `prepare_pathway_enrichment`，`analysis` 填 `ora` 或 `prerank`。`collection` 可填 `both`、`go`、`go_bp`、`go_mf`、`go_cc` 或 `reactome`。省略 `table` 会创建教学计划。默认连接模式可传最多 512 KiB 的 UTF-8 表格文本，随后通过 `review_url` 在计算主机网页确认运行。完成后用 `get_job` 查询摘要和下载链接。启用专用教学提交的连接器继续执行教学任务。大表或不适合经由聊天传送的文件可以直接在网页上传。

## 人类单细胞 ATAC-seq 质控

在工作台选择「人类单细胞 ATAC-seq 质控」。可上传一份 Cell Ranger ATAC 的 `singlecell.csv`，使用 `is_cell_barcode`（旧版为 `is__cell_barcode`）为 1 的条形码，按 `peak_region_fragments / passed_filters` 计算峰内片段比例 FRiP。原表的 `TSS_fragments` 表示注释区域中的片段数。逐细胞 TSS 富集得分须由 Signac 等上游工具计算，再通过标准表导入。 [10x 逐条形码指标](https://www.10xgenomics.com/support/software/cell-ranger-atac/2.1/analysis/outputs/per-barcode-qc-atac-signal-and-cell-calling) · [Signac 方法论文](https://doi.org/10.1038/s41592-021-01282-5)

标准 UTF-8 CSV/TSV 包含 `barcode`、`sample_id`、`total_fragments`、`frip` 和 `tss_enrichment`。片段数为非负整数，FRiP 以 0 至 1 的比例表示。FRiP 或 TSS 富集缺失时填空白或 `NA`，片段数为零时 FRiP 应留空。条形码在同一样本内须唯一。每次上传上限为 32 MiB、50,000 个细胞和 12 个样本。 [Signac PBMC 质控示例](https://stuartlab.org/signac/articles/pbmc_vignette.html)

片段数、FRiP 和 TSS 富集的最低阈值均可留空，留空的指标只做描述性汇总。启用阈值后，任何测得的指标低于阈值记为失败，未失败且缺少启用指标时记为指标缺失。结果包包含 HTML、PNG、可编辑 SVG、逐细胞筛查状态及原因、样本汇总 CSV、阈值及输入校验值。MCP 教学入口为 `prepare_scatac_qc_demo`。

## bulk RNA-seq 剪接事件质控

在工作台选择「bulk RNA-seq 剪接事件质控」。上传一份 UTF-8 的 rMATS-turbo `*.MATS.JC.txt` 或 `*.MATS.JCEC.txt`，同一任务对应一种事件类型和一次两组比较。读取 `IncLevel1/2` 和各组 `IJC_SAMPLE_*`、`SJC_SAMPLE_*`。`G1_R1` 对应生成 rMATS 文件时 `--b1` 列表中的第一个样本，`G2_R1` 对应 `--b2` 中的第一个样本。筛查使用包含与跳过支持计数之和，默认小于 10 的已观测 PSI 标为低支持。JC 和 JCEC 的计数口径随 rMATS 输出类型而异，界面可按实验方案调整阈值。 [rMATS 输出格式](https://github.com/Xinglab/rmats-turbo#output) · [rMATS 方法论文](https://doi.org/10.1073/pnas.1419161111)

也可以上传首列为 `event_id`、随后各列为样本的 PSI TSV，例如整理后的 SUPPA2 事件表。样本和事件编号须唯一，支持 2 至 24 个样本。PSI 以 0 至 1 表示，0 和 1 均有效，空白和 `NA` 表示缺失。主表上限为 12 MiB、50,000 个事件或 600,000 个表格单元，以先达到的限制为准。普通 PSI TSV 可另上传最多 16 KiB 的 `sample_id`、`group` 两列分组 TSV，覆盖全部样本。普通表的支持量列留空。 [SUPPA2 方法论文](https://doi.org/10.1186/s13059-018-1417-1)

样本对的描述性一致性指标取共同可用事件的绝对 PSI 差中位数，至少需要 3 个共同事件。报告标记同组或跨组，便于优先检查同组重复。结果包包含 HTML、PNG、可编辑 SVG、逐样本和逐事件汇总、样本对共同事件数和绝对 PSI 差，以及输入校验值。MCP 教学入口为 `prepare_splicing_qc_demo`。

## 人类 DNA 甲基化芯片质控

在工作台选择「人类 DNA 甲基化芯片质控」。上传 UTF-8 的 β 值 TSV，首列为 `probe_id`，随后为 2 至 32 个样本。探针使用 Infinium CpG 编号，如 `cg00000029`，可保留 EPIC v2 探针后缀。每张表上限为 12 MiB、60 万探针和 200 万个数据单元，以先达到的上限为准。大矩阵可先按研究目的选择样本或探针子集。β 值介于 0 和 1，两个端点均有效，空白及 `NA` 表示缺失。 [Bioconductor 甲基化芯片分析工作流](https://bioconductor.org/packages/release/workflows/vignettes/methylationArrayAnalysis/inst/doc/methylationArrayAnalysis.html)

可选上传来自同一批探针和样本的检测 p 值 TSV。两表按编号对齐，允许改变行列顺序。检测失败定义为 p > 0.01，失败率用有 p 值的单元作分母，缺失 p 值单列。提供检测表时，分布图采用 β 值存在且 p ≤ 0.01 的单元。省略检测表时，分布图使用所有有效 β 值。ZIP 包含 HTML、PNG、可编辑 SVG、逐样本和逐探针 CSV、计算主机与输入校验值。教学入口为 `prepare_methylation_qc_demo`。当前流程的输入是已处理矩阵，覆盖描述性质控。 [minfi detectionP 文档](https://rdrr.io/bioc/minfi/man/detectionP.html)

## 非靶向代谢组峰面积质控

在工作台选择「非靶向代谢组峰面积质控」。峰面积 TSV 的首列为唯一的 `feature_id`，其余各列为进样样本。文件上限 4 MiB，最多 192 针、20,000 个特征及 500,000 个表格数值。提供线性非负峰面积或峰强度，0、留空和 `NA` 记为缺失。另上传 32 KiB 内的进样 TSV，按顺序包含 `sample_id`、`sample_type`、`batch` 和 `injection_order`。类型填写 `study`、`pooled_qc` 或 `blank`，每个批次内进样序号须为唯一的正整数，最多 8 个批次。`pooled_qc` 应为同一混合样本的重复进样。用于平衡仪器的预进样请在准备输入时排除。 [混合 QC 方法指南](https://doi.org/10.1007/s11306-018-1367-3)

工作流按批次报告混合 QC 检出率和 RSD。至少有 3 针有效 QC 观测才计算 RSD，使用样本标准差除以均值，百分数保存在 `feature-qc.csv`。检出率低于 80% 或 RSD 高于 30% 的特征会被标记复核。这两个阈值用于初筛。进样顺序图提供每针检出率和混合 QC 整体 log₂ 偏移，每批的偏移使用相同的完整 QC 特征；QC 少于 3 针时继续输出覆盖统计。归档保留 HTML、CSV、可编辑 SVG 和运行记录。MCP 教学入口为 `prepare_metabolomics_qc_demo`。 [混合 QC 应用综述](https://www.nist.gov/publications/current-practices-lc-ms-untargeted-metabolomics-scoping-review-use-pooled-quality)

## 非靶向代谢组两组差异分析

在工作台选择「非靶向代谢组两组差异分析」。上传与峰面积质控同格式的线性峰面积 TSV（最多 4 MiB），以及含 `sample_id` 和 `group` 的分组 TSV（最多 16 KiB）。分组表只填写参加比较的研究样本，表外列排除。选择比较组和参考组，每组至少 3 个独立生物学样本。请使用已质控且适合样本间直接比较的峰面积。本流程的模型只包含分组。

零、空白和 `NA` 按缺失处理。正值取 log₂，每个特征在两组各有至少 3 个观测时可进行双侧 Welch t 检验。结果表给出有效样本数、比较组相对参考组的 log₂ 倍数变化、95% 置信区间、p 值、BH 校正 p 值及检验状态。火山图突出 FDR ≤ 0.05 的特征。热图按校正 p 值及变化幅度排列最多 30 个受检特征，逐特征在观测值上计算 z 分数，灰格表示缺失。 [代谢组单变量分析方法](https://doi.org/10.3390/metabo2040775) · [代谢组可视化综述](https://pmc.ncbi.nlm.nih.gov/articles/PMC11610048/)

下载 `metabolomics-differential.zip` 获取全量结果、PNG 与 SVG 图、热图数据、样本设计、报告和运行记录。计算主机使用 `.[expression,study]`。GitHub Actions 使用公开 MTBLS79 首轮进样的 8 个牛样本和 8 个羊样本，核对差异方向、Welch 检验和 BH 校正。 [MTBLS79 数据论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC4381748/)

MCP 调用 `prepare_metabolomics_differential`。无参数可创建教学示例。默认审阅连接可以传入已完成的真实峰面积质控任务 `source_job_id`，以及 `groups_tsv`、`comparison` 和 `reference`。复用质控任务时，分组样本须来自其进样表中标为 `study` 的样本。用 `review_url` 在网页确认后运行，通过 `get_job` 获取摘要及下载链接。

## 人类定量蛋白组质控

在工作台选择「人类定量蛋白组质控」。上传 UTF-8 蛋白丰度 TSV，最大 4 MiB，支持 2–32 个样本和至多 20,000 个蛋白条目、500,000 个表格数值。首列为唯一的 `protein_id`，后续列为样本编码。若来源是 MaxQuant，可从去除反向匹配、污染物和仅靠位点识别条目后的表中整理蛋白组编号及 LFQ 强度列。可选样本分组 TSV 含 `sample_id` 和 `group` 两列，上限 16 KiB。 [MaxQuant 蛋白组输入示例与方法](https://doi.org/10.1021/acs.jproteome.9b00496)

选择「线性强度」时，正值转换为 log₂，零作缺失。选择「已取 log₂」时保留零值和负值。两种尺度均以空白或 `NA` 表示缺失。Pearson 相关以各样本对共同观测的蛋白计算，至少需要 3 个共同观测。PCA 采用在所有样本都观测到且非恒定的蛋白，按蛋白中心化，不填补缺失。结果包提供 HTML、可编辑 SVG、样本和蛋白质控 CSV、相关矩阵、成对共同观测数，以及条件满足时的 PCA 坐标和纳入蛋白编号。MCP 教学入口为 `prepare_proteomics_qc_demo`。 [Bioconductor DEP](https://bioconductor.org/packages/release/bioc/html/DEP.html)

## 定量蛋白组差异丰度分析

**关注弱变化时**　在上传页的「预先选定分析方法」中选择「limma 主分析」。MCP 调用 `prepare_proteomics_differential` 时指定 `moderated_primary=true`，同时给出蛋白组质控任务编号、分组表和比较方向。独立或配对均可。应在查看结果前选定一种方法，禁止与 `limma_treat=true` 同时使用。

零门槛使用 eBayes，正门槛使用 TREAT。只检验全部样本都有有效观测、标准误非零的蛋白，至少需 100 个。缺失和零方差行仍保留。独立样本需组间残差方差相近。MCP 摘要的 `primary_test` 记录主检验，`holm.primary_hits` 给出严格命中数，`holm.alpha` 为 0.025。BH 0.05 仍供筛查。[方法假设](METHODS.md#预先选择-limma-主分析)

**查看严格结果**　每次任务自动在 `proteomics-differential.zip` 里生成 `protein-holm.csv`，按方法列出通过 Holm 严格复核的检验。若只有表头，表示没有检验通过。主表新增 `p_holm` 和 `holm_direction`，未受检行留空。MCP `get_job` 的 `summary.holm` 给出校正检验数、主分析通过数和 TREAT 通过数。同一蛋白可在两种方法中出现，不能直接相加。BH 结果仍可用于探索性筛查。

在 Welch 主分析上增加 TREAT 对照时，Holm 校正会同时考虑主分析和 TREAT。两种方法的校正值见 `protein-treat.csv` 最后两列，图中深色外圈为严格通过的点。启用此选项可能改变主分析的 Holm 值，原始 P 值与主表 BH 值保持不变。[检验范围及统计解释](METHODS.md#怎样使用-holm-严格复核)

**可选的独立组复核。** 网页在「预先选定分析方法」里选择「增加 limma TREAT 对照图和明细表」。MCP 在 `prepare_proteomics_differential` 中指定 `limma_treat=true` 和事先定义的正数 `min_abs_log2fc`。例如 1.5 倍对应约 0.58496。仅供上传数据的两组独立样本使用，至少需要 100 个无缺失且可检验的蛋白。主分析保持原样，另在完整子集上分别校正 Welch 与 TREAT。结果包中包含 `protein-treat.csv` 和同名双图，`get_job` 返回两者共同命中和各自单独命中的数量。[解释与限制](METHODS.md#蛋白组完整数据复核)

管理员须在实际计算环境中安装 R、Bioconductor limma 与 statmod。例如 Debian 或 Ubuntu 可安装 `r-base-core r-bioc-limma r-cran-statmod`。两种 limma 选项都需要这些依赖。计算环境或完整观测数不足时，任务会明确报错。默认 t 检验无需 R。

在工作台选择「定量蛋白组差异丰度分析」。上传与蛋白组质控同格式的蛋白丰度 TSV，选择线性强度或 log₂ 强度。请使用已完成质控、适合样本间比较的蛋白级强度。丰度表最多 4 MiB、32 个样本、20,000 个蛋白和 500,000 个强度值。分组 TSV 最大 16 KiB，含 `sample_id` 和 `group`，样本须与丰度表一一对应。填写比较组和参考组。两组各需至少 3 个生物学样本。

默认独立组设计用 Welch 双侧 t 检验。供体前后或组织配对比较时，分组表增加 `pair_id`。每个配对恰含两个样本，各组一个。配对检验按蛋白使用两侧均有观测的配对。独立组要求每组至少 3 个有效观测且覆盖该组至少一半样本。配对组要求至少 3 个完整配对且覆盖至少一半配对。该覆盖门槛是项目预设的筛查规则，缺失值保留。结果报告比较组相对参考组的 log₂ 倍数变化、95% 置信区间和观测数。BH 校正只纳入可检验蛋白。当前支持无额外批次因素的两组设计，丰度相关缺失可能使观测值分析有偏。 [独立组检验](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_ind.html) · [配对检验](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.ttest_rel.html) · [蛋白组缺失值方法评估](https://doi.org/10.1038/s41598-017-03650-8)

网页的最小绝对 log₂ 倍数变化和 MCP 的 `min_abs_log2fc` 接受 0 到 10。建议依据研究问题事先指定。默认 0 检验有无变化。设置为 1 时要求丰度比超出 0.5 至 2 的范围。检验零假设为 |真实 log₂ FC| ≤ δ。默认方法以双侧 t 区间反演计算保守 p 值，即 min(1, 2 × t 上尾概率((|估计值| − δ) / 标准误))，再统一做 BH 校正。置信区间描述原始效应。独立组使用 Welch 近似自由度。区间零假设参考 [McCarthy 与 Smyth](https://doi.org/10.1093/bioinformatics/btp053)，上述 t 区间公式仅适用于默认方法。

下载 `proteomics-differential.zip` 获取全量逐蛋白结果、样本设计、HTML 报告、火山图、检出覆盖图、输入校验值和版本记录。`detection_pattern` 与两组检出比例按各组全部样本计算。`exclusion_reason` 按互斥原因区分双侧缺失、单侧检出、样本不足、完整配对不足、检出比例不足（`low_detection_fraction`）和零标准误。仅一组检出时不填补丰度，也不赋予变化方向。计算主机使用 `.[expression,study]`。GitHub Actions 使用 CPTAC Study 6 的 6C、6D 技术重复复核全表及加标组与背景组的命中情况。该数据用于测量方法检查，无法估计生物学重复间的变异。 [CPTAC 加标数据方法](https://pmc.ncbi.nlm.nih.gov/articles/PMC4739679/)

从 `protein-review.csv` 查看通过 BH 筛查的候选。优先级按逐蛋白 95% 置信区间到零的距离从大到小排列，即 max(0, 区间下限, −区间上限)。并列时按原始 p 值和蛋白 ID 升序排列。图中最多展示前八名，无命中时清单仅保留表头。完整结果表保留原行序及所有排除原因。逐蛋白区间没有做筛选或多重校正，排序不会改变显著性，前几名没有单独的 FDR 保证。对照研究使用 [StatOmics 的 Staes DIA 蛋白组数据](https://statomics.github.io/SGA/02-workflow-optimisation.html) 中三个预设浓度对比和 CPTAC 数据，逐项核对统计量、加标组和背景命中。三项 DIA 比较共享样本。

`protein-differential.csv` 中的 `exploratory_rank` 按同样的区间规则对全部可检验蛋白排序，`review_rank` 只对应 BH 筛查通过的蛋白。没有显著发现时也可以查看探索排名。该排名不具有额外的显著性含义。

MCP 调用 `prepare_proteomics_differential`。无参数可创建配对教学示例。默认审阅连接可传入 `source_job_id`（已完成的自带数据蛋白组质控任务）、`groups_tsv`、`comparison` 和 `reference`，继承原始丰度表及其强度尺度。使用返回的 `review_url` 在网页确认，运行后调用 `get_job` 获取摘要和下载链接。摘要的 `review` 给出清单长度、排序依据和包内文件名。

## 人类空间转录组质控

在工作台选择「人类空间转录组质控」，上传包含组织内点位的人类原始计数 `.h5ad`。最多 32 MiB、10,000 个点位、40,000 个基因和 20 张切片。稀疏矩阵支持至多 3,000 万个存储值，稠密矩阵支持至多 400 万个元素。选择 `X` 或 `layers/counts` 作为计数来源，在 `obs` 中填切片列。坐标从 `obsm/spatial` 读取，两列依次为 X、Y，单位沿用输入。同一切片的坐标须唯一。Visium 像素坐标选择 Y 向下，笛卡尔坐标可以选 Y 向上。 [AnnData 文件规范](https://anndata.scverse.org/en/stable/fileformat-prose.html)

每张切片有总计数、检出基因数、线粒体比例和筛选状态四张图，同一指标跨切片使用统一色标。默认只排除零计数点位，最低基因数及线粒体比例阈值由用户指定。低覆盖可能来自组织区域的真实差异，宜同时查看空间图和原始组织信息。结果包括逐点位和逐切片 CSV、每张切片的 PNG/SVG、HTML 和运行记录。图以点位坐标绘制，适用于质控筛选与定位。WorkBuddy 的合成教学示例为 `prepare_spatial_qc_demo`。 [Bioconductor 空间转录组质控](https://bioconductor.org/books/release/OSTA/pages/seq-quality-control.html) · [SpotSweeper 方法论文](https://doi.org/10.1038/s41592-025-02713-3)

## 空间基因表达与空间变异基因

在工作台选择「空间基因表达与空间变异基因」，输入与空间质控相同的原始计数 H5AD 和坐标设置。可填最多 6 个基因，通过 `var` 索引或符号列选择。符号重名时请使用唯一的基因 ID。留空时按逐切片最低 FDR 优先绘制最多 3 个基因。表达图先按点位总计数归一化至 10,000，再取 `log1p`。同一基因跨切片使用统一色标，灰点为质控排除点。 [AnnData 文件规范](https://anndata.scverse.org/en/stable/fileformat-prose.html)

每张切片使用通过质控的点位。每个点位最多提名 6 个近邻，保留距离不超过该切片最近邻距离中位数的 1.5 倍的边，随后对称化为二元权重。孤立点可以绘图，Moran 检验使用有近邻的点位。须有至少 20 个有近邻的点位，且基因须在至少 10 个及至少 5% 的这些点位检出。线粒体基因和恒定基因不进入检验。用随机标签下的均值和方差作正态近似，计算正向空间自相关的单侧 p 值，并在每张切片内做 BH 校正。显著性表示切片内的空间自相关候选。 [Squidpy 论文](https://doi.org/10.1038/s41592-021-01358-2) · [PySAL Moran’s I](https://pysal.org/esda/stable/user-guide/global_morans_i.html)

结果包提供逐切片 PNG、可编辑 SVG、逐点位绘图基因表达量、完整检验结果、邻域与色标参数、HTML 和输入校验值。MCP 调用 `prepare_spatial_expression`，可选传入 `genes`，也可通过 `source_job_id` 引用已完成的真实空间质控任务，继承原 H5AD 与设置。默认连接中通过网页确认后执行，随后可用 `get_job` 查询摘要和下载链接。

在查看数据结果前指定至多 6 个绘图基因可获得 `spatial-permutations.csv`。对每个切片中可检验的指定基因固定邻接图，置换有邻居点位的表达向量 999 次。单侧 p 为 (大于等于观测统计量的次数 + 1) / 1,000。文件保留随机种子和超越次数。[置换 p 值推导](https://pubmed.ncbi.nlm.nih.gov/21044043/)

`panel_fdr_bh` 仅校正该切片内指定且合格的基因，`screen_fdr_bh` 沿用全切片筛查校正。两者不能择优报告。自动选图不执行此复核。置换假设零假设下点位标签可以交换，同一切片的复核不能代替独立切片或供体验证。

## 空间转录组组织区域比较

选择「空间转录组组织区域比较」，上传原始计数 H5AD，配置空间质控参数，填写 `obs` 中已有的区域标签列、比较区域和参考区域。两个名称与矩阵标注精确匹配。其他区域及未标注点位不参与汇总。每张切片的两个目标区域分别输出原始计数、CPM、筛查前后点位数和总计数。 [Bioconductor 空间域分析](https://bioconductor.org/books/3.22/OSTA/pages/mult-diff-spatial-patterns.html)

要做差异分析，另上传 UTF-8 TSV，表头为 `section_id`、`donor_id`，一行一张切片并覆盖 H5AD 内的所有切片。若同一供体有多张切片，使用相同的供体编号。每张切片的两个区域都达到最低点位数（默认各 20）才整张纳入模型。同一供体同一区域的合格切片先合并原始计数，每位供体贡献一对区域计数。至少需要 3 位独立供体，以 `~pair_id + condition` 拟合 PyDESeq2。若没有映射或合格供体不足，仍输出逐切片汇总。 [DESeq2 配对设计](https://bioconductor.org/packages/release/bioc/vignettes/DESeq2/inst/doc/DESeq2.html)

ZIP 提供切片计数及 CPM、区域覆盖图及 SVG、模型记录，并在完成配对检验时附供体伪批量矩阵、火山图和可供下游富集的 `differential.csv`。正 log₂ 倍数变化表示比较区域表达较高。区域表达差异可包含细胞组成差异。

MCP 调用 `prepare_spatial_region_comparison`。省略参数可创建教学计划。默认审阅连接可通过 `source_job_id` 引用已完成的真实空间质控任务，提供 `region_column`、`comparison`、`reference`，以及可选的 `donors_tsv` 和 `min_spots`。经网页确认后运行，从 `get_job` 获取摘要和下载链接。计算主机使用 `.[spatial,bulk]`。

## 人类 VCF 变异概览

在工作台选择「人类 VCF 变异概览」。上传 UTF-8 的 `.vcf` 或 gzip、BGZF 压缩的 `.vcf.gz`，支持 VCFv4.1 至 VCFv4.5 和仅含位点的 VCF。上传上限为 8 MiB，解压上限为 32 MiB，最多 128 个样本、100,000 条记录和 200 万个样本数据单元。较大的全基因组 VCF 可使用待分析的染色体或区域子集。样本请使用唯一编码。 [GA4GH VCF 规范](https://samtools.github.io/hts-specs/VCFv4.5.pdf)

报告按记录汇总人类主染色体和线粒体上的序列型变异类型与分布。多等位记录计一次，等位基因类型不同时归为 `MIXED`。参考块、含符号或其他非序列 ALT 的记录，以及其他 contig 分别计入排除数。染色体名称统一为 `1`–`22`、`X`、`Y` 和 `MT`，POS 沿用输入的 1 基坐标。样本缺失率以筛选前、含 `GT` 字段的纳入记录为分母，部分缺失如 `0/.` 也计为缺失。

筛选表可选仅保留 `FILTER=PASS`，也可填写最低 `QUAL`。启用最低 QUAL 后，缺少 QUAL 的记录会被筛除。结果包 `vcf-overview.zip` 包含 HTML 报告、PNG 与 SVG 分布图、逐样本 CSV、筛选后的变异 TSV、输入校验值与纳入统计。计算主机使用 `.[plots]`。

MCP 调用 `prepare_vcf_overview`。无参数可创建教学示例，`pass_only` 和 `min_qual` 可选。默认审阅连接可通过 `vcf_text` 提供最多 512 KiB 的完整公开 VCF 文本。自有文件和压缩文件可从网页上传。经 `review_url` 审阅并确认后运行，随后通过 `get_job` 取得摘要和下载链接。

GitHub Actions 使用公开的 1000 Genomes 线粒体 VCF 子集，与 HTSlib 对照坐标、REF、ALT 和基因型缺失统计。 [公开测试数据](https://github.com/sgkit-dev/bio2zarr/blob/250c88b3c9e110c04a6b132cbc956c9cd8799464/tests/data/vcf/1kg_2020_chrM.vcf.gz)

## ChIP-seq 窄峰检测

在网页打开已完成的 ChIP 比对任务，点击「用比对结果做 ChIP-seq 峰检测」，再填写匹配的 Input 对照比对任务编号。也可以直接选择「ChIP-seq 窄峰检测」。两个样本均须使用同一 GRCh38 参考及同一单端或双端布局。本流程仅在 GRCh38 的 1–22 号常染色体上调用窄峰，每次分析一对样本。计算主机安装 `.[read-alignment]`，并在 PATH 提供 `macs3`。

MACS3 默认 q 值阈值为 0.05，使用 `hs` 有效基因组大小。纳入 MAPQ ≥20 的主比对，排除已标记重复和质控失败记录。双端使用正插入长度的正确配对主记录代表片段，上限 2,000 bp。单端按 5′ 端延伸，默认 150 bp，可设为 50 至 500 bp。MACS3 在同坐标只保留一个输入。选择「教学示例」可用内置的小型合成数据体验。 [MACS3 callpeak 手册](https://macs3-project.github.io/MACS/docs/callpeak.html)

输出包含 `chip-peaks.narrowpeak`、图和简报。已有候选峰时，可点击「注释这些窄峰」继续准备 GRCh38 峰注释，或下载 narrowPeak 用于区间交集与覆盖。MCP 调用 `prepare_chipseq_peaks`，传入 `treatment_job_id` 和 `control_job_id`，打开 `review_url` 确认后通过 `get_job` 获取摘要和文件。用 `prepare_peak_annotation(source_job_id=…)` 可引用已完成的真实窄峰任务。

## bulk ATAC-seq 开放染色质峰检测

在已完成的 GRCh38 双端 ATAC-seq 比对任务中点击「用比对结果做 bulk ATAC-seq 峰检测」。每次处理一个样本，可调 q 值阈值（默认 0.01）。计算主机安装 `.[read-alignment]` 并在 PATH 提供 `macs3`。

工作流使用 GRCh38 的 1–22 号常染色体。提取 MAPQ ≥20、正确配对且主记录的正插入长度不超过 2,000 bp 的片段，排除已标记重复和质控失败记录后按染色体、起点、终点去重。MACS3 以有效基因组大小 `hs` 及 BEDPE 片段边界调用峰。这里使用完整片段，无需 Tn5 切点偏移。 [MACS3 callpeak 手册](https://macs3-project.github.io/MACS/docs/callpeak.html)

输出包含 `atac-peaks.narrowpeak`、片段长度 TSV、对比图和简报。FRiP 在这里指去重后与任意峰至少相交 1 bp 的片段比例。分母为实际用于调用峰的片段，峰之间的重叠不会重复计数。结果可接续 GRCh38 峰注释。MCP 调用 `prepare_bulk_atac_peaks(source_job_id)`，通过 `review_url` 确认后用 `get_job` 获取结果。省略任务编号可准备合成教学示例。

## 多样本 ATAC-seq 共识峰与计数矩阵

在网页选择「多样本 ATAC-seq 共识峰与计数矩阵」，添加 2 至 16 个使用同一 GRCh38 参考的 ATAC-seq 峰检测任务。也可从某个峰任务点击「加入 ATAC-seq 共识峰分析」。按任务顺序填写样本编号，或接受默认的 S01、S02 等。计算主机复用 `.[read-alignment]`。

每个参考位置由覆盖该位置的样本数决定是否保留。同一样本内重叠的峰只贡献一次支持。默认要求至少 2 个样本支持，并合并保留下来的相邻区间。对每个样本重用其比对结果，采用单样本 ATAC 流程相同的片段过滤与去重方式。一个片段相交多个共识峰时会分别进入各峰的计数，样本 FRiP 只计一次。 [BEDTools 多样本区间交集定义](https://bedtools.readthedocs.io/en/latest/content/tools/multiinter.html)

下载 `atac-consensus.bed`、`atac-counts.tsv` 和 `atac-consensus-samples.tsv` 查看共识峰、原始计数及样本统计。也可直接从结果页创建峰注释。MCP 使用 `prepare_atac_consensus`，传入 `source_job_ids`，可选 `min_samples` 和同顺序的 `sample_ids`。在 `review_url` 确认后，用 `get_job` 获取下载链接。省略来源可准备双样本合成示例。

## 两组 ATAC-seq 差异可及性

打开一项已完成的多样本 ATAC-seq 共识峰任务，点击「用此矩阵做差异可及性分析」。上传 UTF-8 样本分组 TSV 并填写比较组与参考组。分组表须包含 `sample_id` 和 `group`，样本编号与矩阵列一一对应。每组至少 3 个生物学重复，总数最多 16 个样本。可加 `pair_id` 或 `batch`。使用配对设计时，每对在两个条件下各有一个样本，至少 3 个完整配对。

计算主机安装 `.[bulk]`。PyDESeq2 对共识峰原始片段计数拟合负二项模型，采用正计数大小因子、Wald 检验和 BH 校正。一个峰须在至少 3 个样本中达到 10 个片段，过滤后可检验 20 至 50,000 个峰。显著性使用 FDR ≤ 0.05。正 log₂ 倍数变化表示比较组相对参考组的可及性升高。 [DESeq2 方法论文](https://doi.org/10.1186/s13059-014-0550-8)

输出 `atac-differential-peaks.tsv`、火山图与 HTML 简报。峰表按峰编号关联 GRCh38 的 0 基半开坐标，保留低计数或无法估计的峰并标记状态。MCP 使用 `prepare_atac_differential`，提供 `source_job_id`、`groups_tsv`、`comparison` 和 `reference`。省略参数可准备合成示例。打开 `review_url` 确认运行，再用 `get_job` 获取摘要和结果。

## 人类表观组峰注释

在工作台选择「人类表观组峰注释」。上传 **GRCh38（hg38）** 的 ATAC-seq 或 ChIP-seq 峰文件。支持 BED、narrowPeak、broadPeak 和相应 gzip 文件，上传最多 8 MiB，解压最多 32 MiB，最多 200,000 个峰。输入前三列为染色体、起点和终点，第四列可提供峰名称。区间使用 BED 的 0 基半开坐标，分类使用整个峰区间。 [BED 格式规范](https://samtools.github.io/hts-specs/BEDv1.pdf) · [UCSC 的 narrowPeak 与 broadPeak 格式](https://genome.ucsc.edu/FAQ/FAQformat.html)

计算主机取得固定版本的 UCSC GENCODE v47 Basic 转录本参考。先判断峰是否与任意 TSS 的上下游各 2 kb 范围相交，再按峰是否与任意转录本跨度相交划分基因体或基因间。其他 contig 或缺少转录本参考时单列。每个峰另报告最近 TSS、对应基因名和转录本。峰覆盖 TSS 时距离为零，负值表示该峰在对应转录本上游。同距时优先取较小的 TSS 坐标，同坐标按转录本编号选取。 [GENCODE v47](https://www.gencodegenes.org/human/release_47.html) · [ChIPseeker 峰注释方法](https://bioconductor.org/packages/release/bioc/vignettes/ChIPseeker/inst/doc/ChIPseeker.html)

下载 `peak-annotation.zip` 可取得逐峰 TSV、各染色体分类计数、HTML 报告、PNG 与 SVG 分布图、参考版本和校验值。计算主机使用 `.[plots]`。GitHub Actions 使用 10x 公开人类 PBMC ATAC 峰文件对照区间和最近 TSS。 [公开 PBMC 数据说明](https://stuartlab.org/signac/articles/pbmc_vignette.html)

MCP 调用 `prepare_peak_annotation`。无参数可创建教学示例。默认审阅连接可以通过 `bed_text` 提交最多 512 KiB 的 GRCh38 BED 文本，完整峰文件和压缩文件可以从网页上传。打开 `review_url` 确认后运行，通过 `get_job` 获取计数摘要与下载链接。

## 微生物组组成与多样性分析

在工作台选择「微生物组组成与多样性分析」，上传同一分类层级的物种丰度表和样本分组表。两表均可使用 UTF-8 CSV 或 TSV。丰度表首列为 `species_id`、`taxon_id` 或 `feature_id`，其余各列为样本。支持非负计数或相对丰度，用零表示未检出。每个样本须有正的丰度总和。分组表的列为 `sample_id` 和 `group`，与丰度表样本列一一对应。支持 2 至 128 个样本、2 至 8 组，最多 20,000 个物种和 500,000 个数值。文件大小上限分别为 4 MiB 和 16 KiB。

每个样本先按丰度总和转换为相对丰度。组成图按组展示平均相对丰度最高的至多 8 个物种，余下物种合计显示。α 多样性包含观测物种数和以自然对数计算的 Shannon 指数。β 多样性使用 Bray–Curtis 距离和 PCoA。图中轴占比以正惯量为分母，运行记录包含负惯量与正惯量之比。组间概览提供各组 α 多样性中位数以及组内、组间平均距离。样本相互独立且可交换时，可选全局单因素 PERMANOVA，每组至少 3 个样本，固定随机种子并置换 999 次。观测物种数受测序深度和检出阈值影响，PERMANOVA 结果也受组内离散度影响。 [Shannon 指数](https://scikit.bio/docs/latest/generated/skbio.diversity.alpha.shannon.html) · [Bray–Curtis 距离](https://docs.scipy.org/doc/scipy/reference/generated/scipy.spatial.distance.braycurtis.html) · [PERMANOVA](https://scikit.bio/docs/latest/generated/skbio.stats.distance.permanova.html)

下载 `microbiome.zip` 可取得 HTML、PNG 与 SVG 组成和多样性图、逐样本 α 指标、Bray–Curtis 距离矩阵、PCoA 坐标、组间汇总及运行记录。计算主机使用 `.[expression,study]`。GitHub Actions 使用公开粪便微生物组数据复核统计结果，并实际通过浏览器上传、确认和下载。 [公开数据论文](https://pubmed.ncbi.nlm.nih.gov/42424147/)

MCP 调用 `prepare_microbiome_overview`。无参数可创建教学示例。默认审阅连接可通过 `abundance_table` 和 `groups_table` 提供 CSV 或 TSV 文本，分别最多 512 KiB 和 16 KiB。样本相互独立且可交换时，可传 `permanova: true`。打开返回的 `review_url` 确认运行，通过 `get_job` 获取摘要和下载链接。

## 测序样本清单批处理

在 Linux 计算主机上配置 `BIOAGENT_BATCH_INPUT_DIR` 为绝对路径。建议由主机管理员将允许分析的文件放入专用只读目录。网页服务和 MCP 使用同一个输入目录、参考设置和作业目录。清单路径以输入目录为起点，仅允许普通 FASTQ/FASTQ.gz 文件。路径不会出现在公开计划、结果摘要或下载清单中。批次每次串行运行 1 至 32 个同布局样本，单文件最多 2 GiB，展开最多 8 GiB。

在网页选择「测序样本清单批处理」，选择 RNA-seq 或 bulk ATAC-seq，上传 UTF-8 TSV 并填写预建参考编号。RNA-seq 使用 `BIOAGENT_HISAT2_REFERENCE_DIR` 中的 HISAT2 索引和配套 GTF。ATAC-seq 使用 `BIOAGENT_BOWTIE2_REFERENCE_DIR` 中的 GRCh38 Bowtie 2 索引，并要求双端数据。计算主机安装 `.[read-alignment]` 和对应工具。需要去接头时，额外安装 `.[fastq-clean]` 并填写每端的接头。留空表示文件已清洗。

```tsv
sample_id	r1	r2
S01	project/S01_R1.fastq.gz	project/S01_R2.fastq.gz
S02	project/S02_R1.fastq.gz	project/S02_R2.fastq.gz
```

单端 RNA-seq 的清单只保留 `sample_id` 和 `r1` 两列。批次页面逐样本显示状态、进度和结果。RNA-seq 输出可用于多样本计数矩阵，ATAC-seq 的峰任务可用于共识峰。失败项不会阻止后续样本。修复失败文件或主机环境后，点击「仅重试失败样本」，再确认新任务。重试用原参数与文件路径，包含原批次中失败的样本，并提供返回原批次的入口。提交同一批次的重试会打开已经建立的重试任务。

MCP 使用 `prepare_sequencing_batch` 提交 `manifest_tsv`、`pipeline`（`rna-seq` 或 `atac-seq`）和 `reference_alias`，可选填 `strand`、`adapter_r1`、`adapter_r2`。打开 `review_url` 确认后，调用 `get_job` 查看逐样本状态。用 `prepare_failed_batch_retry` 创建只包含失败样本的重试计划。

## FASTQ 读段质控

选择「FASTQ 读段质控」，上传一份 Phred+33 的 `.fastq`、`.fq` 或相应 gzip 文件。上传上限 16 MiB，解压上限 64 MiB，单条读段最多 100,000 个碱基。支持序列或质量换行的 FASTQ。R1 和 R2 分别提交，可分别下载报告。 [FASTQ 格式与质量编码](https://biopython.org/docs/latest/api/Bio.SeqIO.QualityIO.html)

报告包含读段数、总碱基数、读长分布、GC 和 N 比例、平均 Phred 质量及 Q20/Q30。GC 以 A/C/G/T 为分母，N 和 Q20/Q30 以全部碱基为分母。逐位置统计展示前 300 个位置，并列出各位置覆盖的读段数。下载 `fastq-qc.zip` 可取得 HTML 简报、PNG 和 SVG、读长与逐位置 CSV 和运行记录。计算主机使用 `.[plots]`。 [FastQC 逐位置质量说明](https://www.bioinformatics.babraham.ac.uk/projects/fastqc/Help/3%20Analysis%20Modules/2%20Per%20Base%20Sequence%20Quality.html)

MCP 调用 `prepare_fastq_qc`。省略输入可用教学数据，默认审阅连接可传入 `fastq_text` 或 `fastq_gzip_base64`，原始输入或 Base64 解码后的 gzip 文件最多 512 KiB。打开 `review_url` 确认后，用 `get_job` 获取摘要和下载链接。GitHub Actions 实测网页和 MCP，并将统计与 Biopython 解析结果核对。

## FASTQ 清洗

在网页选择「FASTQ 清洗」和「上传文件」。单端上传一份文件，双端上传 R1 和 R2，读段 ID 与顺序须对应。支持 Phred+33 的 `.fastq`、`.fq` 及 gzip 格式，每份文件上传上限 16 MiB、解压上限 64 MiB。为每端填写文库实际使用的 3′ 接头，允许 8 至 100 个 A/C/G/T 字符。计算主机安装当前版本的 `.[fastq-clean]`。

Cutadapt 以 Q20 为默认 3′ 端修剪阈值，进行接头匹配（最短重叠 8 bp，最大错误率 10%），再按清洗后读长及每碱基平均预期错误率过滤。最短读长默认 30 bp，平均预期错误率上限为 1%。质量阈值和最短读长可调整。双端任一端触发过滤时会丢弃整对。 [Cutadapt 使用说明](https://cutadapt.readthedocs.io/en/stable/guide.html) · [Martin 2011](https://doi.org/10.14806/ej.17.1.200)

下载 `fastq-cleaning.zip` 可取得清洗后的 `cleaned.fastq.gz` 或 `cleaned-r1.fastq.gz`、`cleaned-r2.fastq.gz`，以及 HTML 简报、质控图、清洗前后汇总表、逐位置质量 CSV 和运行记录。报告列出各端的读段数、碱基数、平均读长、GC、N、平均 Phred 和 Q20/Q30。

MCP 调用 `prepare_fastq_cleaning`。单端提供 `r1_text` 或 `r1_gzip_base64` 及 `adapter_r1`。双端再加 `r2_text` 或 `r2_gzip_base64` 及 `adapter_r2`。默认审阅连接的输入上限为每端 512 KiB（文本或 Base64 解码后的 gzip）。省略输入运行双端教学示例。打开 `review_url` 确认后，再用 `get_job` 获取清洗摘要和下载链接。

## 短读段参考基因组比对

在网页打开已完成的 FASTQ 清洗任务，点击「用清洗结果做参考基因组比对」。也可以单独选择「短读段参考基因组比对」，上传清洗后的单端 FASTQ，或按原始顺序提供 R1 和 R2。读段文件支持 gzip，每份上传上限 16 MiB、解压上限 64 MiB。工作台在计算主机运行任务前要求确认。

可上传 `.fa`、`.fasta`、`.fna` 或对应的 gzip，上传上限 8 MiB、解压上限 64 MiB。全基因组参考可使用计算主机预建的 Bowtie 2 索引。计算主机安装 `.[read-alignment]`，在 PATH 提供 `bowtie2` 和 `bowtie2-build`。设置 `BIOAGENT_BOWTIE2_REFERENCE_DIR` 指向索引目录。六个索引文件放在同一目录，文件前缀作为网页或 MCP 的索引编号。例如，`GRCh38.1.bt2` 等索引文件对应编号 `GRCh38`。索引由计算主机管理员准备。 [Bowtie 2 索引与比对手册](https://bowtie-bio.sourceforge.net/bowtie2/manual.shtml)

结果含 `alignment.bam`、`alignment.bam.bai` 和简要比对报告。报告按主记录给出读段数、比对率和 proper pair 读段数，双端每端分别计数。采用 Bowtie 2 端到端 DNA 比对、FR 方向和 1,000 bp 双端插入片段上限。排序使用参考坐标。 [SAMtools 排序说明](https://www.htslib.org/doc/samtools-sort.html)

MCP 调用 `prepare_read_alignment`。用 `source_job_id` 引用清洗结果，或提供各端的 `r1_text`、`r2_text` 或 `r1_gzip_base64`、`r2_gzip_base64`，每端上限 512 KiB。参考用 `reference_fasta`（ASCII 文本，最多 512 KiB）或 `reference_alias`。不带参数可生成教学示例。打开 `review_url` 确认，再用 `get_job` 获取比对摘要与 BAM、BAI 下载链接。

## BAM 深度与覆盖质控

打开已完成的短读段比对任务，点击「用比对结果做覆盖质控」。也可选择「BAM 深度与覆盖质控」并填写已完成的比对任务编号。工作流直接读取原任务的坐标排序 BAM。也可试用教学示例。计算主机复用 `.[read-alignment]` 中的 pysam 与 Matplotlib。

下载 `bam-coverage.csv` 可查看每条参考序列的长度、平均深度、达到 1×、10×、30× 的碱基数与比例。简报按所有参考序列合计，包含深度为零的参考碱基。图展示长度最大的 15 条参考序列。统计排除未比对、次要、补充、重复和质控失败的记录，计入有碱基对齐的 CIGAR 区间。双端重叠计为两次。 [SAMtools depth 统计规则](https://www.htslib.org/doc/samtools-depth.html)

默认 MCP 审阅连接可调用 `prepare_bam_coverage(source_job_id)`。省略编号可准备教学示例。在 `review_url` 确认后，调用 `get_job` 获取摘要与下载链接。

## 单样本胚系小变异检测

打开已完成的人类基因组 DNA 比对任务，点击「用比对结果检测小变异」。也可选择该工作流并填写原比对任务编号。计算主机复用 `.[read-alignment]`，并在 PATH 中提供 `bcftools`。若原任务用上传的 FASTA，工作流会复用并核对文件摘要。若用预建索引，请由管理员在索引目录放置构建该索引所用的同前缀 `.fa` 和 `.fa.fai`。工作流会核对参考序列编号及长度。

BCFtools 对 1–22 或 chr1–chr22 常染色体作单样本二倍体调用。最低 MAPQ、碱基质量均为 20，每位点最大输入深度 250。保留规范化的 SNP 与长度差最多 50 bp 的简单 INDEL，输出 `small-variants.vcf.gz`、Tabix 索引及报告。可将 VCF 下载后上传到「人类 VCF 变异概览」。结果供科研探索。 [BCFtools 使用手册](https://samtools.github.io/bcftools/bcftools.html)

MCP 调用 `prepare_germline_variants(source_job_id)`。省略编号可准备教学示例。通过 `review_url` 确认后，用 `get_job` 获取候选 SNP、INDEL 数和下载链接。

## bulk RNA-seq 基因计数

打开一项已完成的 RNA-seq FASTQ 清洗任务，点击「用清洗结果做 RNA-seq 基因计数」。填写样本编号并按文库协议选择非链特异、正向或反向链特异。填写计算主机的参考索引编号，或上传同一组装的 FASTA 和 GTF。上传文件可用 gzip，每份最多 8 MiB。GTF 的外显子行须有 `gene_id` 和链方向。

计算主机安装 `.[read-alignment]`，在 PATH 提供 `hisat2`、`hisat2-build` 和 Subread 的 `featureCounts`。完整基因组可配置 `BIOAGENT_HISAT2_REFERENCE_DIR`，在目录中放置同前缀的 HISAT2 索引（八个 `.ht2` 或 `.ht2l` 文件）与未压缩的 `.gtf`。前缀即索引编号。经 MCP 引用预建参考时，MCP 和网页服务需要使用同一参考目录。 [HISAT2 手册](https://daehwankimlab.github.io/hisat2/manual/) · [featureCounts 计数说明](https://subread.sourceforge.net/featureCounts.html)

结果包含 `rna-gene-counts.tsv`（`feature_id` 加一个样本列，保留零计数基因）、`rna-assignment.tsv`、图和报告。单端按读段计数，双端要求两端均比对并按片段计数。每次处理一个样本。做两组差异分析时，从相同参考和参数生成各样本计数，再用「多样本 RNA-seq 计数矩阵」按基因编号合并，准备分组表后可接续差异分析。

MCP 调用 `prepare_rna_gene_counts`，传入清洗任务的 `source_job_id`，以及 `reference_alias` 或 `reference_fasta` 和 `annotation_gtf`。文本每项最多 512 KiB。用 `sample_id` 指定输出列名，`strand` 可填 `unstranded`、`forward` 或 `reverse`。省略任务和参考可运行教学案例。使用 `review_url` 确认任务，并通过 `get_job` 获取摘要与结果。

## 多样本 RNA-seq 计数矩阵

在网页选择「多样本 RNA-seq 计数矩阵」，从最近的计数任务添加样本，或填写任务编号。也可在某个已完成的计数任务里点击「加入多样本计数矩阵」。支持 2 至 32 个不同样本，须使用相同参考、注释、链特异性和同一种单端或双端布局。使用上传参考时，各批次须复用相同的 FASTA 和 GTF 文件。预建索引升级时请使用新的索引编号。全体样本的基因编号集合必须相同。矩阵按基因编号匹配、按选择顺序排列样本列，保留全零基因。

任务输出 `rna-count-matrix.tsv`、`rna-matrix-samples.tsv`、图和简报。矩阵文件最多 32 MiB。由任务结果点击「用此矩阵做差异表达」，上传匹配样本的分组 TSV 并填写比较方向。现有差异表达支持 4 MiB 以内的计数矩阵、6 至 32 个样本以及 20 至 20,000 个人类 Ensembl 基因。独立组每组须至少有 3 个生物学重复。较大的矩阵可下载后按实验设计整理，再从差异表达入口上传。

MCP 用 `prepare_rna_count_matrix(source_job_ids)` 准备合并，确认运行后调用 `get_job` 获取汇总和文件。用 `prepare_bulk_differential_expression` 提供合并任务的 `source_job_id`、`groups_tsv`、`comparison` 和 `reference`，可继续准备差异表达。

## 目标基因共表达分析

选择「目标基因共表达分析」，上传 UTF-8 CSV 或 TSV。首列为 `gene_id`、`gene_symbol` 或 `feature_id`，每个基因一行，其余列为样本。文件最多 4 MiB，支持 5 至 128 个样本、20,000 个基因及 500,000 个数值。填入和表中一致的目标基因编号，区分大小写。表达量须已归一化，可使用线性或对数尺度，缺失用空白或 `NA`，零值照常使用。

按基因对各自共同观测的样本计算 Spearman ρ，至少需要 5 个有效样本。每个基因对的有效样本量和计算状态均写入排名表。候选表包含 |ρ| ≥ 0.60 的正、负相关基因，按 |ρ| 从高到低排列。这个阈值用于探索性排序，相关结果可能受样本组成和批次影响。 [SciPy Spearman 说明](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.spearmanr.html) · [RNA-seq 共表达和归一化](https://doi.org/10.1186/s13059-021-02568-9)

结果包括完整排名与候选 CSV、相关系数分布及排名图和 HTML 简报。结果包另附 SVG 和运行记录。计算主机使用 `.[study]`。调用 MCP 工具 `prepare_coexpression` 可用内置样例，也可传入最多 512 KiB 的 `expression_table` 文本及 `target_gene`，在 `review_url` 确认后用 `get_job` 查询。GitHub Actions 在公开 CPTAC 表达数据上核对相关系数并实测两种入口。 [CPTAC 数据研究](https://pubmed.ncbi.nlm.nih.gov/34534465/)

## 转录组与蛋白组联合分析

在工作台选择「转录组与蛋白组联合分析」，上传两张已归一化的丰度 CSV 或 TSV。两张表都以基因标识为首列，推荐用 `gene_id`，每个基因一行，其余列为样本。蛋白数据预先汇总到基因级，两张表使用同一套基因编号或基因符号。样本及基因按标识精确匹配，列和行的排列可以不同。每张表最多 4 MiB、128 个样本、20,000 个基因或 500,000 个数值，至少有 5 个共享样本。允许线性或对数丰度。用空白或 `NA` 表示缺失，蛋白组的未检出零可选作缺失处理。

对两表共有的基因，使用至少 5 个两侧都有观测的样本计算 Spearman ρ。相同丰度用平均秩。ρ ≥ 0.60 的基因进入共同变化候选表。全量表保留每个基因的有效样本数和计算状态。相关性图含逐基因 ρ 分布和一个示例基因的配对丰度秩散点图。结果用于探索跨样本丰度变化。 [Spearman 秩相关](https://docs.scipy.org/doc/scipy/reference/generated/scipy.stats.spearmanr.html) · [CPTAC 联合数据研究](https://pubmed.ncbi.nlm.nih.gov/34534465/)

下载 `multiomics.zip` 可取得全量和候选 CSV、联合 HTML 报告、PNG 与 SVG 图、样本匹配记录、示例配对数值和运行记录。计算主机使用 `.[expression,study]`。GitHub Actions 使用公开 CPTAC 丰度表核对匹配和 ρ，并在 Chrome 实测上传、确认和下载。

MCP 调用 `prepare_multiomics_overview`。无参数可创建教学示例。默认审阅连接可以提供 `rna_table` 和 `protein_table` 两段 CSV 或 TSV 文本，每段最多 512 KiB。蛋白组未检出值编码为零时，可设置 `protein_zero_is_missing: true`。打开返回的 `review_url` 确认运行，通过 `get_job` 获取摘要和下载链接。

## 人类 GWAS 汇总结果概览

在工作台选择「人类 GWAS 汇总结果概览」，上传一个性状、一套检验的人类 GWAS 汇总 CSV 或 TSV，支持 gzip。每份文件最多 16 MiB，解压最多 64 MiB，最多 500,000 行检验记录。表头使用 `chromosome`、`base_pair_location` 和 `p_value` 或 `neg_log_10_p_value`，`variant_id` 可选。也识别 `CHR`、`BP` 或 `POS`、`P`、`SNP` 或 `ID`。位置采用输入的 1 基坐标。染色体使用 1–22、X、Y 或 MT，可带 `chr` 前缀。数字 23、24 表示 X、Y。`chromosome` 列中的 25 采用 GWAS Catalog 约定表示 MT，`CHR` 或 `CHROM` 列中的 26 采用 PLINK 约定表示 MT。 [GWAS Catalog 汇总统计规范](https://www.ebi.ac.uk/gwas/docs/methods/summary-statistics/) · [PLINK 2.0 格式文档](https://www.cog-genomics.org/plink/2.0/formats)

用同一份有效检验绘制 Manhattan 图和 Q–Q 图。Q–Q 参考分位点使用 R `ppoints` 的约定，应提供完整的未按 P 值筛选的检验集合。两种 P 值列都出现时使用负对数列。缺失 P 和原始 P = 0 的行单独计数。原始 P = 0 时可改用负对数列提供对应值，非常小的正 P（如 `1e-420`）可直接保留。默认用 P ≤ 5 × 10⁻⁸ 标出常见变异 GWAS 的参考阈值，可按研究调整。各行独立列入阈值内检验表，同一坐标可有多条记录。 [qqman 方法论文](https://joss.theoj.org/papers/10.21105/joss.00731) · [R ppoints](https://stat.ethz.ch/R-manual/R-devel/library/stats/html/ppoints.html) · [GWAS 参考阈值研究](https://pmc.ncbi.nlm.nih.gov/articles/PMC4970684/)

下载 `gwas-overview.zip` 可取得 PNG 和 SVG 图、逐染色体统计、阈值内位点 TSV、Q–Q 坐标、HTML 报告和运行记录。计算主机使用 `.[plots]`。GitHub Actions 用 qqman 公开模拟数据与 R 对照，并实测网页上传下载和 MCP stdio。

MCP 调用 `prepare_gwas_overview`。省略 `summary_table` 时使用教学数据。默认审阅连接可传入最多 512 KiB 的 CSV 或 TSV 文本以及可选的 `p_threshold`。打开返回的 `review_url` 确认，再用 `get_job` 查询摘要和结果链接。

## 人类拷贝数变异分段概览

在工作台选择「人类拷贝数变异分段概览」，上传已有的 log₂ 归一化拷贝数分段 SEG、CSV 或 TSV。也支持同格式的 TXT 和 gzip 文件。每份上传最多 16 MiB，解压最多 64 MiB，最多 1,000 个样本和 200,000 个分段。表头使用 `sample_id,chromosome,start,end,segment_mean`，兼容 cBioPortal 的 `ID,chrom,loc.start,loc.end,seg.mean` 和 GDC 的 `GDC Aliquot,Chromosome,Start,End,Segment_Mean`。样本编号使用字母和数字开头，支持点、下划线、短横线和冒号。 [GDC 拷贝数分段说明](https://docs.gdc.cancer.gov/Data/Bioinformatics_Pipelines/CNV_Pipeline/) · [cBioPortal SEG 格式](https://docs.cbioportal.org/file-formats/#segmented-data)

所有分段使用同一人类参考组装，坐标为 1 基闭区间，包含终点。允许无序输入。同一样本同一染色体的相邻分段共用一个端点时，该碱基计入前段。导出表保留原始和有效起点。超过一个碱基的重叠或全段被覆盖时，系统提示检查相应行。染色体支持 1–22、X、Y、MT，可加 `chr` 前缀。采用对称 log₂ 阈值，默认 0.20。达到正阈值的是增益，达到负阈值的是缺失，其余为中性。 [IGV SEG 说明](https://igv.org/doc/desktop/FileFormats/DataTracks/#seg) · [CINmetrics 方法论文](https://pmc.ncbi.nlm.nih.gov/articles/PMC10143595/)

分段长度按终点减有效起点加 1。各样本以自己实际覆盖的碱基数为分母，逐染色体统计以该染色体在所有样本中的覆盖碱基数加总为分母。下载 `cnv-overview.zip` 可取得逐分段分类、逐样本与逐染色体统计、PNG 和 SVG 覆盖图、HTML 报告以及运行记录。计算主机使用 `.[plots]`。GitHub Actions 实测网页与 MCP，并用 R 对照公开 TCGA 分段。 [TCGA-ACC 公开研究](https://gdc.cancer.gov/about-data/publications/acc_2016)

MCP 调用 `prepare_cnv_overview`。省略 `segment_table` 时用教学数据，默认审阅连接支持最多 512 KiB 的 SEG、CSV 或 TSV 文本和可选的 `threshold`。打开 `review_url` 确认后，用 `get_job` 查看摘要及下载链接。

## 基因组区间交集与覆盖

在工作台选择「基因组区间交集与覆盖」，上传 A、B 两份同一参考组装的 BED、narrowPeak、broadPeak 或对应的 gzip 文件。每份上传最多 8 MiB，解压最多 32 MiB，最多 200,000 条记录。前三列为染色体、0 基起点和半开终点，坐标最多 9 位。染色体名称精确匹配（例如 `chr1` 和 `1` 分开计），输入可未排序。按前三列所定义的完整区间比较，忽略链和其他列。 [BED 格式规范](https://samtools.github.io/hts-specs/BEDv1.pdf)

相交至少 1 bp 即标记为重叠。逐区间表保留两侧的源文件行号、覆盖碱基数和覆盖比例。同一组内重叠的区间先合并再统计基因组覆盖，避免重复计算碱基。Jaccard 为交集碱基数除以并集碱基数。下载 `interval-overlap.zip` 可取得交集 BED、逐区间 TSV、逐染色体 CSV、覆盖图（PNG 和 SVG）、HTML 报告以及运行记录。计算主机使用 `.[plots]`。GitHub Actions 使用公开 GRCh38 区间集对照 BEDTools，并实测网页和 MCP。 [BEDTools 方法论文](https://pubmed.ncbi.nlm.nih.gov/20110278/) · [BEDTools 覆盖计算](https://bedtools.readthedocs.io/en/stable/content/tools/coverage.html)

MCP 调用 `prepare_interval_overlap`。无参数可用教学数据。默认审阅连接可以提供 `bed_a` 和 `bed_b` 两段 UTF-8 BED 文本，每段最多 512 KiB。打开返回的 `review_url` 确认，再用 `get_job` 查看摘要和下载链接。

## 生存分析

在工作台选择「生存分析」，上传 UTF-8 CSV 或 TSV 随访表和样本分组表，每表最多 2 MiB、20,000 行样本。随访表包含 `sample_id,time,event`，分组表包含 `sample_id,group`。每个独立研究个体一行，使用去标识的编号，同一个体在两张表使用相同编号。随访时长为 0 至 10^12 之间的数值，所有人使用相同起点和单位。事件列采用 1（事件已发生）和 0（右删失）。样本标识区分大小写。列顺序与行顺序可不同，额外列忽略。分组名称支持中文。

只分析两表匹配的样本，计划和报告给出两侧独有样本数。匹配样本须包含 2 至 6 组。输出各组 Kaplan–Meier 阶梯曲线、右删失标记和在险人数，报告列出样本量、事件数、删失数和中位生存时长。中位时长取曲线首次达到或低于 50% 的时点。对所有组进行一次总体 log-rank 检验，给出 χ²、自由度及渐近 P 值。右删失个体计入同一时点的事件前风险集。全为删失或可比较风险集不足时，报告仍提供曲线并标明检验状态。 [Kaplan–Meier 原论文](https://doi.org/10.1080/01621459.1958.10501452) · [Mantel 的 log-rank 论文](https://pubmed.ncbi.nlm.nih.gov/5910392/) · [R survival 方法文档](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/survdiff.html)

下载 `survival.zip` 可取得 HTML 报告、PNG 和 SVG 曲线、逐时间点 CSV、检验 CSV 和运行记录。计算主机使用 `.[study]`。GitHub Actions 使用 R `survfit` 和 `survdiff` 复核公开随访数据的结果，并实测 Chrome 和 MCP stdio。 [NCCTG 公开随访样本](https://stat.ethz.ch/R-manual/R-devel/library/survival/html/lung.html)

MCP 调用 `prepare_survival_analysis`。无参数时创建教学任务。默认审阅连接可传入 `followup_table` 和 `groups_table`，每段 CSV 或 TSV 文本最多 512 KiB。在返回的 `review_url` 确认任务，通过 `get_job` 查看统计摘要和结果链接。

## 通过其他智能体发起

在计算主机上的同一虚拟环境中额外安装 `.[mcp]`。在支持标准输入输出 MCP 的客户端配置 `ssh` 为命令，参数使用 `-T`、计算主机的 SSH 别名和计算主机上 `bioagent-mcp` 的绝对路径。预先完成主机指纹和 SSH 认证，确保连接可以无交互启动。网页服务与 MCP 使用相同运行账户及作业目录。 [MCP stdio 规范](https://modelcontextprotocol.io/specification/2026-07-28/basic/transports/stdio)

默认的 MCP 可列出能力、创建待确认的教学分析计划和查询任务。可在网页确认计划，完成后在聊天查看教学任务摘要。`find_transcriptomics_tools` 提供 DESeq2、PyDESeq2、limma、Scanpy、Seurat 和 GSEApy 的安装指引。实际安装在选定的运行环境里按各自的指引完成。

### 在腾讯 WorkBuddy 桌面端执行教学任务

WorkBuddy 的自定义连接器可以用 `stdio` 启动 `ssh.exe`。SSH 将 MCP 消息传给 5090 上的 BioAgent，任务和结果都存在计算主机上。WorkBuddy 可在对话里提交教学任务并查询完成状态和摘要。下载文件时打开网页，并保持前面的 SSH 端口转发。 [WorkBuddy 连接器规范](https://open.workbuddy.cn/docs/connector)

1. 在计算主机的 Python 3.12 项目环境中安装 MCP 和分析依赖。在项目目录运行 `.venv/bin/python -m pip install --only-binary=:all: '.[trajectory,expression,bulk,plots,study,mcp,singlecell,spatial,pathways,singlecell-cluster]'`，记录 `.venv/bin/bioagent-mcp` 的绝对路径。
2. 在用户电脑上配置 SSH 别名 `bioagent-5090`。如果走公司已有的本机转发，让别名指向该转发地址和端口。经独立渠道核对主机指纹，并为有权访问服务器的用户配置 SSH 密钥或代理。用 `ssh -o BatchMode=yes -o StrictHostKeyChecking=yes -T bioagent-5090 hostname` 检查该别名能无交互登录，输出应为计算主机名。私钥、密码留在各自的认证渠道。
3. 在 WorkBuddy 依次打开「专家 · 技能 · 连接器」→「连接器」→「自定义连接器」→「添加 MCP」。在 `mcpServers` 中加入[连接器示例](../examples/workbuddy/mcp.example.json)中的 `bioagent-5090` 条目，把 `/home/bioagent/app/.venv/bin/bioagent-mcp` 换成实际绝对路径。示例给出 Windows OpenSSH 的标准路径，如果系统位置不同也应替换。保存并完成 WorkBuddy 的信任确认。 [腾讯桌面端配置指引](https://docs.ardot.tencent.com/ardot-mcp/ide-integration.html#workbuddy)
4. 当计算主机管理员授权对话内提交教学任务时，保留示例末尾的 `--allow-teaching-submit 5090` 两个参数，其中 `5090` 要与上一步核对的主机名一致。移除这两个参数即可采用默认的网页确认流程。可选[配套 Skill](../examples/workbuddy/bioagent-trajectory/SKILL.md)用于提示 WorkBuddy 如何使用工具。WorkBuddy 版本和企业策略可能影响能否使用自定义连接器。

配置后可试「在 5090 上用教学数据画一张演示版折线图」「在 5090 上运行教学 RNA-seq 差异表达」或「告诉我如何安装 Scanpy」。绘图用 `prepare_table_plot` 选择图形和版式，再用 `submit_teaching_analysis` 提交。自带文件从网页选择并提交。使用已有连接器时，重新连接以刷新工具列表。 [绘图 Skill](../.agents/skills/bioagent-scientific-plot/SKILL.md) · [WorkBuddy Skill 上传说明](https://www.workbuddy.cn/docs/workbuddy/From-Beginner-to-Expert-Guide/Function-Description/Skills-Market#上传技能)
