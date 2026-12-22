# 在自有 Linux 服务器部署 Hsp90 结构分析与对接

该工具包在计算主机上运行 BioAgent 网页和 MCP，提供固定的 2XHT 共晶重对接案例，以及上传人源 Hsp90α N 端结构与 3D 小分子的接触分析和对接。RCSB 参考结构随包提供。首次构建需要拉取镜像及 Python 依赖，建成后可离线分析。

## 启动网页

在装有 Docker Engine 和 Compose v2 的 Linux x86-64 服务器上，将仓库或发布包放到例如 `/srv/bioagent-skills`。从仓库根目录运行：

```bash
docker compose -f deploy/hsp90/compose.yaml up --build -d --wait
docker compose -f deploy/hsp90/compose.yaml exec -T workbench cat /data/web-token
```

第二条命令只在管理员私有终端运行。它显示自动生成的工作台口令。工作台使用 Linux 主机网络，且只监听服务器的 `127.0.0.1:8765`，该端口需空闲。作业和口令保存在 Docker 命名卷中。停止或升级服务时可沿用该卷。 [Docker 主机网络文档](https://docs.docker.com/engine/network/drivers/host/)

在用户电脑确认 SSH 别名 `bioagent-lab` 指向这台服务器，开启转发：

```bash
ssh -NT -o ExitOnForwardFailure=yes -L 127.0.0.1:8765:127.0.0.1:8765 bioagent-lab
```

打开浏览器工作台，使用用户名 `bioagent` 和工作台口令登录。此服务适用于管理员和受信任的小组，同一工作台的用户共享任务列表。 [浏览器工作台](http://127.0.0.1:8765/)

- 选择「人源 Hsp90 · 上传结构与小分子对接」。受体为包含人源 Hsp90α 12–223 残基且重原子齐全的单链 PDB，最多 512 KiB。支持重编号，需先截取 N 端结构域。使用单一构象，保留标准 ATOM 和元素列。程序把口袋映射到上传坐标，并将输出受体统一标为 2XHT 链 A 的编号。水、共晶配体和其他 HETATM 记录会被忽略。
- 上传仅包含一个三维小分子的 ASCII SDF，最多 128 KiB，含 5–50 个重原子。若 SDF 已放置在与受体相同的坐标系，勾选选项统计输入构象接触。单独生成的自由构象可直接对接，报告会展示最高排名姿势的接触。
- 生成计划并确认。任务完成后可直接下载 HTML 报告、预测构象 SDF 和 ZIP。用分子查看器同时打开 ZIP 内的受体 PDB 和预测 SDF，即可查看预测位置。
- 使用公开数据可选择「Hsp90 2XHT 相互作用与重对接」。固定案例额外报告与共晶 C0Y 的重原子 RMSD。

## 接入 WorkBuddy

在 WorkBuddy 的「自定义连接器」添加 [MCP 配置示例](workbuddy.mcp.json)里的 `bioagent-hsp90` 条目。将 SSH 别名、远端 Compose 文件的绝对路径及本机 SSH 程序路径换成实际值。该 Docker 示例使用有权在服务器上管理此 Compose 服务的管理员 SSH 账户。只使用网页的组员通过 SSH 转发和工作台口令登录即可。 [WorkBuddy 连接器规范](https://open.workbuddy.cn/docs/connector)

对话示例

> 用 BioAgent 的 prepare_hsp90_ligand_docking 读取我选定的 PDB 和 SDF 的原始文本，准备 Hsp90 对接，并发给我网页确认链接。我的 SDF 是自由构象，shared_frame 设为 false。

`protein_pdb` 和 `ligand_sdf` 参数是两个文件的完整 ASCII 文本，保留换行和 SDF 的 `$$$$` 终止行。上传经 WorkBuddy 客户端及其工具调用链处理。文件偏大、客户端无法完整传入或资料需留在本组时，可在网页直接上传，之后在 WorkBuddy 中用 `get_job` 和网页显示的任务编号查阅结果。公开案例调用 `prepare_hsp90_case`。

默认在网页确认后执行。WorkBuddy 可以用 `get_job` 按编号读取摘要和下载链接。也可用 `list_workflows` 核对连接。已有 BioAgent 环境可安装 `.[hsp90,mcp]`，沿用原有 `bioagent-web` 和 `bioagent-mcp` 入口。

## 核对结果

- HTML 报告区分实验坐标上的几何接触与模型预测。距离阈值表中的极性近邻属于几何证据。
- 上传模式的 ZIP 包含受体、预测构象 SDF 和 PDBQT、最高排名姿势的逐残基接触表及 Vina 排名。勾选同坐标系时另外包含输入构象接触表。Vina 分值用于预测姿势排序。 [AutoDock Vina 文档](https://autodock-vina.readthedocs.io/en/latest/docking_basic.html)
- `run.json` 记录输入文件摘要、软件版本及运行参数。固定案例的 RMSD 以受体坐标系为基准比较，考虑配体对称性。 [2XHT 共晶条目](https://www.rcsb.org/structure/2XHT) · [RDKit RMSD 文档](https://rdkit.org/docs/source/rdkit.Chem.rdMolAlign.html)
- GitHub Actions 从干净容器验证网页文件上传、MCP 提交、构象和报告下载、共晶接触计算，以及容器重建后的结果读取。
