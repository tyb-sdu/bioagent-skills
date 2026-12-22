# 在自有 Linux 服务器部署 Hsp90 案例

该工具包在计算主机上运行 BioAgent 网页和 MCP，包含固定的人源 Hsp90 2XHT 共晶、C0Y 接触分析与已知配体重对接。镜像安装本案例使用的科学依赖。RCSB 输入随包提供，运行时可离线分析，首次构建需要拉取镜像及 Python 依赖。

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

打开 [浏览器工作台](http://127.0.0.1:8765/)，用户名为 `bioagent`。选择「Hsp90 2XHT 相互作用与重对接」，查看并确认计划。任务完成后可下载 HTML 报告和 ZIP。此服务面向管理员或受信任的小组，共用工作台口令的用户共享任务列表。

## 接入 WorkBuddy

在 WorkBuddy 的「自定义连接器」添加 [MCP 配置示例](workbuddy.mcp.json)里的 `bioagent-hsp90` 条目。将 SSH 别名、远端 Compose 文件的绝对路径及本机 SSH 程序路径换成实际值。该 Docker 示例使用有权在服务器上管理此 Compose 服务的管理员 SSH 账户。只使用网页的组员通过 SSH 转发和工作台口令登录即可。 [WorkBuddy 连接器规范](https://open.workbuddy.cn/docs/connector)

对话示例：

> 用 BioAgent 的 prepare_hsp90_case 准备 2XHT 和 C0Y 的相互作用分析和重对接，把网页确认链接发给我。

默认在网页确认后执行。WorkBuddy 可以用 `get_job` 按编号读取摘要和下载链接。也可用 `list_workflows` 核对连接。已有 BioAgent 环境可安装 `.[hsp90,mcp]`，沿用原有 `bioagent-web` 和 `bioagent-mcp` 入口。

## 核对结果

- HTML 报告区分实验坐标上的几何接触与模型预测。距离阈值表中的极性近邻属于几何证据。
- ZIP 包含共晶、受体、预测构象 SDF 和 PDBQT、逐残基接触表、Vina 排名和重原子 RMSD 表。
- `run.json` 记录输入文件摘要、软件版本、参数、最高排名与最低 RMSD 的姿势。RMSD 以受体坐标系为基准比较，考虑配体对称性。 [2XHT 共晶条目](https://www.rcsb.org/structure/2XHT) · [RDKit RMSD 文档](https://rdkit.org/docs/source/rdkit.Chem.rdMolAlign.html)
- GitHub Actions 从干净容器验证网页提交、MCP 调用、报告下载、共晶接触计算和容器重建后的结果读取。
