# 远端轨迹分析

BioAgent 可以在计算主机上分析已有轨迹。使用者通过本机浏览器或 MCP 查看同一批任务。轨迹分析用 CPU，可运行在装有 GPU 的服务器上。

## 启动计算主机

下列命令在**已获授权的计算主机**上执行。准备 Python 3.12，在项目目录创建独立环境。将工作台访问口令保存到运行账户的私有目录里，使用下例生成随机口令。请为工作台单独生成口令。

Linux

```bash
python3.12 -m venv .venv
.venv/bin/python -m pip install --only-binary=:all: '.[trajectory]'
umask 077
.venv/bin/python -c 'import secrets; from pathlib import Path; p = Path.home() / ".bioagent-web-token"; p.open("x").write(secrets.token_urlsafe(32) + "\n")'
.venv/bin/bioagent-web --compute-host --no-browser --access-token-file "$HOME/.bioagent-web-token"
```

Windows PowerShell

```powershell
py -3.12 -m venv .venv
.\.venv\Scripts\python.exe -m pip install --only-binary=:all: ".[trajectory]"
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

## 通过其他智能体发起

在计算主机上的同一虚拟环境中额外安装 `.[mcp]`。在支持标准输入输出 MCP 的客户端配置 `ssh` 为命令，参数使用 `-T`、计算主机的 SSH 别名和计算主机上 `bioagent-mcp` 的绝对路径。预先完成主机指纹和 SSH 认证，确保连接可以无交互启动。网页服务与 MCP 使用相同运行账户及作业目录。 [MCP stdio 规范](https://modelcontextprotocol.io/specification/2026-07-28/basic/transports/stdio)

MCP 可列出能力、创建教学分析计划和查看任务。通过已有浏览器入口核对计划并点击运行，再回原来的智能体查询状态。浏览器与 MCP 都通过 SSH 连接计算主机。
