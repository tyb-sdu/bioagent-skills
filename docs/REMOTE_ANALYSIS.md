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

默认的 MCP 可列出能力、创建待确认的教学分析计划和查询任务。计划可以用网页入口确认，完成后可在聊天里查看结果摘要。

### 在腾讯 WorkBuddy 桌面端执行教学任务

WorkBuddy 的自定义连接器可以用 `stdio` 启动 `ssh.exe`。SSH 将 MCP 消息传给 5090 上的 BioAgent，任务和结果都存在计算主机上。WorkBuddy 可在对话里提交教学任务并查询完成状态和摘要。下载文件时打开网页，并保持前面的 SSH 端口转发。 [WorkBuddy 连接器规范](https://open.workbuddy.cn/docs/connector)

1. 在 5090 的项目环境中安装 MCP 和轨迹分析依赖。在计算主机项目目录运行 `.venv/bin/python -m pip install --only-binary=:all: '.[trajectory,mcp]'`，记录 `.venv/bin/bioagent-mcp` 的绝对路径。
2. 在用户电脑上配置 SSH 别名 `bioagent-5090`。如果走公司已有的本机转发，让别名指向该转发地址和端口。经独立渠道核对主机指纹，并为有权访问服务器的用户配置 SSH 密钥或代理。用 `ssh -o BatchMode=yes -o StrictHostKeyChecking=yes -T bioagent-5090 hostname` 检查该别名能无交互登录，输出应为计算主机名。私钥、密码留在各自的认证渠道。
3. 在 WorkBuddy 依次打开「专家 · 技能 · 连接器」→「连接器」→「自定义连接器」→「添加 MCP」。在 `mcpServers` 中加入[连接器示例](../examples/workbuddy/mcp.example.json)中的 `bioagent-5090` 条目，把 `/home/bioagent/app/.venv/bin/bioagent-mcp` 换成实际绝对路径。示例给出 Windows OpenSSH 的标准路径，如果系统位置不同也应替换。保存并完成 WorkBuddy 的信任确认。 [腾讯桌面端配置指引](https://docs.ardot.tencent.com/ardot-mcp/ide-integration.html#workbuddy)
4. 当计算主机管理员授权对话内提交教学任务时，保留示例末尾的 `--allow-teaching-submit 5090` 两个参数，其中 `5090` 要与上一步核对的主机名一致。移除这两个参数即可采用默认的网页确认流程。可选[配套 Skill](../examples/workbuddy/bioagent-trajectory/SKILL.md)用于提示 WorkBuddy 如何使用工具。WorkBuddy 版本和企业策略可能影响能否使用自定义连接器。

配置后用新对话输入「请在 5090 上运行内置教学轨迹分析，给我任务编号和结果摘要」。连接器启用聊天提交时应先创建教学计划，再调用 `submit_teaching_analysis` 提交；状态和结果可用同一任务编号查询。已有的自带 PDB/DCD 仍从网页选择和提交。这份配置基于腾讯的自定义 MCP 规范，实际可用性以所用客户端显示工具并成功执行为准。
