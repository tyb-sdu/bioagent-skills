"""Check a deployed workbench with its bundled public case."""

import argparse
import asyncio
import base64
from contextlib import closing
from http.client import HTTPConnection, HTTPException
from io import BytesIO
import json
from math import isfinite
import os
import re
import sys
from zipfile import BadZipFile, ZipFile

from mcp import Client, StdioServerParameters

from bioagent_skills.hsp90_case import ARCHIVE, OUTPUTS, POSE_LIMIT, WORKFLOW_ID
from bioagent_skills.ligand_docking import WORKFLOW_ID as UPLOAD_ID
from bioagent_skills.webapp import DEFAULT_PORT, read_access_token
from serve import TOKEN


HOST = "127.0.0.1"
ORIGIN = f"http://{HOST}:{DEFAULT_PORT}"
ACTIVE = {"queued", "running", "cancelling"}
DOWNLOAD_LIMIT = 4 * 1024 * 1024


class CheckError(RuntimeError):
    """The workbench did not meet an acceptance condition."""


def require(condition, message):
    if not condition:
        raise CheckError(message)


def request(path, *, auth=None, csrf=None, expected=200):
    headers = {} if auth is None else {"Authorization": auth}
    if csrf is not None:
        headers.update({"Content-Type": "application/json", "Origin": ORIGIN, "X-BioAgent-CSRF": csrf})
    method = "GET" if csrf is None else "POST"
    with closing(HTTPConnection(HOST, DEFAULT_PORT, timeout=8)) as connection:
        connection.request(method, path, body=None if csrf is None else b"{}", headers=headers)
        with connection.getresponse() as response:
            data = response.read(DOWNLOAD_LIMIT + 1)
            require(len(data) <= DOWNLOAD_LIMIT, f"{path} 的响应超过验收大小上限。")
            if response.status == 409 and csrf is not None:
                raise CheckError(json.loads(data).get("error", "工作台拒绝了作业提交。"))
            require(response.status == expected, f"{method} {path} 返回 HTTP {response.status}，预期 {expected}。")
            return data, response.headers


async def call_tool(client, name, args=None):
    response = await client.call_tool(name, args or {})
    payload = response.structured_content
    require(not response.is_error and isinstance(payload, dict), f"MCP 工具 {name} 未返回预期结果。")
    return payload


async def wait_for_result(path, auth):
    loop = asyncio.get_running_loop()
    deadline = loop.time() + 180
    while loop.time() < deadline:
        result = json.loads(request(path, auth=auth)[0])
        state = result["status"]
        if state == "completed":
            return
        require(state in ACTIVE, f"公开 2XHT 作业处于 {state} 状态。请打开上方任务链接查看详情。")
        await asyncio.sleep(2)
    raise CheckError("公开 2XHT 作业等待超过 180 秒。可通过任务链接查看后续状态。")


def check_downloads(path, auth, summary, artifacts):
    urls = {item["name"]: item["url"] for item in artifacts}
    require(urls == {name: f"{ORIGIN}{path}/artifacts/{name}" for name in OUTPUTS},
            "MCP 返回的下载地址或文件清单不匹配。")

    files = {}
    for name in OUTPUTS:
        content, headers = request(f"{path}/artifacts/{name}", auth=auth)
        if name != "plot.png":
            require(headers.get("Content-Disposition") == f'attachment; filename="{name}"',
                    f"{name} 缺少下载附件标记。")
        files[name] = content
    require(files["plot.png"].startswith(b"\x89PNG\r\n\x1a\n") and b"2XHT" in files["report.html"],
            "下载的报告或图片内容不完整。")
    record = json.loads(files["run.json"])
    require(record.get("workflow") == WORKFLOW_ID and record.get("pdb") == "2XHT"
            and record.get("ligand") == "C0Y" and record.get("summary") == summary,
            "下载的运行记录与 MCP 摘要不匹配。")
    with ZipFile(BytesIO(files[ARCHIVE])) as bundle:
        require(bundle.testzip() is None and all(bundle.read(name) == files[name] for name in OUTPUTS if name != ARCHIVE),
                "结果包损坏，或其中的文件与直接下载不一致。")
        require(bundle.read("docked-poses.sdf").count(b"$$$$") == summary["poses"],
                "结果包中的 SDF 构象数量与 MCP 摘要不一致。")
    return {"report_url": urls["report.html"], "archive_url": urls[ARCHIVE]}


async def verify(check_only):
    print("检查网页、访问口令和工作台计算模式。", file=sys.stderr)
    auth = "Basic " + base64.b64encode(f"bioagent:{read_access_token(TOKEN)}".encode("ascii")).decode("ascii")
    request("/", expected=401)
    html, _ = request("/", auth=auth)
    csrf = re.search(rb'<meta name="bioagent-csrf" content="([A-Za-z0-9_-]{32,128})">', html)
    require(csrf and b'<meta name="bioagent-compute-host" content="true">' in html,
            "工作台未启用计算模式，或页面缺少确认令牌。")

    print("检查 MCP 工具发现和 WorkBuddy 用的上传链接。", file=sys.stderr)
    server = StdioServerParameters(command="bioagent-mcp", env={"BIOAGENT_JOBS_DIR": os.environ["BIOAGENT_JOBS_DIR"]})
    async with Client(server) as client:
        tools = {tool.name for tool in (await client.list_tools()).tools}
        require({"list_workflows", "prepare_hsp90_case", "prepare_hsp90_ligand_docking",
                 "prepare_docking_benchmark", "get_job"} <= tools,
                "缺少 Hsp90 工作流所需的 MCP 工具。")
        catalog = await call_tool(client, "list_workflows")
        require({WORKFLOW_ID, UPLOAD_ID, "protein-ligand-docking-benchmark"}
                <= {workflow["id"] for workflow in catalog["workflows"]},
                "MCP 未登记 Hsp90 公开案例或上传工作流。")
        upload = await call_tool(client, "prepare_hsp90_ligand_docking")
        upload_url = f"{ORIGIN}/#workflow={UPLOAD_ID}"
        require(upload.get("status") == "upload_required" and upload.get("upload_url") == upload_url,
                "MCP 未返回指向网页上传表单的链接。")
        receipt = {"status": "passed", "mode": "check-only" if check_only else "full",
                   "web_url": ORIGIN + "/", "upload_url": upload_url}
        if check_only:
            return receipt

        jobs = json.loads(request("/api/jobs", auth=auth)[0])["jobs"]
        require(not any(job["status"] in ACTIVE for job in jobs),
                "有作业正在运行。请等当前作业结束后再做完整验收，或用 --check-only 检查连通性。")
        plan = await call_tool(client, "prepare_hsp90_case")
        job_id = plan.get("id", "")
        require(re.fullmatch(r"[0-9a-f]{32}", job_id) and plan["status"] == "pending"
                and plan["plan"]["id"] == WORKFLOW_ID and plan["plan"]["input_mode"] == "demo",
                "MCP 未创建预期的公开 2XHT 待确认作业。")
        review_url = f"{ORIGIN}/#job={job_id}"
        require(plan.get("review_url") == review_url, "MCP 返回的待确认作业链接不匹配。")
        print(f"提交公开 2XHT 作业 {review_url}", file=sys.stderr)
        path = f"/api/jobs/{job_id}"
        pending = json.loads(request(path, auth=auth)[0])
        require(pending["status"] == "pending" and pending["id"] == job_id, "网页与 MCP 未共享同一项待确认作业。")
        request(path + "/submit", auth=auth, csrf=csrf.group(1).decode("ascii"))
        await wait_for_result(path, auth)

        print("验证 MCP 结果、网页报告和 ZIP 中的预测构象。", file=sys.stderr)
        result = await call_tool(client, "get_job", {"job_id": job_id})
        require(result.get("status") == "completed" and result.get("id") == job_id and "summary" in result,
                "网页已报告完成，MCP 未返回该作业的完成状态与摘要。")
        summary = {key: value for key, value in result["summary"].items() if key not in ("compute_host", "pdb", "ligand")}
        rmsd = summary["best_rmsd_angstrom"]
        require(type(summary["poses"]) is int and 1 <= summary["poses"] <= POSE_LIMIT
                and summary["contact_residues"] > 0 and isfinite(rmsd) and 0 <= rmsd < 3.0,
                "公开 2XHT 回归核对未通过。请查看作业报告。")
        downloads = check_downloads(path, auth, summary, result["artifacts"])
        return {**receipt, "job_id": job_id, "review_url": review_url, **downloads,
                "poses": summary["poses"], "best_rmsd_angstrom": rmsd}


async def main():
    parser = argparse.ArgumentParser(description="Hsp90 工作台部署验收")
    parser.add_argument("--check-only", action="store_true", help="只检查网页和 MCP")
    args = parser.parse_args()
    try:
        async with asyncio.timeout(250):
            receipt = await verify(args.check_only)
    except TimeoutError:
        print("验收失败：服务响应超时。", file=sys.stderr)
        return 1
    except (CheckError, HTTPException, OSError, ValueError, BadZipFile, KeyError, TypeError) as error:
        print(f"验收失败：{error}", file=sys.stderr)
        return 1
    except Exception:
        print("验收失败：MCP 会话初始化或通信异常。请检查 Compose 工作台日志。", file=sys.stderr)
        return 1
    print(json.dumps(receipt, ensure_ascii=False))
    return 0


if __name__ == "__main__":
    sys.exit(asyncio.run(main()))
