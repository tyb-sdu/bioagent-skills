"""Review BioAgent jobs and run an opted-in teaching workflow over MCP stdio."""

from __future__ import annotations

import argparse
import json
import math
import re
import socket
import sys
from typing import Any

if __package__:
    from .jobs import ARTIFACTS, JobError, JobStore
    from .trajectory import DEFAULT_REQUEST, describe_workflows
else:
    from jobs import ARTIFACTS, JobError, JobStore
    from trajectory import DEFAULT_REQUEST, describe_workflows


DEFAULT_WEB_PORT = 8765
SUMMARY_LIMIT = 8192
SUMMARY_FIELDS = ("mean_rmsd_angstrom", "max_rmsd_angstrom", "mean_geometric_radius_angstrom")


def web_port(value: str) -> int:
    try:
        port = int(value)
    except ValueError as error:
        raise argparse.ArgumentTypeError("web port must be an integer") from error
    if not 1 <= port <= 65535:
        raise argparse.ArgumentTypeError("web port must be between 1 and 65535")
    return port


def browser_job(record: dict, port: int) -> dict:
    """Provide structured status and browser links without raw user text or paths."""
    origin = f"http://127.0.0.1:{port}"
    job_id = record["id"]
    result = {key: record[key] for key in ("id", "status", "progress", "message", "created_at")}
    result["plan"] = {key: value for key, value in record["plan"].items() if key != "request"}
    result["review_url"] = f"{origin}/#job={job_id}"
    result["artifacts"] = [
        {"name": name, "url": f"{origin}/api/jobs/{job_id}/artifacts/{name}"}
        for name in record["artifacts"] if name in ARTIFACTS and record["status"] == "completed"
    ]
    return result


def read_teaching_summary(store: JobStore, job_id: str) -> dict | None:
    try:
        with store.artifact(job_id, "run.json").open("rb") as report:
            raw = report.read(SUMMARY_LIMIT + 1)
        if len(raw) > SUMMARY_LIMIT:
            return None
        record = json.loads(raw)
        if record["input_mode"] != "demo":
            return None
        summary = {field: record["summary"][field] for field in SUMMARY_FIELDS}
        if any(type(value) not in (int, float) or not math.isfinite(value) or value < 0 for value in summary.values()):
            return None
        frames, atoms, host = record["frames"], record["atoms"], record["compute_host"]
        if type(frames) is not int or type(atoms) is not int or frames < 2 or atoms < 3:
            return None
        if not isinstance(host, str) or not re.fullmatch(r"[A-Za-z0-9_.-]{1,253}", host):
            return None
        return {"frames": frames, "atoms": atoms, "compute_host": host, **summary}
    except (KeyError, TypeError, ValueError, OSError, OverflowError, RecursionError):
        return None


def build_server(store: JobStore | None = None, port: int = DEFAULT_WEB_PORT, *, allow_teaching_submit: bool = False):
    from mcp.server import MCPServer
    from mcp.server.mcpserver.exceptions import ToolError
    from mcp.types import ToolAnnotations

    if store is None:
        store = JobStore()
    instructions = "Create a pending plan for the built-in teaching trajectory. "
    if allow_teaching_submit:
        instructions += "Submit it if the user asks to run the example, then check the job for the in-chat result summary. "
    else:
        instructions += "Share the review link for the user to approve the plan on the compute-host webpage. "
    instructions += "Browser links need the configured SSH browser tunnel."
    server = MCPServer("BioAgent Skills", instructions=instructions)
    read_only = ToolAnnotations(read_only_hint=True, open_world_hint=False)

    @server.tool(annotations=read_only)
    def list_workflows() -> dict[str, list[dict[str, Any]]]:
        """List the supported existing-trajectory workflow, input modes, and outputs."""
        return {"workflows": describe_workflows()}

    @server.tool(annotations=ToolAnnotations(
        read_only_hint=False, destructive_hint=False, idempotent_hint=False, open_world_hint=False,
    ))
    def prepare_trajectory_analysis(request: str = DEFAULT_REQUEST) -> dict[str, Any]:
        """Save a pending plan for the built-in teaching trajectory and return its job ID and browser link."""
        try:
            return browser_job(store.create(request), port)
        except JobError as error:
            raise ToolError(str(error)) from error

    def job_visible(record: dict) -> bool:
        return not allow_teaching_submit or record["plan"]["input_mode"] == "demo"

    def require_visible(job_id: str) -> dict:
        record = store.get(job_id)
        if not job_visible(record):
            raise JobError("该连接器只允许访问内置教学任务。")
        return record

    if allow_teaching_submit:
        @server.tool(annotations=ToolAnnotations(
            read_only_hint=False, destructive_hint=False, idempotent_hint=True, open_world_hint=False,
        ))
        def submit_teaching_analysis(job_id: str) -> dict[str, Any]:
            """Start an existing teaching plan on the designated host if the user asked to run it; return promptly."""
            try:
                record = require_visible(job_id)
                if record["status"] == "pending":
                    try:
                        record = store.submit(job_id)
                    except JobError:
                        # Concurrent retries can observe the already-submitted job.
                        record = require_visible(job_id)
                        if record["status"] == "pending":
                            raise
                return browser_job(record, port)
            except JobError as error:
                raise ToolError(str(error)) from error

    @server.tool(annotations=read_only)
    def list_jobs() -> dict[str, list[dict[str, Any]]]:
        """List recent jobs visible to this connector, with status and browser links."""
        return {"jobs": [browser_job(record, port) for record in store.list() if job_visible(record)]}

    @server.tool(annotations=read_only)
    def get_job(job_id: str) -> dict[str, Any]:
        """Get a job's status, verified teaching summary when available, and result links."""
        try:
            record = require_visible(job_id)
        except JobError as error:
            raise ToolError(str(error)) from error
        result = browser_job(record, port)
        if record["status"] == "completed" and record["plan"]["input_mode"] == "demo":
            summary = read_teaching_summary(store, job_id)
            if summary is not None:
                result["summary"] = summary
        return result

    return server


def main() -> int:
    parser = argparse.ArgumentParser(description="Serve BioAgent tools over MCP stdio.")
    parser.add_argument("--web-port", type=web_port, default=DEFAULT_WEB_PORT, help="Browser tunnel port (default: 8765)")
    parser.add_argument("--allow-teaching-submit", metavar="EXPECTED_HOSTNAME",
                        help="Enable submission of built-in teaching jobs only when running on this compute host")
    args = parser.parse_args()
    if args.allow_teaching_submit and args.allow_teaching_submit.casefold() != socket.gethostname().casefold():
        parser.error("Teaching submission requires the exact hostname of the compute host running this process")
    try:
        server = build_server(port=args.web_port, allow_teaching_submit=bool(args.allow_teaching_submit))
    except ModuleNotFoundError as error:
        if error.name != "mcp":
            raise
        print('Install the MCP extra with: python -m pip install ".[mcp]"', file=sys.stderr)
        return 2
    server.run(transport="stdio")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
