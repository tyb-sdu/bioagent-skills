"""MCP entry point for reviewing BioAgent jobs over standard streams."""

from __future__ import annotations

import argparse
import sys
from typing import Any

if __package__:
    from .jobs import ARTIFACTS, JobError, JobStore
    from .trajectory import DEFAULT_REQUEST, describe_workflows
else:
    from jobs import ARTIFACTS, JobError, JobStore
    from trajectory import DEFAULT_REQUEST, describe_workflows


DEFAULT_WEB_PORT = 8765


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


def build_server(store: JobStore | None = None, port: int = DEFAULT_WEB_PORT):
    from mcp.server import MCPServer
    from mcp.server.mcpserver.exceptions import ToolError
    from mcp.types import ToolAnnotations

    if store is None:
        store = JobStore()
    server = MCPServer(
        "BioAgent Skills",
        instructions=(
            "Create a pending teaching trajectory plan, then share its browser review link. "
            "The user approves the plan on the configured compute-host webpage. "
            "Use the same SSH browser tunnel for review and downloads."
        ),
    )
    read_only = ToolAnnotations(read_only_hint=True, open_world_hint=False)

    @server.tool(annotations=read_only)
    def list_workflows() -> dict[str, list[dict[str, Any]]]:
        """List the supported existing-trajectory workflow, input modes, and outputs."""
        return {"workflows": describe_workflows()}

    @server.tool(annotations=ToolAnnotations(
        read_only_hint=False, destructive_hint=False, idempotent_hint=False, open_world_hint=False,
    ))
    def prepare_trajectory_analysis(request: str = DEFAULT_REQUEST) -> dict[str, Any]:
        """Save a pending analysis of the built-in teaching trajectory and return the browser approval link."""
        try:
            return browser_job(store.create(request), port)
        except JobError as error:
            raise ToolError(str(error)) from error

    @server.tool(annotations=read_only)
    def list_jobs() -> dict[str, list[dict[str, Any]]]:
        """List recent BioAgent jobs in the compute host account, with their status and review links."""
        return {"jobs": [browser_job(record, port) for record in store.list()]}

    @server.tool(annotations=read_only)
    def get_job(job_id: str) -> dict[str, Any]:
        """Get current status and any completed artifacts for a BioAgent job ID."""
        try:
            return browser_job(store.get(job_id), port)
        except JobError as error:
            raise ToolError(str(error)) from error

    return server


def main() -> int:
    parser = argparse.ArgumentParser(description="Serve BioAgent review tools over MCP stdio.")
    parser.add_argument("--web-port", type=web_port, default=DEFAULT_WEB_PORT, help="Browser tunnel port (default: 8765)")
    args = parser.parse_args()
    try:
        server = build_server(port=args.web_port)
    except ModuleNotFoundError as error:
        if error.name != "mcp":
            raise
        print('Install the MCP extra with: python -m pip install ".[mcp]"', file=sys.stderr)
        return 2
    server.run(transport="stdio")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
