import asyncio
from importlib.util import find_spec
from pathlib import Path
import sys
import tempfile
import unittest


@unittest.skipUnless(find_spec("mcp"), "the MCP extra is not installed")
class MCPAdapterTests(unittest.IsolatedAsyncioTestCase):
    async def test_stdio_creates_plan_without_launching_analysis(self):
        from mcp import Client, StdioServerParameters

        script = Path(__file__).resolve().parents[1] / "scripts" / "mcp_server.py"
        for mode in ("auto", "legacy"):
            with self.subTest(mode=mode), tempfile.TemporaryDirectory() as directory:
                connection = StdioServerParameters(
                    command=sys.executable,
                    args=[str(script), "--web-port", "8876"],
                    env={"BIOAGENT_JOBS_DIR": directory},
                )
                await asyncio.wait_for(self._exercise(Client(connection, mode=mode), Path(directory)), timeout=30)

    async def _exercise(self, connection, storage):
        async with connection as client:
            listing = await client.list_tools()
            self.assertEqual({tool.name for tool in listing.tools}, {
                "list_workflows", "prepare_trajectory_analysis", "list_jobs", "get_job",
            })
            workflow = await client.call_tool("list_workflows")
            self.assertEqual(workflow.structured_content["workflows"][0]["id"], "trajectory-geometry")
            result = await client.call_tool("prepare_trajectory_analysis", {"request": "分析这条教学轨迹"})
            job = result.structured_content
            self.assertEqual(job["status"], "pending")
            self.assertEqual(job["review_url"], f"http://127.0.0.1:8876/#job={job['id']}")
            self.assertEqual(job["artifacts"], [])
            self.assertFalse((storage / job["id"] / "worker.log").exists())
            status = await client.call_tool("get_job", {"job_id": job["id"]})
            self.assertEqual(status.structured_content, job)
            recent = await client.call_tool("list_jobs")
            self.assertEqual(recent.structured_content["jobs"], [job])
            invalid = await client.call_tool("get_job", {"job_id": "not-an-id"})
            self.assertTrue(invalid.is_error)
            self.assertIn("任务编号无效", invalid.content[0].text)
