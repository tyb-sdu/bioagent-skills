"""Exercise the real WorkBuddy transport with temporary jobs, never a user's data."""
import base64
import hashlib
from importlib.util import find_spec
import json
import os
from pathlib import Path
import socket
import sys
import tempfile
import unittest
from unittest.mock import patch

from examples.workbuddy import receive
from scripts import jobs, mcp_server


ROOT = Path(__file__).resolve().parents[1]


def complete(store, job, payload):
    for name, data in payload.items():
        (store.root / job / name).write_bytes(data)
    names = [name for name in payload if name != "figures.zip"]
    with store._connect() as db:
        db.execute("UPDATE jobs SET status='completed',progress=100,artifacts=? WHERE id=?", (json.dumps(names), job))


class DeliveryTest(unittest.TestCase):
    def setUp(self):
        temp = tempfile.TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.root = Path(temp.name).resolve()
        self.store = jobs.JobStore(self.root / "jobs")
        self.out = self.root / "工作目录 1"
        self.job = self.store.create("分析这条教学轨迹")["id"]
        self.content = b"A" * (2 * receive.BLOCK + 5)
        complete(self.store, self.job, {"report.html": self.content})
        self.record = {"id": self.job, "status": "completed", "plan": {"input_mode": "demo"},
                       "artifacts": [{"name": "report.html"}]}

    def fetch(self, job, name, offset):
        return mcp_server.teaching_file_part(self.store, job, name, offset)

    def test_visibility_and_registration(self):
        custom = self.store.create("分析我的已有轨迹", topology=b"PDB", trajectory=b"DCD")["id"]
        complete(self.store, custom, {"report.html": b"PRIVATE"})
        pending = self.store.create("分析这条教学轨迹")["id"]
        for job, name, offset in [
                (custom, "report.html", 0), (pending, "report.html", 0), ("../bad", "report.html", 0),
                (self.job, "../report.html", 0), (self.job, "worker.log", 0), (self.job, "plot.png", 0),
                (self.job, "figures.zip", 0), (self.job, "report.html", -1), (self.job, "report.html", 1),
                (self.job, "report.html", 3 * receive.BLOCK)]:
            with self.subTest(name=name, offset=offset), self.assertRaises(jobs.JobError):
                self.fetch(job, name, offset)
        path = self.store.root / self.job / "report.html"
        path.unlink()
        os.link(self.store.root / custom / "report.html", path)
        with self.assertRaises(jobs.JobError):
            self.fetch(self.job, "report.html", 0)

    def test_multiblock_repair_and_conflict(self):
        def broken(*args):
            part = self.fetch(*args)
            if part["offset"]:
                part["data"] = base64.b64encode(b"!" * len(base64.b64decode(part["data"]))).decode()
            return part
        with self.assertRaises(receive.DeliveryError):
            receive.collect(self.record, self.out, broken)
        self.assertFalse(list((self.out / self.job).iterdir()))
        for _ in range(2):
            target, = receive.collect(self.record, self.out, self.fetch)
            self.assertEqual(target.read_bytes(), self.content)
        target.write_bytes(b"my notes")
        with self.assertRaises(receive.DeliveryError):
            receive.collect(self.record, self.out, self.fetch)
        self.assertEqual(target.read_bytes(), b"my notes")

    def test_background_delivery_and_blocked_filenames(self):
        relay = receive.Receiver(None, self.out)
        relay.watch(self.job)
        with patch.object(relay, "refresh", return_value=self.record), patch.object(relay, "fetch", self.fetch):
            relay.tick()
        self.assertFalse(relay.pending)
        self.assertEqual((self.out / self.job / "report.html").read_bytes(), self.content)
        for bad in ("../a.csv", "C:/a.csv", "aux.csv", "other.html", "x.ps1", "a.png:stream", "a.bat"):
            with self.subTest(name=bad), self.assertRaises(receive.DeliveryError):
                receive.collect(dict(self.record, artifacts=[{"name": bad}]), self.out, self.fetch)

    @unittest.skipIf(os.name == "nt", "Windows symlinks require a special privilege")
    def test_no_symlinks(self):
        self.out.mkdir()
        (self.out / self.job).symlink_to(self.store.root, target_is_directory=True)
        with self.assertRaises(receive.DeliveryError):
            receive.collect(self.record, self.out, self.fetch)
        path = self.store.root / self.job / "report.html"
        path.unlink()
        path.symlink_to(self.store.root / "jobs.sqlite3")
        with self.assertRaises(jobs.JobError):
            self.fetch(self.job, "report.html", 0)


@unittest.skipUnless(find_spec("mcp"), "MCP extra required")
class StdioTest(unittest.IsolatedAsyncioTestCase):
    async def test_teaching_delivery(self):
        from mcp import Client, StdioServerParameters
        with tempfile.TemporaryDirectory() as temp:
            root = Path(temp).resolve()
            store = jobs.JobStore(root / "jobs")
            custom = store.create("分析我的已有轨迹", topology=b"PDB", trajectory=b"DCD")["id"]
            complete(store, custom, {"report.html": b"PRIVATE"})
            out = root / "Test Results"
            args = ["-I", "-B", str(ROOT / "examples/workbuddy/receive.py"), "--output", str(out),
                    "--", sys.executable, str(ROOT / "scripts/mcp_server.py"), "--allow-teaching-submit",
                    socket.gethostname(), "--teaching-files"]
            server = StdioServerParameters(command=sys.executable, args=args, env={"BIOAGENT_JOBS_DIR": str(store.root)})
            with self.assertRaises(ValueError):
                mcp_server.build_server(store, teaching_files=True)
            async with Client(server, mode="legacy") as client:
                tools = {t.name for t in (await client.list_tools()).tools}
                self.assertIn("get_job", tools)
                self.assertNotIn(receive.PART, tools)
                denied = await client.call_tool("get_job", {"job_id": custom})
                self.assertTrue(denied.is_error)
                job = (await client.call_tool("prepare_hsp90_case")).structured_content["id"]
                self.assertFalse(out.exists())
                payload = {"report.html": b"html" * 60000, "plot.png": b"\x89PNG\r\n\x1a\npng",
                           "hsp90-case.zip": b"zip" * 160000, "run.json": b"{}", "figures.zip": b"figures"}
                complete(store, job, payload)
                index = (await client.call_tool("list_jobs")).structured_content["jobs"]
                self.assertEqual([j["id"] for j in index], [job])
                self.assertFalse(out.exists())
                for tool in ("get_job", "submit_teaching_analysis"):
                    result = await client.call_tool(tool, {"job_id": job})
                    self.assertFalse(result.is_error)
                    data = result.structured_content
                    self.assertEqual(data["delivery"]["status"], "saved")
                    self.assertEqual(data["delivery"]["files"], len(payload))
                    self.assertNotIn("127.0.0.1", json.dumps(data))
                    self.assertIn("report.html", result.content[1].text)
                    self.assertEqual(result.content[2].type, "image")
                    self.assertEqual(base64.b64decode(result.content[2].data), payload["plot.png"])
                self.assertFalse((out / custom).exists())
                for name, buf in payload.items():
                    self.assertEqual(hashlib.sha256((out / job / name).read_bytes()).digest(), hashlib.sha256(buf).digest())
