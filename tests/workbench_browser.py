"""Shared browser and MCP helpers for disposable CI workbenches."""

from contextlib import contextmanager
import re
import sys
from threading import Thread

from mcp import Client, StdioServerParameters
from playwright.sync_api import expect

from bioagent_skills.webapp import make_server


@contextmanager
def running_workbench(store):
    token = "disposable-ci-workbench"
    with make_server(0, store, compute_host=True, access_token=token) as server:
        thread = Thread(target=server.serve_forever, kwargs={"poll_interval": .02}, daemon=True)
        thread.start()
        try:
            yield server, {"username": "bioagent", "password": token}
        finally:
            server.shutdown()
            thread.join(timeout=5)
            for exited in store.worker_exited.values():
                assert exited.wait(15), "Analysis worker still running after the browser check"


async def call_stdio(store, port, tool, arguments, *, extra_env=None):
    env = {"BIOAGENT_JOBS_DIR": str(store.root), **(extra_env or {})}
    options = StdioServerParameters(command=sys.executable, args=["-m", "bioagent_skills.mcp_server", "--web-port", str(port)],
                                    env=env)
    async with Client(options) as client:
        result = await client.call_tool(tool, arguments)
        assert not result.is_error, result
        return result.structured_content


def approve_in_browser(page):
    status = page.locator("#status")
    expect(status).to_have_text("待确认", timeout=12_000)
    page.locator("#approve").click()
    expect(status).to_have_text(re.compile("已完成|失败|已取消"), timeout=90_000)
    assert status.inner_text() == "已完成", page.locator("#job-message").inner_text()
    expect(page.locator("#result-plot")).to_be_visible()
    page.wait_for_function('document.querySelector("#result-plot").naturalWidth > 0')
