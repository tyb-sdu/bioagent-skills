"""Verify the public multi-structure docking benchmark in the disposable container."""

import asyncio
import json
import os
from pathlib import Path
import re
import subprocess
from urllib.error import HTTPError
from urllib.request import urlopen
from zipfile import ZipFile

from mcp import Client, StdioServerParameters
from playwright.sync_api import expect, sync_playwright


COMPOSE = ["docker", "compose", "-f", "deploy/hsp90/compose.yaml"]
ORIGIN = "http://127.0.0.1:8765"
WORKFLOW = "protein-ligand-docking-benchmark"
CASES = {"2XHT_C0Y", "1IEP_STI", "1HSG_MK1", "1M17_AQ4"}
OUTPUTS = {"report.html", "docking-benchmark.zip", "plot.png", "run.json"}


async def tool(name, arguments=None):
    options = StdioServerParameters(command=COMPOSE[0], args=[*COMPOSE[1:], "exec", "-T", "workbench", "bioagent-mcp"])
    async with Client(options) as client:
        response = await client.call_tool(name, arguments or {})
        assert not response.is_error, response
        return response.structured_content


def download(output, plan, token):
    with sync_playwright() as driver:
        browser = driver.chromium.launch(channel="chrome")
        page = browser.new_page(http_credentials={"username": "bioagent", "password": token})
        page.goto(plan["review_url"])
        expect(page.locator("#status")).to_have_text("待确认")
        page.locator("#approve").click()
        status = page.locator("#status")
        expect(status).to_have_text(re.compile("已完成|失败|已取消"), timeout=360_000)
        assert status.inner_text() == "已完成", page.locator("#job-message").inner_text()
        expect(page.locator("#result-plot")).to_be_visible()
        assert page.evaluate("""async () => {
            const family = '"Source Sans 3"';
            const weights = await Promise.all([400, 600].map(w => document.fonts.load(w + ' 16px ' + family)));
            return weights.every(faces => faces.length > 0 && faces[0].status === 'loaded');
        }""")
        for filename in ("report.html", "docking-benchmark.zip", "run.json", "figures.zip"):
            link = page.locator(f'#result-links a[href$="/{filename}"]')
            expect(link).to_be_visible()
            response = page.request.get(ORIGIN + link.get_attribute("href"))
            assert response.ok, (filename, response.status)
            assert response.headers.get("content-disposition") == f'attachment; filename="{filename}"'
            with page.expect_download() as download_event:
                link.click()
            download_event.value.save_as(output / filename)
            assert (output / filename).read_bytes() == response.body()
        page.goto(ORIGIN)
        page.locator("#workflow").select_option(WORKFLOW)
        expect(page.locator("#docking-benchmark-note")).to_be_visible()
        page.locator("#preview").click()
        expect(page.locator("#status")).to_have_text("待确认")
        expect(page.locator("#analysis-title")).to_contain_text("四个公开")
        browser.close()


def check_archive(output):
    with ZipFile(output / "docking-benchmark.zip") as bundle:
        assert bundle.testzip() is None
        assert bundle.read("report.html") == (output / "report.html").read_bytes()
        report = bundle.read("report.html").decode("utf-8")
        assert all(word in report for word in ("Public holo-complex redocking", "Pass criterion", "2.0 Å"))
        assert bundle.read("plot.png").startswith(b"\x89PNG")
        record = json.loads(bundle.read("run.json"))
        assert json.loads((output / "run.json").read_bytes()) == record
        summary = record["summary"]
        assert summary["cases"] == 4 and summary["poses_per_case"] == 9
        assert 0 <= summary["top1_success"] <= summary["best_pose_success"] <= 4
        assert summary["threshold_angstrom"] == 2.0
        observed = {item["case_id"] for item in record["cases"]}
        assert observed == CASES
        assert all(type(item["top_rmsd_angstrom"]) in (int, float)
                   and (item["best_rmsd_angstrom"] is None or type(item["best_rmsd_angstrom"]) in (int, float))
                   for item in record["cases"])
        for case_id in CASES:
            prefix = f"cases/{case_id}/"
            names = set(bundle.namelist())
            assert {prefix + name for name in ("complex.pdb", "crystal-ligand.sdf", "ideal-ligand.sdf",
                                                "receptor.pdb", "prepared.pdbqt", "ligand.pdbqt",
                                                "docked-poses.pdbqt", "poses.sdf", "poses.csv", "contacts.csv")} <= names
        return summary


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    try:
        urlopen(ORIGIN + "/api/jobs", timeout=3)
    except HTTPError as error:
        assert error.code == 401
    else:
        raise AssertionError("Workbench accepted an unauthenticated request")
    token = subprocess.check_output([*COMPOSE, "exec", "-T", "workbench", "cat", "/data/web-token"], text=True).strip()
    workflows = asyncio.run(tool("list_workflows"))["workflows"]
    assert any(item["id"] == WORKFLOW and item["input_modes"] == ["demo"] for item in workflows)
    plan = asyncio.run(tool("prepare_docking_benchmark"))
    assert plan["status"] == "pending" and plan["plan"]["id"] == WORKFLOW
    download(output, plan, token)
    summary = check_archive(output)
    with ZipFile(output / "figures.zip") as figures:
        assert figures.testzip() is None and figures.read("plot.pdf").startswith(b"%PDF")
        assert b"Public holo-complex redocking" in figures.read("plot.svg")
        assert b"best-of-nine" in figures.read("figure-notes.txt")
        (output / "redocking.png").write_bytes(figures.read("plot.png"))
    result = asyncio.run(tool("get_job", {"job_id": plan["id"]}))
    assert result["status"] == "completed"
    assert result["figure_package"]["url"] == f'{ORIGIN}/api/jobs/{plan["id"]}/artifacts/figures.zip'
    assert {item["name"] for item in result["artifacts"]} == OUTPUTS
    assert result["summary"]["cases"] == 4
    subprocess.run([*COMPOSE, "up", "-d", "--force-recreate", "--wait", "--wait-timeout", "60"], check=True)
    assert asyncio.run(tool("get_job", {"job_id": plan["id"]}))["status"] == "completed"
    (output / "validation.json").write_text(json.dumps({"browser": "passed", "container_stdio": "passed",
         "four_case_archive": "passed", "volume_persistence": "passed", "summary": summary}, indent=2) + "\n",
         encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the container benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "docking-benchmark")
