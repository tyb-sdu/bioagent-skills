"""Test the deployable Hsp90 case through the browser and container MCP."""

import asyncio
import csv
from io import StringIO
import json
from math import dist, isclose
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
WORKFLOW = "hsp90-structure-case"
OUTPUTS = {"report.html", "hsp90-case.zip", "plot.png", "run.json"}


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
        expect(status).to_have_text(re.compile("已完成|失败|已取消"), timeout=150_000)
        assert status.inner_text() == "已完成", page.locator("#job-message").inner_text()
        expect(page.locator("#result-plot")).to_be_visible()
        assert page.evaluate("""async () => {
            const family = '"Source Sans 3"';
            const weights = await Promise.all([400, 600].map(w => document.fonts.load(w + ' 16px ' + family)));
            return weights.every(faces => faces.length > 0 && faces[0].status === 'loaded');
        }""")
        for filename in ("report.html", "hsp90-case.zip", "run.json", "figures.zip"):
            link = page.locator(f'#result-links a[href$="/{filename}"]')
            expect(link).to_be_visible()
            response = page.request.get(ORIGIN + link.get_attribute("href"))
            assert response.ok, (filename, response.status)
            assert response.headers.get("content-disposition") == f'attachment; filename="{filename}"'
            with page.expect_download() as download:
                link.click()
            download.value.save_as(output / filename)
            assert (output / filename).read_bytes() == response.body()

        page.goto(ORIGIN)
        page.locator("#workflow").select_option(WORKFLOW)
        expect(page.locator("#hsp90-case-note")).to_be_visible()
        page.locator("#preview").click()
        expect(page.locator("#status")).to_have_text("待确认")
        expect(page.locator("#analysis-title")).to_contain_text("2XHT")
        browser.close()


def read_point(line):
    return tuple(float(line[i:i + 8]) for i in (30, 38, 46))


def check_archive(output):
    with ZipFile(output / "hsp90-case.zip") as bundle:
        assert bundle.testzip() is None
        assert bundle.read("report.html") == (output / "report.html").read_bytes()
        report = bundle.read("report.html").decode("utf-8")
        assert all(word in report for word in ("晶体结构中的接触", "重对接姿势", "RMSD", "C0Y"))
        assert bundle.read("plot.png").startswith(b"\x89PNG")
        assert "prepared.pdbqt" in bundle.namelist()
        rows = list(csv.DictReader(StringIO(bundle.read("contacts.tsv").decode("ascii")), delimiter="\t"))
        poses = list(csv.DictReader(StringIO(bundle.read("poses.tsv").decode("ascii")), delimiter="\t"))
        record = json.loads(bundle.read("run.json"))
        assert json.loads((output / "run.json").read_bytes()) == record

        # Independently enumerate the crystallographic residue contacts from the deposited PDB.
        lines = bundle.read("2xht-complex.pdb").decode("ascii").splitlines()
        ligand = [read_point(row) for row in lines if row.startswith("HETATM") and row[17:26] == "C0Y A1224"]
        assert len(ligand) == 19
        distances = {}
        for row in lines:
            if row.startswith("ATOM  ") and row[21] == "A" and row[76:78].strip() != "H":
                residue = (row[21], row[22:27].strip(), row[17:20].strip())
                minimum = min(dist(read_point(row), atom) for atom in ligand)
                distances[residue] = min(distances.get(residue, float("inf")), minimum)
        expected = {key: value for key, value in distances.items() if value <= 4.0}
        observed = {(row["chain"], row["residue_number"], row["residue_name"]): float(row["min_distance_angstrom"])
                    for row in rows}
        assert expected.keys() == observed.keys() and len(expected) > 5
        assert all(isclose(value, observed[key], abs_tol=1e-6) for key, value in expected.items())
        assert len(poses) == bundle.read("docked-poses.sdf").count(b"$$$$") == record["summary"]["poses"]
        assert [int(row["rank"]) for row in poses] == list(range(1, len(poses) + 1))
        rmsd = [float(row["crystal_heavy_atom_rmsd_angstrom"]) for row in poses]
        assert min(rmsd) == record["summary"]["best_rmsd_angstrom"]
        assert record["summary"]["best_rmsd_angstrom"] < 3.0, record["summary"]
        assert record["summary"]["top_rmsd_angstrom"] == rmsd[0]
        assert record["summary"]["within_2a"] == sum(value <= 2 for value in rmsd)
        print("BIOAGENT_SCORE " + json.dumps(dict(case="fixed", **record["summary"],
              max_contact_error=max(abs(value-observed[key]) for key,value in expected.items()))))
        return record["summary"]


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
    assert any(item["id"] == WORKFLOW for item in workflows)
    plan = asyncio.run(tool("prepare_hsp90_case"))
    assert plan["status"] == "pending" and plan["plan"]["id"] == WORKFLOW
    download(output, plan, token)
    summary = check_archive(output)
    with ZipFile(output / "figures.zip") as figures:
        assert figures.testzip() is None and figures.read("plot.pdf").startswith(b"%PDF")
        assert b"RMSD" in figures.read("plot.svg") and b"2XHT" in figures.read("figure-notes.txt")
        (output / "redocking.png").write_bytes(figures.read("plot.png"))
    result = asyncio.run(tool("get_job", {"job_id": plan["id"]}))
    assert result["status"] == "completed"
    assert result["figure_package"]["url"] == f'{ORIGIN}/api/jobs/{plan["id"]}/artifacts/figures.zip'
    assert {item["name"] for item in result["artifacts"]} == OUTPUTS
    assert all(result["summary"][key] == value for key, value in summary.items())

    subprocess.run([*COMPOSE, "up", "-d", "--force-recreate", "--wait", "--wait-timeout", "60"], check=True)
    assert asyncio.run(tool("get_job", {"job_id": plan["id"]}))["status"] == "completed"
    (output / "validation.json").write_text(json.dumps({"browser": "passed", "container_stdio": "passed",
         "independent_crystal_contact_check": "passed", "volume_persistence": "passed", "summary": summary}, indent=2) + "\n",
         encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the container benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "hsp90-package")
