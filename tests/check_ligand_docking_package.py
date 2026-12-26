"""Validate the upload workflow through browser files and Compose MCP on GitHub Actions."""

import asyncio
import base64
from hashlib import sha256
import json
from math import dist
import os
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen
from zipfile import ZipFile

from playwright.sync_api import expect, sync_playwright

from check_hsp90_package import COMPOSE, ORIGIN, read_point, tool


SOURCE = Path("scripts/hsp90_data")
WORKFLOW = "human-hsp90-ligand-docking"
POSES = "predicted-poses.sdf"
BUNDLE = "hsp90-ligand-docking.zip"
OUTPUTS = {"report.html", "plot.png", "run.json", POSES, BUNDLE}


def transform(point):
    x, y, z = point
    return -y + 5, x - 3, z + 1


def fixtures():
    pdb = []
    for line in (SOURCE / "2xht.pdb").read_text(encoding="ascii").splitlines():
        if line.startswith("ATOM  ") and int(line[22:26]) != 224:
            coordinates = "".join(f"{value:8.3f}" for value in transform(read_point(line)))
            # Test independent chain identifiers and sequential residue numbering as well as coordinates.
            pdb.append(line[:21] + "B" + f"{int(line[22:26]) + 14:4d}" + line[26:30] + coordinates + line[54:])
    sdf = (SOURCE / "crystal-c0y.sdf").read_text(encoding="ascii").splitlines()
    count = int(sdf[3][:3])
    for index in range(4, 4 + count):
        point = [float(sdf[index][i:i + 10]) for i in (0, 10, 20)]
        sdf[index] = "".join(f"{value:10.4f}" for value in transform(point)) + sdf[index][30:]
    return "\n".join([*pdb, "TER", "END", ""]), "\n".join([*sdf, ""])


def finish(page, *, fail=False):
    expect(page.locator("#status")).to_have_text("待确认")
    page.locator("#approve").click()
    status = page.locator("#status")
    expect(status).to_have_text(re.compile("已完成|失败|已取消"), timeout=150_000)
    assert status.inner_text() == ("失败" if fail else "已完成"), page.locator("#job-message").inner_text()


def download(page, output, filename):
    link = page.locator(f'#result-links a[href$="/{filename}"]')
    expect(link).to_be_visible()
    response = page.request.get(ORIGIN + link.get_attribute("href"))
    assert response.ok, (filename, response.status)
    expected_header = None if filename == "plot.png" else f'attachment; filename="{filename}"'
    assert response.headers.get("content-disposition") == expected_header
    with page.expect_download() as item:
        link.click()
    item.value.save_as(output / filename)
    assert (output / filename).read_bytes() == response.body()


def verify_record(output, pdb, sdf):
    record = json.loads((output / "run.json").read_bytes())
    assert record["workflow"] == WORKFLOW and record["input_mode"] == "custom"
    assert record["input_sha256"] == {"upload-protein.pdb": sha256(pdb.encode()).hexdigest(),
                                      "upload-ligand.sdf": sha256(sdf.encode()).hexdigest()}
    assert record["receptor_ca_rmsd_angstrom"] < 0.005
    public = (SOURCE / "2xht.pdb").read_text(encoding="ascii").splitlines()
    native_points = [read_point(line) for line in public if line.startswith("HETATM") and line[17:27] == "C0Y A1224 "]
    expected = transform([sum(axis) / len(axis) for axis in zip(*native_points, strict=True)])
    assert dist(record["settings"]["box_center_angstrom"], expected) < 0.005
    assert record["summary"]["input_contact_residues"] == 13
    assert record["summary"]["top_contact_residues"] > 0
    with ZipFile(output / BUNDLE) as archive:
        assert archive.testzip() is None
        for filename in OUTPUTS - {BUNDLE}:
            assert archive.read(filename) == (output / filename).read_bytes()
        poses = archive.read(POSES)
        assert poses.count(b"$$$$") == poses.count(b"<VinaScore_kcal_mol>") == record["summary"]["poses"]
        assert b"CrystalHeavyAtomRMSD" not in poses
        assert b"ATOM      1  N   MET A  12" in archive.read("receptor.pdb")
        assert len(archive.read("input-contacts.tsv").splitlines()) == 14
        def residues(name):
            return {tuple(row.split(b"\t")[:3]) for row in archive.read(name).splitlines()[1:]}
        reference = residues("input-contacts.tsv")
        predicted = residues("top-pose-contacts.tsv")
        print("BIOAGENT_SCORE " + json.dumps(dict(case="upload", ca=record["receptor_ca_rmsd_angstrom"],
              shared=len(reference & predicted), reference=len(reference), predicted=len(predicted),
              jaccard=len(reference & predicted)/len(reference | predicted),
              precision=len(reference & predicted)/len(predicted), recall=len(reference & predicted)/len(reference))))
        assert len(archive.read("top-pose-contacts.tsv").splitlines()) == record["summary"]["top_contact_residues"] + 1
        report = archive.read("report.html").decode("utf-8")
        assert all(word in report for word in ("输入构象接触", "最高排名姿势接触", "13 个", "极性近邻对数"))
    return record


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    pdb, sdf = fixtures()
    args = {"protein_pdb": pdb, "ligand_sdf": sdf}
    # Use a different conventional small molecule with an independently placed conformer via MCP.
    fixture_code = (
        "from rdkit import Chem; from rdkit.Chem import AllChem; "
        "mol = Chem.AddHs(Chem.MolFromSmiles('Cn1c(=O)c2c(ncn2C)n(C)c1=O')); "
        "assert AllChem.EmbedMolecule(mol, randomSeed=10) >= 0; "
        "writer = Chem.SDWriter('-'); writer.write(mol); writer.close()"
    )
    free_ligand = subprocess.check_output([*COMPOSE, "exec", "-T", "workbench", "python", "-c", fixture_code],
                                           text=True)
    mcp_plan = asyncio.run(tool("prepare_hsp90_ligand_docking", {**args, "ligand_sdf": free_ligand}))
    assert mcp_plan["status"] == "pending" and mcp_plan["plan"]["shared_frame"] is False
    assert mcp_plan["plan"]["id"] == WORKFLOW
    upload = asyncio.run(tool("prepare_hsp90_ligand_docking"))
    assert upload["status"] == "upload_required" and upload["workflow"] == WORKFLOW
    rejected_plan = asyncio.run(tool("prepare_hsp90_ligand_docking", {**args, "protein_pdb": pdb.replace("MET B  26", "GLY B  26")}))
    invalid_ligand = asyncio.run(tool("prepare_hsp90_ligand_docking", {**args, "ligand_sdf": sdf + sdf}))
    token = subprocess.check_output([*COMPOSE, "exec", "-T", "workbench", "cat", "/data/web-token"], text=True).strip()

    with sync_playwright() as driver:
        browser = driver.chromium.launch(channel="chrome")
        page = browser.new_page(http_credentials={"username": "bioagent", "password": token})
        page.goto(upload["upload_url"])
        expect(page.locator("#workflow")).to_have_value(WORKFLOW)
        expect(page.locator("#ligand-docking-input")).to_be_visible()
        page.locator("#preview").click()
        expect(page.locator("#form-error")).to_contain_text("PDB")
        page.locator("#docking-pdb").set_input_files({"name": "human-hsp90.pdb", "mimeType": "text/plain", "buffer": pdb.encode()})
        page.locator("#docking-sdf").set_input_files({"name": "ligand.sdf", "mimeType": "text/plain", "buffer": sdf.encode()})
        page.locator("#docking-shared-frame").check()
        page.locator("#preview").click()
        finish(page)
        for filename in sorted(OUTPUTS | {"figures.zip"}):
            download(page, output, filename)
        record = verify_record(output, pdb, sdf)

        web_job = page.locator(f'#result-links a[href$="/{POSES}"]').get_attribute("href").split("/")[3]
        page.goto(mcp_plan["review_url"])
        finish(page)

        page.goto(rejected_plan["review_url"])
        finish(page, fail=True)
        expect(page.locator("#job-message")).to_contain_text("12–223")
        page.goto(invalid_ligand["review_url"])
        finish(page, fail=True)
        expect(page.locator("#job-message")).to_contain_text("仅含一个分子")
        browser.close()

    web_result = asyncio.run(tool("get_job", {"job_id": web_job}))
    assert web_result["status"] == "completed"
    assert all(web_result["summary"][key] == value for key, value in record["summary"].items())
    mcp_result = asyncio.run(tool("get_job", {"job_id": mcp_plan["id"]}))
    assert mcp_result["status"] == "completed" and mcp_result["summary"]["input_contact_residues"] is None
    urls = {item["name"]: item["url"] for item in mcp_result["artifacts"]}
    assert urls.keys() == OUTPUTS
    assert mcp_result["figure_package"]["url"].endswith(f'/{mcp_plan["id"]}/artifacts/figures.zip')
    credential = base64.b64encode(f"bioagent:{token}".encode("ascii")).decode("ascii")
    headers = {"Authorization": f"Basic {credential}"}
    with urlopen(Request(urls[POSES], headers=headers), timeout=10) as response:
        assert response.read().count(b"$$$$") == mcp_result["summary"]["poses"]
    with urlopen(Request(urls["run.json"], headers=headers), timeout=10) as response:
        mcp_record = json.load(response)
    assert mcp_record["input_sha256"]["upload-ligand.sdf"] == sha256(free_ligand.encode()).hexdigest()
    rejected = asyncio.run(tool("get_job", {"job_id": rejected_plan["id"]}))
    assert rejected["status"] == "failed" and not rejected["artifacts"]

    (output / "validation.json").write_text(json.dumps({
        "web_upload_and_download": "passed", "mcp_submit_and_download": "passed", "cross_channel_readback": "passed",
        "transformed_receptor_and_ligand": "passed", "invalid_target_and_multirecord_ligand": "rejected",
        "summary": record["summary"],
    }, ensure_ascii=False, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the container benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "hsp90-upload")
