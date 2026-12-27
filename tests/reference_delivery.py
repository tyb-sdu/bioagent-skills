"""Approve a real stdio plan in Chrome and compare the downloaded files to the worker output."""
import asyncio
import json
from zipfile import ZipFile

from playwright.sync_api import sync_playwright, expect

from workbench_browser import approve_in_browser, call_stdio, running_workbench


def verify_delivery(store, output, source, tool, args, archive_name, link, stem, *, upload=None):
    output.mkdir(parents=True, exist_ok=True)
    with running_workbench(store) as (server, credentials):
        planned = asyncio.run(call_stdio(store, server.server_port, tool, {"source_job_id": source, **args}))
        assert planned["status"] == "pending" and planned["plan"]["source_job_id"] == source
        if upload:
            option = "moderated_primary" if args.get("moderated_primary") else "limma_treat"
            assert planned["plan"]["contrast"][option] is True
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(server.origin)
            page.locator("#workflow").select_option(planned["plan"]["id"])
            page.locator('input[name="mode"][value="custom"]').check()
            if upload:
                expect(page.locator("#protein-treat")).to_have_value("off")
                for name, data in (("table", upload), ("groups", args["groups_tsv"].encode())):
                    page.locator("#protein-" + name).set_input_files(
                        {"name": name + ".tsv", "mimeType": "text/tab-separated-values", "buffer": data})
                page.locator("#protein-scale").select_option("linear")
                for field in ("comparison", "reference"):
                    page.locator("#protein-" + field).fill(args[field])
                page.locator("#protein-margin").fill(str(args["min_abs_log2fc"]))
                page.locator("#protein-treat").select_option("primary" if args.get("moderated_primary") else "on")
                with page.expect_response(lambda r: r.url.endswith("/api/jobs") and r.request.method == "POST") as pending:
                    page.locator("#preview").click()
                preview = pending.value.json()
                assert preview["status"] == "pending" and preview["plan"]["contrast"] == planned["plan"]["contrast"]
            else:
                page.locator("#singlecell-panel").select_option("pbmc")
                expect(page.locator("#singlecell-panel")).to_have_value("pbmc")
            page.goto(planned["review_url"])
            page.reload()
            approve_in_browser(page)
            with page.expect_download() as downloaded:
                page.get_by_role("link", name=link, exact=True).click()
            target = output / archive_name
            downloaded.value.save_as(target)
            browser.close()
        finished = asyncio.run(call_stdio(store, server.server_port, "get_job", {"job_id": planned["id"]}))
        assert finished["status"] == "completed" and finished["figure_package"]["name"] == "figures.zip"
        assert archive_name in {item["name"] for item in finished["artifacts"]}
        assert target.read_bytes() == store.artifact(planned["id"], archive_name).read_bytes()
        with ZipFile(target) as archive, ZipFile(store.artifact(planned["id"], "figures.zip")) as figures:
            assert archive.testzip() is None and figures.testzip() is None
            record = json.loads(archive.read("run.json"))
            for ext in (".png", ".svg", ".pdf"):
                name = stem + ext
                data = figures.read(name)
                if ext != ".pdf":
                    assert archive.read("figure.svg" if name == "plot.svg" else name) == data
                (output / name).write_bytes(data)
            if upload:
                if args.get("moderated_primary"):
                    assert finished["summary"]["primary_test"] == record["moderation"]["test"] == "TREAT"
                    assert finished["summary"]["holm"]["alpha"] == record["holm"]["alpha"] == .025
                    assert "limma_treat" not in record and "protein-treat.csv" not in archive.namelist()
                    assert finished["summary"]["tested"] == record["holm"]["tests"]
                else:
                    assert finished["summary"]["limma_treat"]["tested"] == record["limma_treat"]["tested"]
                assert "protein-holm.csv" in archive.namelist()
                assert finished["summary"]["holm"]["tests"] == record["holm"]["tests"]
            else:
                assert finished["summary"]["reference_assigned"] == record["summary"]["reference_assigned"]
                assert "pbmc-needs-review.csv" in archive.namelist()
                assert "pbmc-recovered.csv" in archive.namelist()
                assert finished["summary"]["reference_recovered"] == record["summary"]["reference_recovered"]
                assert finished["summary"]["reference_supported"] == record["summary"]["reference_supported"]
            (output / (stem + "-report.html")).write_bytes(archive.read("report.html"))
        print("Verified stdio planning, Chrome approval and ZIP download, then MCP summary:", stem, flush=True)
        return finished["summary"]
