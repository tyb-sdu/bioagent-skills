"""Compare survival workflow outputs with R and exercise Chrome and MCP stdio."""

import asyncio
import csv
from hashlib import sha256
import json
from math import isclose
import os
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory
from zipfile import ZipFile

from playwright.sync_api import expect, sync_playwright

from bioagent_skills import survival
from bioagent_skills.jobs import JobError
from check_trajectory_workflow import SmokeJobStore, wait_for_completed
from workbench_browser import approve_in_browser, call_stdio, running_workbench


DATA_SOURCE = "https://stat.ethz.ch/R-manual/R-devel/library/survival/html/lung.html"
R_CODE = r"""
library(survival)
setwd(commandArgs(trailingOnly = TRUE)[1])
options(digits = 17)

reference <- function(data, prefix) {
    fit <- survfit(Surv(time, event) ~ group, data = data, timefix = FALSE, conf.type = "log-log")
    groups <- rep(sub("^group=", "", names(fit$strata)), fit$strata)
    estimates <- data.frame(group = groups, time = fit$time, at_risk = fit$n.risk,
                            events = fit$n.event, censored = fit$n.censor, survival = fit$surv,
                            lower = fit$lower, upper = fit$upper)
    write.csv(estimates, paste0(prefix, "-curve.csv"), row.names = FALSE)
    test <- survdiff(Surv(time, event) ~ group, data = data, rho = 0)
    df <- length(test$n) - 1L
    stats <- data.frame(chi_square = test$chisq, df = df, p_value = pchisq(test$chisq, df, lower.tail = FALSE))
    write.csv(stats, paste0(prefix, "-test.csv"), row.names = FALSE)
}

lung <- survival::lung
public <- data.frame(sample_id = sprintf("L%03d", seq_len(nrow(lung))), time = lung$time,
                     event = as.integer(lung$status == 2L), group = ifelse(lung$sex == 1L, "Male", "Female"))
write.csv(public[, c("sample_id", "time", "event")], "lung.csv", row.names = FALSE)
write.table(public[nrow(public):1, c("sample_id", "group")], "lung-groups.tsv", sep = "\t",
            row.names = FALSE, quote = FALSE)
reference(public, "lung")

demo <- merge(read.csv("demo.csv"), read.delim("demo-groups.tsv"), by = "sample_id")
reference(demo, "demo")
writeLines(as.character(packageVersion("survival")), "r-version.txt")
"""


def check_entry_points(store, reference, output):
    with running_workbench(store) as (server, credentials):
        planned = asyncio.run(call_stdio(store, server.server_port, "prepare_survival_analysis", {
            "followup_table": survival.DEMO_FOLLOWUP.decode(), "groups_table": survival.DEMO_GROUPS.decode(),
        }))
        assert planned["status"] == "pending" and planned["plan"]["input_mode"] == "follow-up-tables"
        assert planned["review_url"].startswith(server.origin + "/#job=")
        with sync_playwright() as driver:
            browser = driver.chromium.launch(channel="chrome")
            page = browser.new_page(http_credentials=credentials)
            page.goto(server.origin)
            expect(page.locator("#workflow optgroup").first.locator("option")).to_have_count(3)
            page.locator("#workflow").select_option("target-gene-coexpression")
            expect(page.locator("#scope-heading")).to_contain_text("探索性分析")
            expect(page.locator("#scope-source")).to_be_hidden()
            page.locator("#workflow").select_option(survival.WORKFLOW_ID)
            expect(page.locator("#scope-heading")).to_contain_text("独立随访个体")
            expect(page.locator("#scope-validation")).to_contain_text("R survival")
            page.locator('input[name="mode"][value="custom"]').check()
            page.locator("#survival-followup").set_input_files(str(reference / "lung.csv"))
            page.locator("#survival-groups").set_input_files(str(reference / "lung-groups.tsv"))
            page.locator("#preview").click()
            for prefix in ("lung", "demo"):
                if prefix == "demo":
                    page.goto(planned["review_url"])
                approve_in_browser(page)
                expect(page.locator("#job-scope")).to_contain_text("右删失")
                expect(page.get_by_role("link", name="总体 log-rank 检验")).to_be_visible()
                with page.expect_download() as download:
                    page.get_by_role("link", name="生存分析结果包").click()
                download.value.save_as(output / f"{prefix}-survival.zip")
            browser.close()
        done = asyncio.run(call_stdio(store, server.server_port, "get_job", {"job_id": planned["id"]}))
        assert done["status"] == "completed"
        assert done["method_scope"]["role"] == "primary"
        assert {item["name"] for item in done["artifacts"]} == set(survival.OUTPUTS)
        result = done["summary"]
        assert result["matched_samples"] == 12 and result["groups"] == 3 and result["events"] == 7
        assert result["followup_only"] == result["groups_only"] == 1
        assert result["log_rank"]["status"] == "tested" and result["log_rank"]["df"] == 2


def verify_archive(path, reference, prefix, followup, groups):
    with (reference / f"{prefix}-curve.csv").open(encoding="utf-8", newline="") as stream:
        expected = {(row["group"], float(row["time"])): row for row in csv.DictReader(stream)}
    with (reference / f"{prefix}-test.csv").open(encoding="utf-8", newline="") as stream:
        test = next(csv.DictReader(stream))
    with ZipFile(path) as archive:
        assert archive.testzip() is None
        assert set(archive.namelist()) == {"report.html", "plot.png", "figure.svg",
                                         survival.CURVE_CSV, survival.TEST_CSV, "run.json"}
        rows = {(row["group"], float(row["time"])): row for row in
                csv.DictReader(archive.read(survival.CURVE_CSV).decode().splitlines())}
        assert rows.keys() == expected.keys()
        for key, row in rows.items():
            other = expected[key]
            assert isclose(float(row["survival"]), float(other["survival"]), rel_tol=0, abs_tol=1e-12), key
            assert all(int(row[name]) == int(other[name]) for name in ("at_risk", "events", "censored")), key
        import numpy as np
        for group in {key[0] for key in expected}:
            data = [expected[key] for key in sorted(expected) if key[0] == group]
            profile = {k: np.array([float(x[col]) for x in data]) for k, col in
                       (("time", "time"), ("survival", "survival"), ("risk", "at_risk"),
                        ("event_counts", "events"), ("censor_counts", "censored"))}
            for bound, column in zip(survival._confidence(profile), ("lower", "upper")):
                for value, source in zip(bound, data):
                    if 0 < float(source["survival"]) < 1:
                        assert isclose(value, float(source[column]), abs_tol=1e-10)
                    else:
                        assert np.isnan(value)
            ticks = np.r_[0, profile["time"], profile["time"][-1] + 1]
            counts = survival._followup_counts(profile, ticks)
            assert np.all(np.sum(counts, axis=0) == profile["risk"][0])
            assert np.array_equal(counts[0][1:-1], profile["risk"])
        result = next(csv.DictReader(archive.read(survival.TEST_CSV).decode().splitlines()))
        assert result["status"] == "tested" and int(result["df"]) == int(test["df"])
        for field in ("chi_square", "p_value"):
            assert isclose(float(result[field]), float(test[field]), rel_tol=1e-10, abs_tol=1e-12), result
        report = archive.read("report.html").decode()
        assert all(text in report for text in ("Kaplan–Meier", "log-rank", "右删失", "data:image/png;base64,"))
        record = json.loads(archive.read("run.json"))
        assert record["source_sha256"] == {"followup": sha256(followup).hexdigest(), "groups": sha256(groups).hexdigest()}
        assert record["log_rank"]["status"] == result["status"] and record["log_rank"]["df"] == int(result["df"])
        assert record["log_rank"]["p_value"] == float(result["p_value"])
        return {"summary": record["summary"], "log_rank": record["log_rank"], "curve_points_verified": len(expected)}


def check_edge_cases(store):
    # A tied event and censor must both be in the pre-exit denominator.
    import numpy as np
    p = {"samples": 2, "events": 1, "censored": 1, "event_counts": np.array([1]),
         "censor_counts": np.array([1]), "risk": np.array([2]), "survival": np.array([.5])}
    summary = {"matched_samples": 4, "events": 2, "censored": 2, "groups": 2}
    test = {"status": "tested", "p_value": 1., "df": 1, "chi_square": 0.}
    survival._verify_risk_sets([p, p], summary, test)
    for wrong in ({"risk": np.array([1])}, {"survival": np.array([.9])}, {"events": 2}):
        try:
            survival._verify_risk_sets([{**p, **wrong}, p], summary, test)
        except survival.SurvivalError:
            continue
        raise AssertionError("Inconsistent risk set accepted")

    def expect_invalid(table, groups, message):
        try:
            store.create(survival.TITLE, workflow_id=survival.WORKFLOW_ID, table=table, groups=groups)
        except JobError as error:
            assert message in str(error)
        else:
            raise AssertionError(f"An invalid input was accepted: {message}")

    table = survival.DEMO_FOLLOWUP
    groups = survival.DEMO_GROUPS
    expect_invalid(table, None, "同时提供")
    expect_invalid(table, groups + b"Late\tC4\n", "无效或重复")
    expect_invalid(table.replace(b"A1,0,1", b"A1,0,2"), groups, "event")
    expect_invalid(table.replace(b"A1,0,1", b"A1,-1,1"), groups, "time")
    expect_invalid(table, b"sample_id,group\nA1,Early\n", "2 至 6")
    for status, followup in (
        ("no_events", b"sample_id,time,event\nA1,1,0\nA2,4,0\nB1,2,0\nB2,3,0\n"),
        ("insufficient_overlap", b"sample_id,time,event\nA1,0,0\nA2,1,0\nB1,2,1\nB2,3,1\n"),
    ):
        metadata = "sample_id,group\nB2,比较组\nA1,对照组\nA2,对照组\nB1,比较组\n".encode()
        job = store.create(survival.TITLE, workflow_id=survival.WORKFLOW_ID, table=followup, groups=metadata)
        job_id = wait_for_completed(store, store.submit(job["id"]))["id"]
        record = json.loads(store.artifact(job_id, "run.json").read_text(encoding="utf-8"))
        assert record["log_rank"] == {"status": status, "chi_square": None, "df": None, "p_value": None}
        report = store.artifact(job_id, "report.html").read_text(encoding="utf-8")
        assert "对照组" in report and "无法进行" in report and "未达到" in report


def main(output):
    output.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory() as temporary:
        reference = Path(temporary)
        (reference / "demo.csv").write_bytes(survival.DEMO_FOLLOWUP)
        (reference / "demo-groups.tsv").write_bytes(survival.DEMO_GROUPS)
        script = reference / "reference.R"
        script.write_text(R_CODE, encoding="utf-8")
        subprocess.run(["Rscript", "--vanilla", str(script), str(reference)], check=True, timeout=45)
        store = SmokeJobStore(reference / "jobs")
        check_edge_cases(store)
        check_entry_points(store, reference, output)
        public = verify_archive(output / "lung-survival.zip", reference, "lung",
                                (reference / "lung.csv").read_bytes(), (reference / "lung-groups.tsv").read_bytes())
        demo = verify_archive(output / "demo-survival.zip", reference, "demo", survival.DEMO_FOLLOWUP, survival.DEMO_GROUPS)
        assert public["summary"]["matched_samples"] == 228 and public["summary"]["events"] == 165
        validation = {"source": DATA_SOURCE, "reference": "R survival " + (reference / "r-version.txt").read_text().strip(),
                      "browser": "passed", "mcp_stdio": "passed", "public": public, "demo": demo}
    (output / "validation.json").write_text(json.dumps(validation, indent=2) + "\n", encoding="utf-8")
    print(json.dumps(validation, sort_keys=True))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the survival benchmark on GitHub Actions.")
    main(Path(os.environ["RUNNER_TEMP"]) / "survival-benchmark")
