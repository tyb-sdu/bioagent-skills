"""Freeze an independent Astex Diverse Set human subset on GitHub Actions.

This script only downloads public metadata and reference inputs. It never docks or scores.
"""
from __future__ import annotations

import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import sys
import importlib.util
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "holdout"))
_cohort_spec = importlib.util.spec_from_file_location(
    "bioagent_holdout_cohort", Path(__file__).resolve().parents[1] / "holdout" / "cohort.py")
cohort = importlib.util.module_from_spec(_cohort_spec)
assert _cohort_spec.loader is not None
_cohort_spec.loader.exec_module(cohort)
sys.modules["cohort"] = cohort
_spec = importlib.util.spec_from_file_location(
    "bioagent_holdout_stage", Path(__file__).resolve().parents[1] / "holdout" / "stage.py")
common = importlib.util.module_from_spec(_spec)
assert _spec.loader is not None
_spec.loader.exec_module(common)

# The compatibility rules deliberately leave eight independent cases from the
# official 85-complex Astex set. Keep the full decision log and count all eight.
CAP = 8
SOURCE = "https://doi.org/10.1021/jm061277y"
OLD_PDB = {"2XHT", "3MXF", "1M17", "1IEP"}
OLD_CCD = {"C0Y", "JQ1", "AQ4", "STI"}
OLD_UNIPROT = {"P07900", "P08238", "O60885", "P00533", "P00519", "P00520",
               "Q99685", "Q9Y233", "P68400", "P10275", "Q460N3", "P17931",
               "P29317", "Q12830", "P01009", "P00374", "P80188", "P07949",
               "Q02127", "P25440", "Q9UGN5"}


def read_candidates():
    with (Path(__file__).with_name("candidates.csv")).open(newline="") as stream:
        rows = list(csv.DictReader(stream))
    assert len(rows) == len({(row["pdb"], row["ccd"]) for row in rows})
    return rows


def freeze_rows():
    entries = sorted({row["pdb"] for row in read_candidates()})
    metadata, obsolete = cohort.metadata(entries)
    rows, decisions = [], []
    seen_targets, seen_ccd = set(), set()
    for candidate in read_candidates():
        code = candidate["pdb"] + "_" + candidate["ccd"]
        if candidate["pdb"] in obsolete:
            decisions.append(dict(id=code, decision="obsolete RCSB entry"))
            continue
        row = cohort.eligible(metadata[candidate["pdb"]], candidate["ccd"])
        if not row:
            decisions.append(dict(id=code, decision="not single-chain human protein or excluded"))
            continue
        rec = dict(zip(("pdb", "ccd", "uniprot", "chains", "resolution", "target"), row))
        if rec["pdb"] in OLD_PDB or rec["ccd"] in OLD_CCD or rec["uniprot"] in OLD_UNIPROT:
            decisions.append(dict(id=code, decision="overlaps development panel"))
            continue
        if rec["uniprot"] in seen_targets or rec["ccd"] in seen_ccd:
            decisions.append(dict(id=code, decision="duplicate target or CCD"))
            continue
        if len(rows) >= CAP:
            decisions.append(dict(id=code, decision="reserve, not screened"))
            continue
        print("SCREEN", code, rec["target"], flush=True)
        try:
            meta, inputs, answer = common.stage(rec)
        except common.Ineligible as error:
            decisions.append(dict(id=code, decision=str(error)))
            print("SKIP", code, str(error), flush=True)
            continue
        meta["cohort"] = "Astex Diverse Set"
        rows.append(meta)
        seen_targets.add(rec["uniprot"])
        seen_ccd.add(rec["ccd"])
        decisions.append(dict(id=code, decision="included"))
        print("STAGED", code, rec["target"], flush=True)
    return rows, decisions


def main():
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("External panel staging runs on GitHub Actions only.")
    root = Path(os.environ["RUNNER_TEMP"]) / "external-stage"
    root.mkdir()
    rows, decisions = freeze_rows()
    assert len(rows) == CAP, f"only {len(rows)} compatible Astex human complexes"
    rows.sort(key=lambda row: sha256(("bioagent-astex-v1:" + row["id"]).encode()).hexdigest())
    with ZipFile(root / "queries.zip", "w") as queries, ZipFile(root / "answers.zip", "w") as answers:
        for rec in rows:
            meta, inputs, answer = common.stage(rec)
            for name, raw in inputs.items():
                queries.writestr(ZipInfo(f"{rec['id']}/{name}"), raw, compress_type=ZIP_DEFLATED)
            answers.writestr(ZipInfo(f"{rec['id']}/crystal.sdf"), answer, compress_type=ZIP_DEFLATED)
    with (root / "selection.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=["id", "decision"], lineterminator="\n")
        writer.writeheader()
        writer.writerows(decisions)
    manifest = {
        "cohort": "Astex Diverse Set human subset",
        "source": SOURCE,
        "source_sha256": sha256((Path(__file__).with_name("candidates.csv")).read_bytes()).hexdigest(),
        "cases": rows,
        "source_run": os.environ["GITHUB_RUN_ID"],
        "source_commit": os.environ["GITHUB_SHA"],
    }
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("TOTAL", len(rows), flush=True)


if __name__ == "__main__":
    main()
