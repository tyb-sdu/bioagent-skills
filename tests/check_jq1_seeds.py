"""Test search sensitivity on 3MXF only. Never use reference distances to pick a seed."""

import csv
import json
import os
from pathlib import Path
import sys
import tempfile
from unittest.mock import patch


SEEDS = range(20261222, 20261227)


def replicate(root, seed):
    from bioagent_skills import docking_benchmark as panel

    assert seed in SEEDS and panel.START_SEED == panel.engine.SEED == SEEDS.start
    case = next(c for c in panel.CASES if c.case_id == "3MXF_JQ1")
    with tempfile.TemporaryDirectory() as tmp, patch.object(panel.engine, "SEED", seed):
        panel._run_case(Path(tmp), case)
        run = json.loads((Path(tmp) / "run.json").read_text(encoding="utf-8"))
    start = run["starting_ligand"]
    assert start["seed"] == SEEDS.start and start["formal_charge"] == 1
    row = {"vina_seed": seed, "etkdg_seed": start["seed"], "start_sha256": start["sha256"],
           "top_score_kcal_mol": run["poses"][0]["vina_score_kcal_mol"]}
    row.update({key: run["case"][key] for key in (
        "top_rmsd_angstrom", "best_rmsd_angstrom", "best_pose_rank", "top1_success",
        "best_pose_success", "valid_pose_count", "poses")})
    print("RESULT", row, flush=True)
    (root / f"seed-{seed}.json").write_text(json.dumps(row, allow_nan=False), encoding="utf-8")


def summarize(root):
    rows = [json.loads((root / f"seed-{seed}.json").read_text(encoding="utf-8")) for seed in SEEDS]
    assert [r["vina_seed"] for r in rows] == list(SEEDS)
    assert len({r["start_sha256"] for r in rows}) == 1
    with (root / "jq1-seeds.csv").open("w", newline="", encoding="utf-8") as f:
        writer = csv.DictWriter(f, fieldnames=list(rows[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)
    first = sum(r["top1_success"] for r in rows)
    any_pose = sum(r["best_pose_success"] for r in rows)
    with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as f:
        print("### 3MXF / JQ1 · same starting ligand, five Vina seeds\n", file=f)
        print(f"Rank 1 recovered {first}/5. Any pose recovered {any_pose}/5. These repeat one complex.\n", file=f)
        print("| Vina seed | Rank 1 (Å) | Minimum (Å) | Closest rank | Rank 1 hit |", file=f)
        print("| --- | ---: | ---: | ---: | --- |", file=f)
        for r in rows:
            print(f"| {r['vina_seed']} | {r['top_rmsd_angstrom']:.3f} | {r['best_rmsd_angstrom']:.3f} "
                  f"| {r['best_pose_rank']} | {r['top1_success']} |", file=f)


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run on GitHub Actions.")
    out = Path(os.environ["RUNNER_TEMP"])
    if sys.argv[1] == "summary":
        summarize(out)
    else:
        replicate(out, int(sys.argv[1]))
