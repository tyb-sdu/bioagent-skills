"""Score locked predictions against the answer key after prediction artifacts exist."""
from __future__ import annotations

import argparse
import csv
from html import escape
import json
from math import sqrt
import os
from pathlib import Path
from statistics import NormalDist
from zipfile import ZipFile

if os.environ.get("GITHUB_ACTIONS") != "true":
    raise SystemExit("Holdout scoring runs on GitHub Actions only.")

from rdkit import Chem
from rdkit.Chem import rdMolAlign
from posebusters import PoseBusters


THRESHOLD = 2.0


def wilson(k, n, z=1.959963984540054):
    if not n:
        return 0.0, 0.0
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2*n)) / d
    h = z * sqrt(p * (1-p) / n + z*z / (4*n*n)) / d
    return c-h, c+h


def rmsd(pose, reference):
    value = rdMolAlign.CalcRMS(pose, reference)
    if value < 0 or not (value == value):
        raise ValueError("invalid RMSD")
    return float(value)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--queries", type=Path, required=True)
    ap.add_argument("--answers", type=Path, required=True)
    ap.add_argument("--predictions", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    manifest = json.loads(args.manifest.read_text())
    with ZipFile(args.answers) as archive:
        archive.extractall(args.out / "answers")
    with ZipFile(args.queries) as archive:
        archive.extractall(args.out / "queries")
    records = []
    per_pose = []
    for case in manifest["cases"]:
        code = case["id"]
        root = args.predictions / code
        status_path = root / "status.json"
        status = json.loads(status_path.read_text()) if status_path.exists() else {"status": "missing"}
        result = {"case_id": code, "pdb": case["pdb"], "ligand": case["ccd"],
                  "target": case["target"], "status": status.get("status", "missing"),
                  "poses": 0, "top_rmsd_angstrom": None, "best_rmsd_angstrom": None,
                  "best_pose_rank": None, "top1_success": False, "best_pose_success": False,
                  "valid_pose_count": 0, "error": status.get("error", "")}
        if status.get("status") == "success" and (root / "poses.sdf").exists():
            crystal_path = args.out / "answers" / f"{code}/crystal.sdf"
            receptor_path = args.out / "queries" / f"{code}/receptor.pdb"
            crystal = Chem.MolFromMolFile(str(crystal_path), removeHs=True)
            if crystal is None:
                result.update(status="scoring_error", error="invalid answer SDF")
            else:
                mols = [mol for mol in Chem.SDMolSupplier(str(root / "poses.sdf"), removeHs=True) if mol]
                try:
                    frame = PoseBusters(config="redock", max_workers=0).bust(
                        root / "poses.sdf", crystal_path, receptor_path)
                    if len(frame) != len(mols):
                        raise ValueError("PoseBusters row count mismatch")
                    local = []
                    for rank, (mol, (_, checks)) in enumerate(zip(mols, frame.iterrows(), strict=True), 1):
                        value = rmsd(mol, crystal)
                        def passed(value):
                            return value is not None and value == value and bool(value)
                        failed = [str(k) for k, flag in checks.items()
                                  if k != "rmsd_≤_2å" and not passed(flag)]
                        valid = not failed
                        success = valid and value <= THRESHOLD
                        local.append({"case_id": code, "rank": rank,
                                      "vina_score_kcal_mol": mol.GetProp("VinaScore_kcal_mol"),
                                      "rmsd_angstrom": value, "valid": valid,
                                      "success": success, "failed_checks": "|".join(failed)})
                    per_pose.extend(local)
                    best = min(local, key=lambda p: p["rmsd_angstrom"])
                    result.update(poses=len(local), top_rmsd_angstrom=local[0]["rmsd_angstrom"],
                                  best_rmsd_angstrom=best["rmsd_angstrom"], best_pose_rank=best["rank"],
                                  top1_success=local[0]["success"], best_pose_success=any(p["success"] for p in local),
                                  valid_pose_count=sum(p["valid"] for p in local), status="success")
                except Exception as error:
                    result.update(status="scoring_error", error=f"{type(error).__name__}: {str(error)[-500:]}")
        records.append(result)
    n = len(records)
    k = sum(bool(r["top1_success"]) for r in records)
    lo, hi = wilson(k, n)
    summary = {"n": n, "rank1_hits": k, "rank1_rate": k/n if n else 0,
               "rank1_wilson95": [lo, hi],
               "any_pose_hits": sum(bool(r["best_pose_success"]) for r in records),
               "engine": "Meeko 0.7.1 / AutoDock Vina 1.2.7 / RDKit 2025.9.3 / PoseBusters 0.6.5",
               "endpoint": "rank 1, symmetry-aware heavy-atom RMSD <= 2.0 A and all non-RMSD PoseBusters redock checks"}
    with (args.out / "benchmark.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(records[0]), lineterminator="\n")
        writer.writeheader(); writer.writerows(records)
    with (args.out / "poses.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(per_pose[0]) if per_pose else ["case_id"], lineterminator="\n")
        writer.writeheader(); writer.writerows(per_pose)
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n")
    rows = "".join(f"<tr><td>{escape(r['case_id'])}</td><td>{escape(r['target'])}</td>"
                    f"<td>{escape(str(r['status']))}</td><td>{r['top_rmsd_angstrom'] if r['top_rmsd_angstrom'] is not None else '—'}</td>"
                    f"<td>{'PASS' if r['top1_success'] else 'MISS'}</td></tr>" for r in records)
    html = f"""<!doctype html><meta charset=utf-8><title>BioAgent external redocking</title>
<style>body{{font:15px Arial,sans-serif;color:#16202a;max-width:1100px;margin:40px auto;padding:0 24px}}h1{{font:28px Georgia,serif}}table{{border-collapse:collapse;width:100%}}th,td{{border-bottom:1px solid #d7dee7;padding:9px;text-align:left}}th{{color:#405466}}.pass{{color:#087f5b}}</style>
<h1>BioAgent human holo redocking holdout</h1><p>Primary endpoint: rank 1 with symmetry-aware heavy-atom RMSD ≤ 2.0 Å and every non-RMSD PoseBusters redock check passing.</p>
<p><strong>{k}/{n}</strong> rank-1 successes, {summary['rank1_rate']:.1%} (95% Wilson interval {lo:.1%}–{hi:.1%}). Any returned pose: {summary['any_pose_hits']}/{n}.</p>
<table><thead><tr><th>Case</th><th>Target</th><th>Status</th><th>Rank-1 RMSD (Å)</th><th>Primary</th></tr></thead><tbody>{rows}</tbody></table>
<p>These are known-site pose-recovery cases. They do not estimate affinity, activity, blind-pocket discovery or unseen-target performance. All failures remain in the denominator.</p>"""
    (args.out / "report.html").write_text(html)


if __name__ == "__main__":
    main()
