"""Audit a paired docking improvement against a frozen holdout.

The command is intended for GitHub Actions. It consumes already-produced baseline
and candidate artifacts and never changes a prediction or selects a pose. RMSD is
recomputed from the SDF files so that a table copied from a worker cannot silently
change the endpoint.
"""
from __future__ import annotations

import argparse
import csv
from html import escape
import json
from math import dist, sqrt
import os
from pathlib import Path
from statistics import NormalDist

if os.environ.get("GITHUB_ACTIONS") != "true":
    raise SystemExit("Holdout comparison runs on GitHub Actions only.")


THRESHOLD = 2.0
TOLERANCE = 0.002


def wilson(k, n, z=1.959963984540054):
    if not n:
        return 0.0, 0.0
    p = k / n
    d = 1 + z * z / n
    c = (p + z * z / (2 * n)) / d
    h = z * ((p * (1 - p) / n + z * z / (4 * n * n)) ** 0.5) / d
    return c - h, c + h


def as_bool(value):
    return str(value).strip().lower() in {"true", "1", "yes"}


def direct_rmsd(pose, reference):
    """Return an unfit, symmetry-aware heavy-atom RMSD in the receptor frame."""
    if pose.GetNumAtoms() != reference.GetNumAtoms():
        raise ValueError("pose and answer have different atom counts")
    a = pose.GetConformer().GetPositions()
    b = reference.GetConformer().GetPositions()
    matches = pose.GetSubstructMatches(reference, uniquify=False, maxMatches=10000)
    if not matches or len(matches) >= 10000:
        raise ValueError("no finite atom mapping for pose")
    return min(
        sqrt(sum(dist(a[k], b[j]) ** 2 for j, k in enumerate(mapping)) / len(mapping))
        for mapping in matches
    )


def read_csv(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))


def audit_case(root, case):
    """Audit one artifact directory and return metrics plus bounded diagnostics."""
    from rdkit import Chem

    case_dir = root / case["id"]
    base = {"status": "error", "poses": 0, "top_rmsd_angstrom": None,
            "best_rmsd_angstrom": None, "best_pose_rank": None,
            "top1_success": False, "best_pose_success": False,
            "valid_pose_count": 0, "error": "missing case directory"}
    if not case_dir.is_dir():
        return base
    error_file = case_dir / "error.txt"
    if error_file.exists():
        base["error"] = error_file.read_text(encoding="utf-8", errors="replace")[-1000:]
        return base
    try:
        rows = read_csv(case_dir / "poses.csv")
        checks = read_csv(case_dir / "pose-checks.csv")
        poses = [mol for mol in Chem.SDMolSupplier(str(case_dir / "poses.sdf"), removeHs=True) if mol]
        refs = [mol for mol in Chem.SDMolSupplier(str(case_dir / "crystal-ligand.sdf"), removeHs=True) if mol]
        if len(refs) != 1 or not rows or len(rows) != len(checks) or len(rows) != len(poses):
            raise ValueError("pose, check and table counts do not agree")
        reference = refs[0]
        audited = []
        for rank, (pose, row, check) in enumerate(zip(poses, rows, checks, strict=True), 1):
            if int(row["rank"]) != rank or int(check["rank"]) != rank:
                raise ValueError("rank order is not consecutive")
            if row.get("pose_id") and pose.HasProp("_Name") and pose.GetProp("_Name") != row["pose_id"]:
                raise ValueError("SDF pose ID differs from poses.csv")
            value = direct_rmsd(pose, reference)
            stated = float(row["rmsd_angstrom"])
            valid = as_bool(row.get("valid", "false"))
            success = valid and value <= THRESHOLD
            audited.append({"rank": rank, "rmsd_angstrom": value, "valid": valid,
                            "success": success,
                            "rmsd_delta_angstrom": abs(value - stated)})
        if max(x["rmsd_delta_angstrom"] for x in audited) > TOLERANCE:
            raise ValueError("reported RMSD differs from independent SDF audit")
        best = min(audited, key=lambda x: x["rmsd_angstrom"])
        return {"status": "success", "poses": len(audited),
                "top_rmsd_angstrom": audited[0]["rmsd_angstrom"],
                "best_rmsd_angstrom": best["rmsd_angstrom"],
                "best_pose_rank": best["rank"],
                "top1_success": audited[0]["success"],
                "best_pose_success": any(x["success"] for x in audited),
                "valid_pose_count": sum(x["valid"] for x in audited),
                "audit_max_delta_angstrom": max(x["rmsd_delta_angstrom"] for x in audited),
                "error": ""}
    except Exception as error:
        return {**base, "error": f"{type(error).__name__}: {str(error)[-1000:]}"}


def csv_write(path, rows):
    fields = list(rows[0]) if rows else ["case_id"]
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader()
        writer.writerows(rows)


def pct(k, n):
    return f"{100 * k / n:.1f}%" if n else "n/a"


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("root", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads((args.root / "manifest.json").read_text(encoding="utf-8"))
    cases = manifest.get("cases", [])
    if not cases:
        raise ValueError("manifest has no frozen cases")
    args.out.mkdir(parents=True, exist_ok=True)
    paired = []
    for case in cases:
        baseline = audit_case(args.root / "baseline", case)
        candidate = audit_case(args.root / "candidate", case)
        paired.append({
            "case_id": case["id"], "target": case.get("target", ""),
            "baseline_status": baseline["status"], "candidate_status": candidate["status"],
            "baseline_top_rmsd_angstrom": baseline["top_rmsd_angstrom"],
            "candidate_top_rmsd_angstrom": candidate["top_rmsd_angstrom"],
            "baseline_best_rmsd_angstrom": baseline["best_rmsd_angstrom"],
            "candidate_best_rmsd_angstrom": candidate["best_rmsd_angstrom"],
            "baseline_rank1_success": baseline["top1_success"],
            "candidate_rank1_success": candidate["top1_success"],
            "baseline_any_pose_success": baseline["best_pose_success"],
            "candidate_any_pose_success": candidate["best_pose_success"],
            "change": ("gain" if not baseline["top1_success"] and candidate["top1_success"]
                       else "loss" if baseline["top1_success"] and not candidate["top1_success"]
                       else "unchanged"),
            "baseline_error": baseline["error"], "candidate_error": candidate["error"],
        })
    n = len(paired)
    baseline_hits = sum(x["baseline_rank1_success"] for x in paired)
    candidate_hits = sum(x["candidate_rank1_success"] for x in paired)
    summary = {
        "cases": n, "threshold_angstrom": THRESHOLD,
        "baseline_rank1_hits": baseline_hits, "candidate_rank1_hits": candidate_hits,
        "baseline_rank1_rate": baseline_hits / n, "candidate_rank1_rate": candidate_hits / n,
        "baseline_wilson95": wilson(baseline_hits, n),
        "candidate_wilson95": wilson(candidate_hits, n),
        "gains": sum(x["change"] == "gain" for x in paired),
        "losses": sum(x["change"] == "loss" for x in paired),
        "baseline_any_pose_hits": sum(x["baseline_any_pose_success"] for x in paired),
        "candidate_any_pose_hits": sum(x["candidate_any_pose_success"] for x in paired),
        "endpoint": "rank 1 with unfit symmetry-aware heavy-atom RMSD <= 2.0 A and all non-RMSD checks passing",
        "audit": "RDKit independent SDF RMSD audit; reported values must agree within 0.002 A",
    }
    csv_write(args.out / "paired.csv", paired)
    (args.out / "summary.json").write_text(json.dumps(summary, indent=2) + "\n", encoding="utf-8")
    rows = []
    for item in paired:
        state = {"gain": "GAIN", "loss": "LOSS", "unchanged": "—"}[item["change"]]
        b = "PASS" if item["baseline_rank1_success"] else "MISS"
        c = "PASS" if item["candidate_rank1_success"] else "MISS"
        br = "—" if item["baseline_top_rmsd_angstrom"] is None else f"{item['baseline_top_rmsd_angstrom']:.3f}"
        cr = "—" if item["candidate_top_rmsd_angstrom"] is None else f"{item['candidate_top_rmsd_angstrom']:.3f}"
        cls = " gain" if item["change"] == "gain" else " loss" if item["change"] == "loss" else ""
        rows.append(f"<tr class='{cls.strip()}'><td>{escape(item['case_id'])}</td><td>{escape(str(item['target']))}</td>"
                    f"<td>{b}<br><small>{br} Å</small></td><td>{c}<br><small>{cr} Å</small></td>"
                    f"<td class='change'>{state}</td></tr>")
    b_lo, b_hi = summary["baseline_wilson95"]
    c_lo, c_hi = summary["candidate_wilson95"]
    html = f"""<!doctype html>
<meta charset='utf-8'><title>BioAgent paired docking improvement audit</title>
<style>
:root{{--ink:#172330;--muted:#5d6c78;--line:#d9e2ea;--blue:#2369a8;--green:#087f5b;--red:#b5473d;--paper:#fbfcfe}}
body{{font:15px/1.5 Arial,sans-serif;color:var(--ink);background:var(--paper);max-width:1080px;margin:42px auto;padding:0 28px}}
h1{{font:30px Georgia,serif;letter-spacing:-.02em;margin-bottom:4px}} h2{{font:18px Georgia,serif;margin-top:32px}}
.dek{{color:var(--muted);max-width:760px}} .cards{{display:flex;gap:14px;flex-wrap:wrap;margin:24px 0}}
.card{{background:white;border:1px solid var(--line);border-radius:10px;padding:15px 18px;min-width:150px}}
.value{{font:26px Georgia,serif}} .label{{font-size:12px;color:var(--muted);text-transform:uppercase;letter-spacing:.08em}}
.bar{{height:8px;background:#e7edf3;border-radius:4px;margin-top:8px;overflow:hidden}}.bar i{{display:block;height:100%;background:var(--blue)}}
table{{width:100%;border-collapse:collapse;background:white;border:1px solid var(--line)}}th,td{{text-align:left;padding:10px 11px;border-bottom:1px solid var(--line)}}th{{font-size:12px;text-transform:uppercase;letter-spacing:.06em;color:var(--muted)}}
tr.gain{{background:#effaf6}}tr.loss{{background:#fff4f1}}td.change{{font-weight:bold;color:var(--muted)}}tr.gain td.change{{color:var(--green)}}tr.loss td.change{{color:var(--red)}}small{{color:var(--muted)}}
.note{{color:var(--muted);font-size:13px;margin-top:24px}}
</style>
<h1>Paired docking improvement audit</h1>
<p class='dek'>A frozen, paired comparison of baseline and candidate predictions. The primary endpoint requires the rank-1 pose to have unfit symmetry-aware heavy-atom RMSD ≤ 2.0 Å and to pass every non-RMSD geometry and chemistry check.</p>
<div class='cards'><div class='card'><div class='label'>Cases</div><div class='value'>{n}</div></div>
<div class='card'><div class='label'>Baseline</div><div class='value'>{baseline_hits}/{n} · {pct(baseline_hits,n)}</div><div class='bar'><i style='width:{100*baseline_hits/n:.1f}%'></i></div><small>95% Wilson {100*b_lo:.1f}–{100*b_hi:.1f}%</small></div>
<div class='card'><div class='label'>Candidate</div><div class='value'>{candidate_hits}/{n} · {pct(candidate_hits,n)}</div><div class='bar'><i style='width:{100*candidate_hits/n:.1f}%;background:var(--green)'></i></div><small>95% Wilson {100*c_lo:.1f}–{100*c_hi:.1f}%</small></div>
<div class='card'><div class='label'>Net change</div><div class='value'>{candidate_hits-baseline_hits:+d}</div><small>{summary['gains']} gains · {summary['losses']} losses</small></div></div>
<h2>Paired case results</h2><table><thead><tr><th>Case</th><th>Target</th><th>Baseline rank 1</th><th>Candidate rank 1</th><th>Change</th></tr></thead><tbody>{''.join(rows)}</tbody></table>
<p class='note'>Any-pose diagnostic: baseline {summary['baseline_any_pose_hits']}/{n}, candidate {summary['candidate_any_pose_hits']}/{n}. RMSD values were independently recomputed from the exported SDF files. This study is a known-site pose-recovery comparison and does not estimate affinity, activity, blind-pocket discovery or unseen-target performance.</p>"""
    (args.out / "report.html").write_text(html, encoding="utf-8")


if __name__ == "__main__":
    main()
