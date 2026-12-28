"""Run one locked holdout prediction. The answer key is never read here."""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import shutil
import sys
from zipfile import ZipFile

if os.environ.get("GITHUB_ACTIONS") != "true":
    raise SystemExit("Holdout prediction runs on GitHub Actions only.")

from rdkit import Chem
from bioagent_skills import hsp90_case as engine


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--queries", type=Path, required=True)
    ap.add_argument("--manifest", type=Path, required=True)
    ap.add_argument("--index", type=int, required=True)
    ap.add_argument("--out", type=Path, required=True)
    args = ap.parse_args()
    manifest = json.loads(args.manifest.read_text())
    try:
        args.case = manifest["cases"][args.index]["id"]
    except (IndexError, KeyError, TypeError) as error:
        raise ValueError("prediction index is outside the frozen case list") from error
    args.out = args.out / args.case
    args.out.mkdir(parents=True, exist_ok=True)
    status = {"case": args.case, "status": "error", "engine": engine.__name__}
    try:
        with ZipFile(args.queries) as archive:
            names = {f"{args.case}/{name}" for name in ("receptor.pdb", "ideal.sdf", "center.json")}
            if not names <= set(archive.namelist()):
                raise ValueError("query archive is missing a required input")
            work = args.out / "work"
            work.mkdir()
            for name in names:
                archive.extract(name, work)
            case_dir = work / args.case
            shutil.copy2(case_dir / "receptor.pdb", args.out / "receptor.pdb")
            shutil.copy2(case_dir / "ideal.sdf", args.out / "ideal.sdf")
            shutil.copy2(case_dir / "center.json", args.out / "center.json")
        ideal = Chem.MolFromMolFile(str(args.out / "ideal.sdf"), removeHs=True)
        if ideal is None or ideal.GetNumConformers() != 1 or not ideal.GetConformer().Is3D():
            raise ValueError("invalid ideal ligand")
        start = Chem.AddHs(ideal, addCoords=True)
        receptor = engine._receptor_pdbqt(args.out, show_details=True)
        center = json.loads((args.out / "center.json").read_text())
        docked, scores = engine._dock(args.out, start, receptor, center, lambda *_: None, "")
        rows = []
        with Chem.SDWriter(str(args.out / "poses.sdf")) as writer:
            for rank, (score, conf) in enumerate(zip(scores, docked.GetConformers(), strict=True), start=1):
                pose_id = f"{args.case}_{rank}"
                docked.SetProp("_Name", pose_id)
                docked.SetDoubleProp("VinaScore_kcal_mol", float(score))
                writer.write(docked, confId=conf.GetId())
                rows.append({"rank": rank, "pose_id": pose_id,
                             "vina_score_kcal_mol": float(score)})
        with (args.out / "poses.csv").open("w", newline="") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        status.update(status="success", poses=len(rows), query_sha256={
            name: sha256((args.out / name).read_bytes()).hexdigest()
            for name in ("receptor.pdb", "ideal.sdf", "center.json")})
    except Exception as error:  # Every failure becomes a scored miss, with a bounded diagnostic.
        status["error"] = f"{type(error).__name__}: {str(error)[-1000:]}"
    (args.out / "status.json").write_text(json.dumps(status, indent=2) + "\n")
    if status["status"] != "success":
        print(status["error"], file=sys.stderr)


if __name__ == "__main__":
    main()
