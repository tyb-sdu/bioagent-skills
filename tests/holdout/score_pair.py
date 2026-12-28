"""Prepare and audit a paired baseline/candidate comparison on Actions."""
from __future__ import annotations
import argparse, csv, json, os, shutil, subprocess, sys
from pathlib import Path
from zipfile import ZipFile

if os.environ.get("GITHUB_ACTIONS") != "true":
    raise SystemExit("Paired holdout scoring runs on GitHub Actions only.")

from rdkit import Chem
from rdkit.Chem import rdMolAlign
from posebusters import PoseBusters

def locate(root, code):
    direct = root / code
    if (direct / "status.json").exists() or (direct / "poses.sdf").exists():
        return direct
    for path in root.rglob("status.json"):
        if path.parent.name == code:
            return path.parent
    for path in root.rglob("poses.sdf"):
        if path.parent.name == code:
            return path.parent
    return None

def copy_query_answer(dst, queries, answers, code):
    dst.mkdir(parents=True, exist_ok=True)
    with ZipFile(queries) as archive:
        for name in ("receptor.pdb", "center.json"):
            source = archive.getinfo(f"{code}/{name}")
            target = dst / name
            target.write_bytes(archive.read(source))
    with ZipFile(answers) as archive:
        target = dst / "crystal-ligand.sdf"
        target.write_bytes(archive.read(f"{code}/crystal.sdf"))

def csv_rows(path):
    with path.open(newline="", encoding="utf-8") as stream:
        return list(csv.DictReader(stream))

def write_rows(path, rows):
    fields = list(rows[0])
    with path.open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=fields, lineterminator="\n")
        writer.writeheader(); writer.writerows(rows)

def score_case(dst):
    poses_path, crystal_path, receptor_path = dst / "poses.sdf", dst / "crystal-ligand.sdf", dst / "receptor.pdb"
    if not poses_path.exists() or not (dst / "poses.csv").exists():
        (dst / "error.txt").write_text("prediction artifact missing poses.sdf or poses.csv\n", encoding="utf-8")
        return
    rows = csv_rows(dst / "poses.csv")
    poses = [mol for mol in Chem.SDMolSupplier(str(poses_path), removeHs=True) if mol]
    crystal = Chem.MolFromMolFile(str(crystal_path), removeHs=True)
    if crystal is None or len(rows) != len(poses):
        (dst / "error.txt").write_text("pose table, SDF and answer counts differ\n", encoding="utf-8")
        return
    frame = PoseBusters(config="redock", max_workers=0).bust(poses_path, crystal_path, receptor_path)
    if len(frame) != len(poses):
        (dst / "error.txt").write_text("PoseBusters returned a different row count\n", encoding="utf-8")
        return
    checks = []
    for rank, (mol, row, (_, values)) in enumerate(zip(poses, rows, frame.iterrows(), strict=True), 1):
        rmsd = float(rdMolAlign.CalcRMS(mol, crystal))
        flags = {str(key): bool(value) for key, value in values.items()}
        failed = [key for key, value in flags.items() if key != "rmsd_≤_2å" and not value]
        valid = not failed
        row.update(rmsd_angstrom=str(rmsd), valid=str(valid), within_2a=str(rmsd <= 2.0),
                   success=str(valid and rmsd <= 2.0), failed_checks="|".join(failed), rank=str(rank))
        checks.append({"rank": rank, **flags})
    write_rows(dst / "poses.csv", rows)
    write_rows(dst / "pose-checks.csv", checks)

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--baseline", type=Path, required=True)
    parser.add_argument("--candidate", type=Path, required=True)
    parser.add_argument("--queries", type=Path, required=True)
    parser.add_argument("--answers", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    root = args.out / "paired"
    for group in ("baseline", "candidate"):
        (root / group).mkdir(parents=True, exist_ok=True)
    for case in manifest["cases"]:
        code = case["id"]
        for group, source_root in (("baseline", args.baseline), ("candidate", args.candidate)):
            dst = root / group / code
            source = locate(source_root, code)
            copy_query_answer(dst, args.queries, args.answers, code)
            if source:
                for name in ("poses.sdf", "poses.csv", "status.json"):
                    if (source / name).exists(): shutil.copy2(source / name, dst / name)
            score_case(dst)
    shutil.copy2(args.manifest, root / "manifest.json")
    command = [sys.executable, str(Path(__file__).with_name("compare_report.py")), str(root), "--out", str(args.out)]
    subprocess.run(command, check=True, env={**os.environ, "GITHUB_ACTIONS": "true"})

if __name__ == "__main__":
    main()
