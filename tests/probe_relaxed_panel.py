"""Compare the deterministic relaxed ligand start on all frozen cases on CI."""
import os
from pathlib import Path
import sys
import tempfile

from rdkit import Chem
from rdkit.Chem import rdMolAlign

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts import docking_benchmark as panel


def run_case(folder, case):
    folder.mkdir()
    crystal, ideal, center, _ = panel._inputs(folder, case)
    ligand, _ = panel._relaxed_ligand(ideal)
    receptor = panel.engine._receptor_pdbqt(folder)
    predicted, scores = panel.engine._dock(folder, ligand, receptor, center, lambda *_: None, "")
    rows = []
    with Chem.SDWriter(str(folder / "poses.sdf")) as writer:
        for rank, (score, conf) in enumerate(zip(scores, predicted.GetConformers(), strict=True), 1):
            name = f"{case.case_id}_{rank}"
            predicted.SetProp("_Name", name)
            writer.write(predicted, confId=conf.GetId())
            rows.append({"rank": rank, "pose_id": name, "vina_score": score,
                         "rmsd_angstrom": rdMolAlign.CalcRMS(predicted, crystal, prbId=conf.GetId())})
    panel._check_poses(folder, rows)
    print("RESULT", case.case_id, rows[0]["rmsd_angstrom"],
          min(row["rmsd_angstrom"] for row in rows), flush=True)
    return rows


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this comparison on GitHub Actions.")
    with tempfile.TemporaryDirectory() as scratch:
        for case in panel.CASES:
            run_case(Path(scratch) / case.case_id, case)
