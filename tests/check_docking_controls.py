"""Run positive and displaced-pose controls inside the installed workbench on Actions."""

import csv
from math import isclose
import os
from pathlib import Path
import tempfile
from unittest.mock import patch

from bioagent_skills import docking_benchmark as panel
from rdkit import Chem
from rdkit.Chem import rdMolAlign


def controls(folder, case):
    ref, ideal, _, _ = panel._inputs(folder, case)
    start, info = panel._starting_ligand(folder, case, ideal)
    if case.pdb == "3MXF":
        assert info["method"] == "ETKDGv3 + MMFF94s"
        assert Chem.MolToInchiKey(start) == "DNVXATUJJDPFDM-KRWDZBQOSA-O"
        # A graph with no input coordinates must yield the same ligand-only start.
        graph = Chem.Mol(ideal)
        graph.RemoveAllConformers()
        repeat, repeat_info = panel._starting_ligand(folder, case, graph)
        assert info == repeat_info and rdMolAlign.CalcRMS(Chem.RemoveHs(start), Chem.RemoveHs(repeat)) < 1e-6
    else:
        assert info["method"] == "CCD ideal" and start is ideal
    reversed_ref = Chem.RenumberAtoms(ref, list(reversed(range(ref.GetNumAtoms()))))
    shifted = Chem.Mol(ref)
    for i, (x, y, z) in enumerate(ref.GetConformer().GetPositions()):
        shifted.GetConformer().SetAtomPosition(i, (x + 5., y, z))
    rows = []
    with Chem.SDWriter(str(folder / "poses.sdf")) as writer:
        for rank, mol in enumerate((reversed_ref, shifted), 1):
            name = f"{case.case_id}_control_{rank}"
            mol.SetProp("_Name", name)
            writer.write(mol)
            rmsd = rdMolAlign.CalcRMS(mol, ref)
            assert isclose(rmsd, 0 if rank == 1 else 5, abs_tol=1e-6), (case.pdb, rmsd)
            rows.append({"rank": rank, "pose_id": name, "rmsd_angstrom": rmsd})
    panel._check_poses(folder, rows)
    with (folder / "pose-checks.csv").open() as stream:
        flags = list(csv.DictReader(stream))
    assert [row["rmsd_≤_2å"] for row in flags] == ["True", "False"], case.pdb
    assert [row["success"] for row in rows] == [True, False], rows
    print(case.pdb, "atom order invariant · 5 Å displacement rejected", flush=True)


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run on GitHub Actions inside the workbench.")
    for case in panel.CASES:
        with tempfile.TemporaryDirectory() as scratch:
            controls(Path(scratch), case)
    with tempfile.TemporaryDirectory() as scratch:
        # A modified snapshot may not be used or silently replaced over the network.
        directory = Path(scratch)
        (directory / "sources.json").write_bytes((panel.DATA / "sources.json").read_bytes())
        (directory / "3mxf.pdb").write_bytes(b"invalid")
        with patch.object(panel, "DATA", directory):
            try:
                panel._inputs(directory, panel.CASES[1])
            except panel.DockingBenchmarkError as error:
                assert "校验失败" in str(error)
            else:
                raise AssertionError("Reference hash mismatch was accepted")
