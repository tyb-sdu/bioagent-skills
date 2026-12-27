"""Paired preparation controls for the frozen 3MXF entry, only on hosted CI."""
import os
from pathlib import Path
import sys
import tempfile
from math import isfinite

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from bioagent_skills import docking_benchmark as panel


def neutral(mol):
    # PubChem CID 46907787 and IUPHAR 7511, same stereoisomer. Keep heavy coordinates.
    result = Chem.RemoveHs(mol)
    print("INPUT", Chem.MolToSmiles(result), Chem.MolToInchiKey(result), flush=True)
    for atom in result.GetAtoms():
        if atom.GetAtomicNum() == 7 and atom.GetIsAromatic():
            atom.SetNumExplicitHs(0)
            atom.SetFormalCharge(0)
    Chem.SanitizeMol(result)
    assert Chem.MolToInchiKey(result) == "DNVXATUJJDPFDM-KRWDZBQOSA-N", Chem.MolToSmiles(result)
    return result


def relax(mol):
    # One conformer chosen by ligand-only energy before looking at the protein.
    params = AllChem.ETKDGv3()
    params.randomSeed = 20261222
    params.numThreads = 1
    ids = AllChem.EmbedMultipleConfs(mol, numConfs=32, params=params)
    scores = AllChem.MMFFOptimizeMoleculeConfs(mol, numThreads=1, maxIters=1000, mmffVariant="MMFF94s")
    energy, cid = min((e, i) for i, (code, e) in zip(ids, scores, strict=True) if code == 0 and isfinite(e))
    print("CONFORMER", len(ids), cid, energy, flush=True)
    return Chem.Mol(mol, confId=cid)


def test_condition(folder, identity, geometry):
    case = next(c for c in panel.CASES if c.pdb == "3MXF")
    ref, ligand, center, _ = panel._inputs(folder, case)
    if identity == "neutral":
        ligand = Chem.AddHs(neutral(ligand), addCoords=True)
        ref = neutral(ref)
        Chem.MolToMolFile(ref, str(folder / "crystal-ligand.sdf"))
    if geometry == "relaxed":
        ligand = relax(ligand)
    print("STATE", identity, geometry, Chem.MolToInchiKey(ligand), flush=True)
    receptor = panel.engine._receptor_pdbqt(folder)
    predicted, scores = panel.engine._dock(folder, ligand, receptor, center, lambda *_: None, "")
    rows = []
    with Chem.SDWriter(str(folder / "poses.sdf")) as writer:
        for rank, (score, conf) in enumerate(zip(scores, predicted.GetConformers(), strict=True), 1):
            name = f"3MXF_JQ1_{rank}"
            predicted.SetProp("_Name", name)
            writer.write(predicted, confId=conf.GetId())
            d = rdMolAlign.CalcRMS(predicted, ref, prbId=conf.GetId())
            rows.append(dict(rank=rank, pose_id=name, vina_score=score, rmsd_angstrom=d))
    panel._check_poses(folder, rows)
    # Retrospective ring-only fit is diagnostic. Never use it for ranking or for pose RMSD.
    ring = [a.GetIdx() for a in ref.GetAtoms() if a.IsInRingSize(7)]
    assert len(ring) == 7
    ring_fit = rdMolAlign.AlignMol(Chem.RemoveHs(ligand), ref, atomMap=[(i, i) for i in ring])
    fields = (identity, geometry, f"{ring_fit:.4f}", f"{rows[0]['rmsd_angstrom']:.5f}",
              f"{min(r['rmsd_angstrom'] for r in rows):.5f}", str(rows[0]["success"]),
              str(sum(r["valid"] for r in rows)) + "/" + str(len(rows)))
    print("RESULT", *fields, flush=True)
    with open(os.environ["GITHUB_STEP_SUMMARY"], "a", encoding="utf-8") as report:
        print("| JQ1 | Start | Ring fit (Å) | First (Å) | Min (Å) | First pass | Valid |", file=report)
        print("| --- | --- | ---: | ---: | ---: | --- | --- |", file=report)
        print("| " + " | ".join(fields) + " |", file=report)


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Use the BRD4 ligand preparation controls workflow.")
    with tempfile.TemporaryDirectory() as scratch:
        test_condition(Path(scratch), *sys.argv[1:])
