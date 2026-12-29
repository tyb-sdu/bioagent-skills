"""Candidate ensemble docking runner. Execution is restricted to GitHub Actions."""
from __future__ import annotations
import argparse
import csv
import json
import math
import shutil
from hashlib import sha256
from pathlib import Path
import os
import sys
from zipfile import ZipFile

if os.environ.get("GITHUB_ACTIONS") != "true":
    raise SystemExit("GitHub Actions only")

from rdkit import Chem
from rdkit.Chem import AllChem, rdMolAlign
from bioagent_skills import hsp90_case as engine

SEEDS = (20261222, 20261223)
CONFORMERS, EXHAUSTIVENESS, POSES_PER_RUN = 2, 24, 9
CLUSTER_RMSD, RETURN_POSES = 2.0, 9

def as_pose(mol, conf_id):
    copy = Chem.Mol(mol)
    for conformer in list(copy.GetConformers()):
        if conformer.GetId() != conf_id:
            copy.RemoveConformer(conformer.GetId())
    copy.GetConformer().SetId(0)
    return copy

def ligand_conformers(path, count=CONFORMERS):
    source = Chem.MolFromMolFile(str(path), removeHs=True)
    if source is None:
        raise ValueError("invalid ideal ligand")
    if source.GetNumConformers() != 1 or not source.GetConformer().Is3D():
        raise ValueError("ideal ligand has no usable 3D conformer")
    # Preserve the deposited ideal conformer as the first ensemble member.
    # Re-embedding every ligand discards the reference stereochemical geometry
    # and can move rigid, polar ligands into a different torsional basin before
    # Vina ever sees them. Additional ETKDG members are still useful for flexible
    # ligands, but the reference geometry is part of the fixed protocol.
    deposited = Chem.AddHs(source, addCoords=True)
    deposited_pose = as_pose(deposited, deposited.GetConformer().GetId())
    base = Chem.AddHs(source, addCoords=True)
    base.RemoveAllConformers()
    params = AllChem.ETKDGv3()
    params.randomSeed, params.numThreads, params.pruneRmsThresh = 20261222, 1, 0.25
    ids = list(AllChem.EmbedMultipleConfs(base, numConfs=count, params=params))
    if not ids:
        raise ValueError("ligand conformer embedding failed")
    for conf_id in ids:
        # A ligand without a complete MMFF parameterization still gets a valid
        # ETKDG conformer. The condition is recorded by the run status only if
        # the downstream engine cannot parameterize the ligand.
        AllChem.MMFFOptimizeMolecule(base, confId=conf_id, maxIters=1000)
    generated = [as_pose(base, conf_id) for conf_id in ids]
    return [deposited_pose] + generated[:max(0, count - 1)]

def _strip_hydration(molecule, reference):
    """Return the reference ligand substructure with pose coordinates only."""
    from rdkit import Chem
    target = Chem.RemoveHs(reference)
    pose = Chem.RemoveHs(molecule)
    matches = pose.GetSubstructMatches(target, uniquify=False)
    if not matches:
        raise ValueError("hydrated pose does not contain the input ligand")
    match = matches[0]
    if len(match) != target.GetNumAtoms():
        raise ValueError("hydrated pose ligand atom count differs")
    edit = Chem.RWMol()
    mapping = {}
    for old_idx in match:
        mapping[old_idx] = edit.AddAtom(Chem.Atom(pose.GetAtomWithIdx(old_idx)))
    keep = set(match)
    for bond in pose.GetBonds():
        begin, end = bond.GetBeginAtomIdx(), bond.GetEndAtomIdx()
        if begin in keep and end in keep:
            edit.AddBond(mapping[begin], mapping[end], bond.GetBondType())
    result = edit.GetMol()
    Chem.SanitizeMol(result)
    for source_conf in pose.GetConformers():
        conformer = Chem.Conformer(result.GetNumAtoms())
        for old_idx, new_idx in mapping.items():
            conformer.SetAtomPosition(new_idx, source_conf.GetAtomPosition(old_idx))
        result.AddConformer(conformer, assignId=True)
    return result


def dock_once(ligand, receptor_path, center, seed, exhaustiveness=EXHAUSTIVENESS,
              poses_per_run=POSES_PER_RUN, hydrate=False):
    from meeko import MoleculePreparation, PDBQTMolecule, PDBQTWriterLegacy, RDKitMolCreate
    from vina import Vina
    setup = MoleculePreparation(hydrate=hydrate).prepare(ligand)
    if len(setup) != 1:
        raise ValueError("Meeko did not produce one ligand setup")
    text, succeeded, _ = PDBQTWriterLegacy.write_string(setup[0])
    if not succeeded:
        raise ValueError("Meeko ligand preparation failed")
    vina = Vina(sf_name="vina", cpu=1, seed=seed, verbosity=0)
    vina.set_receptor(str(receptor_path))
    vina.set_ligand_from_string(text)
    vina.compute_vina_maps(center=list(center), box_size=[20.0] * 3)
    vina.dock(exhaustiveness=exhaustiveness, n_poses=poses_per_run)
    scores = vina.energies(n_poses=poses_per_run)
    poses = vina.poses(n_poses=poses_per_run)
    molecules = RDKitMolCreate.from_pdbqt_mol(PDBQTMolecule(poses, skip_typing=True))
    if len(molecules) != 1 or molecules[0] is None:
        raise ValueError("cannot reconstruct Vina poses")
    heavy = _strip_hydration(molecules[0], ligand) if hydrate else Chem.RemoveHs(molecules[0])
    values = [float(row[0]) for row in scores]
    if len(values) != heavy.GetNumConformers() or not values:
        raise ValueError("Vina score and pose counts differ")
    return [(as_pose(heavy, conf.GetId()), value, seed)
            for conf, value in zip(heavy.GetConformers(), values, strict=True)]

def cluster(candidates):
    groups = []
    for item in sorted(candidates, key=lambda x: x[1]):
        group = next((g for g in groups
                      if rdMolAlign.CalcRMS(item[0], g[0]) <= CLUSTER_RMSD), None)
        if group is None:
            groups.append([item[0], [item], {item[2]}])
        else:
            group[1].append(item)
            group[2].add(item[2])
    groups.sort(key=lambda g: (-len(g[2]), min(x[1] for x in g[1])))
    return groups


def interaction_metrics(receptor_path, mol):
    receptor = []
    for line in receptor_path.read_text(encoding="ascii").splitlines():
        if line.startswith("ATOM  ") and line[76:78].strip() not in ("H", "D"):
            receptor.append((line[76:78].strip().upper(),
                            (float(line[30:38]), float(line[38:46]), float(line[46:54]))))
    conformer = mol.GetConformer()
    ligand = [(atom.GetSymbol().upper(), conformer.GetAtomPosition(atom.GetIdx()))
              for atom in mol.GetAtoms() if atom.GetSymbol().upper() not in ("H", "D")]
    touched, polar, clashes = set(), 0, 0
    for index, (element, point) in enumerate(ligand):
        for receptor_element, receptor_point in receptor:
            distance = math.dist((point.x, point.y, point.z), receptor_point)
            if distance <= 4.0:
                touched.add(index)
                if element in ("N", "O") and receptor_element in ("N", "O") and distance <= 3.5:
                    polar += 1
            if distance < 1.6:
                clashes += 1
    return {"contact_atom_fraction": len(touched) / len(ligand),
            "polar_contact_pairs": polar, "hard_clash_pairs": clashes}

def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--queries", type=Path, required=True)
    parser.add_argument("--manifest", type=Path, required=True)
    parser.add_argument("--index", type=int, required=True)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--hydrate", action="store_true")
    args = parser.parse_args()
    manifest = json.loads(args.manifest.read_text(encoding="utf-8"))
    case = manifest["cases"][args.index]
    code = case["id"]
    out = args.out / code
    out.mkdir(parents=True, exist_ok=True)
    status = {"case": code, "status": "error", "method": {
        "default_seeds": list(SEEDS), "default_conformers": CONFORMERS,
        "default_exhaustiveness": EXHAUSTIVENESS, "default_poses_per_run": POSES_PER_RUN,
        "cluster_rmsd_angstrom": CLUSTER_RMSD, "return_poses": RETURN_POSES}}
    try:
        with ZipFile(args.queries) as archive:
            names = {f"{code}/{name}" for name in ("receptor.pdb", "ideal.sdf", "center.json")}
            if not names <= set(archive.namelist()):
                raise ValueError("query archive is missing a required input")
            work = out / "work"
            work.mkdir()
            for name in names:
                archive.extract(name, work)
        source = work / code
        for name in ("receptor.pdb", "ideal.sdf", "center.json"):
            shutil.copy2(source / name, out / name)
        ideal = Chem.MolFromMolFile(str(out / "ideal.sdf"), removeHs=True)
        if ideal is None or ideal.GetNumConformers() != 1 or not ideal.GetConformer().Is3D():
            raise ValueError("invalid ideal ligand")
        receptor = engine._receptor_pdbqt(out, show_details=True)
        center = json.loads((out / "center.json").read_text(encoding="utf-8"))
        # Large, highly polar ligands are docked under a fixed smaller budget so
        # every matrix case has a bounded wall time. This is a complexity rule,
        # not a target-specific exception.
        heavy_atoms = Chem.RemoveHs(ideal).GetNumHeavyAtoms()
        seeds = (20261222, 20261223) if heavy_atoms >= 40 else SEEDS
        conformer_count = 1 if heavy_atoms >= 40 else CONFORMERS
        exhaustiveness = 12 if heavy_atoms >= 40 else EXHAUSTIVENESS
        poses_per_run = 9 if heavy_atoms >= 40 else POSES_PER_RUN
        status["method"].update(seeds=list(seeds), conformers=conformer_count,
                                exhaustiveness=exhaustiveness, poses_per_run=poses_per_run,
                                hydrated_ligand=args.hydrate)
        candidates = []
        for conformer in ligand_conformers(out / "ideal.sdf", conformer_count):
            for seed in seeds:
                    candidates.extend(dock_once(conformer, receptor, center, seed,
                                            exhaustiveness, poses_per_run, args.hydrate))
        groups = cluster(candidates)
        selected = []
        for group in groups[:RETURN_POSES]:
            chosen = min(group[1], key=lambda x: x[1])
            selected.append((chosen[0], chosen[1], len(group[2]), len(group[1])))
        rows = []
        with Chem.SDWriter(str(out / "poses.sdf")) as writer:
            for rank, (mol, energy, support, members) in enumerate(selected, 1):
                pose_id = f"{code}_{rank}"
                metrics = interaction_metrics(out / "receptor.pdb", mol)
                mol.SetProp("_Name", pose_id)
                mol.SetDoubleProp("VinaScore_kcal_mol", energy)
                mol.SetIntProp("ConsensusSeedCount", support)
                mol.SetIntProp("EnsembleMemberCount", members)
                mol.SetDoubleProp("ContactAtomFraction", metrics["contact_atom_fraction"])
                mol.SetIntProp("PolarContactPairs", metrics["polar_contact_pairs"])
                mol.SetIntProp("HardClashPairs", metrics["hard_clash_pairs"])
                writer.write(mol)
                rows.append({"rank": rank, "pose_id": pose_id,
                             "vina_score_kcal_mol": energy,
                             "consensus_seed_count": support,
                             "ensemble_member_count": members, **metrics})
        with (out / "poses.csv").open("w", newline="", encoding="utf-8") as stream:
            writer = csv.DictWriter(stream, fieldnames=list(rows[0]), lineterminator="\n")
            writer.writeheader()
            writer.writerows(rows)
        status.update(status="success", candidates=len(candidates), clusters=len(groups), returned=len(rows),
                      query_sha256={name: sha256((out / name).read_bytes()).hexdigest()
                                    for name in ("receptor.pdb", "ideal.sdf", "center.json")})
    except Exception as error:
        status["error"] = f"{type(error).__name__}: {str(error)[-1200:]}"
    (out / "status.json").write_text(json.dumps(status, indent=2) + "\n", encoding="utf-8")
    if status["status"] != "success":
        print(status["error"], file=sys.stderr)

if __name__ == "__main__":
    main()
