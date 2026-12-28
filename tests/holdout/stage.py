"""Stage public human complexes on Actions. This script never scores or docks a molecule."""
import csv
from hashlib import sha256
from io import StringIO
import json
from math import dist
import os
from pathlib import Path
import tempfile
from zipfile import ZipFile, ZipInfo, ZIP_DEFLATED

from rdkit import Chem
from scipy.spatial import cKDTree
from bioagent_skills import hsp90_case as engine
from cohort import get


HERE = Path(__file__).resolve().parent
CAP = 16


class Ineligible(Exception):
    pass


def key(row):
    return row["pdb"] + "_" + row["ccd"]


def order(row):
    return sha256(("bioagent-holdout-v1:" + key(row)).encode()).hexdigest()


def structure(url, limit=2_000_000):
    lines = [s.rstrip() for s in get(url, limit).decode("ascii").splitlines()]
    return lines, sha256(("\n".join(lines) + "\n").encode()).hexdigest()


def molfile(url, ccd):
    lines, _ = structure(url)
    if lines[0].strip() != ccd or lines.count("$$$$") != 1 or lines.count("M  END") != 1:
        raise ValueError("Unexpected RCSB ligand response for " + ccd)
    # Discard server timestamps, property tags and headers. Keep the original atom and bond block.
    block = "\n".join([ccd, "  BioAgent          3D", "", *lines[3:lines.index("M  END")+1], "$$$$", ""])
    mol = Chem.MolFromMolBlock(block, removeHs=True)
    if mol is None or not mol.GetConformer().Is3D() or len(Chem.GetMolFrags(mol)) != 1:
        raise Ineligible("invalid or disconnected SDF")
    return mol, block.encode()


def xyz(line):
    return [float(line[i:i+8]) for i in (30, 38, 46)]


def stage(row):
    entry, ccd = row["pdb"], row["ccd"]
    chains = row["chains"].split("+")
    if not all(len(c) == 1 and c.isalnum() for c in chains):
        raise Ineligible("unsupported PDB chain identifiers")
    pdb = f"https://files.rcsb.org/download/{entry}.pdb"
    lines, digest = structure(pdb, 20_000_000)
    if not lines[0].startswith("HEADER") or not lines[0].endswith(entry):
        raise ValueError(f"Unexpected RCSB response for {entry}")
    atoms = [s for s in lines if s.startswith(("ATOM  ", "HETATM")) and s[16] in " A"
             and s[76:78].strip() not in ("H", "D")]
    copies = sorted({(s[21], int(s[22:26])) for s in atoms if s.startswith("HETATM")
                     and s[17:20].strip() == ccd and s[21] in chains and s[26] == " "})
    if not copies:
        raise Ineligible("no ligand with matching author chain")
    chain, number = copies[0]
    def instance(s):
        return s[17:20].strip() == ccd and s[21] == chain and int(s[22:26]) == number and s[26] == " "
    if any(s.startswith("LINK  ") and ccd in (s[17:20].strip(), s[47:50].strip()) for s in lines):
        raise Ineligible("LINK record for this ligand")
    ligand = [s for s in atoms if s.startswith("HETATM") and instance(s)]
    tree = cKDTree([xyz(s) for s in ligand])
    receptor = [s[:16] + " " + s[17:] for s in atoms if s.startswith("ATOM  ") and s[21] == chain]
    if not receptor or tree.query([xyz(s) for s in receptor])[0].min() > 4:
        raise Ineligible("no protein contact within 4 A")
    others = [s for s in atoms if (s.startswith("ATOM  ") and s[21] != chain)
              or (s.startswith("HETATM") and not instance(s) and s[17:20].strip() not in ("HOH", "DOD"))]
    if others and tree.query([xyz(s) for s in others])[0].min() <= 4:
        raise Ineligible("another chain or non-water component within 4 A")
    receptor_pdb = ("\n".join(receptor + ["TER", "END", ""])).encode()
    ideal_url = f"https://files.rcsb.org/ligands/download/{ccd}_ideal.sdf"
    ref_url = (f"https://models.rcsb.org/v1/{entry.lower()}/ligand?auth_asym_id={chain}&auth_seq_id={number}"
               f"&auth_comp_id={ccd}&encoding=sdf")
    ideal, ideal_sdf = molfile(ideal_url, ccd)
    ref, ref_sdf = molfile(ref_url, ccd)
    if Chem.MolToSmiles(ideal) != Chem.MolToSmiles(ref):
        raise Ineligible("CCD and deposited ligand differ in chemistry or stereochemistry")
    if len(ligand) != ref.GetNumAtoms():
        raise Ineligible("incomplete ligand")
    remaining = ligand.copy()
    for atom, point in zip(ref.GetAtoms(), ref.GetConformer().GetPositions(), strict=True):
        match = next((s for s in remaining if s[76:78].strip() == atom.GetSymbol().upper()
                      and dist(xyz(s), point) < .002), None)
        if not match:
            raise Ineligible("deposited SDF does not match PDB coordinates")
        remaining.remove(match)
    with tempfile.TemporaryDirectory() as tmp:
        root = Path(tmp)
        (root / "receptor.pdb").write_bytes(receptor_pdb)
        try:
            engine._receptor_pdbqt(root, show_details=False)
        except engine.StructureCaseError as error:
            raise Ineligible("Meeko cannot prepare unmodified receptor") from error
    center = [round(sum(axis)/len(ligand), 3) for axis in zip(*(xyz(s) for s in ligand))]
    inputs = {"receptor.pdb": receptor_pdb, "ideal.sdf": ideal_sdf,
              "center.json": (json.dumps(center) + "\n").encode()}
    meta = dict(row, id=key(row), chain=chain, auth_seq_id=number, heavy_atoms=len(ligand),
                urls={"complex": pdb, "ideal": ideal_url, "crystal": ref_url},
                normalized_pdb_sha256=digest, answer_sha256=sha256(ref_sdf).hexdigest(),
                query_sha256={k: sha256(v).hexdigest() for k, v in inputs.items()})
    return meta, inputs, ref_sdf


def main():
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Use GitHub Actions for reference staging.")
    dest = Path(os.environ["RUNNER_TEMP"]) / "staging"
    dest.mkdir()
    cases, decisions = [], []
    source = list(csv.DictReader(StringIO((HERE / "human.csv").read_text())))
    assert len(set(map(key, source))) == len(source)
    with ZipFile(dest / "queries.zip", "w") as queries, ZipFile(dest / "answers.zip", "w") as answers:
        for row in sorted(source, key=order):
            code = key(row)
            if len(cases) == CAP:
                reason = "reserve, not screened"
            elif any(row["uniprot"] == c["uniprot"] or row["ccd"] == c["ccd"] for c in cases):
                reason = "duplicate accession or ligand"
            else:
                print("SCREEN", code, flush=True)
                try:
                    case, inputs, answer = stage(row)
                except Ineligible as exc:
                    reason = str(exc)
                    print("SKIP", code, reason, flush=True)
                else:
                    reason = "included"
                    cases.append(case)
                    for name, raw in inputs.items():
                        queries.writestr(ZipInfo(f"{code}/{name}"), raw, compress_type=ZIP_DEFLATED)
                    answers.writestr(ZipInfo(f"{code}/crystal.sdf"), answer, compress_type=ZIP_DEFLATED)
                    print("STAGED", code, row["target"], flush=True)
            decisions.append(dict(id=code, uniprot=row["uniprot"], decision=reason))
    with (dest / "selection.csv").open("w", newline="") as stream:
        writer = csv.DictWriter(stream, fieldnames=list(decisions[0]), lineterminator="\n")
        writer.writeheader()
        writer.writerows(decisions)
    assert len(cases) == CAP
    hashes = {f.name: sha256(f.read_bytes()).hexdigest() for f in sorted(dest.iterdir())}
    manifest = dict(cases=cases, sha256=hashes, source_run=os.environ["GITHUB_RUN_ID"],
                    source_commit=os.environ["GITHUB_SHA"])
    (dest / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n")
    print("TOTAL", len(cases), "frozen queries", hashes)


if __name__ == "__main__":
    main()
