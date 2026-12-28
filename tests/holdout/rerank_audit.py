"""Actions-only audit of pose interaction features and unsupervised rerank rules."""
from __future__ import annotations
import argparse, csv, json, math, os
from pathlib import Path
from zipfile import ZipFile

if os.environ.get("GITHUB_ACTIONS") != "true":
    raise SystemExit("GitHub Actions only")
from rdkit import Chem
from rdkit.Chem import rdMolAlign


def atoms_from_pdb(path):
    atoms=[]
    for line in path.read_text(encoding="ascii").splitlines():
        if line.startswith(("ATOM  ", "HETATM")) and line[76:78].strip() not in ("H", "D"):
            atoms.append((line[76:78].strip().upper(), (float(line[30:38]), float(line[38:46]), float(line[46:54])),
                          (line[21], line[22:27].strip(), line[17:20].strip())))
    return atoms


def metrics(receptor_atoms, mol, center):
    conf=mol.GetConformer()
    lig=[]
    for atom in mol.GetAtoms():
        if atom.GetSymbol().upper() in ("H", "D"):
            continue
        p=conf.GetAtomPosition(atom.GetIdx())
        lig.append((atom.GetSymbol().upper(), (p.x,p.y,p.z)))
    contacts=[]; polar=0; clashes=0; touched=set(); polar_lig=set()
    for li,(le,lp) in enumerate(lig):
        for re,rp,res in receptor_atoms:
            d=math.dist(lp,rp)
            if d <= 4.0:
                contacts.append(d); touched.add(li); 
                if le in ("N","O") and re in ("N","O") and d <= 3.5:
                    polar += 1; polar_lig.add(li)
            if d < 1.6:
                clashes += 1
    cx=sum(p[0] for _,p in lig)/len(lig); cy=sum(p[1] for _,p in lig)/len(lig); cz=sum(p[2] for _,p in lig)/len(lig)
    return {"contact_pairs":len(contacts), "contact_atoms":len(touched), "contact_fraction":len(touched)/len(lig),
            "polar_pairs":polar, "polar_atoms":len(polar_lig), "clashes":clashes,
            "centroid_offset":math.dist((cx,cy,cz),tuple(center)),
            "min_contact":min(contacts) if contacts else 99.0}


def main():
    ap=argparse.ArgumentParser(); ap.add_argument("--candidate",type=Path,required=True); ap.add_argument("--queries",type=Path,required=True); ap.add_argument("--answers",type=Path,required=True); ap.add_argument("--manifest",type=Path,required=True); ap.add_argument("--out",type=Path,required=True); args=ap.parse_args(); args.out.mkdir(parents=True,exist_ok=True)
    manifest=json.loads(args.manifest.read_text(encoding="utf-8")); answers={}
    with ZipFile(args.answers) as z:
        for case in manifest["cases"]:
            answers[case["id"]]=Chem.MolFromMolBlock(z.read(f'{case["id"]}/crystal.sdf').decode(),removeHs=True)
    rows=[]; best={}
    for case in manifest["cases"]:
        code=case["id"]; root=args.candidate/code; receptor_atoms=atoms_from_pdb(root/"receptor.pdb"); center=json.loads((root/"center.json").read_text())
        suppl=Chem.SDMolSupplier(str(root/"poses.sdf"),removeHs=True,sanitize=True); answer=answers[code]
        for idx,mol in enumerate(suppl):
            if mol is None: continue
            energy=float(mol.GetProp("VinaScore_kcal_mol")); met=metrics(receptor_atoms,mol,center)
            rmsd=rdMolAlign.CalcRMS(mol,answer)
            rec={"case_id":code,"rank":idx+1,"energy":energy,"rmsd":rmsd,**met}; rows.append(rec)
    fields=list(rows[0]);
    with (args.out/"metrics.csv").open("w",newline="",encoding="utf-8") as h: w=csv.DictWriter(h,fieldnames=fields); w.writeheader(); w.writerows(rows)
    # Report the interaction features without changing the production ranking.
    summary={"cases":len(manifest["cases"]),"poses":len(rows),"threshold_angstrom":2.0,"features":["contact_pairs","contact_fraction","polar_pairs","polar_atoms","clashes","centroid_offset"]}
    (args.out/"summary.json").write_text(json.dumps(summary,indent=2)+"\n",encoding="utf-8")
    print(json.dumps(summary))

if __name__ == "__main__": main()
