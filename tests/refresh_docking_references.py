"""Stage a candidate RCSB snapshot on Actions. Never update the installed panel automatically."""

from hashlib import sha256
import json
import os
from pathlib import Path
import sys
import tempfile
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from scripts import hsp90_case, public_source


# Each ligand is one deposited instance in author chain A. 2XHT already ships in hsp90_data.
PANEL = (("2XHT", "C0Y", 1224, 224), ("3MXF", "JQ1", 1, 141),
         ("1M17", "AQ4", 999, None), ("1IEP", "STI", 201, None))


def fetch(directory):
    directory.mkdir()
    metadata = {}
    for entry, ligand, number, _ in PANEL:
        urls = hsp90_case.SOURCES if entry == "2XHT" else {
            f"{entry.lower()}.pdb": f"https://files.rcsb.org/download/{entry}.pdb",
            f"crystal-{ligand.lower()}.sdf": (
                f"https://models.rcsb.org/v1/{entry.lower()}/ligand?auth_asym_id=A&auth_seq_id={number}"
                f"&auth_comp_id={ligand}&encoding=sdf"),
            f"ideal-{ligand.lower()}.sdf": f"https://files.rcsb.org/ligands/download/{ligand}_ideal.sdf",
        }
        for name, url in urls.items():
            if entry == "2XHT":
                raw = (hsp90_case.DATA_DIR / name).read_bytes()
            else:
                for attempt in range(3):
                    try:
                        raw = public_source.download(url, 2_000_000 if name.endswith(".pdb") else 100_000)
                        break
                    except public_source.SourceError:
                        if attempt == 2:
                            raise
                        time.sleep(3 * (attempt + 1))
                raw = b"\n".join(line.rstrip() for line in raw.splitlines()) + b"\n"
                if name.endswith(".pdb"):
                    assert raw.startswith(b"HEADER") and raw.splitlines()[0].endswith(entry.encode())
                else:
                    assert raw.splitlines()[0].strip() == ligand.encode() and raw.count(b"$$$$") == 1, name
                (directory / name).write_bytes(raw)
            metadata[name] = {"url": url, "sha256": sha256(raw).hexdigest()}
    (directory / "sources.json").write_text(json.dumps(metadata, indent=2, sort_keys=True) + "\n")


def check(directory):
    from rdkit import Chem
    from posebusters import PoseBusters

    for entry, ligand, _, exclude in PANEL:
        source = hsp90_case.DATA_DIR if entry == "2XHT" else directory
        crystal, ideal = [Chem.MolFromMolFile(str(source / f"{kind}-{ligand.lower()}.sdf"))
                          for kind in ("crystal", "ideal")]
        assert Chem.MolToSmiles(crystal) == Chem.MolToSmiles(ideal), entry
        lines = (source / f"{entry.lower()}.pdb").read_text().splitlines()
        atoms = [line[:16] + " " + line[17:] for line in lines
                 if line.startswith("ATOM  ") and line[21] == "A" and line[16] in " A"
                 and line[76:78].strip() not in ("H", "D") and int(line[22:26]) != exclude]
        with tempfile.TemporaryDirectory() as scratch:
            root = Path(scratch)
            receptor = root / "receptor.pdb"
            receptor.write_text("\n".join([*atoms, "TER", "END", ""]))
            hsp90_case._receptor_pdbqt(root)
            frame = PoseBusters(config="redock", max_workers=0).bust(crystal, crystal, receptor)
            print(entry, ligand, crystal.GetNumHeavyAtoms(), "reference flags",
                  [key for key, ok in frame.iloc[0].items() if not ok], flush=True)
            assert len(frame) == 1 and bool(frame["rmsd_≤_2å"].iloc[0])


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Reference preparation runs on GitHub Actions only.")
    (check if sys.argv[1:] == ["--check"] else fetch)(Path(os.environ["RUNNER_TEMP"]) / "rcsb")
