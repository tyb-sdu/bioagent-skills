"""Freeze a temporal RCSB human holo-complex panel on GitHub Actions only.

The search is run before prediction, uses deposition dates and structure metadata,
and stores every selection decision. It never reads docking scores or runs docking.
"""
from __future__ import annotations

import csv
from hashlib import sha256
import importlib.util
import json
import os
from pathlib import Path
import sys
import time
from urllib.request import Request, urlopen
from zipfile import ZIP_DEFLATED, ZipFile, ZipInfo

HERE = Path(__file__).resolve().parent
HOLDOUT = HERE.parent / "holdout"
_cohort_spec = importlib.util.spec_from_file_location("bioagent_temporal_cohort", HOLDOUT / "cohort.py")
cohort = importlib.util.module_from_spec(_cohort_spec)
assert _cohort_spec.loader is not None
_cohort_spec.loader.exec_module(cohort)
sys.modules["cohort"] = cohort
_stage_spec = importlib.util.spec_from_file_location("bioagent_temporal_stage", HOLDOUT / "stage.py")
common = importlib.util.module_from_spec(_stage_spec)
assert _stage_spec.loader is not None
_stage_spec.loader.exec_module(common)

CAP = 16
DATE_FROM, DATE_TO = "2024-01-01", "2025-12-31"
OLD_PDB = {"2XHT", "3MXF", "1M17", "1IEP"}
OLD_CCD = {"C0Y", "JQ1", "AQ4", "STI"}
OLD_UNIPROT = {"P07900", "P08238", "O60885", "P00533", "P00519", "P00520",
               "Q99685", "Q9Y233", "P68400", "P10275", "Q460N3", "P17931",
               "P29317", "Q12830", "P01009", "P00374", "P80188", "P07949",
               "Q02127", "P25440", "Q9UGN5"}
ASTEX_PDB = {"1N1M", "1N46", "1TOW", "1U4D", "1V4S", "1XM6", "1XOZ", "1Y6B"}
ASTEX_CCD = {"A3M", "PFA", "CRZ", "DBQ", "MRK", "5RM", "CIA", "AAX"}
EXCLUDED_HET = {"HOH", "DOD", "SO4", "PO4", "GOL", "EDO", "PEG", "ACT", "FMT", "CL", "NA", "K", "MG", "CA", "ZN"}


def post_json(url, payload):
    body = json.dumps(payload, separators=(",", ":")).encode()
    request = Request(url, data=body, headers={"Content-Type": "application/json", "User-Agent": "BioAgent temporal panel"})
    with urlopen(request, timeout=45) as response:
        return json.loads(response.read(4_000_001))


def search_entries():
    payload = {"query": {"type": "group", "logical_operator": "and", "nodes": [
        {"type": "terminal", "service": "text", "parameters": {"attribute": "exptl.method", "operator": "exact_match", "value": "X-RAY DIFFRACTION"}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_entry_info.resolution_combined", "operator": "less_or_equal", "value": 2.0}},
        {"type": "terminal", "service": "text", "parameters": {"attribute": "rcsb_accession_info.deposit_date", "operator": "range", "value": {"from": DATE_FROM, "to": DATE_TO, "include_lower": True, "include_upper": True}}},
    ]}, "return_type": "entry", "request_options": {"paginate": {"start": 0, "rows": 500}, "sort": [{"sort_by": "rcsb_accession_info.deposit_date", "direction": "desc"}], "results_content_type": ["experimental"]}}
    response = post_json("https://search.rcsb.org/rcsbsearch/v2/query", payload)
    if response.get("status") not in (None, "success"):
        raise ValueError(f"RCSB search failed: {response}")
    return sorted({row["identifier"].upper() for row in response.get("result_set", []) if len(row.get("identifier", "")) == 4})


DATE_FIELDS = """rcsb_id rcsb_accession_info {deposit_date}
  rcsb_entry_info {resolution_combined}
  polymer_entities {
    entity_poly {rcsb_entity_polymer_type}
    rcsb_entity_source_organism {ncbi_taxonomy_id}
    rcsb_polymer_entity {pdbx_description}
    rcsb_polymer_entity_container_identifiers {uniprot_ids auth_asym_ids}
  }"""


def metadata_with_dates(ids):
    data = {}
    for start in range(0, len(ids), 30):
        batch = ids[start:start + 30]
        query = "{entries(entry_ids:" + json.dumps(batch) + ") {" + DATE_FIELDS + "}}"
        response = json.loads(cohort.get("https://data.rcsb.org/graphql?" + cohort.urlencode({"query": query})))
        if response.get("errors"):
            raise ValueError(str(response["errors"])[:400])
        data.update({row["rcsb_id"]: row for row in response["data"]["entries"]})
        time.sleep(.25)
    return data


def ligand_candidates(pdb):
    raw = cohort.get(f"https://files.rcsb.org/download/{pdb}.pdb", 20_000_000).decode("ascii")
    groups = {}
    for line in raw.splitlines():
        if not line.startswith("HETATM") or line[16] not in " A" or line[76:78].strip() in ("H", "D"):
            continue
        ccd, chain, residue = line[17:20].strip(), line[21], line[22:26].strip()
        if ccd in EXCLUDED_HET or not chain or not residue:
            continue
        key = (ccd, chain, residue, line[26])
        groups.setdefault(key, []).append(line)
    records = []
    for (ccd, chain, residue, insertion), atoms in groups.items():
        if len(atoms) >= 5:
            records.append((ccd, chain, int(residue), insertion, len(atoms)))
    return sorted(records, key=lambda item: (-item[4], item[0], item[1], item[2], item[3]))


def main():
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Temporal panel staging runs on GitHub Actions only.")
    root = Path(os.environ["RUNNER_TEMP"]) / "temporal-stage"
    root.mkdir()
    entries = search_entries()
    print("SEARCH", DATE_FROM, DATE_TO, len(entries), flush=True)
    metadata = metadata_with_dates(entries)
    obsolete = sorted(set(entries) - set(metadata))
    candidates = []
    decisions = []
    for pdb in entries:
        if pdb in obsolete:
            decisions.append({"id": pdb, "decision": "obsolete RCSB entry"})
            continue
        row = metadata[pdb]
        deposit = (row.get("rcsb_accession_info") or {}).get("deposit_date", "")
        if not DATE_FROM <= deposit[:10] <= DATE_TO:
            decisions.append({"id": pdb, "decision": f"outside deposit window {deposit}"})
            continue
        eligible = cohort.eligible(row, "ZZZ")
        if eligible is None:
            decisions.append({"id": pdb, "decision": "not a single human protein entity"})
            continue
        for ccd, chain, residue, insertion, atom_count in ligand_candidates(pdb):
            selected = cohort.eligible(row, ccd)
            if selected is None:
                continue
            rec = dict(zip(("pdb", "ccd", "uniprot", "chains", "resolution", "target"), selected))
            code = f"{pdb}_{ccd}"
            if pdb in OLD_PDB or ccd in OLD_CCD or rec["uniprot"] in OLD_UNIPROT:
                decisions.append({"id": code, "decision": "overlaps development panel"})
                break
            if pdb in ASTEX_PDB or ccd in ASTEX_CCD:
                decisions.append({"id": code, "decision": "overlaps independent Astex panel"})
                break
            if any(item["uniprot"] == rec["uniprot"] or item["ccd"] == ccd for item in candidates):
                decisions.append({"id": code, "decision": "duplicate target or CCD"})
                break
            print("SCREEN", code, rec["target"], flush=True)
            try:
                meta, inputs, answer = common.stage(rec)
            except common.Ineligible as error:
                decisions.append({"id": code, "decision": str(error)})
                print("SKIP", code, str(error), flush=True)
                continue
            meta.update(cohort="temporal-human-holo-v1", deposit_window=f"{DATE_FROM}/{DATE_TO}", ligand_atom_count=atom_count)
            candidates.append((meta, inputs, answer))
            decisions.append({"id": code, "decision": "included"})
            print("STAGED", code, rec["target"], flush=True)
            break
        if len(candidates) >= CAP:
            break
    if len(candidates) != CAP:
        raise AssertionError(f"only {len(candidates)} compatible temporal human complexes")
    candidates.sort(key=lambda item: sha256(("bioagent-temporal-v1:" + item[0]["id"]).encode()).hexdigest())
    with ZipFile(root / "queries.zip", "w") as queries, ZipFile(root / "answers.zip", "w") as answers:
        for meta, inputs, answer in candidates:
            for name, raw in inputs.items():
                queries.writestr(ZipInfo(f"{meta['id']}/{name}"), raw, compress_type=ZIP_DEFLATED)
            answers.writestr(ZipInfo(f"{meta['id']}/crystal.sdf"), answer, compress_type=ZIP_DEFLATED)
    with (root / "selection.csv").open("w", newline="", encoding="utf-8") as stream:
        writer = csv.DictWriter(stream, fieldnames=["id", "decision"], lineterminator="\n")
        writer.writeheader(); writer.writerows(decisions)
    manifest = {"cohort": "Temporal human holo complexes 2024-2025", "date_from": DATE_FROM, "date_to": DATE_TO,
                "source": "RCSB Search API", "search_entries": len(entries),
                "cases": [meta for meta, _, _ in candidates], "source_run": os.environ["GITHUB_RUN_ID"],
                "source_commit": os.environ["GITHUB_SHA"]}
    (root / "manifest.json").write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    print("TOTAL", len(candidates), flush=True)


if __name__ == "__main__":
    main()
