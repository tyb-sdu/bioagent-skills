"""Metadata only. Never read benchmark scores or candidate ligand poses for selection."""
import csv
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import time
from urllib.parse import urlencode
from urllib.request import Request, urlopen

IDS = "https://github.com/maabuu/posebusters/files/14516485/posebusters_pdb_ccd_ids.txt"
EXCLUDE = {"P07900", "P08238", "O60885", "P00533", "P00519", "P00520"}
FIELDS = """rcsb_id rcsb_entry_info {resolution_combined}
  polymer_entities {
    entity_poly {rcsb_entity_polymer_type}
    rcsb_entity_source_organism {ncbi_taxonomy_id}
    rcsb_polymer_entity {pdbx_description}
    rcsb_polymer_entity_container_identifiers {uniprot_ids auth_asym_ids}
  }"""


def get(url, limit=2_000_000):
    for attempt in range(4):
        try:
            with urlopen(Request(url, headers={"User-Agent": "BioAgent public metadata review"}), timeout=25) as r:
                data = r.read(limit + 1)
            if len(data) > limit:
                raise ValueError("Metadata size limit exceeded")
            return data
        except OSError:
            if attempt == 3:
                raise
            time.sleep(2 ** attempt)


def metadata(ids):
    data = {}
    for start in range(0, len(ids), 30):
        batch = ids[start:start+30]
        query = "{entries(entry_ids:" + json.dumps(batch) + ") {" + FIELDS + "}}"
        response = json.loads(get("https://data.rcsb.org/graphql?" + urlencode({"query": query})))
        if response.get("errors"):
            raise ValueError(str(response["errors"])[:400])
        data.update({row["rcsb_id"]: row for row in response["data"]["entries"]})
        time.sleep(.5)
    obsolete = []
    for code in sorted(set(ids)-set(data)):
        status = json.loads(get(f"https://data.rcsb.org/rest/v1/holdings/status/{code}"))
        if status["rcsb_repository_holdings_combined"]["status_code"] != "OBS":
            raise ValueError(f"Missing RCSB metadata for active entry {code}")
        obsolete.append(code)
        print("SKIP obsolete PDB ID", code)
    return data, obsolete


def eligible(row, ccd):
    entities = row["polymer_entities"]
    if len(entities) != 1 or entities[0]["entity_poly"]["rcsb_entity_polymer_type"] != "Protein":
        return
    entity = entities[0]
    if {r["ncbi_taxonomy_id"] for r in entity["rcsb_entity_source_organism"] or []} != {9606}:
        return
    ids = entity["rcsb_polymer_entity_container_identifiers"]
    acc = ids["uniprot_ids"] or []
    if len(acc) != 1 or acc[0] in EXCLUDE or ccd in {"C0Y", "JQ1", "AQ4", "STI"}:
        return
    return [row["rcsb_id"], ccd, acc[0], "+".join(ids["auth_asym_ids"]),
            row["rcsb_entry_info"]["resolution_combined"][0], entity["rcsb_polymer_entity"]["pdbx_description"]]


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Use the hosted cohort review.")
    out = Path(os.environ["RUNNER_TEMP"]) / "census"
    out.mkdir()
    ids = sorted(get(IDS).decode().upper().split())
    assert len(ids) == len(set(ids)) == 308 and all(re.fullmatch(r"[0-9A-Z]{4}_[0-9A-Z]{3}", x) for x in ids)
    digest = sha256(("\n".join(ids) + "\n").encode()).hexdigest()
    rows, obsolete = metadata(sorted({x[:4] for x in ids}))
    seen = set()
    with (out / "human.csv").open("w", encoding="utf-8", newline="") as stream:
        writer = csv.writer(stream, lineterminator="\n")
        writer.writerow(["pdb", "ccd", "uniprot", "chains", "resolution", "target"])
        for entry in ids:
            if entry[:4] in obsolete:
                continue
            result = eligible(rows[entry[:4]], entry[5:])
            if result:
                if result[2] not in seen:
                    print("CANDIDATE", *result)
                seen.add(result[2])
                writer.writerow(result)
    print("CENSUS", len(ids), digest, "human targets", len(seen))
    assert seen
    (out / "provenance.json").write_text(json.dumps(dict(source=IDS, sha256_sorted=digest, count=len(ids),
                                                        obsolete=obsolete, targets=len(seen)), indent=2) + "\n")
