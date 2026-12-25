"""Retrieve public study values from cBioPortal's read-only data endpoints."""

from io import StringIO
import csv
import json
from urllib.request import Request, build_opener

from bioagent_skills.public_source import NoRedirect, download

API = "https://www.cbioportal.org/api"


def fetch(route, query):
    request = Request(API + route, data=json.dumps(query).encode(),
                      headers={"Content-Type": "application/json", "Accept": "application/json"})
    with build_opener(NoRedirect()).open(request, timeout=60) as response:
        raw = response.read(64 * 1024 * 1024 + 1)
    assert len(raw) <= 64 * 1024 * 1024
    rows = json.loads(raw)
    assert isinstance(rows, list) and rows
    return rows


def segments():
    study = "acc_tcga_pan_can_atlas_2018"
    samples = json.loads(download(f"{API}/studies/{study}/samples", 2 * 1024 * 1024))
    ids = sorted(row["sampleId"] for row in samples)
    assert len(ids) == len(set(ids)) and len(ids) > 50
    rows = fetch("/copy-number-segments/fetch", [{"studyId": study, "sampleId": name} for name in ids])
    assert {item["studyId"] for item in rows} == {study}
    assert {item["sampleId"] for item in rows} <= set(ids)
    stream = StringIO(newline="")
    out = csv.writer(stream, delimiter="\t", lineterminator="\n")
    out.writerow(("ID", "chrom", "loc.start", "loc.end", "num.mark", "seg.mean"))
    for item in rows:
        out.writerow([item[k] for k in ("sampleId", "chromosome", "start", "end", "numberOfProbes", "segmentMean")])
    return stream.getvalue().encode()


def paired_profiles():
    study = "paad_cptac_2021"
    genes = json.loads(download(f"{API}/genes?pageSize=1200&sortBy=entrezGeneId&direction=ASC", 4 * 1024 * 1024))
    ids = [g["entrezGeneId"] for g in genes if g["type"] == "protein-coding"]
    assert len(ids) >= 256
    profiles = []
    for suffix in ("mrna", "protein_quantification"):
        profile = f"{study}_{suffix}"
        rows = fetch(f"/molecular-profiles/{profile}/molecular-data/fetch?projection=DETAILED",
                     {"sampleListId": f"{study}_all", "entrezGeneIds": ids})
        matrix = {}
        for item in rows:
            assert item["studyId"] == study and item["molecularProfileId"] == profile
            symbol, sample = item["gene"]["hugoGeneSymbol"], item["sampleId"]
            assert item["entrezGeneId"] in ids
            assert sample not in matrix.setdefault(symbol, {})
            matrix[symbol][sample] = str(item["value"])
        profiles.append(matrix)
    rna, protein = profiles
    common = sorted({s for row in rna.values() for s in row} & {s for row in protein.values() for s in row})
    samples = common[:24]
    assert len(samples) == 24
    return samples, [{gene: tuple(row.get(s, "") for s in samples) for gene, row in matrix.items()}
                     for matrix in profiles]
