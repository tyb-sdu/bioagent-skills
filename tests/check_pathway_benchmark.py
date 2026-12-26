"""Run both enrichment modes against archived human references in CI."""

import csv
import json
from math import comb, isclose
import os
from pathlib import Path
import tempfile
from zipfile import ZipFile

from bioagent_skills import pathways

from check_trajectory_workflow import SmokeJobStore, wait_for_completed


def main(output):
    terms, digest = pathways.load_pathway_reference()
    print(f"Archive SHA-256: {digest}", flush=True)
    assert all(len(terms[name]) > 100 for name in ("GO BP", "GO MF", "GO CC", "Reactome"))
    go_id, _, go_members = next(row for row in terms["GO BP"] if row[0] == "GO:0007049")
    reactome_id, _, reactome_members = next(row for row in terms["Reactome"]
                                            if 20 <= len(row[2]) <= 100 and len(row[2] - go_members) >= 14)
    up = sorted(go_members - reactome_members - {"7157"}, key=int)[:14]
    down = sorted(reactome_members - go_members - {"7157"}, key=int)[:14]
    pool = set().union(*(members for collection in terms.values() for _, _, members in collection))
    neutral = sorted(pool - go_members - reactome_members - {"7157"}, key=int)[:100]
    ids = [*up, "TP53", *neutral, *down]
    de = ["gene_id\tpadj\tlog2FoldChange", *(f"{gene}\t.01\t2" for gene in up), "TP53\t.8\t0",
          *(f"{gene}\t.9\t0" for gene in neutral), *(f"{gene}\t.01\t-2" for gene in down)]
    ranking = [f"{gene}\t{58 - index}" for index, gene in enumerate(ids)]
    output.mkdir(parents=True, exist_ok=True)
    with tempfile.TemporaryDirectory() as temporary:
        store = SmokeJobStore(Path(temporary))
        for mode, table in (("ora", de), ("prerank", ranking)):
            raw = ("\n".join(table) + "\n").encode()
            job = store.create("Verify frozen public human references with synthetic scores",
                               workflow_id=pathways.WORKFLOW_ID, table=raw, pathway_options={"analysis": mode})
            job = wait_for_completed(store, store.submit(job["id"]))
            path = store.artifact(job["id"], "pathways.zip")
            with ZipFile(path) as archive:
                assert archive.testzip() is None
                result = json.loads(archive.read("run.json"))
                assert result["gene_sets"]["sha256"] == digest
                assert result["summary"]["mapped_genes"] == len(ids)
                assert b"TP53\t7157\tmapped" in archive.read("gene-mapping.tsv")
                rows = list(csv.DictReader(archive.read("enrichment.csv").decode().splitlines()))
                if mode == "ora":
                    go = next(row for row in rows if row["term_id"] == go_id and row["direction"] == "up")
                    reactome = next(row for row in rows if row["term_id"] == reactome_id and row["direction"] == "down")
                    for row in (go, reactome):
                        background, term, foreground = (int(row[field]) for field in
                            ("background_size", "term_size_in_background", "foreground_size"))
                        hits = int(row["hits"])
                        expected = sum(comb(term, hit) * comb(background - term, foreground - hit)
                                       for hit in range(hits, min(term, foreground) + 1)) / comb(background, foreground)
                        assert hits == 14 and isclose(float(row["pvalue"]), expected, rel_tol=1e-11)
                else:
                    scores = {row["term_id"]: float(row["nes"]) for row in rows if row["nes"]}
                    assert scores[go_id] > 0 > scores[reactome_id], (scores.get(go_id), scores.get(reactome_id))
                    print("BIOAGENT_SCORE " + json.dumps(dict(case="pathways", up=scores[go_id], down=scores[reactome_id])))
                print(json.dumps(result["summary"], sort_keys=True))
            (output / f"{mode}.zip").write_bytes(path.read_bytes())
            (output / ("differential-demo.tsv" if mode == "ora" else "ranked-demo.rnk")).write_bytes(raw)
    (output / "source.json").write_text(json.dumps({"gene_sets": pathways.GMT_URL,
        "description": "Synthetic differential statistics and ranks over public curated memberships. No biological contrast is inferred."},
        indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this check on the disposable GitHub runner.")
    main(Path(os.environ["RUNNER_TEMP"]) / "pathway-benchmark")
