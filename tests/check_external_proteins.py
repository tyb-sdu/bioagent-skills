"""Paired method comparisons on an unchanged family per contrast. No imputation."""

import csv
import hashlib
import io
import json
import os
from pathlib import Path

import numpy as np
from scipy.stats import ttest_ind, false_discovery_control

from bioagent_skills.public_source import download
from bioagent_skills import intensity_statistics, proteomics_differential
from check_proteomics_differential_benchmark import SOURCE, SAMPLES


STAES = ("https://raw.githubusercontent.com/statOmics/msqrob2data/"
         "6338dcfebea8681b20f6f30431b865a37d3ef428/dia/spikeinStaes/spikein248-staesetal2024.pg_matrix.tsv")


def parse(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t", quoting=csv.QUOTE_NONE))


def score(rows, columns, key):
    assert len(columns) == 6, columns
    x = np.array([[float(r[c]) if r[c] not in ("", "NA", "NaN") else np.nan for c in columns] for r in rows])
    ok = np.all(np.isfinite(x) & (x > 0), axis=1)
    ups = np.array([key(r) for r in rows])[ok]
    log = np.log2(x[ok])
    assert len(log) > 250 and ups.sum() >= 5
    corrected = log - np.median(log - log.mean(axis=1, keepdims=True), axis=0)
    results = {"tested": len(log), "ups": int(ups.sum())}
    for mode, matrix in (("reported", log), ("centered", corrected)):
        test = ttest_ind(matrix[:, 3:], matrix[:, :3], axis=1, equal_var=False)
        assert np.isfinite(test.pvalue).all()
        order = np.argsort(test.pvalue)
        lo, hi = test.confidence_interval()
        minimum = np.maximum(0, np.maximum(lo, -hi))
        holm = np.empty(len(order))
        holm[order] = np.minimum(1, np.maximum.accumulate(test.pvalue[order] * np.arange(len(order), 0, -1)))
        stats = {}
        for name, adj in (("bh", false_discovery_control(test.pvalue)), ("holm", holm)):
            called = adj <= .05
            stats[name] = {"ups_higher": int(np.sum(called & ups & (test.statistic > 0))),
                           "ups_lower": int(np.sum(called & ups & (test.statistic < 0))),
                           "non_ups": int(np.sum(called & ~ups))}
            if name == "bh":
                def ranked(evidence):
                    which = evidence[called[evidence]]
                    return {"top5_ups": int(ups[which[:5]].sum()), "n": len(which[:5]),
                            "average_precision": float((np.cumsum(ups[evidence])/np.arange(1,len(evidence)+1))[ups[evidence]].mean())}
                stats["by_p"] = ranked(order)
                stats["by_confidence_bound"] = ranked(np.lexsort((test.pvalue, -minimum)))
                stats["by_absolute_effect"] = ranked(np.argsort(-np.abs(matrix[:, 3:].mean(axis=1) - matrix[:, :3].mean(axis=1))))
                if mode == "reported":
                    rows = [{"protein_id": f"R{i:05d}", **intensity_statistics.compare_log2(r[3:], r[:3])}
                            for i, r in enumerate(matrix)]
                    tested = intensity_statistics.adjust_p_values(rows)
                    selected = proteomics_differential.rank_candidates(tested)
                    assert len(tested) == len(matrix)
                    assert np.allclose([r["fdr_bh"] for r in tested], adj, atol=1e-11)
                    assert np.allclose([r["ci95_abs_lower_bound"] for r in tested], minimum, atol=1e-11)
                    ranked_ids = np.lexsort((np.arange(len(order)), test.pvalue, -minimum))
                    assert [r["protein_id"] for r in selected] == [f"R{i:05d}" for i in ranked_ids if called[i]]
        results[mode] = stats
    print(json.dumps(results), flush=True)
    return results


def main():
    from score_accuracy import report, binary
    raw = download(SOURCE, 8 * 1024 * 1024)
    def spike(r):
        return "_HUMAN_UPS" in r["Protein IDs"]
    cptac = [r for r in parse(raw) if r["Reverse"] != "+" and r["Only identified by site"] != "+"
             and (r["Potential contaminant"] != "+" or spike(r))]
    outcomes = {"CPTAC": score(cptac, ["LFQ intensity " + name for name in SAMPLES], spike),
                "cptac_sha256": hashlib.sha256(raw).hexdigest()}
    raw = download(STAES, 8 * 1024 * 1024)
    groups = parse(raw)
    assert len(groups) == 3694 and sum("UPS" in r["Protein.Group"] for r in groups) == 31
    outcomes.update(staes_sha256=hashlib.sha256(raw).hexdigest(), staes_source=STAES)
    for first, second in (("02", "08"), ("02", "04"), ("04", "08")):
        columns = [k for level in (first, second) for k in groups[0] if "ratio"+level in k and k.endswith(".raw")]
        outcomes[f"Staes_{second}_vs_{first}"] = score(groups, columns, lambda r: "UPS" in r["Protein.Group"])
    assert outcomes["CPTAC"]["reported"]["by_confidence_bound"]["top5_ups"] >= 3
    for source in ("CPTAC", "Staes_08_vs_02", "Staes_04_vs_02", "Staes_08_vs_04"):
        item = outcomes[source]
        data = item["reported"]["bh"]
        report(source, **binary(data["ups_higher"] + data["ups_lower"], data["non_ups"],
                                item["ups"], item["tested"]), lower=data["ups_lower"],
               rank=item["reported"]["by_confidence_bound"])
    assert outcomes["Staes_08_vs_02"]["reported"]["by_confidence_bound"]["top5_ups"] == 5
    (Path(os.environ["RUNNER_TEMP"]) / "ups-check.json").write_text(json.dumps(outcomes, indent=2))


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this benchmark on GitHub Actions.")
    main()
