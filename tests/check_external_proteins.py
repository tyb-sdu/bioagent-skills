"""Paired method comparisons on an unchanged family per contrast. No imputation."""

import csv
import hashlib
import io
import json
import os
from pathlib import Path
import subprocess
import tempfile

import numpy as np
from scipy.stats import t, ttest_ind, false_discovery_control

from bioagent_skills.public_source import download
from bioagent_skills import intensity_statistics, protein_multiplicity, protein_treat, proteomics_differential
from check_proteomics_differential_benchmark import SOURCE, SAMPLES
from score_accuracy import report, binary


STAES = ("https://raw.githubusercontent.com/statOmics/msqrob2data/"
         "6338dcfebea8681b20f6f30431b865a37d3ef428/dia/spikeinStaes/spikein248-staesetal2024.pg_matrix.tsv")


def parse(raw):
    return list(csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t", quoting=csv.QUOTE_NONE))


def limma_reference(log, ups):
    """Run Bioconductor on the unchanged complete-case matrix, blinded to UPS labels."""
    with tempfile.TemporaryDirectory() as tmp:
        matrix, result = Path(tmp) / "log2.tsv", Path(tmp) / "fit.csv"
        np.savetxt(matrix, log, delimiter="\t", fmt="%.17g")
        process = subprocess.run(["Rscript", "--vanilla", Path(__file__).with_name("check_external_limma.R"),
                                  matrix, result], stdout=subprocess.PIPE, text=True, check=True, timeout=90)
        versions = dict(zip(("R", "limma", "statmod"), process.stdout.strip().split("\t"), strict=True))
        with result.open(encoding="utf-8", newline="") as stream:
            rows = list(csv.DictReader(stream))
        digest = hashlib.sha256(matrix.read_bytes()).hexdigest()
    assert [int(r["row_id"]) for r in rows] == list(range(1, len(log) + 1))
    effect, p, q = (np.array([float(r[k]) for r in rows]) for k in ("effect", "p_value", "q_value"))
    assert np.allclose(effect, log[:, 3:].mean(axis=1) - log[:, :3].mean(axis=1), rtol=0, atol=1e-10)
    assert np.allclose(q, false_discovery_control(p, method="bh"), rtol=1e-10, atol=1e-14)
    called = q <= .05
    tp = np.array([float(r["treat_p"]) for r in rows])
    tq = np.array([float(r["treat_q"]) for r in rows])
    assert np.allclose(tq, false_discovery_control(tp), rtol=1e-10, atol=1e-14)
    assert np.all(tp >= p - 1e-12)
    observed_p, observed_q, env = protein_treat.fit(log, 3, np.log2(1.5))
    primary_p, primary_q, primary_versions, low, high = protein_treat.fit(log, 3, np.log2(1.5), primary=True)
    assert primary_versions == env and np.allclose(primary_p, tp) and np.allclose(primary_q, tq)
    assert np.all((low < effect) & (effect < high))
    zero_p, zero_q, *_ = protein_treat.fit(log, 3, 0, primary=True)
    assert np.allclose(zero_p, p, rtol=1e-10, atol=1e-14) and np.allclose(zero_q, q, rtol=1e-10, atol=1e-14)
    assert env == versions
    assert np.allclose(observed_p, tp, rtol=1e-10, atol=1e-14)
    assert np.allclose(observed_q, tq, rtol=1e-10, atol=1e-14)
    test = ttest_ind(log[:, 3:], log[:, :3], axis=1, equal_var=False)
    se = np.sqrt(log[:, 3:].var(axis=1, ddof=1)/3 + log[:, :3].var(axis=1, ddof=1)/3)
    raw = np.minimum(1., 2*t.sf((np.abs(effect)-np.log2(1.5))/se, test.df))
    wh, th = protein_multiplicity.holm(raw, observed_p)
    chosen, _ = protein_multiplicity.holm(observed_p)
    assert np.allclose(chosen, [float(r["primary_holm"]) for r in rows], rtol=1e-9, atol=1e-12)
    for actual, column in ((wh, "welch_holm"), (th, "treat_holm")):
        assert np.allclose(actual, [float(r[column]) for r in rows], rtol=1e-9, atol=1e-12)
    assert np.all(th + 1e-12 >= tq) and np.all(wh + 1e-12 >= false_discovery_control(raw))
    def bounded_metrics(qvals, alpha=.05):
        hits = qvals <= alpha
        return dict(**binary(int(sum(hits & ups)), int(sum(hits & ~ups)), int(sum(ups)), len(log)),
                    lower=int(sum(hits & ups & (effect < 0))), min_abs_log2fc=float(np.log2(1.5)))
    order = np.argsort(p, kind="stable")
    return {"versions": versions, "raw_log2_sha256": digest,
            "treat": bounded_metrics(tq), "welch_margin": bounded_metrics(false_discovery_control(raw)),
            "treat_holm": bounded_metrics(th), "welch_margin_holm": bounded_metrics(wh),
            "primary_holm": bounded_metrics(chosen, proteomics_differential.MODERATED_ALPHA),
            "standard_holm": bounded_metrics(protein_multiplicity.holm(raw)[0]),
            "bh": {"ups_higher": int(np.sum(called & ups & (effect > 0))),
                   "ups_lower": int(np.sum(called & ups & (effect < 0))),
                   "non_ups": int(np.sum(called & ~ups))},
            "by_p": {"average_precision": float((np.cumsum(ups[order]) / np.arange(1, len(log)+1))[ups[order]].mean()),
                     "top5_ups": int(ups[order[called[order]][:5]].sum()), "n": min(5, int(called.sum()))}}


def score(rows, columns, key):
    assert len(columns) == 6, columns
    x = np.array([[float(r[c]) if r[c] not in ("", "NA", "NaN") else np.nan for c in columns] for r in rows])
    ok = np.all(np.isfinite(x) & (x > 0), axis=1)
    ups = np.array([key(r) for r in rows])[ok]
    log = np.log2(x[ok])
    assert len(log) > 250 and ups.sum() >= 5
    corrected = log - np.median(log - log.mean(axis=1, keepdims=True), axis=0)
    results = {"tested": len(log), "ups": int(ups.sum()), "columns": columns,
               "limma_trend_robust": limma_reference(log, ups)}
    for mode, matrix in (("reported", log), ("centered", corrected)):
        test = ttest_ind(matrix[:, 3:], matrix[:, :3], axis=1, equal_var=False)
        assert np.isfinite(test.pvalue).all()
        order = np.argsort(test.pvalue)
        lo, hi = test.confidence_interval()
        minimum = np.maximum(0, np.maximum(lo, -hi))
        holm, _ = protein_multiplicity.holm(test.pvalue)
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
                    assert np.array_equal(np.argsort([r["exploratory_rank"] for r in tested]), ranked_ids)
                    stats["priority"] = {"k": 10, "ups_by_bound": int(ups[ranked_ids[:10]].sum()),
                                         "ups_by_p": int(ups[order[:10]].sum())}
        results[mode] = stats
    return results


def check_adjustment():
    # Ties, missing sensitivity rows, and reordered values in the same family.
    out, supplement = protein_multiplicity.holm([.5, .01, .001], [.01, 1.])
    assert np.allclose(out, [1., .04, .005]) and np.allclose(supplement, [.04, 1.])
    assert all(len(part) == 0 for part in protein_multiplicity.holm([]))
    for value in (-.1, 1.01, np.nan, np.inf):
        try:
            protein_multiplicity.holm([value])
        except ValueError:
            continue
        raise AssertionError("Invalid p accepted")
    # The complete-case Welch subset is not an additional family. Include the partial protein only once.
    tested = [{"protein_id": f"R{i}", "log2_fold_change": 1., "direction": "up", "p_value": p}
              for i, p in enumerate([.001, .02, .08])]
    with tempfile.TemporaryDirectory() as folder:
        stats, th = proteomics_differential._strict_review(Path(folder), tested, "welch",
                                                          [tested[0], tested[2]], [.002, .6])
        assert stats["tests"] == 5 and stats["primary_hits"] == stats["treat_hits"] == 1
        assert np.allclose([r["p_holm"] for r in tested], [.005, .06, .16])
        assert np.allclose(th, [.008, .6])


def simulation():
    """Known truth. Evaluate the per-comparison error event, not just individual calls."""
    from scipy.stats import binomtest

    seed, runs, features, pairs, changing, rho = 47021, 2000, 100, 8, 20, .2
    rng = np.random.default_rng(seed)
    # Rows are independent paired log2 differences. Proteins within each pair share a sample component.
    differences = (rng.normal(size=(runs, features, pairs)) * np.sqrt(1 - rho)
                   + rng.normal(size=(runs, 1, pairs)) * np.sqrt(rho))
    differences[:, :changing, :] += 1.5
    z = differences.mean(axis=2) / (differences.std(axis=2, ddof=1) / np.sqrt(pairs))
    raw = 2*t.sf(np.abs(z), pairs-1)
    for j in range(features):
        result = intensity_statistics.compare_log2(differences[0, j], np.zeros(pairs), paired=True)
        assert np.isclose(result["p_value"], raw[0, j], rtol=1e-10, atol=1e-14)
    bh = false_discovery_control(raw, axis=1)
    holm = np.stack([protein_multiplicity.holm(family)[0] for family in raw])
    assert np.all(holm >= bh - 1e-14)
    data = {"seed": seed, "runs": runs, "proteins": features, "pairs": pairs, "positives": changing,
            "correlation": rho, "shift_log2": 1.5, "alpha": .05}
    for name, values in (("BH", bh), ("Holm", holm)):
        false = (values[:, changing:] <= .05).sum(axis=1)
        true = (values[:, :changing] <= .05).sum(axis=1)
        events = int(np.count_nonzero(false))
        interval = binomtest(events, runs).proportion_ci(confidence_level=.95, method="exact")
        data[name] = {"runs_with_false_call": events, "family_error_fraction": events/runs,
                      "monte_carlo_95ci": [float(interval.low), float(interval.high)],
                      "mean_false_discovery_proportion": float(np.mean(false / np.maximum(1, true + false))),
                      "mean_recall": float(true.mean() / changing)}
    report("paired-known-truth", **data)
    assert data["Holm"]["family_error_fraction"] < .075 and data["Holm"]["mean_recall"] > 0
    return data


def main():
    check_adjustment()
    simulated = simulation()
    raw = download(SOURCE, 8 * 1024 * 1024)
    def spike(r):
        return "_HUMAN_UPS" in r["Protein IDs"]
    cptac = [r for r in parse(raw) if r["Reverse"] != "+" and r["Only identified by site"] != "+"
             and (r["Potential contaminant"] != "+" or spike(r))]
    outcomes = {"simulation": simulated, "CPTAC": score(cptac, ["LFQ intensity " + name for name in SAMPLES], spike),
                "cptac_sha256": hashlib.sha256(raw).hexdigest(), "cptac_source": SOURCE,
                "comparison": {"expression": "identical uncentered log2 values, first 3 reference, last 3 comparison",
                               "eligibility": "positive finite intensity in all 6 samples, no imputation",
                               "methods": ["Welch", "limma lmFit + eBayes(trend=TRUE, robust=TRUE)",
                                           "Welch interval and robust trend TREAT at log2(1.5)"],
                               "adjustment": "BH per method, Holm across both methods at the 1.5-fold margin, 0.05 per contrast",
                               "scope": "Technical spike-ins. Detection counts both directions, lower counts wrong signs. "
                                        "Background calls are a diagnostic. No pooled estimate or method selection."}}
    # Additional concentration contrast, separate from the four prior comparisons.
    extra = [f"LFQ intensity 6{level}_{rep}" for level in "DE" for rep in (1, 2, 3)]
    outcomes["CPTAC_E_vs_D"] = score(cptac, extra, spike)
    raw = download(STAES, 8 * 1024 * 1024)
    groups = parse(raw)
    assert len(groups) == 3694 and sum("UPS" in r["Protein.Group"] for r in groups) == 31
    outcomes.update(staes_sha256=hashlib.sha256(raw).hexdigest(), staes_source=STAES)
    for first, second in (("02", "08"), ("02", "04"), ("04", "08")):
        columns = [k for level in (first, second) for k in groups[0] if "ratio"+level in k and k.endswith(".raw")]
        outcomes[f"Staes_{second}_vs_{first}"] = score(groups, columns, lambda r: "UPS" in r["Protein.Group"])
    assert outcomes["CPTAC"]["reported"]["by_confidence_bound"]["top5_ups"] >= 3
    for source in ("CPTAC", "Staes_08_vs_02", "Staes_04_vs_02", "Staes_08_vs_04", "CPTAC_E_vs_D"):
        item = outcomes[source]
        for method in ("treat", "welch_margin", "treat_holm", "welch_margin_holm", "primary_holm", "standard_holm"):
            report(source + "-" + method, **item["limma_trend_robust"][method])
        stats = item["reported"]["holm"]
        report(source + "-welch_zero_holm", **binary(stats["ups_higher"] + stats["ups_lower"],
               stats["non_ups"], item["ups"], item["tested"]), lower=stats["ups_lower"])
        for method, case in (("reported", source), ("limma_trend_robust", source + "-limma")):
            fit = item[method]
            data = fit["bh"]
            measures = binary(data["ups_higher"] + data["ups_lower"], data["non_ups"], item["ups"], item["tested"])
            fit["metrics"] = {**measures, "lower": data["ups_lower"], "higher": data["ups_higher"]}
            report(case, **fit["metrics"], method="Welch" if method == "reported" else method, priority=fit.get("priority"),
                   rank=fit.get("by_confidence_bound", fit["by_p"]), average_precision_by_p=fit["by_p"]["average_precision"])
    assert outcomes["Staes_08_vs_02"]["reported"]["by_confidence_bound"]["top5_ups"] == 5
    (Path(os.environ["RUNNER_TEMP"]) / "ups-check.json").write_text(
        json.dumps(outcomes, indent=2, allow_nan=False) + "\n", encoding="utf-8")


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run this benchmark on GitHub Actions.")
    main()
