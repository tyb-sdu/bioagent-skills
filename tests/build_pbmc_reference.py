"""Build a frozen six-lineage classifier from Ding et al. PBMCs on Actions only."""
from collections import Counter
import hashlib
import json
import os
from pathlib import Path
import re

import numpy as np
from scipy.io import mmread
from scipy.special import softmax
from sklearn.linear_model import LogisticRegression


def lineage(name):
    key = re.sub(r"[^a-z0-9]", "", name.lower())
    if key.startswith(("cd14", "cd16", "monocyte", "fcgr3a")):
        return "Monocyte"
    if key.startswith(("cd4", "cd8", "cytotoxict", "tcell")):
        return "T cell"
    if key in ("b", "bcell", "bcells"):
        return "B cell"
    if key in ("nk", "nkcell", "nkcells", "naturalkillercell", "naturalkillercells"):
        return "NK cell"
    if key in ("dc", "dcs", "dendriticcell", "dendriticcells", "cdc", "myeloiddendriticcell"):
        return "Dendritic cell"
    if key.startswith(("megakaryocyte", "platelet")) or key == "mk":
        return "Platelet"
    return ""


def build(root):
    symbols = [s.strip().upper() for s in (root / "ref-genes.txt").read_text().splitlines()]
    names = (root / "ref-labels.txt").read_text().splitlines()
    labels = np.array([lineage(s) for s in names])
    x = mmread(root / "ref.mtx").T.tocsr().astype(float)
    assert x.shape == (len(labels), len(symbols))
    depth = x.sum(axis=1).A1
    valid = (labels != "") & (depth > 0)
    x = x[valid].multiply((10000 / depth[valid])[:, None]).tocsr()
    x.data = np.log1p(x.data)
    y = labels[valid]
    counts = Counter(y.tolist())
    print("Training classes:", counts, "excluded:", Counter(np.array(names)[~valid].tolist()))
    assert len(counts) == 6 and min(counts.values()) >= 30
    # Select features on the training set alone. Equal per-class budgets keep
    # infrequent classes represented. Do not use the validation datasets here.
    freq = Counter(symbols)
    allowed = np.array([freq[s] == 1 and not s.startswith(("MT-", "RPS", "RPL"))
                        and bool(re.fullmatch(r"[A-Z][A-Z0-9.-]{0,30}", s)) for s in symbols])
    tot = x.sum(axis=0).A1
    hit = (x > 0).sum(axis=0).A1
    chosen = set()
    panels = {}
    for label in sorted(counts):
        sub = x[y == label]
        n, other = sub.shape[0], len(y) - sub.shape[0]
        val, det = sub.sum(axis=0).A1, (sub > 0).sum(axis=0).A1
        frac, bg = det/n, (hit-det)/other
        delta = val/n - (tot-val)/other
        score = delta * np.maximum(0, frac-bg)
        ok = np.flatnonzero(allowed & (frac >= .05) & (score > 0))
        ix = ok[np.argsort(-score[ok], kind="stable")[:64]]
        assert len(ix) >= 20
        chosen.update(ix)
        panels[label] = [symbols[i] for i in ix[:20]]
    columns = sorted(chosen, key=lambda i: symbols[i])
    data = x[:, columns].toarray()
    center, scale = data.mean(axis=0), np.maximum(data.std(axis=0), .2)
    z = np.clip((data-center)/scale, -10, 10)
    weights = np.array([(len(y)/(6*counts[t]))**.5 for t in y])
    clf = LogisticRegression(C=.1, solver="lbfgs", max_iter=600, tol=1e-6).fit(z, y, sample_weight=weights)
    assert max(clf.n_iter_) < 600
    doc = dict(schema=1, study="Ding et al., Nature Biotechnology (2020)",
               doi="10.1038/s41587-020-0465-8", source="pbmcsca.SeuratData 3.0.0", source_license="CC BY 4.0",
               sha256=hashlib.file_digest((root/"pbmcsca.tar.gz").open("rb"), "sha256").hexdigest(),
               classes=clf.classes_.tolist(), train_counts=dict(counts), panels=panels,
               genes=[symbols[i] for i in columns], center=center.round(9).tolist(), scale=scale.round(9).tolist(),
               intercept=clf.intercept_.round(9).tolist(), coefficients=clf.coef_.round(9).tolist())
    saved = json.dumps(doc, sort_keys=True, ensure_ascii=True, allow_nan=False, separators=(",", ":"))+"\n"
    check = json.loads(saved)
    restored = np.clip((data[:512]-check["center"])/check["scale"], -10, 10)
    scores = softmax(restored @ np.asarray(check["coefficients"]).T + check["intercept"], axis=1)
    assert np.allclose(scores, clf.predict_proba(z[:512]), atol=1e-6)
    print("features", len(columns), "reference SHA256", hashlib.sha256(saved.encode()).hexdigest())
    (root / "pbmc-reference.json").write_text(saved)


if __name__ == "__main__":
    if os.environ.get("GITHUB_ACTIONS") != "true":
        raise SystemExit("Run the build workflow on GitHub Actions.")
    build(Path(os.environ["RUNNER_TEMP"]))
