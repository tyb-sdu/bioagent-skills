"""Point estimates for fixed benchmark cases, not pooled or clinical performance."""
from collections import Counter
import json


def binary(tp, fp, positives, n):
    fn = positives - tp
    tn = n - positives - fp
    assert n and min(tp, fp, fn, tn) >= 0
    return dict(tp=tp, fp=fp, fn=fn, tn=tn, n=n,
                precision=tp/(tp+fp) if tp+fp else None,
                recall=tp/positives if positives else None,
                f1=2*tp/(2*tp+fp+fn) if 2*tp+fp+fn else None,
                accuracy=(tp+tn)/n)


def signed_calls(pairs):
    """Expected and observed in {-1,0,1}. No call on a positive counts as a miss."""
    counts = Counter(pairs)
    n = sum(counts.values())
    positives = sum(v for (truth, _), v in counts.items() if truth)
    tp = sum(v for (truth, call), v in counts.items() if truth and call)
    fp = sum(v for (truth, call), v in counts.items() if not truth and call)
    wrong_sign = sum(v for (truth, call), v in counts.items() if truth*call < 0)
    return dict(**binary(tp, fp, positives, n), wrong_sign=wrong_sign,
                correct_direction_or_null=sum(v for (a, b), v in counts.items() if a == b))


def labels(reference, predictions, groups):
    """Report calls and abstentions on a fixed set of barcodes with mapped references."""
    from sklearn.metrics import adjusted_rand_score
    assert len(reference) == len(predictions) == len(groups)
    n = len(reference)
    called = sum(bool(p) for p in predictions)
    cells = Counter(zip(reference, predictions))
    by_class = {}
    for label in sorted(set(reference)):
        hit = cells[label, label]
        fp = sum(v for (a, b), v in cells.items() if a != label and b == label)
        by_class[label] = binary(hit, fp, reference.count(label), n)
    correct = sum(cls["tp"] for cls in by_class.values())
    return dict(n=n, assigned=called, correct=correct, coverage=called/n,
                assigned_agreement=correct/called if called else None, overall_agreement=correct/n,
                macro_recall=sum(cls["recall"] for cls in by_class.values())/len(by_class),
                ari_vs_broad_labels=float(adjusted_rand_score(reference, groups)), per_class=by_class)


def report(case, **measures):
    print("BIOAGENT_SCORE " + json.dumps({"case": case, **measures}, allow_nan=False, ensure_ascii=True),
          flush=True)
