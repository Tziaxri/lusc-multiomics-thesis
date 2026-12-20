"""Descriptive decomposition of mean test-fold AUROC by subtype agreement.

Sample one of the recorded folds uniformly and then one positive and one
negative uniformly within that fold. No comparison involves two different
model fits. Results depend on the expression assignments, not just the labels.
"""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from sklearn.metrics import roc_auc_score

if __package__:
    from .manifest import EN, RNA, MG, TARGET, SUB, STRICT
else:
    from manifest import EN, RNA, MG, TARGET, SUB, STRICT


def pairs(y, p, group):
    y, p, group = map(np.asarray, (y, p, group))
    if (y.ndim != 1 or y.shape != p.shape or p.shape != group.shape or
            not np.isfinite(p).all() or pd.isna(group).any() or set(y) != {0, 1}):
        raise ValueError("Both classes, finite scores and aligned subgroup labels are required")
    diff = p[y == 1, None] - p[y == 0]
    same = group[y == 1, None] == group[y == 0]
    credit = (diff > 0) + .5 * (diff == 0)
    if not np.isclose(credit.mean(), roc_auc_score(y, p), rtol=0, atol=1e-12):
        raise ValueError("Invalid pairwise credit")
    return diff.size, same.sum(), credit[same].sum(), credit[~same].sum()


def combine(counts):
    total, same, a, b = np.asarray(counts, dtype=float).T
    if np.any((total <= 0) | (same < 0) | (same > total) | (a < 0) | (a > same)
              | (b < 0) | (b > total - same)):
        raise ValueError("Invalid pair counts")
    w = np.mean(same / total)
    sa = np.mean(a / total)
    sb = np.mean(b / total)
    return dict(pairs=int(total.sum()), same_pairs=int(same.sum()), within_fraction=w,
                within=sa / w if w > 0 else np.nan, between=sb / (1 - w) if w < 1 else np.nan,
                overall=sa+sb)


def analyse(base):
    base = Path(base)
    centroid = pd.read_table(base / "cohort/centroids.tsv", index_col="patient")
    pred = pd.read_table(base / "benchmark/predictions.tsv")
    expected = pd.read_table(base / "benchmark/summary.tsv", index_col="model")
    if pred.duplicated(["patient", "repeat", "model"]).any() or not centroid.index.is_unique:
        raise ValueError("Duplicate patient in the same prediction repeat or in the subtype reference")
    records = []
    for assignment, ref in [("original", SUB), ("disjoint_minus_genes", STRICT)]:
        for model in [ref, TARGET, RNA, EN, "Elastic net (methylation)", MG]:
            subset = pred[pred.model == model]
            blocks = subset.groupby(["repeat", "outer_fold"])
            if len(blocks) != 25 or len(subset) != 1645:
                raise ValueError("Incomplete held-out predictions")
            result = combine([pairs(t.y, t.p, centroid.loc[t.patient, assignment]) for _, t in blocks])
            if not np.isclose(result["overall"], expected.at[model, "AUROC"], atol=1e-12, rtol=0):
                raise ValueError("Overall AUROC mismatch")
            if model == ref and not np.isclose(result["within"], .5):
                raise ValueError("Subtype-only predictor discriminates within subtype")
            records.append(dict(assignment=assignment, model=model, **result))
    return pd.DataFrame(records)


if __name__ == "__main__":
    root = Path(sys.argv[1])
    summary = analyse(root)
    summary.to_csv(root / "benchmark/strata.tsv", sep="\t", index=False)
    print(summary.round(4).to_string(index=False))
