"""Elastic-net logistic regression baselines for NRF2-pathway alteration (thesis v11, Chapter 5).

Uses the folds and matrices of stage s26 (identical to MOGONET). Inside every training set (outer and inner) the top-variance
features per view are selected (RNA 2,000; methylation 2,000; miRNA 300) and standardised with training statistics only.
saga shuffling is seeded (random_state=20261203; v7 - the cached v11 predictions were produced without a fixed seed).
Hyperparameters (l1_ratio in {0.2, 0.5, 1}; C on a 9-point log grid 1e-3..10) are chosen by mean inner-fold AUROC on the
three inner folds; the model is refitted on the full outer training set. Class weights are balanced (as for MOGONET).
Feature sets: rna, meth, mirna and the concatenation rna+meth+mirna.
Usage: python enet_nrf2.py <data_dir> <out_dir> [n_jobs]
"""
import sys, os, itertools, warnings
import numpy as np, pandas as pd
from joblib import Parallel, delayed
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from sklearn.exceptions import ConvergenceWarning

D, O = sys.argv[1], sys.argv[2]; NJ = int(sys.argv[3]) if len(sys.argv) > 3 else 8; os.makedirs(O, exist_ok=True)
FILES = {"rna": "rna_log2rsem.tsv.gz", "meth": "methylation_mvalues.tsv.gz", "mirna": "mirna_log2.tsv.gz"}
NFEAT = {"rna": 2000, "meth": 2000, "mirna": 300}
lab = pd.read_csv(os.path.join(D, "labels.tsv"), sep="\t", index_col=0)["nrf2"].astype(int)
VIEWS = {v: pd.read_csv(os.path.join(D, f), sep="\t", index_col=0).loc[lab.index] for v, f in FILES.items()}
folds = pd.read_csv(os.path.join(D, "folds.tsv"), sep="\t")
GRID = list(itertools.product([0.2, 0.5, 1.0], np.logspace(-3, 1, 9)))
SETS = {"rna": ["rna"], "meth": ["meth"], "mirna": ["mirna"], "rna+meth+mirna": ["rna", "meth", "mirna"]}

def prep(views, tr, te):
    xtr, xte, names = [], [], []
    for v in views:
        X = VIEWS[v]; a, b = X.loc[tr].values, X.loc[te].values
        var = a.var(0); keep = np.argsort(-var, kind="stable")[: NFEAT[v]]; keep = keep[var[keep] > 0]
        mu, sd = a[:, keep].mean(0), a[:, keep].std(0); sd[sd == 0] = 1
        xtr.append((a[:, keep] - mu) / sd); xte.append((b[:, keep] - mu) / sd); names += [f"{v}:{c}" for c in X.columns[keep]]
    return np.hstack(xtr), np.hstack(xte), names

def fit(X, y, l1, C):
    with warnings.catch_warnings():
        warnings.simplefilter("ignore", ConvergenceWarning)
        return LogisticRegression(penalty="elasticnet", solver="saga", l1_ratio=l1, C=C, class_weight="balanced",
                                  max_iter=3000, tol=1e-3, random_state=20261203).fit(X, y)   # v7: saga shuffling seeded

def one(setname, rep, f):
    views = SETS[setname]
    ff = folds[(folds["repeat"] == rep) & (folds.outer_fold == f)]
    tr = ff[ff.set == "train"].patient.values; te = ff[ff.set == "test"].patient.values
    inner = ff[ff.set == "train"].set_index("patient").inner_fold
    cv = {g: 0.0 for g in range(len(GRID))}
    for g_ in sorted(inner.unique()):
        itr, iva = inner.index[inner != g_].values, inner.index[inner == g_].values
        a, b, _ = prep(views, itr, iva)
        for gi, (l1, C) in enumerate(GRID):
            p = fit(a, lab[itr].values, l1, C).predict_proba(b)[:, 1]
            cv[gi] += roc_auc_score(lab[iva].values, p) / inner.nunique()
    best = max(cv, key=cv.get); l1, C = GRID[best]
    a, b, names = prep(views, tr, te); m = fit(a, lab[tr].values, l1, C)
    pred = pd.DataFrame({"patient": te, "y_true": lab[te].values, "prob_1": m.predict_proba(b)[:, 1], "repeat": rep, "outer_fold": f})
    coef = pd.DataFrame({"feature": names, "coef": m.coef_[0], "repeat": rep, "outer_fold": f})
    return setname, pred, coef[coef.coef != 0], dict(set=setname, repeat=rep, outer_fold=f, l1_ratio=l1, C=C, inner_auc=cv[best],
                                                    n_nonzero=int((m.coef_ != 0).sum()))

jobs = [(s, r, f) for s in SETS for r in sorted(folds["repeat"].unique()) for f in sorted(folds.outer_fold.unique())]
res = Parallel(n_jobs=NJ, verbose=0)(delayed(one)(*j) for j in jobs)
for s in SETS:
    pd.concat([r[1] for r in res if r[0] == s]).to_csv(os.path.join(O, f"enet_{s}_pred.tsv"), sep="\t", index=False)
    pd.concat([r[2] for r in res if r[0] == s]).to_csv(os.path.join(O, f"enet_{s}_coef.tsv"), sep="\t", index=False)
H = pd.DataFrame([r[3] for r in res]); H.to_csv(os.path.join(O, "enet_hyperparameters.tsv"), sep="\t", index=False)
for s in SETS:
    P = pd.concat([r[1] for r in res if r[0] == s])
    au = P.groupby(["repeat", "outer_fold"]).apply(lambda x: roc_auc_score(x.y_true, x.prob_1))
    print(f"{s}: AUROC {au.mean():.3f} +/- {au.std():.3f}; median nonzero {int(H[H.set == s].n_nonzero.median())}")
