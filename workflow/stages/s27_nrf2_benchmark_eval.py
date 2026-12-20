"""Evaluation of the NRF2-status benchmark (thesis v11, Chapter 5).

Reads MOGONET outputs (pred_r*_f*.tsv, pred_single_*; one run directory per view set) and elastic-net predictions
(enet_*_pred.tsv), adds a subtype-only reference (altered fraction per expression subtype in each outer training set),
and computes per-test-set AUROC, AUPRC (average precision), F1 of the altered class and balanced accuracy (threshold 0.5).
Paired comparisons against the RNA elastic net use the corrected resampled t-test (Nadeau and Bengio 2003):
var = (1/J + n_test/n_train) * s^2 with J = 25 test sets. AUROC within classical tumours uses each patient's mean
out-of-fold probability across the five repeats.
Usage: python s27_nrf2_benchmark_eval.py <ws> <bench_data> <mogonet_dir> <enet_dir> <out_dir>
"""
import sys, os, glob, json
import numpy as np, pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score, average_precision_score, f1_score, balanced_accuracy_score

W, D, MG, EN, O = sys.argv[1:6]; os.makedirs(O, exist_ok=True)
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
lab = pd.read_csv(os.path.join(D, "labels.tsv"), sep="\t", index_col=0).nrf2
folds = pd.read_csv(os.path.join(D, "folds.tsv"), sep="\t")
P = []
NAMES = {"rna+meth+mirna": "MOGONET (3 views)", "rna": "GCN (RNA)", "meth": "GCN (methylation)", "mirna": "GCN (microRNA)"}
for d in sorted(glob.glob(os.path.join(MG, "*_*"))):
    if not os.path.isdir(d): continue
    vs = os.path.basename(d).rsplit("_", 1)[0]
    for tag, suffix in (("", "pred_r"), (" single", "pred_single_r")):
        for f in glob.glob(os.path.join(d, f"{suffix}*_f*.tsv")):
            r, k = os.path.basename(f).replace(suffix, "").replace(".tsv", "").split("_f")
            x = pd.read_csv(f, sep="\t"); P.append(pd.DataFrame({"model": NAMES.get(vs, vs) + tag, "patient": x.patient, "y": (x.y_true.astype(str) == "1").astype(int),
                                                                 "p": x.prob_1, "repeat": int(r), "outer_fold": int(k)}))
ENN = {"rna": "Elastic net (RNA)", "meth": "Elastic net (methylation)", "mirna": "Elastic net (microRNA)", "rna+meth+mirna": "Elastic net (3 views)"}
for s, n in ENN.items():
    x = pd.read_csv(os.path.join(EN, f"enet_{s}_pred.tsv"), sep="\t")
    P.append(pd.DataFrame({"model": n, "patient": x.patient, "y": x.y_true, "p": x.prob_1, "repeat": x["repeat"], "outer_fold": x.outer_fold}))
sub = ov.subtype.reindex(lab.index)
# knowledge-based reference: mean z of 19 canonical NRF2 targets (training-fold z-scoring) + one-variable logistic model
from sklearn.linear_model import LogisticRegression
TARGETS = ["GCLC", "GCLM", "SLC7A11", "TXN", "TXNRD1", "SRXN1", "G6PD", "PGD", "TKT", "TALDO1", "ME1",
           "NQO1", "AKR1C1", "AKR1C2", "AKR1C3", "AKR1B10", "ABCC1", "ABCC2", "ABCC3"]
R = pd.read_csv(os.path.join(D, "rna_log2rsem.tsv.gz"), sep="\t", index_col=0); R = R[[g for g in TARGETS if g in R.columns]].loc[lab.index]
if list(R.columns) != TARGETS:
    raise ValueError("The fixed reference requires all 19 target genes")
for (r, k), ff in folds.groupby(["repeat", "outer_fold"]):
    tr = ff[ff.set == "train"].patient; te = ff[ff.set == "test"].patient
    mu, sd = R.loc[tr].mean(), R.loc[tr].std()
    s_tr = ((R.loc[tr] - mu) / sd).mean(axis=1).values[:, None]; s_te = ((R.loc[te] - mu) / sd).mean(axis=1).values[:, None]
    lr = LogisticRegression(class_weight="balanced").fit(s_tr, lab[tr].values)
    P.append(pd.DataFrame({"model": f"Target score ({R.shape[1]} genes)", "patient": te.values, "y": lab[te].values, "p": lr.predict_proba(s_te)[:, 1],
                           "repeat": r, "outer_fold": k}))
print("target genes in RNA view:", R.shape[1])
for (r, k), ff in folds.groupby(["repeat", "outer_fold"]):
    tr = ff[ff.set == "train"].patient; te = ff[ff.set == "test"].patient
    rate = lab[tr].groupby(sub[tr]).mean()
    P.append(pd.DataFrame({"model": "Subtype only", "patient": te.values, "y": lab[te].values, "p": sub[te].map(rate).fillna(lab[tr].mean()).values,
                           "repeat": r, "outer_fold": k}))
P = pd.concat(P, ignore_index=True); P.to_csv(os.path.join(O, "benchmark_predictions.tsv"), sep="\t", index=False)

def met(x):
    yp = (x.p >= 0.5).astype(int)
    return pd.Series({"AUROC": roc_auc_score(x.y, x.p), "AUPRC": average_precision_score(x.y, x.p),
                      "F1": f1_score(x.y, yp, zero_division=0), "BalAcc": balanced_accuracy_score(x.y, yp)})
F = P.groupby(["model", "repeat", "outer_fold"])[["y", "p"]].apply(met).reset_index()
F.to_csv(os.path.join(O, "benchmark_fold_metrics.tsv"), sep="\t", index=False)
nfold = F.groupby("model").size()
S = F.groupby("model")[["AUROC", "AUPRC", "F1", "BalAcc"]].agg(["mean", "std"])
S.columns = [f"{a}_{b}" for a, b in S.columns]; S["n_folds"] = nfold
# paired comparison vs RNA elastic net (corrected resampled t-test)
ref = F[F.model == "Elastic net (RNA)"].set_index(["repeat", "outer_fold"])
ntr = (folds.set == "train").sum() / folds.groupby(["repeat", "outer_fold"]).ngroups; nte = (folds.set == "test").sum() / folds.groupby(["repeat", "outer_fold"]).ngroups
for m in S.index:
    x = F[F.model == m].set_index(["repeat", "outer_fold"]).reindex(ref.index)
    for met_ in ("AUROC", "AUPRC"):
        dlt = (x[met_] - ref[met_]).dropna(); J = len(dlt)
        if J < 2 or m == "Elastic net (RNA)": continue
        se = np.sqrt((1 / J + nte / ntr) * dlt.var(ddof=1)); t = dlt.mean() / se if se > 0 else np.nan
        S.loc[m, f"d{met_}_vs_ENrna"] = dlt.mean(); S.loc[m, f"d{met_}_lo"] = dlt.mean() - stats.t.ppf(0.975, J - 1) * se
        S.loc[m, f"d{met_}_hi"] = dlt.mean() + stats.t.ppf(0.975, J - 1) * se; S.loc[m, f"p{met_}_vs_ENrna"] = 2 * stats.t.sf(abs(t), J - 1)
        S.loc[m, f"wins_{met_}"] = int((dlt > 0).sum())
# within-classical AUROC on mean OOF probability per patient
cl = sub[sub == "classical"].index
for m in S.index:
    q = P[P.model == m].groupby("patient").agg(y=("y", "first"), p=("p", "mean"))
    qc = q.loc[q.index.intersection(cl)]
    S.loc[m, "AUROC_pooled"] = roc_auc_score(q.y, q.p)
    S.loc[m, "AUROC_within_classical"] = roc_auc_score(qc.y, qc.p) if qc.y.nunique() == 2 else np.nan
# probability saturation (ties at 0/1 reduce ranking information)
for m in S.index:
    pm = P[P.model == m].p
    S.loc[m, "frac_saturated"] = ((pm < 0.01) | (pm > 0.99)).mean()
S = S.sort_values("AUROC_mean", ascending=False); S.to_csv(os.path.join(O, "benchmark_metrics.tsv"), sep="\t")
pd.set_option("display.width", 250)
print(S[["n_folds", "AUROC_mean", "AUROC_std", "AUPRC_mean", "AUPRC_std", "F1_mean", "BalAcc_mean", "dAUROC_vs_ENrna", "dAUROC_lo", "dAUROC_hi", "pAUROC_vs_ENrna", "AUROC_within_classical", "frac_saturated"]].round(3).to_string())
# MOGONET runtime / k choices / batch vs single check
for d in sorted(glob.glob(os.path.join(MG, "*_*"))):
    js = [json.load(open(f)) for f in glob.glob(os.path.join(d, "fold_r*_f*.json"))]
    if js: print(os.path.basename(d), "folds", len(js), "| k:", pd.Series([j["edges_per_node"] for j in js]).value_counts().to_dict(),
                 "| max |p batch-single|", round(max(j["max_abs_prob_diff_batch_vs_single"] for j in js), 4),
                 "| changed preds", sum(j["pred_changed_batch_vs_single"] for j in js), "| mean s/fold", round(np.mean([j["seconds"] for j in js]), 1))
