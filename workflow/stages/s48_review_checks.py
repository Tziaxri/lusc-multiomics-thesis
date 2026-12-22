"""Stage 48 (code v7.1) - checks added after the pre-defence review of thesis v11.5. Uses saved tables only (no raw matrices).
  1. nrf2_factor_by_purity.tsv    NRF2-factor differences (OLS, HC3) adjusted for subtype and each of five purity measures (Aran et al. 2015)
  2. factor4_purity_rho.tsv       Spearman correlation of factors with each purity measure
  3. subtype_global_tests.tsv     likelihood-ratio test of subtype (3 df) for OS, DSS, PFI (cBioPortal endpoints; PFI stratified by stage)
  4. model_differences.tsv        paired fold differences between classifiers (corrected resampled t, Nadeau and Bengio 2003)
  5. within_classical_auroc.tsv   AUROC in classical tumours with stratified bootstrap CI; within_classical_differences.tsv
  6. brier.tsv                    Brier score of the held-out probabilities
Usage: python s48_review_checks.py <repo_root>
"""
import os, sys
import numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests
from lifelines import CoxPHFitter
R = os.path.join(sys.argv[1], ""); V = R + "results/v12/"; O = V + "robustness/review_checks/"; os.makedirs(O, exist_ok=True)
FZ = R + "data/frozen/msc_thesis_a2ca82ca/outputs/"; rd = lambda p, **k: pd.read_csv(p, sep="\t", **k); out = lambda d, n, **k: d.to_csv(O + n, sep="\t", **k)
T = rd(R + "data/frozen/overleaf_verification/data/tcga.tsv", index_col=0); T.index = rd(R + "data/frozen/project/tcga_nrf2_scores_cnv.tsv").patient.values
T["alt"] = rd(V + "nrf2_labels.tsv", index_col=0).nrf2_altered.reindex(T.index); P = rd(FZ + "node02/purity_estimates.tsv").set_index("participant").reindex(T.index)
PM = ["ESTIMATE", "ABSOLUTE", "LUMP", "CPE", "IHC"]
# 1, 2
s0 = T[T.alt.notna()].copy(); s0["alt"] = s0.alt.astype(int); rows = []
for pm in PM:
    s0["pur"] = P[pm].reindex(s0.index)
    for k in range(1, 14):
        f = f"Factor{k}"; d = s0.dropna(subset=["pur", "subtype"]).copy(); d["y"] = (d[f] - s0[f].mean()) / s0[f].std()
        m = smf.ols("y ~ alt + pur + C(subtype)", d).fit(cov_type="HC3"); ci = m.conf_int().loc["alt"]
        rows.append(dict(purity=pm, factor=k, n=int(m.nobs), n_alt=int(d.alt.sum()), b=m.params["alt"], lo=ci[0], hi=ci[1], p=m.pvalues["alt"]))
A = pd.DataFrame(rows); A["q"] = A.groupby("purity").p.transform(lambda p: multipletests(p, method="fdr_bh")[1]); out(A, "nrf2_factor_by_purity.tsv", index=False)
out(pd.DataFrame([dict(factor=k, purity=pm, n=int(P[pm].notna().sum()), rho=stats.spearmanr(T[f"Factor{k}"], P[pm], nan_policy="omit")[0]) for k in range(1, 14) for pm in PM]), "factor_purity_rho.tsv", index=False)
# 3
C = rd(FZ + "node00/clinical_harmonised.tsv").set_index("participant").reindex(T.index); X = pd.DataFrame({"age10": T.age / 10, "male": (T.sex == "Male").astype(int), "pur": (T.ESTIMATE - T.ESTIMATE.mean()) / T.ESTIMATE.std()})
X["st2"] = (T.stage == "II").astype(float).where(T.stage.notna()); X["st34"] = T.stage.isin(["III", "IV"]).astype(float).where(T.stage.notna()); X["stage3"] = T.stage.replace({"IV": "III"})
S = pd.get_dummies(T.subtype).astype(float)[["classical", "primitive", "secretory"]]; rows = []
for e in ("os", "dss", "pfi"):
    t, c = f"{e}_months", f"{e}_event"; st = e == "pfi"; cols = ["age10", "male", "pur"] + (["stage3"] if st else ["st2", "st34"]); d = X[cols].join(C[[t, c]]).join(S).dropna(); d = d[d[t] > 0]; kw = dict(strata=["stage3"]) if st else {}
    f1 = CoxPHFitter().fit(d, t, c, **kw); f0 = CoxPHFitter().fit(d.drop(columns=list(S)), t, c, **kw); lr = 2 * (f1.log_likelihood_ - f0.log_likelihood_)
    rows.append(dict(endpoint=e.upper(), n=len(d), events=int(d[c].sum()), chi2=lr, df=3, p=stats.chi2.sf(lr, 3)))
out(pd.DataFrame(rows), "subtype_global_tests.tsv", index=False)
# 4-6
B = V + "bench_eval/"; F = rd(B + "benchmark_fold_metrics.tsv"); Q = rd(B + "benchmark_predictions.tsv"); F, Q = [d[~d.model.str.endswith(" single")] for d in (F, Q)]
fl = rd(V + "bench_data/folds.tsv"); g = fl.groupby(["repeat", "outer_fold"]).set.value_counts().unstack(); ratio = g.test.mean() / g.train.mean(); EN3, ENR, MG, GR, TS, SO = "Elastic net (3 views)", "Elastic net (RNA)", "MOGONET (3 views)", "GCN (RNA)", "Target score (19 genes)", "Subtype only"
rows = []
for a, b in [(EN3, ENR), (MG, ENR), (MG, EN3), (MG, GR), (MG, SO), (EN3, TS), (MG, TS)]:
    for me in ("AUROC", "AUPRC"):
        d = F[F.model == a].set_index(["repeat", "outer_fold"])[me] - F[F.model == b].set_index(["repeat", "outer_fold"])[me]; J = len(d); se = np.sqrt((1 / J + ratio) * d.var(ddof=1)); q = stats.t.ppf(.975, J - 1)
        rows.append(dict(model=a, reference=b, metric=me, diff=d.mean(), lo=d.mean() - q * se, hi=d.mean() + q * se, p=2 * stats.t.sf(abs(d.mean() / se), J - 1), wins=int((d > 0).sum())))
out(pd.DataFrame(rows), "model_differences.tsv", index=False)
W = Q.groupby(["patient", "model"]).p.mean().unstack(); y = Q.drop_duplicates("patient").set_index("patient").y.reindex(W.index); cl = T.subtype.reindex(W.index) == "classical"; W, y = W[cl], y[cl].values
def auc(p, y): r = stats.rankdata(p); n1 = y.sum(); return (r[y == 1].sum() - n1 * (n1 + 1) / 2) / (n1 * (len(y) - n1))
rng = np.random.default_rng(20261222); i1, i0 = np.where(y == 1)[0], np.where(y == 0)[0]; bt = {m: [] for m in W}
for _ in range(5000):
    ix = np.r_[rng.choice(i1, len(i1)), rng.choice(i0, len(i0))]
    for m in W: bt[m].append(auc(W[m].values[ix], y[ix]))
bt = pd.DataFrame(bt); ob = pd.Series({m: auc(W[m].values, y) for m in W}); out(pd.DataFrame({"auc": ob, "lo": bt.quantile(.025), "hi": bt.quantile(.975), "n": len(y), "n_altered": int(y.sum())}), "within_classical_auroc.tsv", index_label="model")
out(pd.DataFrame([dict(model=a, reference=b, diff=ob[a] - ob[b], lo=(bt[a] - bt[b]).quantile(.025), hi=(bt[a] - bt[b]).quantile(.975)) for a, b in [(EN3, MG), (EN3, ENR), (TS, MG), (TS, EN3)]]), "within_classical_differences.tsv", index=False)
br = Q.assign(e=(Q.p - Q.y) ** 2).groupby("model").e.mean(); pv = Q.drop_duplicates("patient").y.mean(); br["Constant prevalence"] = pv * (1 - pv); out(br.sort_values().rename("brier"), "brier.tsv", index_label="model")
for f in sorted(os.listdir(O)): print("##", f); print(rd(O + f).round(4).head(14).to_string(index=False))
