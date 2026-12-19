"""MOFA2 factors versus clinical and composition covariates (thesis v11, Chapter 4).
For each of the 13 factors: expression subtype (eta squared, Kruskal-Wallis), stage I-IV (Spearman), age, pack-years and ESTIMATE
purity (Spearman), sex (rank-biserial correlation, Mann-Whitney), and overall survival (Cox HR per SD adjusted for age, sex, stage and
purity; archived factor_survival_cox.tsv). BH correction across the 13 factors within each covariate.
Usage: python s34_mofa_covariates.py <ws> <out_dir>"""
import sys, os
import numpy as np, pandas as pd
from scipy.stats import spearmanr, kruskal, mannwhitneyu
from statsmodels.stats.multitest import multipletests
W, O = sys.argv[1:3]; os.makedirs(O, exist_ok=True)
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
cox = pd.read_csv(os.path.join(W, "ov/data/verification/factor_survival_cox.tsv"), sep="\t"); cox = cox[cox.endpoint == "OS"].set_index("factor")
ov["stage_num"] = ov.stage.map({"I": 1, "II": 2, "III": 3, "IV": 4})
rows = []
for k in range(1, 14):
    f = f"Factor{k}"; x = ov[f]
    d = ov.dropna(subset=[f, "subtype"]); g = [v[f].values for _, v in d.groupby("subtype")]
    eta = sum(len(v) * (v.mean() - d[f].mean()) ** 2 for v in g) / ((d[f] - d[f].mean()) ** 2).sum()
    rows.append((f, "Subtype", eta, kruskal(*g).pvalue, len(d)))
    for cov, lab in (("stage_num", "Stage"), ("age", "Age"), ("pack_years", "Pack-years"), ("ESTIMATE", "ESTIMATE purity")):
        dd = ov[[f, cov]].dropna(); r, p = spearmanr(dd[f], dd[cov]); rows.append((f, lab, r, p, len(dd)))
    dd = ov[[f, "sex"]].dropna(); a, b = dd[f][dd.sex == "Male"], dd[f][dd.sex == "Female"]
    u = mannwhitneyu(a, b); rows.append((f, "Sex (male vs female)", 2 * u.statistic / (len(a) * len(b)) - 1, u.pvalue, len(dd)))
    if "--without-survival" not in sys.argv:
        rows.append((f, "OS (adjusted HR per SD)", cox.loc[f, "hr_adj"], cox.loc[f, "p_adj"], int(cox.loc[f, "n_adj"])))
T = pd.DataFrame(rows, columns=["factor", "covariate", "effect", "p", "n"])
T["q"] = T.groupby("covariate").p.transform(lambda v: multipletests(v, method="fdr_bh")[1])
T.to_csv(os.path.join(O, "mofa_covariates.tsv"), sep="\t", index=False)
W_ = T.pivot(index="covariate", columns="factor", values="effect")[[f"Factor{k}" for k in range(1, 14)]]
Q = T.pivot(index="covariate", columns="factor", values="q")[[f"Factor{k}" for k in range(1, 14)]]
pd.set_option("display.width", 250); print(W_.round(2).to_string()); print("significant (q<0.05):"); print((Q < 0.05).sum(axis=1).to_string())
for cov in W_.index:
    s = T[(T.covariate == cov) & (T.q < 0.05)].sort_values("p").head(4)
    print(cov, s[["factor", "effect", "q"]].round(3).values.tolist())

# v11.6 reports harmonised survival models from a separate stage.
if "--without-survival" in sys.argv:
    footprints = [c for c in ov if c.startswith("PROGENy_")]
    axes = [f"Factor{k}" for k in range(1, 14)]
    values = ov[footprints + axes].corr(method="spearman").loc[footprints, axes]
    values.index = values.index.str.removeprefix("PROGENy_")
    values.to_csv(os.path.join(O, "mofa_progeny_rho.tsv"), sep="\t")
