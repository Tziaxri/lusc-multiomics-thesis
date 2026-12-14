"""MOFA2 factor associations with NRF2-pathway alteration, stage, expression subtype and PROGENy; survival of NRF2 status (thesis v11).
Inputs: verification table (factor scores, clinical, subtype, ESTIMATE purity, PROGENy), v11/nrf2_labels.tsv (s23),
factor_survival_cox.tsv (existing factor Cox models). Usage: python s25_mofa_associations.py <ws> <v11_dir>
"""
import sys, os
import numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy import stats
from statsmodels.stats.multitest import multipletests
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import logrank_test

W, V = sys.argv[1:3]
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
L = pd.read_csv(os.path.join(V, "nrf2_labels.tsv"), sep="\t", index_col=0)
d = ov.join(L[["nrf2_altered"]])
facs = [f"Factor{i}" for i in range(1, 14)]
stage_ord = d.stage.map({"I": 1, "II": 2, "III": 3, "IV": 3})
rows = []
s = d[d.nrf2_altered.notna()].copy(); s["alt"] = s.nrf2_altered.astype(int)
for f in facs:
    s["y"] = (s[f] - s[f].mean()) / s[f].std()
    a, b = s.loc[s.alt == 1, f], s.loc[s.alt == 0, f]; u, p = stats.mannwhitneyu(a, b)
    m0 = smf.ols("y ~ alt", data=s).fit(cov_type="HC3")
    m1 = smf.ols("y ~ alt + ESTIMATE + C(subtype)", data=s.dropna(subset=["subtype"])).fit(cov_type="HC3")
    eta = smf.ols(f"{f} ~ C(subtype)", data=d.dropna(subset=["subtype"])).fit().rsquared
    rs, ps = stats.spearmanr(d[f], stage_ord, nan_policy="omit")
    rows.append(dict(factor=f, n=len(s), n_alt=int(s.alt.sum()), AUC=u / len(a) / len(b), p_mw=p,
                     diff_SD=m0.params["alt"], lo=m0.conf_int().loc["alt", 0], hi=m0.conf_int().loc["alt", 1],
                     adj_SD=m1.params["alt"], adj_lo=m1.conf_int().loc["alt", 0], adj_hi=m1.conf_int().loc["alt", 1], adj_p=m1.pvalues["alt"],
                     adj_n=int(m1.nobs), subtype_eta2=eta, stage_rho=rs, stage_p=ps))
R = pd.DataFrame(rows)
R["q_mw"] = multipletests(R.p_mw, method="fdr_bh")[1]; R["adj_q"] = multipletests(R.adj_p, method="fdr_bh")[1]
R["stage_q"] = multipletests(R.stage_p, method="fdr_bh")[1]
cox = pd.read_csv(os.path.join(W, "ov/data/verification/factor_survival_cox.tsv"), sep="\t")
cox = cox[cox.endpoint == "OS"][["factor", "n_adj", "hr_adj", "lo_adj", "hi_adj", "p_adj", "fdr_adj"]]
R = R.merge(cox, on="factor", how="left")
R.to_csv(os.path.join(V, "mofa_associations.tsv"), sep="\t", index=False)
print(R[["factor", "AUC", "diff_SD", "q_mw", "adj_SD", "adj_lo", "adj_hi", "adj_q", "subtype_eta2", "stage_rho", "stage_q", "hr_adj", "fdr_adj"]].round(3).to_string(index=False))

pw = [c for c in ov.columns if c.startswith("PROGENy_")]
P = pd.DataFrame({f: {p.replace("PROGENy_", ""): stats.spearmanr(d[f], d[p])[0] for p in pw} for f in facs})
P.to_csv(os.path.join(V, "mofa_progeny_rho.tsv"), sep="\t")
print("strongest PROGENy per factor:", {f: (P[f].abs().idxmax(), round(P.loc[P[f].abs().idxmax(), f], 2)) for f in facs})

# survival of NRF2 status (OS; sequenced tumours with valid OS)
o = d[(d.os_valid == True) & d.nrf2_altered.notna()].copy()
o["alt"] = o.nrf2_altered.astype(int); o["age10"] = o.age / 10
o["stage2"] = (o.stage == "II").astype(int); o["stage34"] = o.stage.isin(["III", "IV"]).astype(int)
lr = logrank_test(o.os_months[o.alt == 1], o.os_months[o.alt == 0], o.os_event[o.alt == 1], o.os_event[o.alt == 0])
cc = o.dropna(subset=["age10", "stage"])[["os_months", "os_event", "alt", "age10", "stage2", "stage34"]]
cph = CoxPHFitter().fit(cc, "os_months", "os_event"); sm = cph.summary.loc["alt"]
cu = CoxPHFitter().fit(o[["os_months", "os_event", "alt"]], "os_months", "os_event").summary.loc["alt"]
km = {}
for g in (0, 1):
    k = KaplanMeierFitter().fit(o.os_months[o.alt == g], o.os_event[o.alt == g]); km[g] = k.median_survival_time_
S = pd.DataFrame([dict(n=len(o), events=int(o.os_event.sum()), n_alt=int(o.alt.sum()), logrank_p=lr.p_value,
                       hr_unadj=cu["exp(coef)"], lo_unadj=cu["exp(coef) lower 95%"], hi_unadj=cu["exp(coef) upper 95%"], p_unadj=cu["p"],
                       n_adj=len(cc), events_adj=int(cc.os_event.sum()), hr_adj=sm["exp(coef)"], lo_adj=sm["exp(coef) lower 95%"],
                       hi_adj=sm["exp(coef) upper 95%"], p_adj=sm["p"], median_os_alt=km[1], median_os_wt=km[0])])
S.to_csv(os.path.join(V, "nrf2_survival.tsv"), sep="\t", index=False); print(S.round(3).T.to_string())
