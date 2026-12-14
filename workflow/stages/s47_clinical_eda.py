"""Stage 47 (code v7) - clinical exploratory analysis (defence backup; hypothesis-generating, not a thesis claim).

Screens 19 curated clinical variables against molecular features (subtype, NRF2 alteration, ESTIMATE purity, CpG-island
score, 13 MOFA2 factors, 6 PROGENy pathways) with type-appropriate tests (chi-square, Kruskal-Wallis, Fisher,
Mann-Whitney with rank-biserial r, Spearman), BH-FDR across all tests, and reports five pre-specified hypotheses:
H1 F13 (ciliated airway) higher in central tumours; H2 NRF2 alteration independent of smoking; H3 basaloid histology vs
subtype; H4 location vs subtype; H5 era (diagnosis year, prospective collection) vs batch-linked factors.
Usage: python s47_clinical_eda.py <verification_dir> <patients_tsv> <nrf2_labels.tsv> <clinical_matrix> <methylome_scores.tsv> <out_dir> <fig_dir>
"""
import sys, os, json
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../src"))
from lusc.robustness import thesis_table, clinical_matrix, curated_clinical, FACTORS

V, PTS, LAB, CLIN, MS, O, FD = sys.argv[1:8]
os.makedirs(O, exist_ok=True); os.makedirs(FD, exist_ok=True)
T = thesis_table(V, PTS, LAB); K = curated_clinical(clinical_matrix(CLIN, T.index), T)
ms = pd.read_csv(MS, sep="\t"); ms = ms[ms.tissue == "Tumour"].drop_duplicates("patient").set_index("patient").island_hyper.reindex(T.index)
K.to_csv(os.path.join(O, "clinical_curated.tsv"), sep="\t")
mol = pd.DataFrame(index=T.index)
mol["Subtype"] = T.subtype; mol["NRF2 altered"] = T.nrf2; mol["Purity"] = T.ESTIMATE; mol["Island score"] = ms
for f in FACTORS: mol[f"F{f[6:]}"] = T[f]
for p_ in ["p53", "JAK-STAT", "Androgen", "EGFR", "WNT", "TGFb"]: mol[f"PROGENy {p_}"] = T[f"PROGENy_{p_}"]
clinvars = ["Current smoker", "Pack-years", "Years since quitting", "Location", "Upper lobe", "Basaloid", "Residual R1/R2", "Radiotherapy",
            "Targeted/molecular therapy", "Prospective collection", "Diagnosis year", "AJCC edition 7", "pT3\u2013T4", "pN1\u2013N3", "ECOG \u22651",
            "Prior/other malignancy", "Male", "Age", "Stage III\u2013IV"]
is_bin = lambda s: set(pd.Series(s).dropna().unique()) <= {0, 1}
rows = []
for cv in clinvars:
    x = K[cv]
    if cv == "Location": x = (x == "Central").astype(float).where(x.notna())
    for mv in mol.columns:
        y = mol[mv]; m = x.notna() & y.notna(); xx, yy = x[m], y[m]
        if m.sum() < 30: continue
        if mv == "Subtype":
            if is_bin(xx): ct = pd.crosstab(yy, xx); p = stats.chi2_contingency(ct)[1]; eff = np.nan; test = "chi2"
            else: p = stats.kruskal(*[xx[yy == s] for s in yy.unique()]).pvalue; eff = np.nan; test = "KW"
        elif is_bin(yy) and is_bin(xx):
            ct = pd.crosstab(xx, yy); p = stats.fisher_exact(ct.values)[1] if ct.shape == (2, 2) else np.nan
            eff = (ct.loc[1, 1] / ct.loc[1].sum()) - (ct.loc[0, 1] / ct.loc[0].sum()) if ct.shape == (2, 2) else np.nan; test = "Fisher (risk difference)"
        elif is_bin(xx):
            a_, b_ = yy[xx == 1], yy[xx == 0]; u = stats.mannwhitneyu(a_, b_); p = u.pvalue; eff = 2 * u.statistic / (len(a_) * len(b_)) - 1; test = "MWU (rank-biserial)"
        elif is_bin(yy):
            a_, b_ = xx[yy == 1], xx[yy == 0]; u = stats.mannwhitneyu(a_, b_); p = u.pvalue; eff = 2 * u.statistic / (len(a_) * len(b_)) - 1; test = "MWU (rank-biserial)"
        else:
            eff, p = stats.spearmanr(xx, yy); test = "Spearman"
        rows.append(dict(clinical=cv, molecular=mv, n=int(m.sum()), test=test, effect=eff, p=p))
AS = pd.DataFrame(rows); AS["fdr"] = sm.stats.multipletests(AS.p.fillna(1), method="fdr_bh")[1]
AS.to_csv(os.path.join(O, "clinical_associations.tsv"), sep="\t", index=False)
q = lambda cv, mv: AS[(AS.clinical == cv) & (AS.molecular == mv)].iloc[0]
H = []
for hid, cv, mv, txt in [("H1", "Location", "F13", "F13 (ciliated airway) vs central location"), ("H2a", "Current smoker", "NRF2 altered", "NRF2 alteration vs current smoking"),
                         ("H2b", "Pack-years", "NRF2 altered", "NRF2 alteration vs pack-years"), ("H3", "Basaloid", "Subtype", "Basaloid histology vs subtype"),
                         ("H4", "Location", "Subtype", "Central location vs subtype"), ("H5a", "Diagnosis year", "PROGENy Androgen", "Diagnosis year vs PROGENy Androgen"),
                         ("H5b", "Prospective collection", "F7", "Prospective collection vs F7"), ("H6", "Location", "Island score", "Central location vs island score"),
                         ("H7", "pN1\u2013N3", "Island score", "Nodal involvement vs island score")]:
    r = q(cv, mv); H.append(dict(id=hid, hypothesis=txt, n=r.n, test=r.test, effect=r.effect, p=r.p, fdr=r.fdr))
H = pd.DataFrame(H); H.to_csv(os.path.join(O, "prespecified_hypotheses.tsv"), sep="\t", index=False)
KEY = {"n_tests": int(len(AS)), "n_fdr_lt_0.05": int((AS.fdr < 0.05).sum())}
for _, r in H.iterrows(): KEY[f"{r.id}_p"] = float(r.p); KEY[f"{r.id}_fdr"] = float(r.fdr); KEY[f"{r.id}_effect"] = None if pd.isna(r.effect) else float(r.effect)
json.dump(KEY, open(os.path.join(O, "key_numbers.json"), "w"), indent=1)

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from lusc.figstyle import apply_style, W2, MM, TICK, GREY
apply_style()
keep_c = [c for c in clinvars if (AS[AS.clinical == c].fdr < 0.05).any()]
cols = ["Subtype", "NRF2 altered", "Purity", "Island score"] + [f"F{i}" for i in range(1, 14)] + [c for c in mol.columns if c.startswith("PROGENy")]
P = AS.pivot(index="clinical", columns="molecular", values="fdr").reindex(index=keep_c, columns=cols)
E = AS.pivot(index="clinical", columns="molecular", values="effect").reindex(index=keep_c, columns=cols)
S = -np.log10(P.values.astype(float)) * np.sign(np.nan_to_num(E.values.astype(float), nan=1.0))
fig, ax = plt.subplots(figsize=(W2, (30 + 6 * len(keep_c)) * MM))
im = ax.imshow(np.clip(S, -4, 4), cmap="RdBu_r", vmin=-4, vmax=4, aspect="auto")
for i in range(S.shape[0]):
    for j in range(S.shape[1]):
        if P.values[i, j] < 0.05: ax.text(j, i, "\u2022", ha="center", va="center", fontsize=7, color="black")
ax.set_xticks(range(len(cols))); ax.set_xticklabels([c.replace("PROGENy ", "") for c in cols], rotation=60, ha="right", fontsize=TICK)
ax.set_yticks(range(len(keep_c))); ax.set_yticklabels(keep_c, fontsize=TICK); ax.tick_params(length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.025, pad=0.015, ticks=[-4, -2, 0, 2, 4]); cb.set_label("signed \u2212log\u2081\u2080 FDR", fontsize=TICK); cb.ax.tick_params(labelsize=TICK)
ax.set_title(f"Clinical associations with FDR < 0.05 (\u2022): {KEY['n_fdr_lt_0.05']} of {KEY['n_tests']} tests; sign = direction (subtype unsigned)", loc="left")
for ext in ("pdf", "png"): fig.savefig(os.path.join(FD, f"figB_clinical_eda.{ext}"), dpi=600, bbox_inches="tight")
print(KEY["n_tests"], KEY["n_fdr_lt_0.05"]); print(H.round(4).to_string(index=False))
