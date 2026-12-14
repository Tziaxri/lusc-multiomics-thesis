# LEGACY (code v7): Superseded thesis-v11 figure script (Figures 3.2-3.4 of an earlier layout); reads a de_rerun/ directory that no stage writes. The v11.3+ Chapter 3 figures come from fig_rna_de_detail.py, fig_tumour_normal_volcano.py, fig_subtypes.py, fig_methylome_landscape.py and fig_mirna_landscape.py. Not run by run_v12.sh.
"""Chapter 3 figures: clinical survival (3.2), RNA structure (3.3) and paired tumour-normal contrasts (3.4).
Inputs: ov/data/verification/tcga.tsv (clinical + subtype), tcga_nrf2_scores_cnv.tsv (patient order),
benchmark RNA matrix, de_rerun/paired_limma_trend_{RNA,miRNA}.tsv (stage s18), the paired methylation table
(DMP_tumour_vs_normal_paired_limma.csv), and the subtype-CV and PVCA values of Tables 3.2 and 3.4.
Usage: python fig_ch3_single_omics.py <workspace> <benchmark_dir> <dmp_table> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter, CoxPHFitter
from lifelines.statistics import multivariate_logrank_test
from lusc.figstyle import apply_style

W, B, DMP, O = sys.argv[1:5]
apply_style(sizes=(8, 7, 6)); mpl.rcParams["errorbar.capsize"] = 0
def letters(fig, axes, labs):
    fig.canvas.draw(); r = fig.canvas.get_renderer()
    for a, l in zip(axes, labs):
        tb = a._left_title.get_window_extent(r).transformed(fig.transFigure.inverted())
        fig.text(tb.x0 - 0.012, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
def save(fig, name):
    for e in ("pdf", "png"): fig.savefig(os.path.join(O, f"{name}.{e}"), dpi=600, bbox_inches="tight")

ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t")
ov.index = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").patient

# ---- Figure 3.2: clinical survival
d = ov[(ov.os_valid == 1)].copy() if "os_valid" in ov else ov.copy()
d = d.dropna(subset=["os_months", "os_event"]); d = d[d.os_months > 0]
d["stg"] = d.stage.astype(str).str.replace("Stage ", "").str.strip()
d["sg"] = np.where(d.stg.isin(["III", "IV", "III-IV", "III–IV"]), "III–IV", d.stg)
fig, ax = plt.subplots(1, 2, figsize=(7.2, 2.9), gridspec_kw=dict(wspace=0.75, width_ratios=[1, 1]))
cols = {"I": "#4c72b0", "II": "#55a868", "III–IV": "#c44e52"}
dd = d[d.sg.isin(cols)]
for g, c in cols.items():
    s = dd[dd.sg == g]; KaplanMeierFitter().fit(s.os_months, s.os_event, label=f"Stage {g} (n={len(s)})").plot_survival_function(ax=ax[0], ci_show=False, color=c, lw=1.2)
lr = multivariate_logrank_test(dd.os_months, dd.sg, dd.os_event)
ax[0].set_xlim(0, 120); ax[0].set_ylim(0, 1.02); ax[0].set_xlabel("Months from diagnosis"); ax[0].set_ylabel("Overall survival")
ax[0].legend(frameon=False, fontsize=6, loc="lower left"); ax[0].set_title(f"Overall survival by stage\n(log-rank p = {lr.p_value:.3f})", loc="left")
cc = d.dropna(subset=["age", "sex", "pack_years"]).copy(); cc = cc[cc.sg.isin(cols)]
X = pd.DataFrame({"T": cc.os_months, "E": cc.os_event, "age10": cc.age / 10, "male": (cc.sex.astype(str).str.lower().str.startswith("m")).astype(float),
                  "stII": (cc.sg == "II").astype(float), "stIII": (cc.sg == "III–IV").astype(float), "py20": cc.pack_years / 20})
cph = CoxPHFitter().fit(X, "T", "E"); sm = cph.summary
lab = {"age10": "Age (per 10 years)", "male": "Male sex", "stII": "Stage II vs I", "stIII": "Stage III–IV vs I", "py20": "Pack-years (per 20)"}
for i, k in enumerate(lab):
    r = sm.loc[k]; ax[1].errorbar(r["exp(coef)"], -i, xerr=[[r["exp(coef)"] - r["exp(coef) lower 95%"]], [r["exp(coef) upper 95%"] - r["exp(coef)"]]], fmt="o", ms=3.5, color="#333", lw=1)
    ax[1].text(2.75, -i, f"{r['exp(coef)']:.2f} ({r['exp(coef) lower 95%']:.2f}–{r['exp(coef) upper 95%']:.2f})", va="center", fontsize=6)
ax[1].set_xscale("log"); ax[1].xaxis.set_minor_formatter(mpl.ticker.NullFormatter()); ax[1].set_xticks([0.5, 1, 2], ["0.5", "1", "2"]); ax[1].set_xlim(0.5, 5.2)
ax[1].axvline(1, color="#888", lw=0.6, ls="--"); ax[1].set_yticks([-i for i in range(len(lab))], list(lab.values()))
ax[1].set_xlabel("Hazard ratio (95% CI)"); ax[1].set_title(f"Multivariable Cox model\n(n = {len(X)}, {int(X.E.sum())} deaths)", loc="left")
letters(fig, ax, "ab"); save(fig, "fig_clinical_survival")
print("Cox n", len(X), "events", int(X.E.sum()), "| age", round(sm.loc['age10','exp(coef)'], 2), "| III-IV", round(sm.loc['stIII','exp(coef)'], 2), "| logrank p", round(lr.p_value, 4))

# ---- Figure 3.3: RNA structure, subtype recovery, PVCA
R = pd.read_csv(os.path.join(B, "exp"), sep=r"\s+", index_col=0)
st = R.columns.str.split(".").str[3].str[:2]; Rt = R.loc[:, st == "01"]; Rt.columns = Rt.columns.str.replace(".", "-").str[:12]
Rt = Rt.loc[:, Rt.columns.isin(ov.index)]; Rt = Rt[((Rt >= 1).mean(1) >= 0.2) & ~Rt.index.str.startswith("?|")]; Rt = np.log2(Rt + 1)
v = Rt.var(1).sort_values(ascending=False).index[:5000]; Z = Rt.loc[v].T; Z = (Z - Z.mean()) / Z.std()
U, S, Vt = np.linalg.svd(Z.values, full_matrices=False); pc = U[:, :2] * S[:2]; ve = S ** 2 / (S ** 2).sum()
sub = ov.subtype.reindex(Z.index)
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(wspace=0.75, width_ratios=[1.1, 1, 1]))
scol = {"classical": "#c44e52", "basal": "#4c72b0", "secretory": "#55a868", "primitive": "#e1a33b"}
for k, c in scol.items():
    m = (sub.astype(str).str.lower() == k).values
    ax[0].scatter(pc[m, 0], pc[m, 1], s=4, color=c, lw=0, alpha=0.75, label=f"{k} ({m.sum()})", rasterized=True)
ax[0].set_xlabel(f"PC1 ({ve[0]*100:.1f}%)"); ax[0].set_ylabel(f"PC2 ({ve[1]*100:.1f}%)"); ax[0].set_title("RNA principal components", loc="left")
ax[0].legend(frameon=False, fontsize=5.5, markerscale=2, loc="upper left", bbox_to_anchor=(0, -0.22), ncol=2, handletextpad=0.1)
G = [100, 200, 500, 1000]; acc = [83.0, 84.7, 89.8, 90.3]; kap = [0.762, 0.785, 0.858, 0.866]
ax[1].plot(G, kap, "-o", ms=3, color="#4c72b0", label="Cohen's κ"); ax[1].plot(G, np.array(acc) / 100, "-s", ms=3, color="#c44e52", label="Accuracy")
ax[1].axvline(200, ls="--", lw=0.6, color="#888"); ax[1].set_xscale("log"); ax[1].set_xticks(G, [str(g) for g in G]); ax[1].xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
ax[1].set_xlabel("Centroid genes (G)"); ax[1].set_ylabel("Agreement with TCGA labels"); ax[1].set_title("Centroid validation\n(10-fold CV; G = 200 set)", loc="left")
ax[1].legend(frameon=False, fontsize=6, loc="lower right")
fac = ["Subtype", "Source site", "Year", "Stage", "Sex", "450k plate"]
pv = {"mRNA": [23.3, 4.3, 1.5, 1.3, 1.2, np.nan], "Methylation": [19.5, 1.3, 0.4, 0.9, 0.4, 1.5], "miRNA": [13.0, 7.4, 4.6, 0.7, 0.1, np.nan]}
vc = {"mRNA": "#4c72b0", "Methylation": "#55a868", "miRNA": "#c44e52"}
for j, (k, vals) in enumerate(pv.items()):
    ax[2].barh(np.arange(len(fac)) + (j - 1) * 0.26, vals, height=0.26, color=vc[k], label=k)
ax[2].set_yticks(range(len(fac)), fac); ax[2].invert_yaxis(); ax[2].set_xlabel("Variance explained (%)"); ax[2].set_title("Variance components (PVCA;\nresidual 68–76%)", loc="left")
ax[2].legend(frameon=False, fontsize=6, loc="lower right")
letters(fig, ax, "abc"); save(fig, "fig_rna_structure")
print("PC1/PC2 %", round(ve[0]*100, 1), round(ve[1]*100, 1), "| n", len(Z))

# ---- Figure 3.4: paired tumour-normal volcanoes
rna = pd.read_csv(os.path.join(W, "de_rerun/paired_limma_trend_RNA.tsv"), sep="\t", index_col=0); rna.index = rna.index.str.split("|").str[0]
mir = pd.read_csv(os.path.join(W, "de_rerun/paired_limma_trend_miRNA.tsv"), sep="\t", index_col=0)
dm = pd.read_csv(DMP, index_col=0)
fig, ax = plt.subplots(1, 3, figsize=(7.2, 2.6), gridspec_kw=dict(wspace=0.45))
spec = [(rna, "logFC", "adj.P.Val", 1, "RNA (51 pairs)", "$\\log_2$ fold change", ["KRT5", "KRT6A", "TP63", "SOX2", "SFTPC", "AGER"]),
        (dm, "delta_beta", "adj.P.Val", 0.2, "Methylation (40 pairs)", "Δβ (tumour − normal)", []),
        (mir, "logFC", "adj.P.Val", 1, "microRNA (45 pairs)", "$\\log_2$ fold change", ["hsa-mir-210", "hsa-mir-205", "hsa-mir-101-2", "hsa-mir-140"])]
for a, (D, x, q, thr, title, xl, lab) in zip(ax, spec):
    y = -np.log10(D[q].clip(lower=1e-300)); up = (D[q] < 0.05) & (D[x] >= thr); dn = (D[q] < 0.05) & (D[x] <= -thr); ns = ~(up | dn)
    a.scatter(D[x][ns], y[ns], s=2, color="#c8ccd2", lw=0, rasterized=True)
    a.scatter(D[x][up], y[up], s=2, color="#c44e52", lw=0, rasterized=True); a.scatter(D[x][dn], y[dn], s=2, color="#4c72b0", lw=0, rasterized=True)
    a.axhline(-np.log10(0.05), ls="--", lw=0.5, color="#888"); [a.axvline(s * thr, ls="--", lw=0.5, color="#888") for s in (-1, 1)]
    for g in lab:
        if g in D.index:
            r = D.loc[g]; r = r.iloc[0] if isinstance(r, pd.DataFrame) else r
            off = {"TP63": (4, -9), "SOX2": (4, 3), "hsa-mir-205": (-22, 5), "hsa-mir-140": (4, -8), "hsa-mir-101-2": (4, 2)}.get(g, (3, 2))
            a.annotate(g.replace("hsa-", ""), (r[x], -np.log10(max(r[q], 1e-300))), xytext=off, textcoords="offset points", fontsize=5.5)
    a.set_title(title, loc="left"); a.set_xlabel(xl)
ax[0].set_ylabel("$-\\log_{10}$ FDR")
letters(fig, ax, "abc"); save(fig, "fig_tumour_normal_volcano")
