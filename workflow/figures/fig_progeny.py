"""PROGENy pathway activity (thesis v11.3, Chapter 3), following the PROGENy and decoupler vignettes.
a, tumour minus normal activity for the 51 RNA pairs. Activities are the multivariate-linear-model t-statistics (decoupler mlm)
on the top-500 PROGENy footprints (config/progeny_human_top500.csv), with genes standardised across the 102 paired samples;
Wilcoxon signed-rank test, BH across the 14 pathways. b, median activity by expression subtype in the 494 tumours, using the
stored thesis activities (same model, genes standardised across tumours); Kruskal-Wallis, BH.
Inputs: benchmark exp, config/progeny_human_top500.csv, ov verification table, v113/tumour_annotation.tsv.
Usage: python fig_progeny.py <ws> <benchmark_dir> <repo_config_dir> <v113_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from statsmodels.stats.multitest import multipletests
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC

W, B, CF, V, OD = sys.argv[1:6]
apply_style(sizes=(8, 7, 6))
net = pd.read_csv(os.path.join(CF, "progeny_human_top500.csv"))
Wt = net.pivot_table(index="target", columns="source", values="mor", fill_value=0)
X = pd.read_csv(os.path.join(B, "exp"), sep=r"\s+", index_col=0)
st = X.columns.str.split(".").str[3].str[:2]; pt = X.columns.str.replace(".", "-").str[:12]
pairs = sorted(set(pt[st == "01"]) & set(pt[st == "11"]))
cn = [X.columns[(pt == p) & (st == "11")][0] for p in pairs]; ct = [X.columns[(pt == p) & (st == "01")][0] for p in pairs]
Y = np.log2(X[cn + ct].astype(float) + 1); Y.index = Y.index.str.split("|").str[0]; Y = Y[~Y.index.duplicated()]
Y = Y[(Y.std(1) > 0)]; Z = Y.sub(Y.mean(1), axis=0).div(Y.std(1), axis=0)
g = Wt.index.intersection(Z.index); Wg = Wt.loc[g]; Zg = Z.loc[g]
Dm = np.column_stack([np.ones(len(g)), Wg.values]); XtX = np.linalg.inv(Dm.T @ Dm); Bc = XtX @ Dm.T @ Zg.values
res = Zg.values - Dm @ Bc; s2 = (res ** 2).sum(0) / (len(g) - Dm.shape[1]); Tm = (Bc / np.sqrt(np.outer(np.diag(XtX), s2)))[1:]
act = pd.DataFrame(Tm.T, index=cn + ct, columns=Wg.columns)
dif = act.loc[ct].values - act.loc[cn].values
rows = []
for j, pw in enumerate(Wg.columns):
    rows.append(dict(pathway=pw, median_diff=float(np.median(dif[:, j])), frac_up=float(np.mean(dif[:, j] > 0)), p=stats.wilcoxon(dif[:, j]).pvalue))
P = pd.DataFrame(rows); P["q"] = multipletests(P.p, method="fdr_bh")[1]; P = P.sort_values("median_diff")
P.to_csv(os.path.join(V, "progeny_tumour_normal.tsv"), sep="\t", index=False)
# b subtype medians from stored thesis activities
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
A = pd.read_csv(os.path.join(V, "tumour_annotation.tsv"), sep="\t", index_col=0)
ORD = ["Classical", "Basal", "Secretory", "Primitive"]; sub = A.subtype.reindex(ov.index)
norm = lambda s: s.replace("-", "").replace("_", "").lower()
col = {pw: [c for c in ov if c.startswith("PROGENy_") and norm(c[8:]) == norm(pw)][0] for pw in Wg.columns}
M = pd.DataFrame({pw: [ov[col[pw]][sub == k].median() for k in ORD] for pw in Wg.columns}, index=ORD).T
kq = multipletests([stats.kruskal(*[ov[col[pw]][sub == k] for k in ORD]).pvalue for pw in M.index], method="fdr_bh")[1]
M["q"] = kq; M.to_csv(os.path.join(V, "progeny_subtype_medians.tsv"), sep="\t")
NAMES = {"NFkB": "NF-κB", "TGFb": "TGF-β", "TNFa": "TNF-α", "Trail": "TRAIL", "JAK-STAT": "JAK–STAT"}
fig = plt.figure(figsize=(7.2, 3.6)); gs = fig.add_gridspec(1, 2, width_ratios=[1, 0.95], wspace=0.55)
ax = fig.add_subplot(gs[0]); y = np.arange(len(P))
for i, (_, r) in enumerate(P.iterrows()):
    d = dif[:, list(Wg.columns).index(r.pathway)]; c = OI["vermillion"] if r.median_diff > 0 else OI["blue"]
    ax.scatter(d, np.full(len(d), i) + np.random.default_rng(i).uniform(-0.18, 0.18, len(d)), s=2.5, color=LIGHT, lw=0, zorder=1)
    ax.plot([r.median_diff] * 2, [i - 0.3, i + 0.3], color=c, lw=2, zorder=3)
    ax.text(ax.get_xlim()[1] if False else 1.02, i, ("q < 0.001" if r.q < 0.001 else f"q = {r.q:.2f}"), transform=ax.get_yaxis_transform(),
            va="center", fontsize=5.5, fontweight="bold" if r.q < 0.05 else None)
ax.axvline(0, color=GREY, lw=0.6); ax.set_yticks(y); ax.set_yticklabels([NAMES.get(p, p) for p in P.pathway])
ax.set_xlabel("Tumour − normal activity (MLM t)"); ax.set_title("Pathway activity in 51 tumour–normal pairs", loc="left")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax2 = fig.add_subplot(gs[1]); Mv = M[ORD].loc[P.pathway[::-1]]   # same top-to-bottom order as panel a
lim = np.nanmax(np.abs(Mv.values)); im = ax2.imshow(Mv.values, cmap="RdBu_r", vmin=-lim, vmax=lim, aspect="auto")
for i in range(Mv.shape[0]):
    for j in range(4):
        v = Mv.values[i, j]; ax2.text(j, i, f"{v:.1f}", ha="center", va="center", fontsize=5.3, color="w" if abs(v) > 0.6 * lim else "k")
ax2.set_xticks(range(4)); ax2.set_xticklabels(ORD, rotation=30, ha="right", rotation_mode="anchor"); ax2.set_yticks(range(len(P)))
ax2.set_yticklabels([NAMES.get(p, p) for p in Mv.index], fontsize=6)
cb = fig.colorbar(im, ax=ax2, fraction=0.05, pad=0.03); cb.set_label("Median activity (MLM t)")
ax2.set_title(f"Median activity by subtype ({int(sub.notna().sum())} tumours; all {int((M.q < 0.05).sum())} pathways q < 0.05)", loc="left")
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for a_, l in zip((ax, ax2), "ab"):
    tb = a_._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted()); fig.text(tb.x0 - 0.012, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for e in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_progeny.{e}"), dpi=600, bbox_inches="tight")
print("genes in model", len(g)); print(P.round(4).to_string(index=False)); print(M.round(2).to_string())
