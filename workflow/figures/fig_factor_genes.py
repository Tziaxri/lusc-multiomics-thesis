"""MOFA2 factor annotation (thesis v11, Chapter 4): a, genes most positively and negatively correlated with eight interpretable
factors (Pearson r of gene expression with factor score, 17,452 genes); b, scores of factors 1, 4 and 5 by expression subtype
with eta squared, and factor 1 against factor 5 (the two subtype factors). Seed-stable factors in bold.
Usage: python fig_factor_genes.py <ws> <v11_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC

W, V, OD = sys.argv[1:4]
apply_style(sizes=(8, 7, 6))
R = pd.read_csv(os.path.join(V, "factor_gene_correlations.tsv"), sep="\t", index_col=0)
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
A = pd.read_csv(os.path.join(W, "mofa_factor_atlas.tsv"), sep="\t"); stable = set(A.factor[A.stable_seeds == 9].astype(int))
FACT = [(1, "Classical squamous"), (2, "Methylation / immune"), (4, "Purity (immune, stroma)"), (5, "Squamous differentiation"),
        (6, "Ribosome, OXPHOS, redox"), (8, "Extracellular matrix"), (9, "Interferon-γ (neg.)"), (13, "Ciliated epithelium")]
n = 6
fig = plt.figure(figsize=(7.2, 8.4)); gs = fig.add_gridspec(3, 4, height_ratios=[1, 1, 0.8], hspace=0.55, wspace=0.95)
for i, (f, name) in enumerate(FACT):
    ax = fig.add_subplot(gs[i // 4, i % 4]); r = R[f"Factor{f}"].dropna().sort_values()
    t = pd.concat([r.head(n), r.tail(n)])
    ax.barh(range(len(t)), t.values, color=[OI["blue"] if v < 0 else OI["vermillion"] for v in t.values], height=0.72)
    ax.set_yticks(range(len(t))); ax.set_yticklabels(t.index, fontsize=5.4, fontstyle="italic"); ax.axvline(0, color=GREY, lw=0.6)
    ax.axhline(n - 0.5, color=LIGHT, lw=0.6, ls="--"); ax.set_xlim(-1, 1); ax.set_xticks([-1, 0, 1]); ax.tick_params(axis="x", labelsize=5.5)
    ax.set_title(f"Factor {f}\n{name}", fontsize=6.3, loc="left", fontweight="bold" if f in stable else None)
    if i // 4 == 1: ax.set_xlabel("Correlation (r)", fontsize=6)
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    if i == 0: ax.text(-1.05, 1.18, "a", transform=ax.transAxes, fontweight="bold", fontsize=8)
ORD = ["Classical", "Primitive", "Basal", "Secretory"]; sub = ov.subtype.str.capitalize()
gsb = gs[2, :].subgridspec(1, 4, wspace=0.42, width_ratios=[1, 1, 1, 1.15]); rng = np.random.default_rng(2)
for j, f in enumerate((1, 4, 5)):
    ax = fig.add_subplot(gsb[j]); x = ov[f"Factor{f}"]
    ok = sub.isin(ORD) & x.notna(); xs, ss = x[ok], sub[ok]
    eta = sum(len(g) * (g.mean() - xs.mean()) ** 2 for _, g in xs.groupby(ss)) / ((xs - xs.mean()) ** 2).sum()
    for i, k in enumerate(ORD):
        y = xs[ss == k]; ax.scatter(i + rng.uniform(-0.18, 0.18, len(y)), y, s=3, color=LUSC[k], alpha=0.5, lw=0)
        ax.plot([i - 0.25, i + 0.25], [y.median()] * 2, color="k", lw=1.2)
    ax.set_xticks(range(4)); ax.set_xticklabels(ORD, fontsize=5.5, rotation=35, ha="right", rotation_mode="anchor"); ax.set_ylabel(f"Factor {f} score", fontsize=6.5)
    ax.set_title(f"Factor {f}: η² = {eta:.2f}", fontsize=6.5, loc="left", fontweight="bold" if f in stable else None)
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    if j == 0: ax.text(-0.3, 1.12, "b", transform=ax.transAxes, fontweight="bold", fontsize=8)
    print(f"Factor{f} eta2 {eta:.3f} n {len(xs)}")
ax = fig.add_subplot(gsb[3]); ok = sub.isin(ORD) & ov.Factor1.notna() & ov.Factor5.notna()
for k in ORD:
    m = ok & (sub == k); ax.scatter(ov.Factor1[m], ov.Factor5[m], s=3, color=LUSC[k], alpha=0.6, lw=0, label=f"{k} ({int(m.sum())})", rasterized=True)
ax.set_xlabel("Factor 1 score", fontsize=6.5); ax.set_ylabel("Factor 5 score", fontsize=6.5); ax.margins(0.04)
ax.legend(frameon=False, fontsize=5, markerscale=2.2, handletextpad=0.1, loc="lower left", borderaxespad=0.1)
ax.set_title("Factors 1 and 5 jointly", fontsize=6.5, loc="left", fontweight="bold")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
for ext in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_factor_genes.{ext}"), dpi=600, bbox_inches="tight")
print("saved")
