"""Paired RNA contrast in detail (thesis v11.3, Chapter 3), after the limma/limma-trend user guide (plotSA, plotMA) and the
ComplexHeatmap convention for expression heatmaps with annotation tracks.
a, residual SD against average expression with the limma-trend prior (sqrt(sigma) vs Amean, as in limma::plotSA);
b, MA plot of the tumour-normal contrast; c, row-scaled expression of the 20 most significant increased and decreased genes
(15 each; |log2FC| >= 1, FDR < 0.05, ranked by moderated t) in the 51 pairs; d, paired expression of six lineage markers.
Inputs: v113/rna_limma_diagnostics.tsv (stage s36), benchmark exp, v113/tumour_annotation.tsv.
Usage: python fig_rna_de_detail.py <v113_dir> <benchmark_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy.cluster.hierarchy import linkage, leaves_list
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC, TISSUE

V, B, OD = sys.argv[1:4]
NPAIR = int(pd.read_csv(os.path.join(V, "inputs_manifest.tsv"), sep="\t").set_index("quantity").value["RNA pairs"])   # v7
apply_style(sizes=(8, 7, 6))
D = pd.read_csv(os.path.join(V, "rna_limma_diagnostics.tsv"), sep="\t"); D["sym"] = D.gene.str.split("|").str[0]
H = pd.read_csv(os.path.join(V, "rna_limma_hyperparameters.tsv"), sep="\t").iloc[0]
A = pd.read_csv(os.path.join(V, "tumour_annotation.tsv"), sep="\t", index_col=0)
X = pd.read_csv(os.path.join(B, "exp"), sep=r"\s+", index_col=0)
st = X.columns.str.split(".").str[3].str[:2]; pt = X.columns.str.replace(".", "-").str[:12]
pairs = sorted(set(pt[st == "01"]) & set(pt[st == "11"]))
up = (D.adj_P < 0.05) & (D.logFC >= 1); dn = (D.adj_P < 0.05) & (D.logFC <= -1)
fig = plt.figure(figsize=(7.2, 8.6)); gs = fig.add_gridspec(3, 2, height_ratios=[1, 1.25, 0.85], hspace=0.55, wspace=0.32)
P = []
# a plotSA
ax = fig.add_subplot(gs[0, 0]); P.append(ax); o = np.argsort(D.Amean.values)
ax.scatter(D.Amean, np.sqrt(D.sigma), s=1.5, color=LIGHT, lw=0, rasterized=True)
ax.plot(D.Amean.values[o], np.sqrt(np.sqrt(D.s2_prior.values[o])), color=OI["blue"], lw=1.4, label="limma-trend prior")
ax.set_xlabel("Average log₂(RSEM + 1)"); ax.set_ylabel("√ residual SD"); ax.legend(frameon=False, loc="upper right", fontsize=6)
ax.set_title(f"Mean–variance trend ({int(H.genes):,} genes)", loc="left")
# b MA
ax = fig.add_subplot(gs[0, 1]); P.append(ax); ns = ~(up | dn)
ax.scatter(D.Amean[ns], D.logFC[ns], s=1.5, color=LIGHT, lw=0, rasterized=True)
ax.scatter(D.Amean[up], D.logFC[up], s=1.5, color=OI["vermillion"], lw=0, rasterized=True)
ax.scatter(D.Amean[dn], D.logFC[dn], s=1.5, color=OI["blue"], lw=0, rasterized=True)
ax.axhline(0, color=GREY, lw=0.6); [ax.axhline(s, color=GREY, lw=0.5, ls="--") for s in (-1, 1)]
ax.text(0.98, 0.97, f"{int(up.sum()):,} up", transform=ax.transAxes, ha="right", va="top", fontsize=6, color=OI["vermillion"])
ax.text(0.98, 0.03, f"{int(dn.sum()):,} down", transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=OI["blue"])
ax.set_xlabel("Average log₂(RSEM + 1)"); ax.set_ylabel("log₂ fold change (tumour vs normal)"); ax.set_title(f"MA plot, {NPAIR} pairs", loc="left")
for a_ in P:
    for s_ in ("top", "right"): a_.spines[s_].set_visible(False)
# c heatmap
NTOP = 15
top_up = D[up].nlargest(NTOP, "t"); top_dn = D[dn].nsmallest(NTOP, "t")
genes = list(top_up.gene) + list(top_dn.gene)
cols_n = [X.columns[(pt == p) & (st == "11")][0] for p in pairs]; cols_t = [X.columns[(pt == p) & (st == "01")][0] for p in pairs]
Y = np.log2(X.loc[genes, cols_n + cols_t].astype(float) + 1); Z = Y.sub(Y.mean(1), axis=0).div(Y.std(1), axis=0).clip(-2.5, 2.5)
order = []
for blk in (list(top_up.gene), list(top_dn.gene)):
    sub = Z.loc[blk]; order += list(sub.index[leaves_list(linkage(sub.values, "average", metric="correlation"))])
Z = Z.loc[order]
g2 = gs[1, :].subgridspec(2, 2, height_ratios=[0.05, 1], width_ratios=[1, 0.018], hspace=0.05, wspace=0.02)
asub = fig.add_subplot(g2[0, 0]); ah = fig.add_subplot(g2[1, 0]); cax = fig.add_subplot(g2[1, 1]); P.append(asub)
sub = [None] * len(cols_n) + [A.subtype.get(p) for p in pairs]
asub.imshow([[mpl.colors.to_rgb(LUSC[s]) if isinstance(s, str) and s in LUSC else (1, 1, 1) for s in sub]], aspect="auto")
asub.set_yticks([0]); asub.set_yticklabels(["Subtype"]); asub.set_xticks([])
im = ah.imshow(Z.values, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
ah.set_yticks(range(len(Z))); ah.set_yticklabels([g.split("|")[0] for g in Z.index], fontsize=5.4, fontstyle="italic")
ah.axhline(NTOP - 0.5, color="k", lw=0.8); ah.axvline(len(cols_n) - 0.5, color="k", lw=0.8)
ah.set_xticks([len(cols_n) / 2, len(cols_n) + len(cols_t) / 2]); ah.set_xticklabels(["51 normal lung samples", "51 matched tumours"])
cb = fig.colorbar(im, cax=cax); cb.set_label("Row z-score", fontsize=6)
asub.set_title("15 most significant increased (top) and decreased genes; normals and tumours in the same patient order", loc="left")
handles = [mpl.patches.Patch(color=LUSC[k], label=f"{k} tumour") for k in ["Classical", "Basal", "Primitive", "Secretory"]]
ah.legend(handles=handles, ncol=4, frameon=False, fontsize=5.5, loc="upper center", bbox_to_anchor=(0.5, -0.07), handlelength=1, columnspacing=0.9)
# d paired markers
MK = ["KRT5", "TP63", "SOX2", "SFTPC", "AGER", "CLDN18"]; frac_up = {}
g3 = gs[2, :].subgridspec(1, 6, wspace=0.55)
for j, g in enumerate(MK):
    ax = fig.add_subplot(g3[j]);  P.append(ax) if j == 0 else None
    gid = D.gene[D.sym == g].iloc[0]; yn = np.log2(X.loc[gid, cols_n].astype(float).values + 1); yt = np.log2(X.loc[gid, cols_t].astype(float).values + 1)
    for a_, b_ in zip(yn, yt): ax.plot([0, 1], [a_, b_], color=OI["vermillion"] if b_ > a_ else OI["blue"], lw=0.35, alpha=0.5)
    ax.scatter(np.zeros(len(yn)), yn, s=3, color=GREY, lw=0, zorder=3); ax.scatter(np.ones(len(yt)), yt, s=3, color=GREY, lw=0, zorder=3)
    frac_up[g] = float(np.mean(yt > yn))
    r = D[D.sym == g].iloc[0]
    ax.set_xticks([0, 1]); ax.set_xticklabels(["N", "T"]); ax.set_xlim(-0.35, 1.35); ax.margins(y=0.06)
    ax.set_title(f"{g}\nlog₂FC {r.logFC:+.1f}", loc="left", fontsize=6.5, fontstyle="italic")
    if j == 0: ax.set_ylabel("log₂(RSEM + 1)")
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for ax, l in zip(P, "abcd"):
    tb = ax._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted())
    fig.text(tb.x0 - 0.012, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for e in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_rna_de_detail.{e}"), dpi=600, bbox_inches="tight")
T = pd.concat([top_up.assign(direction="up"), top_dn.assign(direction="down")])[["sym", "direction", "Amean", "logFC", "t", "adj_P"]]
T.to_csv(os.path.join(V, "rna_top_de.tsv"), sep="\t", index=False)
print("fraction of pairs with tumour > normal", {k: round(v, 3) for k, v in frac_up.items()})
print("top up", list(top_up.sym)); print("top down", list(top_dn.sym))
print({g: round(float(D[D.sym == g].logFC.iloc[0]), 2) for g in MK}, "| df.prior", round(H.df_prior, 2), "| s2.prior range", round(H.s2_prior_min, 3), round(H.s2_prior_max, 3))
