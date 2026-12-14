"""MicroRNA landscape (thesis v11.3, Chapter 3).
a, row-scaled log2 expression of the 15 most significant increased and decreased precursors (moderated t, s18) in the 45 pairs;
b, bipartite network of the 50 strongest candidate regulatory pairs (most negative Spearman rho among the 647 pairs of stage s33;
microRNAs increased and targets decreased in tumours, predicted by miRDB); line width scales with |rho|, edges to ZEB1/ZEB2 in blue;
c, mir-205 and d, the five miR-200 family precursors by expression subtype in the eligible tumours (Kruskal-Wallis, BH).
Inputs: benchmark mirna, v11/de_s18/paired_limma_trend_miRNA.tsv, v11/omics/mirna_target_pairs.tsv, v113/tumour_annotation.tsv.
Usage: python fig_mirna_landscape.py <benchmark_dir> <de_s18_dir> <omics_dir> <v113_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import networkx as nx
NE = 50
from scipy import stats
from statsmodels.stats.multitest import multipletests
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC

B, DE, OM, V, OD = sys.argv[1:6]
apply_style(sizes=(8, 7, 6))
X = pd.read_csv(os.path.join(B, "mirna"), sep=r"\s+", index_col=0); X.index = X.index.str.replace('"', ""); X.columns = X.columns.str.replace('"', "")
st = X.columns.str.split(".").str[3].str[:2]; pt = X.columns.str.replace(".", "-").str[:12]
D = pd.read_csv(os.path.join(DE, "paired_limma_trend_miRNA.tsv"), sep="\t", index_col=0)
Pr = pd.read_csv(os.path.join(OM, "mirna_target_pairs.tsv"), sep="\t"); A = pd.read_csv(os.path.join(V, "tumour_annotation.tsv"), sep="\t", index_col=0)
pairs = sorted(set(pt[st == "01"]) & set(pt[st == "11"]))
cn = [X.columns[(pt == p) & (st == "11")][0] for p in pairs]; ct = [X.columns[(pt == p) & (st == "01")][0] for p in pairs]
sig = D[(D["adj.P.Val"] < 0.05) & (D.logFC.abs() >= 1)]; up = sig[sig.logFC > 0].nlargest(15, "t"); dn = sig[sig.logFC < 0].nsmallest(15, "t")
rows = list(up.index) + list(dn.index); Y = np.log2(X.loc[rows, cn + ct].astype(float) + 1); Z = Y.sub(Y.mean(1), axis=0).div(Y.std(1), axis=0).clip(-2.5, 2.5)
fig = plt.figure(figsize=(7.2, 7.4)); G = fig.add_gridspec(2, 2, height_ratios=[1, 0.62], width_ratios=[1, 1.15], hspace=0.42, wspace=0.28); Pn = []
ax = fig.add_subplot(G[0, 0]); Pn.append(ax)
im = ax.imshow(Z.values, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
ax.set_yticks(range(len(rows))); ax.set_yticklabels([r.replace("hsa-", "") for r in rows], fontsize=5.2); ax.axhline(14.5, color="k", lw=0.8); ax.axvline(len(cn) - 0.5, color="k", lw=0.8)
ax.set_xticks([len(cn) / 2, len(cn) + len(ct) / 2]); ax.set_xticklabels(["45 normal", "45 matched tumours"])
cax = ax.inset_axes([0.62, -0.1, 0.36, 0.025]); cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_label("Row z-score", fontsize=5.5); cax.tick_params(labelsize=5)
ax.set_title("Most changed precursors (15 up, 15 down)", loc="left", fontsize=6.8)
# b bipartite network: microRNAs (left, by degree) and target genes (right, ordered by the mean rank of their microRNAs)
E = Pr.nsmallest(NE, "rho"); FAM = {"hsa-mir-200a", "hsa-mir-200b", "hsa-mir-200c", "hsa-mir-141", "hsa-mir-429"}
Gx = nx.Graph(); [Gx.add_edge(r.mirna, r.gene, w=-r.rho) for _, r in E.iterrows()]
mir = sorted([n for n in Gx if n.startswith("hsa-")], key=lambda n: (-Gx.degree(n), n))
ym = {n: 1 - (i + 0.5) / len(mir) for i, n in enumerate(mir)}
gen = sorted([n for n in Gx if not n.startswith("hsa-")], key=lambda g: (-np.mean([ym[m] for m in Gx[g]]), g))
yg = {n: 1 - (i + 0.5) / len(gen) for i, n in enumerate(gen)}
ax = fig.add_subplot(G[0, 1]); Pn.append(ax)
for u, v, dct in sorted(Gx.edges(data=True), key=lambda e: ("ZEB1" in e[:2]) or ("ZEB2" in e[:2])):
    m, g = (u, v) if u.startswith("hsa-") else (v, u); zeb = g in ("ZEB1", "ZEB2")
    ax.plot([0, 1], [ym[m], yg[g]], color=OI["blue"] if zeb else LIGHT, lw=0.3 + 2.4 * (dct["w"] - 0.45), zorder=2 if zeb else 1, solid_capstyle="round")
ax.scatter([0] * len(mir), [ym[n] for n in mir], s=[14 + 5 * Gx.degree(n) for n in mir], color=OI["vermillion"], zorder=3,
           edgecolors=["k" if n in FAM else "none" for n in mir], linewidths=0.9)
ax.scatter([1] * len(gen), [yg[n] for n in gen], s=6, color=GREY, zorder=3, lw=0)
for n in mir: ax.text(-0.05, ym[n], f"{n.replace('hsa-', '')} ({Gx.degree(n)})", ha="right", va="center", fontsize=5.6, fontweight="bold" if n in FAM else None)
for n in gen: ax.text(1.04, yg[n], n, ha="left", va="center", fontsize=4.4, fontstyle="italic", color=OI["blue"] if n.startswith("ZEB") else "k")
ax.set_xlim(-0.55, 1.3); ax.set_ylim(0, 1); ax.set_xticks([]); ax.set_yticks([]); [s_.set_visible(False) for s_ in ax.spines.values()]
ax.text(0, 1.005, "microRNA (pairs)", ha="right", va="bottom", fontsize=5.6, color=GREY); ax.text(1.04, 1.005, "Predicted target", ha="left", va="bottom", fontsize=5.6, color=GREY)
ax.set_title(f"{NE} strongest candidate pairs ({len(mir)} microRNAs, {len(gen)} genes)", loc="left", fontsize=6.8, pad=9)
# c, d by subtype
tum = (st == "01") & pd.Index(pt).isin(A.index); T = np.log2(X.loc[:, tum].astype(float) + 1); T.columns = pt[tum]; sub = A.subtype.reindex(T.columns)
ORD = ["Classical", "Basal", "Secretory", "Primitive"]
ax = fig.add_subplot(G[1, 0]); Pn.append(ax); rng = np.random.default_rng(5); v205 = T.loc["hsa-mir-205"]
for i, k in enumerate(ORD):
    v = v205[sub == k]; ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=3, color=LUSC[k], alpha=0.6, lw=0); ax.plot([i - 0.28, i + 0.28], [v.median()] * 2, color="k", lw=1.2)
p205 = stats.kruskal(*[v205[sub == k] for k in ORD]).pvalue
ax.set_xticks(range(4)); ax.set_xticklabels([f"{k}\n({int((sub == k).sum())})" for k in ORD], fontsize=5.8); ax.set_ylabel("mir-205, log₂(RPM + 1)")
ax.set_title(f"mir-205 by subtype (Kruskal–Wallis p = {p205:.0e})", loc="left", fontsize=6.8)
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax = fig.add_subplot(G[1, 1]); Pn.append(ax); fam = ["hsa-mir-200a", "hsa-mir-200b", "hsa-mir-200c", "hsa-mir-141", "hsa-mir-429", "hsa-mir-205"]
Zt = T.loc[fam].sub(T.loc[fam].mean(1), axis=0).div(T.loc[fam].std(1), axis=0)
Mm = pd.DataFrame({k: Zt.loc[:, (sub == k).values].median(1) for k in ORD}); q = multipletests([stats.kruskal(*[T.loc[m][sub == k] for k in ORD]).pvalue for m in fam], method="fdr_bh")[1]
im2 = ax.imshow(Mm.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
for i in range(Mm.shape[0]):
    for j in range(4): ax.text(j, i, f"{Mm.values[i, j]:+.2f}", ha="center", va="center", fontsize=5.5)
ax.set_yticks(range(len(fam))); ax.set_yticklabels([m.replace('hsa-', '') for m in fam], fontsize=5.8)
ax.set_xticks(range(4)); ax.set_xticklabels(ORD, fontsize=5.8); ax.axhline(4.5, color="w", lw=1.5)
cb2 = fig.colorbar(im2, ax=ax, fraction=0.05, pad=0.03); cb2.set_label("Median z-score", fontsize=6)
ax.set_title(f"Epithelial microRNAs by subtype ({int(tum.sum())} tumours; all q {'< 0.001' if max(q) < 0.001 else f'≤ {max(q):.2g}'})", loc="left", fontsize=6.8)
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for a_, l in zip(Pn, "abcd"):
    tb = a_._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted()); fig.text(tb.x0 - 0.012, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for e in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_mirna_landscape.{e}"), dpi=600, bbox_inches="tight")
Mm.assign(q=q).to_csv(os.path.join(V, "mirna_subtype_medians.tsv"), sep="\t")
print("top up", [r.replace("hsa-", "") for r in up.index]); print("top down", [r.replace("hsa-", "") for r in dn.index])
print("network", {n: Gx.degree(n) for n in mir}, "| ZEB edges", [(u, v) for u, v in Gx.edges() if "ZEB1" in (u, v) or "ZEB2" in (u, v)]); print("mir-205 medians", {k: round(float(v205[sub == k].median()), 2) for k in ORD}, "p", p205)
print(Mm.round(2).assign(q=q).to_string()); print("tumours", int(tum.sum()))
# purity check for the text: Spearman with ESTIMATE, and F-test for subtype after adjusting for purity (OLS)
import statsmodels.formula.api as smf
from statsmodels.stats.anova import anova_lm
dd = A.loc[T.columns, ["subtype", "ESTIMATE"]].copy(); dd["grp"] = pd.Categorical(dd.subtype, categories=["Secretory", "Classical", "Basal", "Primitive"])
chk = []
for m in fam:
    dd["y"] = T.loc[m].values; r, p = stats.spearmanr(dd.y, dd.ESTIMATE)
    chk.append((m, r, p, anova_lm(smf.ols("y ~ ESTIMATE", data=dd).fit(), smf.ols("y ~ grp + ESTIMATE", data=dd).fit()).iloc[1]["Pr(>F)"]))
pd.DataFrame(chk, columns=["mirna", "rho_purity", "p_purity", "p_subtype_given_purity"]).to_csv(os.path.join(V, "mirna_purity_check.tsv"), sep="\t", index=False)
print(pd.DataFrame(chk, columns=["mirna", "rho_purity", "p_purity", "p_subtype_given_purity"]).to_string(index=False))
