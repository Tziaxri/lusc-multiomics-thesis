"""Methylome landscape (thesis v11.3, Chapter 3), using the minfi-style beta-density QC view and a ComplexHeatmap-style DMP
heatmap, and testing the TCGA (2012) report that the classical subtype carries the most methylation.
a, beta-value density of the 5,000 benchmark CpGs in 368 tumours and 42 normals; b, beta values of the 25 most gained and 25 most
lost DMPs (by delta beta, FDR < 0.05) in the 40 pairs, with CpG-island context; c, CpG-island hypermethylation score (s38) by
subtype, normals for reference; d, the score against ESTIMATE purity and e, against age (Spearman).
An OLS of the score on subtype + purity (+ age) gives the classical effect adjusted for purity.
Inputs: benchmark methy, DMP table, v11/cpg_annotation.tsv, v113/methylome_scores.tsv, beta_density.tsv, tumour_annotation.tsv.
Usage: python fig_methylome_landscape.py <benchmark_dir> <dmp_csv> <cpg_annotation.tsv> <v113_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import statsmodels.formula.api as smf
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC, TISSUE

B, DMP, ANN, V, OD = sys.argv[1:6]
NCPG = sum(1 for _ in open(os.path.join(B, "methy"))) - 1   # v7: CpGs in the benchmark release
apply_style(sizes=(8, 7, 6))
Dn = pd.read_csv(os.path.join(V, "beta_density.tsv"), sep="\t"); S = pd.read_csv(os.path.join(V, "methylome_scores.tsv"), sep="\t")
A = pd.read_csv(os.path.join(V, "tumour_annotation.tsv"), sep="\t", index_col=0)
d = pd.read_csv(DMP, index_col=0); ann = pd.read_csv(ANN, sep="\t").set_index("cpg")
isl = ann.Relation_to_Island.fillna("OpenSea").replace({"N_Shore": "Shore", "S_Shore": "Shore", "N_Shelf": "Shelf", "S_Shelf": "Shelf", "": "OpenSea"})
gene = ann.UCSC_RefGene_Name.fillna("").str.split(";").str[0]
M = pd.read_csv(os.path.join(B, "methy"), sep=r"\s+", index_col=0); M.index = M.index.str.replace('"', "")
st = M.columns.str.split(".").str[3].str[:2]; pt = M.columns.str.replace(".", "-").str[:12]
pairs = sorted(set(pt[st == "01"]) & set(pt[st == "11"]))
cn = [M.columns[(pt == p) & (st == "11")][0] for p in pairs]; ct = [M.columns[(pt == p) & (st == "01")][0] for p in pairs]
NT = 15; sig = d[d["adj.P.Val"] < 0.05]; gsel = list(sig.nlargest(NT, "delta_beta").index); lsel = list(sig.nsmallest(NT, "delta_beta").index)
fig = plt.figure(figsize=(7.2, 7.6)); G = fig.add_gridspec(2, 3, height_ratios=[1, 0.72], hspace=0.5, wspace=0.5); P = []
# a density
ax = fig.add_subplot(G[0, 0]); P.append(ax)
for t in ("Normal", "Tumour"):
    x = Dn[Dn.tissue == t]; ax.plot(x.beta, x.density, color=TISSUE["Normal"] if t == "Normal" else GREY, lw=1.3, label=f"{t} ({int((S.tissue == t).sum())})")
ax.set_xlabel("β value"); ax.set_ylabel("Density"); ax.set_xlim(0, 1); ax.legend(frameon=False, fontsize=6, loc="upper center")
ax.set_title(f"β distribution, {NCPG:,} CpGs", loc="left")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
# b heatmap
g2 = G[0, 1:].subgridspec(1, 2, width_ratios=[0.035, 1], wspace=0.03)
ai = fig.add_subplot(g2[0]); ah = fig.add_subplot(g2[1]); P.append(ah)
rowsel = gsel + lsel; Hm = M.loc[rowsel, cn + ct].astype(float)
ICOL = {"Island": "#1b7837", "Shore": "#7fbf7b", "Shelf": "#d9f0d3", "OpenSea": "#f0f0f0"}
ai.imshow([[mpl.colors.to_rgb(ICOL[isl.get(c, "OpenSea")])] for c in rowsel], aspect="auto"); ai.set_xticks([]); ai.set_yticks([])
im = ah.imshow(Hm.values, aspect="auto", cmap="viridis", vmin=0, vmax=1, interpolation="nearest")
ah.set_yticks(range(len(rowsel))); ah.set_yticklabels([gene.get(c, "") or c for c in rowsel], fontsize=5.2, fontstyle="italic")
ah.yaxis.tick_right(); ah.axhline(NT - 0.5, color="w", lw=1); ah.axvline(len(cn) - 0.5, color="w", lw=1)
ah.set_xticks([len(cn) / 2, len(cn) + len(ct) / 2]); ah.set_xticklabels(["40 normal", "40 matched tumours"])
cax = ah.inset_axes([0.72, -0.2, 0.26, 0.035]); cb = fig.colorbar(im, cax=cax, orientation="horizontal"); cb.set_label("β value", fontsize=5.5); cax.tick_params(labelsize=5)
ah.set_title(f"{NT} most gained (top) and {NT} most lost CpGs, paired samples", loc="left")
ah.legend(handles=[mpl.patches.Patch(color=v, label={"OpenSea": "Open sea"}.get(k, k)) for k, v in ICOL.items()], ncol=4, frameon=False,
          fontsize=5.3, loc="upper left", bbox_to_anchor=(0.0, -0.12), title="CpG context (left strip)", title_fontsize=5.3)
# c score by subtype
T = S[S.tissue == "Tumour"].set_index("patient").join(A[["subtype", "ESTIMATE", "age"]]); Nn = S[S.tissue == "Normal"]
ORD = ["Classical", "Basal", "Secretory", "Primitive"]; ax = fig.add_subplot(G[1, 0]); P.append(ax); rng = np.random.default_rng(3)
groups = [("Normal", Nn.island_hyper.values, TISSUE["Normal"])] + [(k, T.island_hyper[T.subtype == k].values, LUSC[k]) for k in ORD]
for i, (k, v, c) in enumerate(groups):
    ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=3, color=c, alpha=0.6, lw=0); ax.plot([i - 0.28, i + 0.28], [np.median(v)] * 2, color="k", lw=1.2)
ax.set_xticks(range(5)); ax.set_xticklabels([f"{k} ({len(v)})" for k, v, _ in groups], fontsize=5.6, rotation=35, ha="right", rotation_mode="anchor")
ax.set_ylabel("Island hypermethylation score (β)"); kw = stats.kruskal(*[g[1] for g in groups[1:]])
ax.set_title(f"Highest in classical tumours\n(Kruskal–Wallis p = {kw.pvalue:.0e})", loc="left")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
# d, e scatter vs purity and age
for j, (col, lab) in enumerate((("ESTIMATE", "ESTIMATE purity"), ("age", "Age (years)"))):
    ax = fig.add_subplot(G[1, 1 + j]); P.append(ax); x = T[[col, "island_hyper", "subtype"]].dropna()
    for k in ORD: m = x.subtype == k; ax.scatter(x[col][m], x.island_hyper[m], s=3, color=LUSC[k], alpha=0.6, lw=0, label=k)
    r, p = stats.spearmanr(x[col], x.island_hyper); ax.set_xlabel(lab); ax.set_ylabel("Island hypermethylation score (β)" if j == 0 else "")
    ax.text(0.03, 0.97, f"ρ = {r:.2f}\np = {p:.0e}\nn = {len(x)}", transform=ax.transAxes, va="top", fontsize=5.8)
    ax.set_title(("Rises with purity" if r > 0 else "Falls with purity") if j == 0 else ("Weak relation to age" if abs(r) < 0.2 else "Relation to age"), loc="left")
    if j == 1: ax.legend(frameon=False, fontsize=5.3, markerscale=2, loc="lower right", handletextpad=0.1)
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for a_, l in zip(P, "abcde"):
    tb = a_._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted()); fig.text(tb.x0 - 0.012 - (0.035 if l == "b" else 0), tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for e in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_methylome_landscape.{e}"), dpi=600, bbox_inches="tight")
# statistics for the text
T["classical"] = (T.subtype == "Classical").astype(int)
f1 = smf.ols("island_hyper ~ C(subtype, Treatment('Basal')) + ESTIMATE", data=T.dropna(subset=["ESTIMATE"])).fit()
f2 = smf.ols("island_hyper ~ classical + ESTIMATE + age", data=T.dropna(subset=["ESTIMATE", "age"])).fit()
out = pd.DataFrame({"term": f1.params.index, "coef": f1.params.values, "lo": f1.conf_int()[0].values, "hi": f1.conf_int()[1].values, "p": f1.pvalues.values, "model": "subtype+purity"})
out = pd.concat([out, pd.DataFrame({"term": f2.params.index, "coef": f2.params.values, "lo": f2.conf_int()[0].values, "hi": f2.conf_int()[1].values, "p": f2.pvalues.values, "model": "classical+purity+age"})])
out.to_csv(os.path.join(V, "methylome_hyper_models.tsv"), sep="\t", index=False)
print("medians", {k: round(float(np.median(v)), 3) for k, v, _ in groups}, "| KW p", kw.pvalue)
print(out.round(4).to_string(index=False))
print("purity rho", stats.spearmanr(T.ESTIMATE, T.island_hyper, nan_policy="omit")); print("age rho", stats.spearmanr(T.age, T.island_hyper, nan_policy="omit"))
print("density peaks", {t: (Dn[(Dn.tissue == t) & (Dn.beta < 0.3)].density.max().round(2), Dn[(Dn.tissue == t) & (Dn.beta > 0.7)].density.max().round(2)) for t in ("Normal", "Tumour")})
print("top gained", [(c, gene.get(c, ""), round(d.delta_beta[c], 2)) for c in gsel[:5]]); print("top lost", [(c, gene.get(c, ""), round(d.delta_beta[c], 2)) for c in lsel[:5]])
