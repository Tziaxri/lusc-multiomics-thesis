"""Methylome landscape (thesis v11.3, Chapter 3), using the minfi-style beta-density QC view and a ComplexHeatmap-style DMP
heatmap, and testing the TCGA (2012) report that the classical subtype carries the most methylation.
a, beta-value density of the 4,935 benchmark CpGs (SNP control probes removed, stage s50) in 368 tumours and 42 normals; b, beta values of the 15 most
gained and 15 most lost DMPs (by delta beta, FDR < 0.05) in the 40 pairs, with CpG-island context; c, CpG-island hypermethylation score (s38) by
subtype, normals for reference; d, the score against ESTIMATE purity and e, against age (Spearman).
An OLS of the score on subtype + purity (+ age) gives the classical effect adjusted for purity.
Inputs: benchmark methy, DMP table, v11/cpg_annotation.tsv, v113/methylome_scores.tsv, tumour_annotation.tsv, corrections/beta_density.tsv.
Usage: python fig_methylome_landscape.py <benchmark_dir> <dmp_csv> <cpg_annotation.tsv> <v113_dir> <corrections_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
import statsmodels.formula.api as smf
from lusc.figstyle import apply_style, thesis_figure, panel_letters, signed, GREY, LUSC, TISSUE

B, DMP, ANN, V, CO, OD = sys.argv[1:7]
apply_style(sizes=(8, 7, 6))
Dn = pd.read_csv(os.path.join(CO, "beta_density.tsv"), sep="\t"); S = pd.read_csv(os.path.join(V, "methylome_scores.tsv"), sep="\t")
A = pd.read_csv(os.path.join(V, "tumour_annotation.tsv"), sep="\t", index_col=0)
d = pd.read_csv(DMP, index_col=0); d = d[~d.index.str.match(r"rs\d+$")]; ann = pd.read_csv(ANN, sep="\t").set_index("cpg")
isl = ann.Relation_to_Island.fillna("OpenSea").replace({"N_Shore": "Shore", "S_Shore": "Shore", "N_Shelf": "Shelf", "S_Shelf": "Shelf", "": "OpenSea"})
gene = ann.UCSC_RefGene_Name.fillna("").str.split(";").str[0]
M = pd.read_csv(os.path.join(B, "methy"), sep=r"\s+", index_col=0); M.index = M.index.str.replace('"', ""); NCPG = int((~M.index.str.match(r"rs\d+$")).sum())
st = M.columns.str.split(".").str[3].str[:2]; pt = M.columns.str.replace(".", "-").str[:12]
pairs = sorted(set(pt[st == "01"]) & set(pt[st == "11"]))
cn = [M.columns[(pt == p) & (st == "11")][0] for p in pairs]; ct = [M.columns[(pt == p) & (st == "01")][0] for p in pairs]
NT = 15; sig = d[d["adj.P.Val"] < 0.05]; gsel = list(sig.nlargest(NT, "delta_beta").index); lsel = list(sig.nsmallest(NT, "delta_beta").index)
# layout for thesis v11.9: drawn at the printed width
fig, box = thesis_figure(6.1); P = []
def pval(p):
    e = int(np.floor(np.log10(p))); return f"p = {p / 10 ** e:.0f}×10$^{{{signed(e)}}}$" if e < -3 else f"p = {p:.3f}"
# a density
ax = box(0.5, 0.27, 1.5, 1.5); P.append((ax, "a", 0.03))
for t in ("Normal", "Tumour"):
    x = Dn[Dn.tissue == t]; ax.plot(x.beta, x.density, color=TISSUE["Normal"] if t == "Normal" else GREY, ls="-" if t == "Tumour" else (0, (4, 1)), lw=1.3, label=f"{t} ({int((S.tissue == t).sum())})")
ax.set_xlabel("β value", fontsize=7); ax.set_ylabel("Density", fontsize=7); ax.set_xlim(0, 1); ax.set_ylim(0); ax.legend(fontsize=6.5, loc="upper center"); ax.set_title(f"β values of {NCPG:,} CpGs")
# b heatmap
ai = box(2.47, 0.27, 0.08, 2.86); ah = box(2.58, 0.27, 3.0, 2.86); P.append((ah, "b", 2.3))
rowsel = gsel + lsel; Hm = M.loc[rowsel, cn + ct].astype(float)
ICOL = {"Island": "#1b7837", "Shore": "#7fbf7b", "Shelf": "#d9f0d3", "OpenSea": "#d0d0d0"}
ai.imshow([[mpl.colors.to_rgb(ICOL[isl.get(c, "OpenSea")])] for c in rowsel], aspect="auto"); ai.set_xticks([]); ai.set_yticks([])
for s_ in ai.spines.values(): s_.set_visible(False)
im = ah.imshow(Hm.values, aspect="auto", cmap="viridis", vmin=0, vmax=1, interpolation="nearest")
ah.yaxis.tick_right(); ah.set_yticks(range(len(rowsel))); ah.set_yticklabels([gene.get(c, "") or c for c in rowsel], fontsize=6.2)
for tl, c in zip(ah.get_yticklabels(), rowsel): tl.set_fontstyle("italic" if gene.get(c, "") else "normal")
ah.axhline(NT - 0.5, color="w", lw=1.2); ah.axvline(len(cn) - 0.5, color="w", lw=1.2); ah.tick_params(length=0, pad=3)
ah.set_xticks([len(cn) / 2, len(cn) + len(ct) / 2]); ah.set_xticklabels([f"{len(cn)} normal", f"{len(ct)} matched tumours"], fontsize=7)
ah.set_title(f"{NT} CpGs with the largest gain (top) and loss")
cax = box(0.62, 2.42, 1.26, 0.08); cb = fig.colorbar(im, cax=cax, orientation="horizontal", ticks=[0, 0.5, 1]); cb.set_label("β value (panel b)", fontsize=6.5, labelpad=1); cb.outline.set_linewidth(0.4)
fig.legend(handles=[mpl.patches.Patch(color=v, label={"OpenSea": "Open sea"}.get(k, k)) for k, v in ICOL.items()], ncol=2, fontsize=6.5, loc="upper center",
           bbox_to_anchor=(1.25 / fig.get_figwidth(), 1 - 2.84 / fig.get_figheight()), title="CpG context (left strip, panel b)", title_fontsize=6.5)
# c score by subtype
T = S[S.tissue == "Tumour"].set_index("patient").join(A[["subtype", "ESTIMATE", "age"]]); Nn = S[S.tissue == "Normal"]
ORD = ["Classical", "Basal", "Secretory", "Primitive"]; ax = box(0.5, 3.97, 1.5, 1.5); P.append((ax, "c", 0.03)); rng = np.random.default_rng(3)
groups = [("Normal", Nn.island_hyper.values, TISSUE["Normal"])] + [(k, T.island_hyper[T.subtype == k].values, LUSC[k]) for k in ORD]
for i, (k, v, c) in enumerate(groups):
    ax.scatter(i + rng.uniform(-0.2, 0.2, len(v)), v, s=3, color=c, alpha=0.6, lw=0); ax.plot([i - 0.32, i + 0.32], [np.median(v)] * 2, color="k", lw=1.3)
ax.set_xticks(range(5)); ax.set_xticklabels([f"{k} ({len(v)})" for k, v, _ in groups], fontsize=6.2, rotation=35, ha="right", rotation_mode="anchor")
ax.set_ylim(0, 0.92); ax.set_ylabel("Island score (mean β)", fontsize=7); kw = stats.kruskal(*[g[1] for g in groups[1:]]); ax.set_title("Island score by subtype")
ax.text(0.98, 0.99, f"Kruskal–Wallis, tumours\n{pval(kw.pvalue)}", transform=ax.transAxes, ha="right", va="top", fontsize=6)
# d, e scatter vs purity and age
for j, (col, lab) in enumerate((("ESTIMATE", "ESTIMATE purity"), ("age", "Age (years)"))):
    ax = box(2.58 + 2.1 * j, 3.97, 1.5, 1.5); P.append((ax, "de"[j], 2.3 + 2.1 * j)); x = T[[col, "island_hyper", "subtype"]].dropna()
    for k in ORD: m = x.subtype == k; ax.scatter(x[col][m], x.island_hyper[m], s=4, color=LUSC[k], alpha=0.65, lw=0, label=k)
    r, p = stats.spearmanr(x[col], x.island_hyper); ax.set_xlabel(lab, fontsize=7); ax.set_ylim(0, 0.92)
    ax.text(0.03, 0.99, signed(f"ρ = {r:.2f}, n = {len(x)}"), transform=ax.transAxes, va="top", fontsize=6.5); ax.set_title("Island score and " + ("purity" if j == 0 else "age"))
hs = [mpl.lines.Line2D([], [], marker="o", ls="", ms=3.5, color=LUSC[k], label=k) for k in ORD]
fig.legend(handles=hs, ncol=4, fontsize=6.5, loc="upper center", bbox_to_anchor=(4.38 / fig.get_figwidth(), 1 - 5.86 / fig.get_figheight()), handletextpad=0.1)
panel_letters(fig, P)
for e in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_methylome_landscape.{e}"), dpi=600)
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
print("density peaks", {t: (round(Dn[(Dn.tissue == t) & (Dn.beta < 0.3)].density.max(), 2), round(Dn[(Dn.tissue == t) & (Dn.beta > 0.7)].density.max(), 2)) for t in ("Normal", "Tumour")})
print("top gained", [(c, gene.get(c, ""), round(d.delta_beta[c], 2)) for c in gsel[:5]]); print("top lost", [(c, gene.get(c, ""), round(d.delta_beta[c], 2)) for c in lsel[:5]])
