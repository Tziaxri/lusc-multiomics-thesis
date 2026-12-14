"""Expression subtypes integrated with genomic, methylation and clinical features (thesis v11.3, Chapter 3), following the
design of TCGA (2012) Nature 489:519, Fig. 3, and the subtype centroids of Wilkerson et al. (2010).
a, row-scaled expression of the 12 genes most specific to each subtype (one-vs-rest Welch t on log2 RSEM, 494 tumours), with
tracks for NRF2-pathway alteration, TP53 mutation, CDKN2A and PTEN loss (mutation or deep deletion), SOX2/TP63/PIK3CA
amplification (GISTIC2 = 2), ESTIMATE purity, CpG-island hypermethylation score (s38) and stage III-IV; each track is tested
against subtype (chi-square for binary, Kruskal-Wallis for continuous tracks; BH across tracks).
b, subtype proportions in this cohort and in TCGA 2012 (178 tumours; percentages from the text of that paper).
Inputs: v113/tumour_annotation.tsv, v113/methylome_scores.tsv, v113/rna_limma_diagnostics.tsv (expressed genes), benchmark exp.
Usage: python fig_subtypes.py <v113_dir> <benchmark_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from statsmodels.stats.multitest import multipletests
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC

V, B, OD = sys.argv[1:4]
apply_style(sizes=(8, 7, 6))
A = pd.read_csv(os.path.join(V, "tumour_annotation.tsv"), sep="\t", index_col=0)
Sm = pd.read_csv(os.path.join(V, "methylome_scores.tsv"), sep="\t"); Sm = Sm[Sm.tissue == "Tumour"].set_index("patient")
A["island_hyper"] = Sm.island_hyper.reindex(A.index)
genes_ok = set(pd.read_csv(os.path.join(V, "rna_limma_diagnostics.tsv"), sep="\t").gene)
X = pd.read_csv(os.path.join(B, "exp"), sep=r"\s+", index_col=0)
st = X.columns.str.split(".").str[3].str[:2]; pt = X.columns.str.replace(".", "-").str[:12]
T = X.loc[[g for g in X.index if g in genes_ok], (st == "01") & pt.isin(A.index)]; T.columns = pt[(st == "01") & pt.isin(A.index)]
T = np.log2(T.astype(float) + 1)[A.index]; sym = T.index.str.split("|").str[0]
ORD = ["Classical", "Basal", "Secretory", "Primitive"]; sub = A.subtype
markers, rows = [], []
for k in ORD:
    t, p = stats.ttest_ind(T.loc[:, sub == k], T.loc[:, sub != k], axis=1, equal_var=False)
    r = pd.DataFrame({"gene": sym, "t": t, "subtype": k}).dropna().sort_values("t", ascending=False)
    r = r[~r.gene.isin([m for m, _ in markers])].head(12); markers += [(g, k) for g in r.gene]; rows.append(r)
pd.concat(rows).to_csv(os.path.join(V, "subtype_markers.tsv"), sep="\t", index=False)
# column order: subtype, then by own-marker score
Z = T.sub(T.mean(1), axis=0).div(T.std(1).replace(0, 1), axis=0); Z.index = sym; Z = Z[~Z.index.duplicated()]
cols = []
for k in ORD:
    idx = sub.index[sub == k]; score = Z.loc[[g for g, s in markers if s == k], idx].mean(); cols += list(score.sort_values(ascending=False).index)
H = Z.loc[[g for g, _ in markers], cols].clip(-2.5, 2.5)
# tracks
A["CDKN2A_loss"] = np.where(A.CDKN2A_mut.isna() & A.CDKN2A_cna.isna(), np.nan, ((A.CDKN2A_mut == 1) | (A.CDKN2A_cna == -2)).astype(float))
A["PTEN_loss"] = np.where(A.PTEN_mut.isna() & A.PTEN_cna.isna(), np.nan, ((A.PTEN_mut == 1) | (A.PTEN_cna == -2)).astype(float))
for g in ("SOX2", "TP63", "PIK3CA"): A[f"{g}_amp"] = np.where(A[f"{g}_cna"].isna(), np.nan, (A[f"{g}_cna"] == 2).astype(float))
A["stage34"] = np.where(A.stage.isna(), np.nan, A.stage.astype(str).str.contains("III|IV").astype(float))
TR = [("nrf2_altered", "NRF2 pathway altered", "bin"), ("TP53_mut", "TP53 mutation", "bin"), ("CDKN2A_loss", "CDKN2A loss", "bin"),
      ("PTEN_loss", "PTEN loss", "bin"), ("SOX2_amp", "SOX2 amplification", "bin"), ("TP63_amp", "TP63 amplification", "bin"),
      ("PIK3CA_amp", "PIK3CA amplification", "bin"), ("ESTIMATE", "Tumour purity (ESTIMATE)", "cont"),
      ("island_hyper", "CpG-island hypermethylation", "cont"), ("stage34", "Stage III–IV", "bin")]
KEYS = {}
res = []
for c, lab, kind in TR:
    d = A[[c, "subtype"]].dropna()
    if kind == "bin":
        tab = pd.crosstab(d.subtype, d[c]).reindex(ORD); p = stats.chi2_contingency(tab.values)[1]
        summ = {k: float(d[c][d.subtype == k].mean()) for k in ORD}
    else:
        p = stats.kruskal(*[d[c][d.subtype == k] for k in ORD]).pvalue; summ = {k: float(d[c][d.subtype == k].median()) for k in ORD}
    res.append(dict(track=lab, kind=kind, n=len(d), p=p, **summ))
R = pd.DataFrame(res); R["q"] = multipletests(R.p, method="fdr_bh")[1]; R.to_csv(os.path.join(V, "subtype_tracks.tsv"), sep="\t", index=False)

fig = plt.figure(figsize=(7.2, 8.0)); G = fig.add_gridspec(2, 1, height_ratios=[1, 0.2], hspace=0.3)
g1 = G[0].subgridspec(len(TR) + 2, 2, height_ratios=[0.5] + [0.42] * len(TR) + [len(markers) * 0.2], width_ratios=[1, 0.13], hspace=0.08, wspace=0.02)
ax0 = fig.add_subplot(g1[0, 0]); ax0.imshow([[mpl.colors.to_rgb(LUSC[s]) for s in sub[cols]]], aspect="auto"); ax0.set_xticks([]); ax0.set_yticks([0]); ax0.set_yticklabels(["Subtype"])
xpos = np.cumsum([0] + [int((sub == k).sum()) for k in ORD])
for i, k in enumerate(ORD): ax0.text((xpos[i] + xpos[i + 1]) / 2, -0.9, f"{k} ({xpos[i + 1] - xpos[i]})", ha="center", va="bottom", fontsize=6.5)
for i, (c, lab, kind) in enumerate(TR):
    ax = fig.add_subplot(g1[i + 1, 0]); v = A[c].reindex(cols).values.astype(float)
    if kind == "bin":
        img = np.array([[(1, 1, 1) if np.isnan(x) else ((0.1, 0.1, 0.1) if x == 1 else mpl.colors.to_rgb(LIGHT)) for x in v]])
    else:
        lo_, hi_ = np.nanpercentile(v, [2, 98]); cm = plt.get_cmap("Purples" if c == "island_hyper" else "Greys"); KEYS[c] = (lo_, hi_, cm)
        img = np.array([[(1, 1, 1) if np.isnan(x) else cm(0.1 + 0.85 * np.clip((x - lo_) / (hi_ - lo_), 0, 1))[:3] for x in v]])
    ax.imshow(img, aspect="auto", interpolation="nearest"); ax.set_xticks([]); ax.set_yticks([0]); ax.set_yticklabels([lab], fontsize=5.6)
    for xv in xpos[1:-1]: ax.axvline(xv - 0.5, color="w", lw=1.2)
    for s_ in ax.spines.values(): s_.set_visible(False)
    q = R.q.iloc[i]; axq = fig.add_subplot(g1[i + 1, 1]); axq.axis("off")
    axq.text(0.05, 0.5, ("q < 0.001" if q < 0.001 else f"q = {q:.2g}"), va="center", fontsize=5.6, fontweight="bold" if q < 0.05 else None)
axh = fig.add_subplot(g1[-1, 0]); im = axh.imshow(H.values, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
axh.set_yticks(range(len(H))); axh.set_yticklabels(H.index, fontsize=4.8, fontstyle="italic"); axh.set_xticks([])
for xv in xpos[1:-1]: axh.axvline(xv - 0.5, color="k", lw=0.8)
for yv in range(12, len(H), 12): axh.axhline(yv - 0.5, color="k", lw=0.6)
cax = fig.add_subplot(g1[-1, 1]); cax.axis("off"); ci = cax.inset_axes([0.08, 0.3, 0.14, 0.4]); cb = fig.colorbar(im, cax=ci); cb.set_label("Row z-score", fontsize=6); ci.tick_params(labelsize=5.5)
axh.set_xlabel(f"{T.shape[1]} tumours, ordered by subtype and by the expression of each subtype's own marker genes", fontsize=6.5)
axh.legend(handles=[mpl.patches.Patch(color=(0.1, 0.1, 0.1), label="Altered / yes"), mpl.patches.Patch(color=LIGHT, label="Not altered / no"),
                    mpl.patches.Patch(facecolor="w", edgecolor=GREY, label="Not profiled")], ncol=3, frameon=False, fontsize=5.5,
           loc="upper left", bbox_to_anchor=(0.0, -0.06))
for j, (c, lab) in enumerate((("ESTIMATE", "Purity"), ("island_hyper", "Island β"))):
    lo_, hi_, cm = KEYS[c]; ka = axh.inset_axes([0.62 + 0.2 * j, -0.125, 0.1, 0.022]); ka.imshow([np.linspace(0.1, 0.95, 50)], cmap=cm, aspect="auto", vmin=0, vmax=1)
    ka.set_xticks([0, 49]); ka.set_xticklabels([f"{lo_:.2f}", f"{hi_:.2f}"], fontsize=5); ka.set_yticks([]); ka.set_title(lab, fontsize=5.5, pad=1)
# b proportions
axb = fig.add_subplot(G[1]); ours = [100 * (sub == k).mean() for k in ORD]; tcga = {"Classical": 36, "Basal": 25, "Secretory": 24, "Primitive": 15}
x = np.arange(4); w = 0.36
axb.bar(x - w / 2, ours, w, color=[LUSC[k] for k in ORD], label=f"This cohort ({len(A)})")   # v7: n from tumour_annotation
axb.bar(x + w / 2, [tcga[k] for k in ORD], w, color="w", edgecolor=[LUSC[k] for k in ORD], hatch="////", lw=0.8, label="TCGA 2012 (178)")
for i, k in enumerate(ORD):
    axb.text(i - w / 2, ours[i] + 0.8, f"{ours[i]:.0f}%", ha="center", fontsize=6); axb.text(i + w / 2, tcga[k] + 0.8, f"{tcga[k]}%", ha="center", fontsize=6)
axb.set_xticks(x); axb.set_xticklabels(ORD); axb.set_ylabel("Tumours (%)"); axb.set_ylim(0, 48)
axb.legend(frameon=False, fontsize=6, loc="upper right"); axb.set_title("Subtype proportions resemble TCGA 2012, with fewer primitive tumours", loc="left")
for s_ in ("top", "right"): axb.spines[s_].set_visible(False)
fig.canvas.draw(); bb = ax0.get_window_extent(fig.canvas.get_renderer()).transformed(fig.transFigure.inverted()); fig.text(0.02, bb.y1 + 0.03, "a", fontsize=9, fontweight="bold", va="top"); fig.canvas.draw(); rr = fig.canvas.get_renderer()
tb = axb._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted()); fig.text(tb.x0 - 0.012, tb.y1, "b", fontsize=9, fontweight="bold", va="top", ha="right")
for e in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_subtypes.{e}"), dpi=600, bbox_inches="tight")
print(R.round(3).to_string()); print("markers", {k: [g for g, s in markers if s == k][:6] for k in ORD}); print("ours %", dict(zip(ORD, np.round(ours, 1))))
