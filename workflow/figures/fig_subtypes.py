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
from lusc.figstyle import apply_style, thesis_figure, panel_letters, gene, GREY, LIGHT, LUSC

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

# layout for thesis v11.9: drawn at the printed width, one text line per marker gene; b as stacked bars
fig, box = thesis_figure(7.74); X0, WA = 1.42, 3.98                     # left edge and width of the tumour columns (inches)
ax0 = box(X0, 0.40, WA, 0.13); ax0.imshow([[mpl.colors.to_rgb(LUSC[s]) for s in sub[cols]]], aspect="auto"); ax0.set_xticks([]); ax0.set_yticks([0]); ax0.set_yticklabels(["Subtype"], fontsize=6.5)
ax0.set_title("Marker genes, genomic alterations and clinical features", x=(0.2 - X0) / WA, pad=14)
xpos = np.cumsum([0] + [int((sub == k).sum()) for k in ORD])
for i, k in enumerate(ORD): ax0.text((xpos[i] + xpos[i + 1]) / 2, -0.8, f"{k} ({xpos[i + 1] - xpos[i]})", ha="center", va="bottom", fontsize=6.5)
italic = lambda s: " ".join(gene(w) if w in ("TP53", "CDKN2A", "PTEN", "SOX2", "TP63", "PIK3CA") else w for w in s.split(" "))
for i, (c, lab, kind) in enumerate(TR):
    ax = box(X0, 0.565 + 0.137 * i, WA, 0.115); v = A[c].reindex(cols).values.astype(float)
    if kind == "bin":
        img = np.array([[(1, 1, 1) if np.isnan(x) else ((0.1, 0.1, 0.1) if x == 1 else mpl.colors.to_rgb(LIGHT)) for x in v]])
    else:
        lo_, hi_ = np.nanpercentile(v, [2, 98]); cm = plt.get_cmap("Purples" if c == "island_hyper" else "Greys"); KEYS[c] = (lo_, hi_, cm)
        img = np.array([[(1, 1, 1) if np.isnan(x) else cm(0.1 + 0.85 * np.clip((x - lo_) / (hi_ - lo_), 0, 1))[:3] for x in v]])
    ax.imshow(img, aspect="auto", interpolation="nearest"); ax.set_xticks([]); ax.set_yticks([0]); ax.set_yticklabels([italic(lab)], fontsize=6.5)
    for xv in xpos[1:-1]: ax.axvline(xv - 0.5, color="w", lw=1.2)
    for s_ in ax.spines.values(): s_.set_visible(False)
    q = R.q.iloc[i]; ax.text(1.015, 0.5, ("q < 0.001" if q < 0.001 else f"q = {q:.2g}"), transform=ax.transAxes, va="center", fontsize=6.5, fontweight="bold" if q < 0.05 else None); ax.tick_params(length=0)
axh = box(X0, 1.965, WA, 4.36); im = axh.imshow(H.values, aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
axh.set_yticks(range(len(H))); axh.set_yticklabels(H.index, fontsize=6, fontstyle="italic"); axh.set_xticks([])
for a_ in (ax0, axh): a_.tick_params(length=0)
for xv in xpos[1:-1]: axh.axvline(xv - 0.5, color="k", lw=0.8)
for yv in range(12, len(H), 12): axh.axhline(yv - 0.5, color="k", lw=0.6)
for i, k in enumerate(ORD): fig.text(0.2 / fig.get_figwidth(), axh.get_position().y1 - axh.get_position().height * (i + 0.5) / 4, f"{k}\nmarkers", fontsize=6.5, color="k", ha="left", va="center", rotation=90, multialignment="center")
cax = box(5.52, 3.45, 0.09, 1.4); cb = fig.colorbar(im, cax=cax, ticks=[-2, -1, 0, 1, 2]); cb.set_label("Row z-score", fontsize=6.5); cb.outline.set_linewidth(0.4)
fig.legend(handles=[mpl.patches.Patch(color=(0.1, 0.1, 0.1), label="Altered / yes"), mpl.patches.Patch(color=LIGHT, label="Not altered / no"),
                    mpl.patches.Patch(facecolor="w", edgecolor=GREY, label="Not profiled")], ncol=3, fontsize=6.5, loc="upper left",
           bbox_to_anchor=(X0 / fig.get_figwidth(), 1 - 6.42 / fig.get_figheight()))
for j, (c, lab) in enumerate((("ESTIMATE", "Purity"), ("island_hyper", "Island β"))):
    lo_, hi_, cm = KEYS[c]; ka = box(4.62 + 0.93 * j, 6.45, 0.42, 0.09); ka.imshow([np.linspace(0.1, 0.95, 50)], cmap=cm, aspect="auto", vmin=0, vmax=1)
    ka.set_xticks([0, 49]); ka.set_xticklabels([f"{lo_:.2f}", f"{hi_:.2f}"], fontsize=6); ka.set_yticks([0]); ka.set_yticklabels([lab], fontsize=6.5); ka.tick_params(length=0, pad=2)
# b proportions
axb = box(X0, 6.99, WA, 0.42); tcga = {"Classical": 36, "Basal": 25, "Secretory": 24, "Primitive": 15}; ours = [100 * (sub == k).mean() for k in ORD]
for y, v in enumerate((ours, [tcga[k] for k in ORD])):
    left = 0
    for k, x in zip(ORD, v): axb.barh(y, x, left=left, height=0.78, color=LUSC[k], edgecolor="w", lw=0.8); axb.text(left + x / 2, y, f"{x:.0f}%", ha="center", va="center", fontsize=6.5); left += x
axb.set_ylim(1.5, -0.5); axb.set_xlim(0, 100); axb.set_yticks([0, 1]); axb.set_yticklabels([f"This cohort ({len(A)})", "TCGA 2012 (178)"], fontsize=6.5); axb.set_xticks([0, 25, 50, 75, 100]); axb.set_xlabel("Tumours (%)", fontsize=6.5, labelpad=1)
axb.spines["left"].set_visible(False); axb.tick_params(axis="y", length=0); axb.set_title("Subtype proportions, colours as in a", x=(0.2 - X0) / WA)
panel_letters(fig, [(ax0, "a", 0.03), (axb, "b", 0.03)])
for e in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_subtypes.{e}"), dpi=600)
print(R.round(3).to_string()); print("markers", {k: [g for g, s in markers if s == k][:6] for k in ORD}); print("ours %", dict(zip(ORD, np.round(ours, 1))))
