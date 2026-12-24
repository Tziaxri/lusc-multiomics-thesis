"""Biomarkers of NRF2-pathway alteration (thesis v11, Chapter 5): top RNA features of the three-view elastic net (a, selection
frequency over 25 outer fits) and of MOGONET (b, mean ablation importance); c, enrichment of the top-100 RNA features of each
method in the WikiPathways NRF2 pathway and in the 200 genes most correlated with MOFA2 factors in the NRF2-altered direction;
d-e, top CpGs; f, top microRNA precursors. Bar colour gives the direction in altered tumours (standardised mean difference).
Inputs: bench_data (labels, views), bench_biomarkers (biomarkers_enet.tsv, biomarkers_mogonet.tsv, biomarker_overlap.tsv).
Usage: python fig_biomarkers.py <bench_data> <bench_biomarkers> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from lusc.figstyle import apply_style, thesis_figure, panel_letters, OI, GREY, LIGHT

D, B, OD = sys.argv[1:4]
apply_style(sizes=(8, 7, 6))
lab = pd.read_csv(os.path.join(D, "labels.tsv"), sep="\t", index_col=0).nrf2
X = {"rna": "rna_log2rsem.tsv.gz", "meth": "methylation_mvalues.tsv.gz", "mirna": "mirna_log2.tsv.gz"}
E = pd.read_csv(os.path.join(B, "biomarkers_enet.tsv"), sep="\t"); M = pd.read_csv(os.path.join(B, "biomarkers_mogonet.tsv"), sep="\t")
O = pd.read_csv(os.path.join(B, "biomarker_overlap.tsv"), sep="\t")
def smd(view, feats):
    x = pd.read_csv(os.path.join(D, X[view]), sep="\t", index_col=0, usecols=["patient"] + list(feats)).loc[lab.index]
    a, w = x[lab == 1], x[lab == 0]
    return (a.mean() - w.mean()) / np.sqrt((a.var() + w.var()) / 2)
UP, DN = OI["vermillion"], OI["blue"]
# layout for thesis v11.9: drawn at the printed width; direction is given by colour and, for lower features, by hatching
fig, box = thesis_figure(6.35); P = []
mpl.rcParams["hatch.linewidth"] = 0.7
def draw(ax, y, value, up): ax.barh(y, value, height=0.72, color=UP if up else DN, hatch=None if up else "/////", edgecolor=UP if up else "w", lw=0)
def bars(ax, T, view, value, n, xlabel, title):
    t = T[T.view == view].sort_values(value, ascending=False).head(n); d = smd(view, t.feature.unique()); labs = []
    for y, (_, r) in enumerate(t.iterrows()):
        draw(ax, y, r[value], d[r.feature] > 0); g = r.gene if isinstance(r.get("gene"), str) else ""
        labs.append(f"{r.feature} ({'/'.join(g.split(';')[:2])})" if view == "meth" and g else r.feature)
    ax.set_yticks(range(len(t))); ax.set_yticklabels(labs, fontsize=6.2 if view == "rna" else 6); ax.set_ylim(len(t) - 0.4, -0.6)
    for tl, (_, r) in zip(ax.get_yticklabels(), t.iterrows()):
        tl.set_fontweight("bold" if bool(r.NRF2_pathway_gene) else "normal"); tl.set_fontstyle("italic" if view == "rna" else "normal")
    ax.set_xlabel(xlabel, fontsize=7); ax.set_title(title, x=ax_left(ax)); ax.tick_params(axis="y", length=0)
ax_left = lambda ax: (0.2 + P[-1][2] - ax.get_position().x0 * fig.get_figwidth()) / (ax.get_position().width * fig.get_figwidth())   # titles start next to the panel letter
def panel(letter, xl, *b): ax = box(*b); P.append((ax, letter, xl)); return ax
Y1, H1, Y2, H2 = 0.3, 2.66, 3.62, 1.95
ax = panel("a", 0.03, 1.3, Y1, 0.72, H1); bars(ax, E, "rna", "sel_freq", 20, "Selection frequency", "Elastic net, RNA"); ax.set_xlim(0, 1.02); ax.set_xticks([0, 0.5, 1])
ax = panel("b", 2.13, 3.4, Y1, 0.72, H1); bars(ax, M, "rna", "importance", 20, "Mean importance", "MOGONET, RNA")
# c overlap with reference gene sets
refs = ["WikiPathways NRF2 pathway", "Factor 2, negative pole", "Factor 6, negative pole", "Factor 1, positive pole"]
ax = panel("c", 4.23, 5.02, Y1, 1.1, H1); top = O[O.reference.isin(refs)].fold.max()
for m, c, off in (("Elastic net", GREY, -0.19), ("MOGONET", LIGHT, 0.19)):
    o = O[O.method == m].set_index("reference").loc[refs]; ax.barh(np.arange(4) + off, o.fold, height=0.36, color=c, label=m)
    for i, (f, k, p) in enumerate(zip(o.fold, o.overlap, o.p)): ax.text(f + 0.02 * top, i + off, f"{int(k)}" + ("*" if p < 0.05 / 4 else ""), va="center", fontsize=6.2)
ax.axvline(1, color=GREY, ls="--", lw=0.7); ax.set_yticks(range(4)); ax.set_yticklabels(["NRF2\npathway", "Factor 2,\nnegative", "Factor 6,\nnegative", "Factor 1,\npositive"], fontsize=6.5); ax.set_ylim(3.6, -0.95); ax.tick_params(axis="y", length=0)
ax.set_xlabel("Fold enrichment (top 100)", fontsize=7); ax.set_xlim(0, top * 1.2); ax.legend(fontsize=6.5, loc="upper right", bbox_to_anchor=(1.04, 1.015)); ax.set_title("Overlap with gene sets", x=ax_left(ax))
ax = panel("d", 0.03, 1.3, Y2, 0.72, H2); bars(ax, E, "meth", "sel_freq", 12, "Selection frequency", "Elastic net, CpGs"); ax.set_xlim(0, 1.02); ax.set_xticks([0, 0.5, 1])
ax = panel("e", 2.13, 3.4, Y2, 0.72, H2); bars(ax, M, "meth", "importance", 12, "Mean importance", "MOGONET, CpGs")
# f microRNAs, both methods
ax = panel("f", 4.23, 5.02, Y2, 1.1, H2)
te = E[E.view == "mirna"].sort_values("sel_freq", ascending=False).head(6); tm = M[M.view == "mirna"].sort_values("importance", ascending=False).head(6)
d = smd("mirna", pd.concat([te.feature, tm.feature]).unique()); ticks = []; labs = []; y = 0
for name, t, val, scale in (("Elastic net", te, "sel_freq", 1.0), ("MOGONET", tm, "importance", 1.0 / tm.importance.max())):
    ax.text(0.03, y - 0.12, name, fontsize=6.5, va="center", ha="left", fontweight="bold"); y += 1
    for _, r in t.iterrows(): draw(ax, y, r[val] * scale, d[r.feature] > 0); ticks.append(y); labs.append(r.feature.replace("hsa-", "")); y += 1
ax.set_yticks(ticks); ax.set_yticklabels(labs, fontsize=6.2); ax.set_ylim(y - 0.4, -0.7); ax.tick_params(axis="y", length=0)
ax.set_xlabel("Relative score", fontsize=7); ax.set_xlim(0, 1.02); ax.set_xticks([0, 0.5, 1]); ax.set_title("microRNA precursors", x=ax_left(ax))
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=UP, label="Higher in altered tumours"), Patch(facecolor=DN, hatch="/////", edgecolor="w", lw=0, label="Lower in altered tumours")], loc="lower center", ncol=2, fontsize=6.5, bbox_to_anchor=(0.5, 0.012))
panel_letters(fig, P)
for ext in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_biomarkers.{ext}"), dpi=600)
print("saved")
