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
from lusc.figstyle import apply_style, OI, GREY, LIGHT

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
def bars(ax, T, view, value, n, xlabel, title, annot=None):
    t = T[T.view == view].sort_values(value, ascending=False).head(n).iloc[::-1]
    d = smd(view, t.feature.unique())
    cols = [UP if d[f] > 0 else DN for f in t.feature]
    ax.barh(range(len(t)), t[value], color=cols, height=0.7)
    lab_ = []
    for _, r in t.iterrows():
        g = r.get("gene"); g = g if isinstance(g, str) and g else ""
        if view == "rna": s = r.feature
        elif view == "meth": s = f"{r.feature} ({'/'.join(g.split(';')[:2])})" if g else r.feature
        else: s = r.feature.replace("hsa-", "")
        lab_.append(s)
    ax.set_yticks(range(len(t))); ax.set_yticklabels(lab_, fontsize=5.6)
    for tl, (_, r) in zip(ax.get_yticklabels(), t.iterrows()):
        if bool(r.NRF2_pathway_gene): tl.set_fontweight("bold")
        if view == "rna": tl.set_fontstyle("italic")
    ax.set_xlabel(xlabel); ax.set_ylim(-0.6, len(t) - 0.4)
    ax.set_title(title, fontsize=7, loc="left")
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
fig = plt.figure(figsize=(7.2, 6.6))
gs = fig.add_gridspec(2, 3, height_ratios=[1.25, 1], hspace=0.42, wspace=1.05)
ax = fig.add_subplot(gs[0, 0]); bars(ax, E, "rna", "sel_freq", 20, "Selection frequency", "Elastic net, RNA"); ax.set_xlim(0, 1.05)
ax.text(-0.75, 1.03, "a", transform=ax.transAxes, fontweight="bold", fontsize=8)
ax = fig.add_subplot(gs[0, 1]); bars(ax, M, "rna", "importance", 20, "Mean ablation importance", "MOGONET, RNA")
ax.text(-0.75, 1.03, "b", transform=ax.transAxes, fontweight="bold", fontsize=8)
# c overlap
ax = fig.add_subplot(gs[0, 2]); refs = ["WikiPathways NRF2 pathway", "Factor 2, negative pole", "Factor 6, negative pole", "Factor 1, positive pole"]
short = ["WP NRF2\npathway", "Factor 2\n(neg.)", "Factor 6\n(neg.)", "Factor 1\n(pos.)"]
for j, (m, c, off) in enumerate((("Elastic net", GREY, -0.19), ("MOGONET", LIGHT, 0.19))):
    o = O[O.method == m].set_index("reference").reindex(refs)
    ax.barh(np.arange(4) + off, o.fold, height=0.36, color=c, label=m)
    for i, (f, k, p) in enumerate(zip(o.fold, o.overlap, o.p)):
        ax.text(f + 0.4, i + off, f"{int(k)}" + ("*" if p < 0.05 / 4 else ""), va="center", fontsize=5.5)
ax.axvline(1, color=GREY, ls="--", lw=0.7)
ax.set_yticks(range(4)); ax.set_yticklabels(short, fontsize=5.8); ax.set_ylim(3.6, -0.6)
ax.set_xlabel("Fold enrichment, top-100 RNA"); ax.set_xlim(0, 27); ax.legend(frameon=False, fontsize=5.5, loc="lower right")
ax.set_title("Overlap with NRF2 references", fontsize=7, loc="left")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.text(-0.62, 1.03, "c", transform=ax.transAxes, fontweight="bold", fontsize=8)
ax = fig.add_subplot(gs[1, 0]); bars(ax, E, "meth", "sel_freq", 12, "Selection frequency", "Elastic net, CpGs"); ax.set_xlim(0, 1.05)
ax.text(-0.75, 1.03, "d", transform=ax.transAxes, fontweight="bold", fontsize=8)
ax = fig.add_subplot(gs[1, 1]); bars(ax, M, "meth", "importance", 12, "Mean ablation importance", "MOGONET, CpGs")
ax.text(-0.75, 1.03, "e", transform=ax.transAxes, fontweight="bold", fontsize=8)
# f microRNAs, both methods
ax = fig.add_subplot(gs[1, 2])
te = E[E.view == "mirna"].sort_values("sel_freq", ascending=False).head(6); tm = M[M.view == "mirna"].sort_values("importance", ascending=False).head(6)
d = smd("mirna", pd.concat([te.feature, tm.feature]).unique())
y = 0; ticks = []; labs = []
mx = tm.importance.max()
for name, t, val, scale in (("Elastic net", te, "sel_freq", 1.0), ("MOGONET", tm, "importance", 1.0 / mx)):
    for _, r in t.iterrows():
        ax.barh(y, r[val] * scale, color=UP if d[r.feature] > 0 else DN, height=0.7); ticks.append(y); labs.append(r.feature.replace("hsa-", "")); y += 1
    y += 0.8
ax.set_yticks(ticks); ax.set_yticklabels(labs, fontsize=5.6); ax.set_ylim(y - 0.6, -0.8)
ax.axhline(6.4, color=LIGHT, lw=0.6)
ax.text(1.02, 2.5, "Elastic net", transform=ax.get_yaxis_transform(), rotation=270, va="center", fontsize=5.8)
ax.text(1.02, 9.8, "MOGONET", transform=ax.get_yaxis_transform(), rotation=270, va="center", fontsize=5.8)
ax.set_xlabel("Relative score"); ax.set_xlim(0, 1.05); ax.set_title("microRNA precursors", fontsize=7, loc="left")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.text(-0.62, 1.03, "f", transform=ax.transAxes, fontweight="bold", fontsize=8)
from matplotlib.patches import Patch
fig.legend(handles=[Patch(color=UP, label="Higher in altered"), Patch(color=DN, label="Lower in altered")], loc="lower center",
           ncol=2, frameon=False, fontsize=6, bbox_to_anchor=(0.5, -0.01))
for ext in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_biomarkers.{ext}"), dpi=600, bbox_inches="tight")
print("saved")
