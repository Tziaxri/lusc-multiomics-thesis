"""Methylome and microRNA layers (thesis v11, Chapter 3): a, CpG-island context and b, gene-region enrichment of gained and lost DMPs
(odds ratio, 95% CI); c, cis correlation of CpG M-values with expression of the annotated gene (promoter vs gene body, 329 tumours);
d, enrichment of anticorrelated predicted targets (rho <= -0.3) over non-targets for each differentially abundant microRNA;
e, the strongest promoter cis pair (CpG M-value vs expression of its gene); f, Spearman correlation of the five miR-200 family
precursors and miR-205 with ZEB1 and ZEB2 (same tumours as s32/s33).
Inputs: v11/omics/methylation_context.tsv, methylation_cis.tsv, mirna_target_control.tsv (stages s32, s33); v11/bench_data matrices.
Usage: python fig_methylation_mirna.py <omics_dir> <bench_data_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import gaussian_kde, spearmanr
from lusc.figstyle import apply_style, OI, GREY, LIGHT

D, BD, OD = sys.argv[1:4]
NB = len(pd.read_csv(os.path.join(BD, "labels.tsv"), sep="\t"))   # v7: tumours in the three-view benchmark
apply_style(sizes=(8, 7, 6))
C = pd.read_csv(os.path.join(D, "methylation_context.tsv"), sep="\t")
X = pd.read_csv(os.path.join(D, "methylation_cis.tsv"), sep="\t", index_col=0)
K = pd.read_csv(os.path.join(D, "mirna_target_control.tsv"), sep="\t")
GA, LO = OI["vermillion"], OI["blue"]
fig = plt.figure(figsize=(7.2, 8.1)); gs = fig.add_gridspec(3, 2, hspace=0.62, wspace=0.45)
PANELS = []
def forest(ax, axis, cats, labels, title):
    for k, (dirn, c, off) in enumerate((("gained", GA, -0.15), ("lost", LO, 0.15))):
        t = C[(C.axis == axis) & (C.direction == dirn)].set_index("category").loc[cats]
        y = np.arange(len(cats)) + off
        ax.errorbar(t.OR, y, xerr=[t.OR - t.lo, t.hi - t.OR], fmt="o", ms=3.2, color=c, lw=0.9, label=f"{'Gained' if dirn == 'gained' else 'Lost'} ({int(t.n_dmp.sum()):,})")
    ax.axvline(1, color=GREY, lw=0.6, ls="--"); ax.set_xscale("log"); ax.set_xticks([0.1, 0.3, 1, 3, 10]); ax.set_xticklabels(["0.1", "0.3", "1", "3", "10"])
    ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_yticks(range(len(cats))); ax.set_yticklabels(labels); ax.set_ylim(len(cats) - 0.5, -0.5)
    ax.set_xlabel("Odds ratio vs all tested CpGs"); ax.set_title(title, loc="left")
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax = fig.add_subplot(gs[0, 0]); PANELS.append(ax); forest(ax, "CpG-island context", ["Island", "Shore", "Shelf", "OpenSea"], ["Island", "Shore", "Shelf", "Open sea"], "CpG-island context of DMPs")
ax.legend(frameon=False, fontsize=5.5, loc="center right", bbox_to_anchor=(1.0, 0.6))
ax = fig.add_subplot(gs[0, 1]); PANELS.append(ax); forest(ax, "Gene region", ["TSS1500", "TSS200", "5'UTR", "1stExon", "Body", "3'UTR", "Intergenic"],
                                       ["TSS1500", "TSS200", "5′UTR", "First exon", "Gene body", "3′UTR", "Intergenic"], "Gene region of DMPs")
# c cis correlation
ax = fig.add_subplot(gs[1, 0]); PANELS.append(ax); xs = np.linspace(-1, 1, 300); kmax = 0
for sel, lab, c in ((X.promoter, "Promoter", OI["vermillion"]), (X.region == "Body", "Gene body", OI["blue"])):
    r = X.rho[sel].dropna(); k = gaussian_kde(r)(xs); kmax = max(kmax, k.max())
    ax.fill_between(xs, k, color=c, alpha=0.25, lw=0); ax.plot(xs, k, color=c, lw=1.1, label=f"{lab} (n = {len(r):,}; median {r.median():.2f}; {100 * (r < 0).mean():.0f}% < 0)")
ax.plot([0, 0], [0, kmax * 1.08], color=GREY, lw=0.6, ls="--"); ax.set_xlim(-1, 1); ax.set_xticks([-1, -0.5, 0, 0.5, 1])
ax.set_xlabel("Spearman ρ, CpG M-value vs gene expression"); ax.set_ylabel("Density")
ax.set_ylim(0, kmax * 1.42)   # headroom for the legend so it does not overlap the curves
ax.legend(frameon=False, fontsize=5.3, loc="upper left"); ax.set_title(f"Cis coupling in {NB} tumours", loc="left")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
# d miRNA target control: difference in the share of anticorrelated genes (targets minus non-targets)
ax = fig.add_subplot(gs[1, 1]); PANELS.append(ax); dd = 100 * (K.frac_target_rho_le_m03 - K.frac_nontarget_rho_le_m03); sig = (K.q < 0.05) & (K.OR > 1)
ax.scatter(K.mirna_logFC[~sig], dd[~sig], s=9, color=LIGHT, lw=0, label="q ≥ 0.05")
ax.scatter(K.mirna_logFC[sig], dd[sig], s=16, color=OI["vermillion"], lw=0, label="Enriched, q < 0.05")
OFF = {"hsa-mir-429": (6, 4), "hsa-mir-200b": (-40, 6), "hsa-mir-200c": (6, -8), "hsa-mir-141": (8, 0), "hsa-mir-205": (-28, 6), "hsa-mir-200a": (6, -12)}
for _, r in K[K.mirna.isin(list(OFF))].iterrows():
    y = 100 * (r.frac_target_rho_le_m03 - r.frac_nontarget_rho_le_m03)
    ax.annotate(r.mirna.replace("hsa-", ""), (r.mirna_logFC, y), xytext=OFF[r.mirna], textcoords="offset points", fontsize=5.3,
                arrowprops=dict(arrowstyle="-", lw=0.4, color=GREY))
ax.axhline(0, color=GREY, lw=0.6, ls="--"); ax.set_xlabel("microRNA tumour–normal log₂FC")
ax.set_ylabel("Anticorrelated genes (ρ ≤ −0.3), %\ntargets minus non-targets"); ax.legend(frameon=False, fontsize=5.3, loc="lower right")
ax.set_title(f"Predicted targets of {len(K)} changed microRNAs", loc="left")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
# e strongest promoter cis pair
Mv = pd.read_csv(os.path.join(BD, "methylation_mvalues.tsv.gz"), sep="\t", index_col=0)
Rv = pd.read_csv(os.path.join(BD, "rna_log2rsem.tsv.gz"), sep="\t", index_col=0)
Qv = pd.read_csv(os.path.join(BD, "mirna_log2.tsv.gz"), sep="\t", index_col=0)
pts = Mv.index.intersection(Rv.index); top = X[X.promoter].rho.idxmin(); gene = X.loc[top, "gene"]
ax = fig.add_subplot(gs[2, 0]); PANELS.append(ax)
xe, ye = Mv.loc[pts, top], Rv.loc[pts, gene]; rho_e = spearmanr(xe, ye)[0]
ax.scatter(xe, ye, s=5, color=OI["vermillion"], alpha=0.6, lw=0, rasterized=True)
ax.set_xlabel(f"{top} M-value ({X.loc[top, 'region'].replace('1stExon', 'first exon')})"); ax.set_ylabel(f"$\\it{{{gene}}}$ expression, log₂(RSEM + 1)")
ax.text(0.97, 0.95, f"ρ = {rho_e:.2f}\nn = {len(pts)}", transform=ax.transAxes, ha="right", va="top", fontsize=6)
ax.set_title(f"Strongest promoter pair: {gene}", loc="left"); ax.margins(0.05)
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
# f miR-200 family / miR-205 vs ZEB1, ZEB2
MIRS = ["hsa-mir-200a", "hsa-mir-200b", "hsa-mir-200c", "hsa-mir-141", "hsa-mir-429", "hsa-mir-205"]; GENES = ["ZEB1", "ZEB2"]
pm = Qv.index.intersection(Rv.index)
Rho = pd.DataFrame([[spearmanr(Qv.loc[pm, m], Rv.loc[pm, g])[0] for g in GENES] for m in MIRS], index=MIRS, columns=GENES)
ax = fig.add_subplot(gs[2, 1]); PANELS.append(ax)
im = ax.imshow(Rho.values, cmap="RdBu_r", vmin=-0.7, vmax=0.7, aspect="auto")
for i in range(Rho.shape[0]):
    for j in range(Rho.shape[1]):
        v = Rho.values[i, j]; ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=6, color="w" if abs(v) > 0.45 else "k")
ax.set_xticks(range(2)); ax.set_xticklabels(GENES, fontstyle="italic"); ax.set_yticks(range(len(MIRS))); ax.set_yticklabels([m.replace("hsa-", "") for m in MIRS])
ax.axhline(4.5, color="w", lw=1.5)
cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03); cb.set_label("Spearman ρ"); cb.set_ticks([-0.6, -0.3, 0, 0.3, 0.6])
ax.set_title(f"miR-200 family and miR-205 vs ZEB ({len(pm)} tumours)", loc="left")
print("e", top, gene, round(rho_e, 3), len(pts)); print("f n", len(pm)); print(Rho.round(3).to_string())
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for ax, l in zip(PANELS, "abcdef"):
    tb = ax._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted())
    fig.text(tb.x0 - 0.01, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for ext in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_methylation_mirna.{ext}"), dpi=600, bbox_inches="tight")
print("saved")
