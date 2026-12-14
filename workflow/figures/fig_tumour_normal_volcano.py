"""Paired tumour-normal contrasts (thesis v11.2, Chapter 3): volcano plots for RNA, CpG methylation and microRNA.
Thresholds: FDR < 0.05 and |log2FC| >= 1 (RNA, microRNA) or |delta beta| >= 0.2 (CpGs). Counts printed in each panel are
computed from the same tables as the text (stage s18 for RNA and microRNA; the paired methylation table for CpGs).
Inputs: <de_s18>/paired_limma_trend_{RNA,miRNA}.tsv, DMP_tumour_vs_normal_paired_limma.csv.
Usage: python fig_tumour_normal_volcano.py <de_s18_dir> <dmp_csv> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from lusc.figstyle import apply_style, OI, GREY, LIGHT

DE, DMP, OD = sys.argv[1:4]
# v7: pair counts from the inputs manifest of s35 (optional 4th argument)
_M = pd.read_csv(sys.argv[4], sep="\t").set_index("quantity").value if len(sys.argv) > 4 else {"RNA pairs": 51, "CpG pairs": 40, "microRNA pairs": 45}
NP_RNA, NP_CPG, NP_MIR = (int(_M[k]) for k in ("RNA pairs", "CpG pairs", "microRNA pairs"))
apply_style(sizes=(8, 7, 6))
UP, DN = OI["vermillion"], OI["blue"]
rna = pd.read_csv(os.path.join(DE, "paired_limma_trend_RNA.tsv"), sep="\t", index_col=0); rna.index = rna.index.str.split("|").str[0]
mir = pd.read_csv(os.path.join(DE, "paired_limma_trend_miRNA.tsv"), sep="\t", index_col=0)
dm = pd.read_csv(DMP, index_col=0)
spec = [(rna, "logFC", 1, f"RNA, {NP_RNA} pairs", "$\\log_2$ fold change (tumour vs normal)", ("up", "down"),
         {"KRT6A": (4, 2), "KRT5": (4, 2), "TP63": (4, -8), "SOX2": (4, 3), "SFTPC": (-6, 4), "AGER": (-8, 4)}),
        (dm, "delta_beta", 0.2, f"CpGs, {NP_CPG} pairs", "Δβ (tumour − normal)", ("gained", "lost"), {}),
        (mir, "logFC", 1, f"microRNA precursors, {NP_MIR} pairs", "$\\log_2$ fold change (tumour vs normal)", ("up", "down"),
         {"hsa-mir-205": (-24, 4), "hsa-mir-210": (4, 2), "hsa-mir-144": (4, 3), "hsa-mir-486": (4, -6)})]
fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.7), gridspec_kw=dict(wspace=0.42))
counts = {}
for ax, (D, x, thr, title, xl, words, lab) in zip(axes, spec):
    q = D["adj.P.Val"]; y = -np.log10(q.clip(lower=1e-300))
    up = (q < 0.05) & (D[x] >= thr); dn = (q < 0.05) & (D[x] <= -thr); ns = ~(up | dn)
    ax.scatter(D[x][ns], y[ns], s=2, color=LIGHT, lw=0, rasterized=True)
    ax.scatter(D[x][up], y[up], s=2, color=UP, lw=0, rasterized=True)
    ax.scatter(D[x][dn], y[dn], s=2, color=DN, lw=0, rasterized=True)
    ax.axhline(-np.log10(0.05), ls="--", lw=0.5, color=GREY); [ax.axvline(s * thr, ls="--", lw=0.5, color=GREY) for s in (-1, 1)]
    for g, off in lab.items():
        if g in D.index:
            r = D.loc[g]; r = r.iloc[0] if isinstance(r, pd.DataFrame) else r
            ax.annotate(g.replace("hsa-", ""), (r[x], -np.log10(max(r["adj.P.Val"], 1e-300))), xytext=off, textcoords="offset points",
                        fontsize=6, fontstyle="italic" if not g.startswith("hsa-") else "normal", ha="right" if off[0] < 0 else "left")
    ax.text(0.98, 0.02, f"{int(up.sum()):,} {words[0]}", transform=ax.transAxes, ha="right", va="bottom", fontsize=6, color=UP)
    ax.text(0.02, 0.02, f"{int(dn.sum()):,} {words[1]}", transform=ax.transAxes, ha="left", va="bottom", fontsize=6, color=DN)
    ax.set_title(title, loc="left"); ax.set_xlabel(xl); ax.margins(x=0.06, y=0.06)
    for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
    counts[title] = (len(D), int(up.sum()), int(dn.sum()))
axes[0].set_ylabel("$-\\log_{10}$ FDR")
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for ax, l in zip(axes, "abc"):
    tb = ax._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted())
    fig.text(tb.x0 - 0.012, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for e in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_tumour_normal_volcano.{e}"), dpi=600, bbox_inches="tight")
print(counts)
