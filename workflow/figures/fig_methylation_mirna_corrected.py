"""Figure 3.7 for thesis v11.8: panels a and b redrawn from the corrected odds ratios (stage s49); panels c-f are the vector
artwork of the v7 figure, because drawing them again needs the raw benchmark matrices. Panel d therefore shows the v7 shares
of anticorrelated genes. An independent corrected run (pull request 1) finds the same two microRNAs significant.
Usage: python fig_methylation_mirna_corrected.py <code_repo> <v7_figure.pdf> <out_dir>"""
import os, sys, tempfile
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
import pymupdf

R, OLD, OD = sys.argv[1].rstrip("/") + "/", sys.argv[2], sys.argv[3]
C = pd.read_csv(R + "results/v12/robustness/corrections/methylation_context.tsv", sep="\t"); GA, LO, GREY = "#D55E00", "#0072B2", "#404040"
old = pymupdf.open(stream=open(OLD, "rb").read(), filetype="pdf"); pg = old[0]; W, H = pg.rect.width, pg.rect.height
T = {t: pg.search_for(t)[0] for t in ("CpG-island context of DMPs", "Cis coupling in 329 tumours")}
mpl.rcParams.update({"font.family": "DejaVu Sans", "font.size": 8, "axes.titlesize": 8, "axes.labelsize": 8, "xtick.labelsize": 6, "ytick.labelsize": 6, "pdf.fonttype": 42, "axes.linewidth": 0.6,
                     "xtick.major.width": 0.6, "ytick.major.width": 0.6, "xtick.major.size": 2.5, "ytick.major.size": 2.5, "xtick.minor.width": 0.4, "xtick.minor.size": 1.5})
fig = plt.figure(figsize=(7.2, 8.1)); gs = fig.add_gridspec(3, 2, hspace=0.62, wspace=0.45); PAN = []


def forest(ax, axis, cats, labels, title):
    for dirn, c, off in (("gained", GA, -0.15), ("lost", LO, 0.15)):
        t = C[(C.axis == axis) & (C.direction == dirn)].set_index("category").loc[cats]; y = np.arange(len(cats)) + off
        ax.errorbar(t.OR, y, xerr=[t.OR - t.lo, t.hi - t.OR], fmt="o", ms=3.2, color=c, lw=0.9, label=f"{dirn.capitalize()} ({int(t.n_dmp.sum()):,})")
    ax.axvline(1, color=GREY, lw=0.6, ls="--"); ax.set_xscale("log"); ax.set_xticks([0.1, 0.3, 1, 3, 10]); ax.set_xticklabels(["0.1", "0.3", "1", "3", "10"]); ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_yticks(range(len(cats))); ax.set_yticklabels(labels); ax.set_ylim(len(cats) - 0.5, -0.5); ax.set_xlabel("Odds ratio vs all tested CpGs"); ax.set_title(title, loc="left"); PAN.append(ax)
    for s in ("top", "right"): ax.spines[s].set_visible(False)


a = fig.add_subplot(gs[0, 0]); forest(a, "CpG-island context", ["Island", "Shore", "Shelf", "OpenSea"], ["Island", "Shore", "Shelf", "Open sea"], "CpG-island context of DMPs"); a.legend(frameon=False, fontsize=5.5, loc="center right", bbox_to_anchor=(1.0, 0.6))
forest(fig.add_subplot(gs[0, 1]), "Gene region", ["TSS1500", "TSS200", "5'UTR", "1stExon", "Body", "3'UTR", "Intergenic"], ["TSS1500", "TSS200", "5′UTR", "First exon", "Gene body", "3′UTR", "Intergenic"], "Gene region of DMPs")
for ax in PAN: ax.set_xlim(0.1, 10)
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for ax, l in zip(PAN, "ab"): tb = ax._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted()); fig.text(tb.x0 - 0.01, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
tmp = os.path.join(tempfile.mkdtemp(), "top.pdf"); fig.savefig(tmp); plt.close(fig)
new = pymupdf.open(tmp); n = new[0].search_for("CpG-island context of DMPs")[0]; o = T["CpG-island context of DMPs"]; dx, dy = o.x0 - n.x0, o.y0 - n.y0
cut = T["Cis coupling in 329 tumours"].y0 - 6; out = pymupdf.open(); p = out.new_page(width=W, height=H)
p.show_pdf_page(pymupdf.Rect(0, cut, W, H), old, 0, clip=pymupdf.Rect(0, cut, W, H))
p.show_pdf_page(pymupdf.Rect(0, 0, W, cut), new, 0, clip=pymupdf.Rect(-dx, -dy, W - dx, cut - dy))
out.save(os.path.join(OD, "fig_methylation_mirna.pdf"), garbage=4, deflate=True); p.get_pixmap(dpi=400).save(os.path.join(OD, "fig_methylation_mirna.png")); print("shift", round(dx, 2), round(dy, 2), "page", W, H)
