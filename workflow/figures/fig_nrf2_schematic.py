"""Schematic of the KEAP1-NRF2-CUL3 pathway (thesis v11, Chapter 1), with alteration frequencies in the sequenced cohort.
a, basal state: KEAP1 dimer binds NRF2 (ETGE, DLG), CUL3-RBX1 ubiquitinates NRF2, proteasomal degradation.
b, activated state: NRF2 accumulates, enters the nucleus, binds ARE with sMAF; target-gene groups.
Usage: python fig_nrf2_schematic.py <v11_dir> <out_dir>"""
import sys, os
import pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch, Ellipse, FancyArrowPatch, Circle, Rectangle
from lusc.figstyle import apply_style, OI, GREY, LIGHT

V, OD = sys.argv[1:3]
apply_style(sizes=(8, 7, 6))
S = pd.read_csv(os.path.join(V, "nrf2_label_summary.tsv"), sep="\t").set_index("cohort").loc["sequenced eligible"]
pc = lambda k: f"{100 * S[k] / S['n']:.0f}%"
RED = OI["vermillion"]; KC = "#9ecae1"; NC = "#fdae6b"; CC = "#c7e9c0"; MC = "#dadaeb"
fig, axes = plt.subplots(1, 2, figsize=(7.2, 3.6), gridspec_kw=dict(width_ratios=[0.85, 1.15], wspace=0.04))
for ax in axes: ax.set_xlim(0, 10); ax.set_ylim(0, 7.2); ax.axis("off")
def box(ax, x, y, w, h, fc, txt, fs=6.5, ec=GREY, bold=False, r=0.25):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle=f"round,pad=0.02,rounding_size={r}", fc=fc, ec=ec, lw=0.8))
    ax.text(x + w / 2, y + h / 2, txt, ha="center", va="center", fontsize=fs, fontweight="bold" if bold else None)
def arrow(ax, p, q, c=GREY, ls="-", lw=1.0, cs="arc3"):
    ax.add_patch(FancyArrowPatch(p, q, arrowstyle="-|>", mutation_scale=8, color=c, lw=lw, ls=ls, connectionstyle=cs))
# ---- a basal
ax = axes[0]; ax.text(0.1, 7.0, "a", fontweight="bold", fontsize=8, va="top"); ax.text(0.6, 7.0, "Basal state", fontsize=7.5, va="top")
ax.add_patch(Rectangle((0.2, 0.3), 9.6, 6.2, fc="#f7f7f7", ec=LIGHT, lw=0.6)); ax.text(0.4, 6.2, "Cytoplasm", fontsize=5.8, color=GREY, va="top")
ax.add_patch(Ellipse((3.3, 3.9), 1.85, 1.3, fc=KC, ec=GREY, lw=0.8)); ax.text(3.3, 3.9, "KEAP1", ha="center", va="center", fontsize=6.5, fontweight="bold")
ax.add_patch(Ellipse((5.15, 3.9), 1.85, 1.3, fc=KC, ec=GREY, lw=0.8)); ax.text(5.15, 3.9, "KEAP1", ha="center", va="center", fontsize=6.5, fontweight="bold")
box(ax, 3.2, 5.0, 2.0, 0.65, NC, "NRF2", bold=True)
ax.text(3.25, 4.75, "DLG", fontsize=5.5, ha="right", va="center"); ax.text(5.15, 4.75, "ETGE", fontsize=5.5, ha="left", va="center")
ax.plot([3.35, 3.35], [5.0, 4.55], color=GREY, lw=0.8); ax.plot([5.05, 5.1], [5.0, 4.55], color=GREY, lw=0.8)
box(ax, 3.27, 2.1, 1.9, 0.75, CC, "CUL3–RBX1", fs=6.2, bold=True); ax.plot([4.22, 4.22], [2.85, 3.45], color=GREY, lw=0.9)
for i in range(4): ax.add_patch(Circle((6.0 + 0.32 * i, 5.75 + 0.12 * i), 0.15, fc="#fff7bc", ec=GREY, lw=0.6))
ax.text(7.5, 6.3, "Ubiquitin", fontsize=5.5, ha="center")
arrow(ax, (5.25, 5.35), (6.0, 5.7), cs="arc3,rad=-0.2")
box(ax, 6.4, 1.0, 3.0, 0.9, "#e0e0e0", "26S proteasome\n(NRF2 degraded)", fs=5.8)
arrow(ax, (7.2, 5.6), (7.9, 1.95), cs="arc3,rad=-0.25")
ax.text(1.0, 1.2, "Short NRF2 half-life;\nlow target expression", fontsize=6, color=GREY, va="center")
# ---- b activated
ax = axes[1]; ax.text(0.1, 7.0, "b", fontweight="bold", fontsize=8, va="top"); ax.text(0.6, 7.0, "Stress or somatic alteration", fontsize=7.5, va="top")
ax.add_patch(Rectangle((0.2, 0.3), 9.6, 6.2, fc="#f7f7f7", ec=LIGHT, lw=0.6))
ax.text(0.45, 6.25, f"KEAP1 mutation / deletion ({pc('KEAP1_altered')})", fontsize=5.8, color=RED, va="center")
ax.text(0.45, 5.92, f"CUL3 mutation / deletion ({pc('CUL3_altered')})", fontsize=5.8, color=RED, va="center")
ax.text(0.45, 5.59, f"NFE2L2 DLG/ETGE mutation / amplification ({pc('NFE2L2_altered')})", fontsize=5.8, color=RED, va="center")
ax.add_patch(Ellipse((1.55, 4.1), 1.8, 1.1, fc=KC, ec=GREY, lw=0.8, alpha=0.6)); ax.text(1.55, 4.1, "KEAP1", ha="center", va="center", fontsize=6.5, fontweight="bold")
ax.plot([0.9, 2.2], [3.7, 4.5], color=RED, lw=1.4); ax.plot([0.9, 2.2], [4.5, 3.7], color=RED, lw=1.4)
box(ax, 0.6, 2.5, 1.9, 0.65, CC, "CUL3–RBX1", fs=6.2, bold=True); ax.plot([0.75, 2.35], [2.55, 3.1], color=RED, lw=1.4)
box(ax, 2.75, 3.3, 1.35, 0.6, NC, "NRF2", bold=True)
ax.text(0.45, 1.75, "Not captured by the label:\noxidants and electrophiles,\nKEAP1 methylation, p62,\nNFE2L2 exon-2 deletion", fontsize=5.5, color=GREY, va="top")
ax.add_patch(FancyBboxPatch((4.55, 0.5), 5.1, 4.75, boxstyle="round,pad=0.02,rounding_size=0.5", fc="#ffffff", ec=GREY, lw=0.8, ls="--"))
ax.text(9.5, 5.05, "Nucleus", fontsize=5.8, color=GREY, ha="right", va="top")
arrow(ax, (4.1, 3.75), (4.85, 4.35), c=GREY)
box(ax, 4.9, 4.2, 1.2, 0.5, NC, "NRF2", fs=6, bold=True); box(ax, 6.1, 4.2, 1.1, 0.5, MC, "sMAF", fs=6, bold=True)
ax.add_patch(Rectangle((4.85, 3.95), 3.6, 0.12, fc=GREY, ec="none")); ax.text(8.55, 4.01, "ARE", fontsize=5.8, va="center")
arrow(ax, (6.15, 3.9), (6.15, 3.5), c=GREY)
groups = [("Glutathione", "GCLC GCLM SLC7A11"), ("Thioredoxin", "TXN TXNRD1 SRXN1"), ("NADPH", "G6PD PGD TKT TALDO1 ME1"),
          ("Xenobiotics", "NQO1 AKR1C1–3 AKR1B10"), ("Efflux", "ABCC1–3")]
for i, (g, t) in enumerate(groups):
    y = 3.3 - 0.56 * i
    ax.text(4.85, y, g, fontsize=5.6, fontweight="bold", va="center"); ax.text(4.85, y - 0.24, t, fontsize=5.3, fontstyle="italic", va="center")
for ext in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_nrf2_schematic.{ext}"), dpi=600, bbox_inches="tight")
print("saved")
