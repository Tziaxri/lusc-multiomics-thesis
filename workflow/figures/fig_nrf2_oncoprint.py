"""NRF2-pathway alteration landscape (thesis v11 Figure 3.x): oncoprint of NFE2L2/KEAP1/CUL3 in the 476 sequenced tumours,
NFE2L2 variant positions along the protein, and alteration prevalence by expression subtype.
Inputs: v11/nrf2_labels.tsv (stage s23), verification table (subtype). Usage: python fig_nrf2_oncoprint.py <ws> <labels_dir> <out_dir>"""
import sys, os, re
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import Rectangle
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC

W, LD, OD = sys.argv[1:4]
apply_style(sizes=(8, 7, 6))
L = pd.read_csv(os.path.join(LD, "nrf2_labels.tsv"), sep="\t", index_col=0).fillna({c: "" for c in ["NFE2L2_mut", "KEAP1_mut", "CUL3_mut", "NFE2L2_cna", "KEAP1_cna", "CUL3_cna", "NFE2L2_prot", "KEAP1_prot", "CUL3_prot"]})
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
S = L[L.profiled == True].copy(); genes = ["NFE2L2", "KEAP1", "CUL3"]
TYPE_COL = {"Missense": OI["green"], "In-frame": OI["orange"], "Truncating": "#222222", "Splice": OI["purple"],
            "Amplification": OI["vermillion"], "Deep deletion": OI["blue"]}
def mtype(s):
    if not s: return None
    if "Missense" in s: return "Missense"
    if "In_Frame" in s: return "In-frame"
    if "Splice" in s: return "Splice"
    return "Truncating"
A = S[S.nrf2_altered == 1].copy()
key = [A[f"{g}_alt"] for g in genes]
A = A.assign(k0=key[0], k1=key[1], k2=key[2]).sort_values(["k0", "k1", "k2"], ascending=False)

fig = plt.figure(figsize=(7.2, 4.3))
gs = fig.add_gridspec(2, 2, height_ratios=[1, 1.15], width_ratios=[1.6, 1], hspace=0.65, wspace=0.35)
ax = fig.add_subplot(gs[0, :]); n = len(A)
for j, (p, r) in enumerate(A.iterrows()):
    for i, g in enumerate(genes):
        y = len(genes) - 1 - i
        ax.add_patch(Rectangle((j, y + 0.05), 0.9, 0.9, color="#ececec", lw=0))
        if r[f"{g}_cna"]:
            ax.add_patch(Rectangle((j, y + 0.05), 0.9, 0.9, color=TYPE_COL["Amplification" if g == "NFE2L2" else "Deep deletion"], lw=0))
        t = mtype(r[f"{g}_mut"])
        if t: ax.add_patch(Rectangle((j, y + 0.32), 0.9, 0.36, color=TYPE_COL[t], lw=0))
ax.set_xlim(0, n); ax.set_ylim(0, 3); ax.set_yticks([2.5, 1.5, 0.5]); ax.set_xticks([])
ax.set_yticklabels([f"{g}  {int(S[f'{g}_alt'].sum())} ({100 * S[f'{g}_alt'].mean():.0f}%)" for g in genes], fontstyle="italic")
for s in ax.spines.values(): s.set_visible(False)
ax.set_title(f"NRF2-pathway alterations in {int(S.nrf2_altered.sum())} of {len(S)} sequenced tumours "
             f"({100 * S.nrf2_altered.mean():.1f}%); 331 wild-type tumours not shown", loc="left")
h = [Rectangle((0, 0), 1, 1, color=c) for c in TYPE_COL.values()]
ax.legend(h, TYPE_COL.keys(), ncol=6, loc="upper left", bbox_to_anchor=(0, -0.02), frameon=False, fontsize=6, handlelength=1)
# b: NFE2L2 variant positions
ax = fig.add_subplot(gs[1, 0])
pos = []
for s_ in S.NFE2L2_prot:
    for v in str(s_).split(";"):
        m = re.match(r"[A-Z*]?(\d+)", v)
        if v and m: pos.append(int(m.group(1)))
pos = pd.Series(pos).value_counts().sort_index()
ax.vlines(pos.index, 0, pos.values, color=OI["green"], lw=1); ax.scatter(pos.index, pos.values, s=10, color=OI["green"], zorder=3)
for lo, hi, lab in [(24, 34, "DLG"), (75, 82, "ETGE")]:
    ax.axvspan(lo, hi, color=OI["orange"], alpha=0.25, lw=0); ax.text((lo + hi) / 2, pos.max() * 1.08, lab, ha="center", fontsize=6)
ax.set_xlim(0, 120); ax.set_ylim(0, pos.max() * 1.25); ax.set_xlabel("NFE2L2 codon (Neh2 domain, 1–97)"); ax.set_ylabel("Variants")
ax.set_title(f"NFE2L2: {int(pos.sum())} variants at {len(pos)} codons,\nclustered in the KEAP1-binding motifs", loc="left")
# c: prevalence by subtype
ax = fig.add_subplot(gs[1, 1]); st = ov.subtype.str.capitalize().reindex(S.index)
order = ["Classical", "Basal", "Primitive", "Secretory"]
fr = [S.nrf2_altered[st == s].mean() for s in order]; nn = [int((st == s).sum()) for s in order]
ax.bar(range(4), fr, color=[LUSC[s] for s in order])
for i, (f, k) in enumerate(zip(fr, nn)): ax.text(i, f + 0.015, f"{100 * f:.0f}%\n(n={k})", ha="center", fontsize=6)
ax.set_xticks(range(4)); ax.set_xticklabels(order); ax.set_ylim(0, 0.75); ax.set_ylabel("Fraction altered")
ax.set_title("Alterations concentrate\nin classical tumours", loc="left")
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for ax, l in zip(fig.axes, "abc"):
    tb = ax._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted())
    fig.text(tb.x0 - 0.01, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OD, f"fig_nrf2_oncoprint.{ext}"), dpi=600, bbox_inches="tight")
