"""MOFA2 factors, NRF2-pathway alteration and survival (thesis v11, Chapter 5 case study): a, NRF2-alteration effect per factor,
unadjusted and adjusted for ESTIMATE purity and subtype; b, factor 2 by NRF2 status within expression subtypes; c, overall survival
by NRF2-pathway status (Kaplan-Meier, numbers at risk).
Inputs: verification table, v11/mofa_associations.tsv, v11/nrf2_labels.tsv, v11/nrf2_survival.tsv, mofa_factor_atlas.tsv.
Usage: python fig_mofa_nrf2.py <ws> <v11_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from lifelines import KaplanMeierFitter
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC

W, V, OD = sys.argv[1:4]
apply_style(sizes=(8, 7, 6))
R = pd.read_csv(os.path.join(V, "mofa_associations.tsv"), sep="\t")
L = pd.read_csv(os.path.join(V, "nrf2_labels.tsv"), sep="\t", index_col=0)
S = pd.read_csv(os.path.join(V, "nrf2_survival.tsv"), sep="\t").iloc[0]
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
A = pd.read_csv(os.path.join(W, "mofa_factor_atlas.tsv"), sep="\t"); stable = set(A.factor[A.stable_seeds == 9].astype(int))
fig = plt.figure(figsize=(7.2, 3.3))
gs = fig.add_gridspec(1, 3, width_ratios=[0.75, 1.3, 1.05], wspace=0.6)
# a forest
ax = fig.add_subplot(gs[0, 0]); y = np.arange(13)
ax.errorbar(R.diff_SD, y - 0.17, xerr=[R.diff_SD - R.lo, R.hi - R.diff_SD], fmt="o", ms=3, color=GREY, lw=0.8, label="Unadjusted")
ax.errorbar(R.adj_SD, y + 0.17, xerr=[R.adj_SD - R.adj_lo, R.adj_hi - R.adj_SD], fmt="o", ms=3, color=OI["vermillion"], lw=0.8, label="+ purity, subtype")
for i, q in enumerate(R.adj_q):
    if q < 0.05: ax.text(1.32, i + 0.17, "*", va="center", fontsize=8, color=OI["vermillion"])
ax.axvline(0, color="#888", lw=0.6); ax.set_ylim(12.6, -0.6); ax.set_yticks(y); ax.set_yticklabels([f"F{i}" for i in range(1, 14)])
for i in range(13):
    if (i + 1) in stable: ax.get_yticklabels()[i].set_fontweight("bold")
ax.set_xlim(-1.1, 1.45); ax.set_xlabel("Altered vs wild type (SD)")
ax.legend(loc="upper center", bbox_to_anchor=(0.45, -0.17), ncol=1, frameon=False, fontsize=5.5, handletextpad=0.1)
ax.set_title(f"NRF2 alteration (n = {int(R.n.iloc[0])})\n* adjusted q < 0.05", loc="left")
# b factor 2 within subtypes
ax = fig.add_subplot(gs[0, 1]); d = ov.join(L.nrf2_altered).dropna(subset=["nrf2_altered", "subtype"])
order = ["classical", "basal", "primitive", "secretory"]; rng = np.random.default_rng(2); x0 = 0; ticks = []
for st in order:
    for k, (g, c) in enumerate([(0, LIGHT), (1, LUSC[st.capitalize()])]):
        v = d.Factor2[(d.subtype == st) & (d.nrf2_altered == g)].values; xx = x0 + k * 0.42
        ax.scatter(xx + rng.uniform(-0.13, 0.13, len(v)), v, s=3, color=c, lw=0, alpha=0.85, rasterized=True)
        if len(v): ax.plot([xx - 0.16, xx + 0.16], [np.median(v)] * 2, color="k", lw=1)
    ticks.append((x0 + 0.21, f"{st.capitalize()}\n{int(((d.subtype == st) & (d.nrf2_altered == 1)).sum())}/{int((d.subtype == st).sum())}")); x0 += 1.15
ax.set_xticks([t[0] for t in ticks]); ax.set_xticklabels([t[1] for t in ticks], fontsize=5.4)
ax.set_ylabel("Factor 2 score"); ax.set_title("Factor 2 by subtype\n(grey, wild type; altered/total)", loc="left")
# c KM
ax = fig.add_subplot(gs[0, 2]); o = ov.join(L.nrf2_altered); o = o[(o.os_valid == True) & o.nrf2_altered.notna()]
tk = [0, 24, 48, 72, 96, 120]; risk = {}
for g, lab, c in [(0, "Wild type", GREY), (1, "Altered", OI["vermillion"])]:
    x = o[o.nrf2_altered == g]; km = KaplanMeierFitter().fit(x.os_months, x.os_event, label=f"{lab} (n = {len(x)})")
    km.plot_survival_function(ax=ax, ci_show=True, color=c, lw=1.2, ci_alpha=0.12); risk[lab] = [int((x.os_months >= t).sum()) for t in tk]
ax.set_xlim(0, 120); ax.set_ylim(0, 1.02); ax.set_xticks(tk); ax.set_xlabel("Months"); ax.set_ylabel("Overall survival")
ax.legend(loc="upper right", frameon=False, fontsize=5.5)
ax.text(2, 0.04, f"log-rank p = {S.logrank_p:.2f}\nHR (age, stage) {S.hr_adj:.2f} ({S.lo_adj:.2f}–{S.hi_adj:.2f})", fontsize=5.5)
ax.text(-0.10, -0.25, "Number at risk", transform=ax.transAxes, ha="right", fontsize=5.3, fontweight="bold")
for k, (lab, r) in enumerate(risk.items()):
    ax.text(-0.10, -0.31 - 0.065 * k, "Wild type" if k == 0 else "Altered", transform=ax.transAxes, ha="right", fontsize=5.3)
    for t, n in zip(tk, r): ax.text(t / 120, -0.31 - 0.065 * k, str(n), transform=ax.transAxes, ha="center", fontsize=5.3)
ax.set_title(f"Overall survival\n({int(S.n)} patients, {int(S.events)} deaths)", loc="left")
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for ax, l in zip(fig.axes[:3], "abc"):
    tb = ax._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted())
    fig.text(tb.x0 - 0.01, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for ext in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_mofa_nrf2.{ext}"), dpi=600, bbox_inches="tight")
print("saved")
