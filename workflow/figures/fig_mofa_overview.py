"""MOFA2 overview (thesis v11, Chapter 4): a, variance explained per view and seed stability; b, factor associations with subtype,
clinical covariates, purity and overall survival (stage s34); c, Spearman correlation of factors with PROGENy pathway activities.
Inputs: mofa_factor_atlas.tsv, v11/mofa_covariates.tsv, v11/mofa_progeny_rho.tsv.
Usage: python fig_mofa_overview.py <ws> <v11_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from lusc.figstyle import apply_style, OI, GREY, LIGHT

W, V, OD = sys.argv[1:4]
apply_style(sizes=(8, 7, 6))
A = pd.read_csv(os.path.join(W, "mofa_factor_atlas.tsv"), sep="\t").sort_values("factor")
T = pd.read_csv(os.path.join(V, "mofa_covariates.tsv"), sep="\t")
P = pd.read_csv(os.path.join(V, "mofa_progeny_rho.tsv"), sep="\t", index_col=0)
stable = set(A.factor[A.stable_seeds == 9].astype(int))
F = [f"Factor{k}" for k in range(1, 14)]
fig = plt.figure(figsize=(7.2, 6.6))
gs = fig.add_gridspec(2, 2, width_ratios=[0.55, 1.45], height_ratios=[1, 0.95], hspace=0.45, wspace=0.35)
# a variance + seeds
ax = fig.add_subplot(gs[0, 0]); Vm = A[["mrna", "methylation", "mirna"]].values
ax.imshow(Vm, cmap="Blues", vmin=0, vmax=13, aspect="auto")
for i in range(13):
    for j in range(3): ax.text(j, i, f"{Vm[i, j]:.1f}", ha="center", va="center", fontsize=5.5, color="w" if Vm[i, j] > 8 else "k")
    ax.text(3.0, i, f"{int(A.stable_seeds.iloc[i])}/9", ha="left", va="center", fontsize=5.5, fontweight="bold" if int(A.factor.iloc[i]) in stable else None)
ax.set_xticks([0, 1, 2, 3.4]); ax.set_xticklabels(["RNA", "CpG", "miRNA", "Seeds"], fontsize=6); ax.set_xlim(-0.5, 3.9)
ax.set_yticks(range(13)); ax.set_yticklabels([f"F{int(f)}" for f in A.factor])
for i, f in enumerate(A.factor):
    if int(f) in stable: ax.get_yticklabels()[i].set_fontweight("bold")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.set_title("Variance explained (%)\nand seed stability", loc="left")
# b covariates
ax = fig.add_subplot(gs[0, 1])
ROWS = ["Subtype", "ESTIMATE purity", "Stage", "Age", "Sex (male vs female)", "Pack-years", "OS (adjusted HR per SD)"]
LAB = ["Subtype (η²)", "Purity (ρ)", "Stage (ρ)", "Age (ρ)", "Sex (r, male)", "Pack-years (ρ)", "OS HR per SD"]
E = T.pivot(index="covariate", columns="factor", values="effect").loc[ROWS, F]; Q = T.pivot(index="covariate", columns="factor", values="q").loc[ROWS, F]
C = E.copy(); C.loc["OS (adjusted HR per SD)"] = np.log2(E.loc["OS (adjusted HR per SD)"]) * 2.5
im = ax.imshow(C.values.astype(float), cmap="RdBu_r", vmin=-0.8, vmax=0.8, aspect="auto")
for i, r in enumerate(ROWS):
    for j, f in enumerate(F):
        v, q = E.loc[r, f], Q.loc[r, f]
        txt = f"{v:.2f}" if r != "Subtype" else f"{v:.2f}"
        ax.text(j, i, txt + ("*" if q < 0.05 else ""), ha="center", va="center", fontsize=5, color="w" if abs(C.loc[r, f]) > 0.55 else "k",
                fontweight="bold" if q < 0.05 else None)
ax.set_xticks(range(13)); ax.set_xticklabels([f"F{k}" for k in range(1, 14)])
for j in range(13):
    if (j + 1) in stable: ax.get_xticklabels()[j].set_fontweight("bold")
ax.set_yticks(range(len(ROWS))); ax.set_yticklabels(LAB, fontsize=6)
ax.set_title(f"Factor associations ({int(T.n.max())} tumours; * BH q < 0.05 across factors)", loc="left")   # v7: n from s34
# c PROGENy
ax = fig.add_subplot(gs[1, :])
im2 = ax.imshow(P.values, cmap="RdBu_r", vmin=-0.7, vmax=0.7, aspect="auto")
for i in range(P.shape[0]):
    for j in range(P.shape[1]):
        if abs(P.values[i, j]) >= 0.4: ax.text(j, i, f"{P.values[i, j]:.2f}", ha="center", va="center", fontsize=5, color="w" if abs(P.values[i, j]) > 0.55 else "k")
ax.set_xticks(range(13)); ax.set_xticklabels([c.replace("Factor", "F") for c in P.columns])
for j, f in enumerate(P.columns):
    if int(f.replace("Factor", "")) in stable: ax.get_xticklabels()[j].set_fontweight("bold")
ax.set_yticks(range(P.shape[0])); ax.set_yticklabels([p.replace("TGFb", "TGF-β").replace("Trail", "TRAIL").replace("NFkB", "NF-κB").replace("TNFa", "TNF-α") for p in P.index], fontsize=6)
cb = fig.colorbar(im2, ax=ax, fraction=0.02, pad=0.01); cb.set_label("Spearman ρ")
ax.set_title("PROGENy pathway activity vs factor scores (values shown where |ρ| ≥ 0.4)", loc="left")
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for ax, l in zip(fig.axes[:3], "abc"):
    tb = ax._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted())
    fig.text(tb.x0 - 0.01, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for ext in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_mofa_overview.{ext}"), dpi=600, bbox_inches="tight")
print("saved")
