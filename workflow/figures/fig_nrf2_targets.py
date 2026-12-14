"""NRF2 target expression by alteration status (thesis v11, Chapter 3).
a, z-scored expression of 19 canonical NRF2 targets (Rojo de la Vega 2018; Taguchi 2017) in sequenced tumours ordered by
expression subtype and NRF2 status; b, canonical target score (mean z) by status within subtypes with AUROC; c, NFE2L2 and
KEAP1 mRNA by alteration category. Writes nrf2_target_score.tsv and nrf2_target_score_stats.tsv to <v11_dir>.
Usage: python fig_nrf2_targets.py <ws> <rna_parquet> <v11_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy.stats import mannwhitneyu
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC

W, RNA, V, OD = sys.argv[1:5]
apply_style(sizes=(8, 7, 6))
TARGETS = ["GCLC", "GCLM", "SLC7A11", "TXN", "TXNRD1", "SRXN1", "G6PD", "PGD", "TKT", "TALDO1", "ME1",
           "NQO1", "AKR1C1", "AKR1C2", "AKR1C3", "AKR1B10", "ABCC1", "ABCC2", "ABCC3"]
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
L = pd.read_csv(os.path.join(V, "nrf2_labels.tsv"), sep="\t", index_col=0)
X = pd.read_parquet(RNA); X.index = X.index.str.replace(".", "-").str[:12]
X.columns = [c.split("|")[0] for c in X.columns]; X = X.loc[:, ~X.columns.duplicated()]
st = L.nrf2_altered
st = st.dropna().astype(int); pts = st.index.intersection(X.index).intersection(ov.index)
st = st[pts]; sub = ov.subtype.reindex(pts).str.capitalize()
G = [g for g in TARGETS if g in X.columns]; Z = X.loc[pts, G]; Z = (Z - Z.mean()) / Z.std()
score = Z.mean(axis=1)
def cat(p):
    r = L.loc[p]
    if st[p] == 0: return "Wild type"
    if r.NFE2L2_alt == 1: return "NFE2L2 mut" if isinstance(r.NFE2L2_mut, str) and r.NFE2L2_mut else "NFE2L2 amp"
    return "KEAP1" if r.KEAP1_alt == 1 else "CUL3"
cats = pd.Series({p: cat(p) for p in pts})
out = pd.DataFrame({"nrf2": st, "subtype": sub, "category": cats, "score": score}); out.to_csv(os.path.join(V, "nrf2_target_score.tsv"), sep="\t")
rows = []
for s_ in ["All"] + sorted(sub.dropna().unique()):
    d = out if s_ == "All" else out[out.subtype == s_]
    a, w = d.score[d.nrf2 == 1], d.score[d.nrf2 == 0]
    if len(a) and len(w):
        u, p = mannwhitneyu(a, w); rows.append((s_, len(a), len(w), u / (len(a) * len(w)), p, a.median() - w.median()))
S = pd.DataFrame(rows, columns=["subtype", "n_altered", "n_wt", "AUROC", "p", "median_diff"]); S.to_csv(os.path.join(V, "nrf2_target_score_stats.tsv"), sep="\t", index=False)
print(S.round(4).to_string())
# --- figure
fig = plt.figure(figsize=(7.2, 6.2)); gs = fig.add_gridspec(2, 2, height_ratios=[1.15, 1], hspace=0.42, wspace=0.35)
ORD = ["Classical", "Primitive", "Basal", "Secretory"]
order = out.dropna(subset=["subtype"]).assign(o=lambda d: d.subtype.map({k: i for i, k in enumerate(ORD)})).sort_values(["o", "nrf2", "score"], ascending=[True, False, False]).index
gsa = gs[0, :].subgridspec(3, 1, height_ratios=[0.06, 0.06, 1], hspace=0.05)
ax0 = fig.add_subplot(gsa[0]); ax1 = fig.add_subplot(gsa[1]); ax = fig.add_subplot(gsa[2])
from matplotlib.colors import ListedColormap
ax0.imshow([[ORD.index(s) for s in out.loc[order, "subtype"]]], aspect="auto", cmap=ListedColormap([LUSC[k] for k in ORD]), vmin=0, vmax=3, interpolation="nearest")
ax1.imshow([out.loc[order, "nrf2"].values], aspect="auto", cmap=ListedColormap(["#f0f0f0", "k"]), vmin=0, vmax=1, interpolation="nearest")
for a_, t in ((ax0, "Subtype"), (ax1, "NRF2 altered")):
    a_.set_xticks([]); a_.set_yticks([0]); a_.set_yticklabels([t], fontsize=6)
    for s in a_.spines.values(): s.set_visible(False)
im = ax.imshow(Z.loc[order].T.clip(-2.5, 2.5), aspect="auto", cmap="RdBu_r", vmin=-2.5, vmax=2.5, interpolation="nearest")
ax.set_yticks(range(len(G))); ax.set_yticklabels(G, fontsize=5.6, fontstyle="italic"); ax.set_xticks([])
ax.set_xlabel(f"{len(order)} sequenced tumours, ordered by subtype, NRF2 status and target score")
b = 0
for k in ORD:
    n = (out.loc[order, "subtype"] == k).sum(); ax0.text(b + n / 2, -0.9, f"{k} ({n})", ha="center", va="bottom", fontsize=6); b += n
    for a_ in (ax, ax0, ax1): a_.axvline(b - 0.5, color="w", lw=1.2)
cb = fig.colorbar(im, ax=[ax, ax0, ax1], fraction=0.015, pad=0.01); cb.set_label("z-score", fontsize=6); cb.ax.tick_params(labelsize=5.5)
ax0.text(-0.06, 1.8, "a", transform=ax0.transAxes, fontweight="bold", fontsize=8)
# b
ax = fig.add_subplot(gs[1, 0]); rng = np.random.default_rng(3)
for i, k in enumerate(ORD):
    for j, (v, c) in enumerate(((0, LIGHT), (1, OI["vermillion"]))):
        y = out[(out.subtype == k) & (out.nrf2 == v)].score; x = i + (j - 0.5) * 0.36
        ax.scatter(x + rng.uniform(-0.1, 0.1, len(y)), y, s=4, color=c if v else GREY, alpha=0.5 if v else 0.35, lw=0)
        if len(y): ax.plot([x - 0.14, x + 0.14], [y.median()] * 2, color="k", lw=1.2)
    r = S[S.subtype == k]
    if len(r): ax.text(i, ax.get_ylim()[1] if False else 2.25, f"AUROC {r.AUROC.iloc[0]:.2f}\n{int(r.n_altered.iloc[0])}/{int(r.n_altered.iloc[0] + r.n_wt.iloc[0])}", ha="center", fontsize=5.5)
ax.set_xticks(range(4)); ax.set_xticklabels(ORD); ax.set_ylabel(f"Canonical NRF2 target score\n(mean z of {len(G)} genes)"); ax.set_ylim(-1.6, 2.8)
ax.scatter([], [], color=GREY, s=8, label="Wild type"); ax.scatter([], [], color=OI["vermillion"], s=8, label="Altered"); ax.legend(frameon=False, fontsize=5.5, loc="center", ncol=2, bbox_to_anchor=(0.5, 1.07))
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.text(-0.22, 1.04, "b", transform=ax.transAxes, fontweight="bold", fontsize=8)
# c NFE2L2 / KEAP1 mRNA by category
ax = fig.add_subplot(gs[1, 1]); CO = ["Wild type", "NFE2L2 mut", "NFE2L2 amp", "KEAP1", "CUL3"]
for gi, (g, off, c) in enumerate((("NFE2L2", -0.18, OI["orange"]), ("KEAP1", 0.18, OI["blue"]))):
    if g not in X.columns: continue
    e = X.loc[pts, g]; e = (e - e[cats == "Wild type"].mean()) / e[cats == "Wild type"].std()
    for i, k in enumerate(CO):
        y = e[cats == k]
        ax.scatter(i + off + rng.uniform(-0.07, 0.07, len(y)), y, s=4, color=c, alpha=0.45, lw=0)
        if len(y): ax.plot([i + off - 0.11, i + off + 0.11], [y.median()] * 2, color="k", lw=1.2)
    ax.scatter([], [], color=c, s=8, label=g)
ax.set_xticks(range(5)); ax.set_xticklabels([k.replace(" ", "\n") + f"\n({(cats == k).sum()})" for k in CO], fontsize=5.6)
ax.axhline(0, color=LIGHT, lw=0.6); ax.set_ylabel("mRNA (z relative to wild type)"); ax.legend(frameon=False, fontsize=5.5, loc="upper left")
for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
ax.text(-0.18, 1.04, "c", transform=ax.transAxes, fontweight="bold", fontsize=8)
for ext in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_nrf2_targets.{ext}"), dpi=600, bbox_inches="tight")
print("saved; categories", cats.value_counts().to_dict(), "genes", len(G))
