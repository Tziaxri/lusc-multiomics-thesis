"""MOFA2 factors in the methylation and microRNA views (thesis v11.3, Chapter 4), adapting MOFA2's plot_data_overview and
its feature-annotation views (bioFAM/MOFA2) to this model. The fitted weights were not stored, so non-RNA features are annotated
by their Pearson correlation with the factor scores, the same approach used for genes (Figure 4.2):
CpG M-values (all 5,000 benchmark CpGs, a superset of the 3,371 used for fitting) across the 368 methylation-profiled tumours,
microRNA log2(RPM + 1) (416 precursors expressed in >= 20% of tumours) across the 340 microRNA-profiled tumours.
a, data overview: which of the 494 tumours contributed each view (N) and the number of features fitted (D);
b, Spearman correlation of each factor with three methylome summaries (s38: island hypermethylation, open-sea methylation at
lost DMPs, mean beta); c, factor 3 against the island hypermethylation score; d, CpG-island context of the 100 CpGs most
positively and most negatively correlated with factors 1-3, against all CpGs; e, the microRNAs most correlated with factors 1-3.
Inputs: ws (verification table, scores), benchmark methy/mirna, v11/cpg_annotation.tsv, v113/methylome_scores.tsv,
tumour_annotation.tsv, mofa_factor_atlas.tsv. Usage: python fig_mofa_views.py <ws> <benchmark_dir> <v11_dir> <v113_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from scipy import stats
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC

W, B, V11, V, OD = sys.argv[1:6]
NCPG = sum(1 for _ in open(os.path.join(B, "methy"))) - 1   # v7: CpGs in the benchmark release
NPOLE = 100                                                  # CpGs per factor pole in panel d
apply_style(sizes=(8, 7, 6))
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
FS = [f"Factor{i}" for i in range(1, 14)]; F = ov[FS]
At = pd.read_csv(os.path.join(W, "mofa_factor_atlas.tsv"), sep="\t"); stable = set(At.factor[At.stable_seeds == 9].astype(int))
A = pd.read_csv(os.path.join(V, "tumour_annotation.tsv"), sep="\t", index_col=0)
def bench(f):
    X = pd.read_csv(os.path.join(B, f), sep=r"\s+", index_col=0); X.index = X.index.str.replace('"', ""); X.columns = X.columns.str.replace('"', "")
    st = X.columns.str.split(".").str[3].str[:2]; pt = X.columns.str.replace(".", "-").str[:12]; k = (st == "01") & pd.Index(pt).isin(F.index)
    X = X.loc[:, k].astype(float); X.columns = pt[k]; return X
Mt = bench("methy"); Mv = np.log2((Mt + 1e-3) / (1 - Mt + 1e-3)); Q = np.log2(bench("mirna") + 1); Q = Q[(Q >= 1).mean(1) >= 0.2]
def corr(X, Fs):
    Xz = X.sub(X.mean(1), axis=0).div(X.std(1), axis=0); Fz = (Fs - Fs.mean()) / Fs.std()
    return pd.DataFrame(Xz.values @ Fz.values / (Xz.shape[1] - 1), index=X.index, columns=Fs.columns)
Rm = corr(Mv, F.loc[Mv.columns]); Rq = corr(Q, F.loc[Q.columns])
ann = pd.read_csv(os.path.join(V11, "cpg_annotation.tsv"), sep="\t").set_index("cpg")
isl = ann.Relation_to_Island.fillna("OpenSea").replace({"N_Shore": "Shore", "S_Shore": "Shore", "N_Shelf": "Shelf", "S_Shelf": "Shelf", "": "OpenSea"}).reindex(Rm.index).fillna("OpenSea")
gname = ann.UCSC_RefGene_Name.fillna("").str.split(";").str[0].reindex(Rm.index).fillna("")
Rm.assign(context=isl, gene=gname).to_csv(os.path.join(V, "mofa_cpg_correlations.tsv.gz"), sep="\t", float_format="%.4f")
Rq.to_csv(os.path.join(V, "mofa_mirna_correlations.tsv"), sep="\t", float_format="%.4f")
Sm = pd.read_csv(os.path.join(V, "methylome_scores.tsv"), sep="\t"); Sm = Sm[Sm.tissue == "Tumour"].set_index("patient")
SUMS = [("island_hyper", "Island hypermethylation"), ("opensea_hypo", "Open-sea β at lost DMPs"), ("mean_beta_all", f"Mean β, {NCPG:,} CpGs")]
Rs = pd.DataFrame({lab: [stats.spearmanr(F.loc[Sm.index, f], Sm[c])[0] for f in FS] for c, lab in SUMS}, index=FS).T
fig = plt.figure(figsize=(7.2, 8.2)); G = fig.add_gridspec(3, 2, height_ratios=[0.34, 0.9, 1.0], hspace=0.62, wspace=0.42); P = []
# a data overview
ax = fig.add_subplot(G[0, :]); P.append(ax); order = list(F.index)
has = pd.DataFrame({"RNA": True, "CpG methylation": pd.Index(order).isin(Mv.columns), "microRNA": pd.Index(order).isin(Q.columns)}, index=order)
order = list(has.sort_values(["CpG methylation", "microRNA"], ascending=False).index); has = has.loc[order]
VCOL = {"RNA": OI["blue"], "CpG methylation": OI["green"], "microRNA": OI["orange"]}; D_ = {"RNA": 4000, "CpG methylation": 3371, "microRNA": 324}
for i, v in enumerate(VCOL):
    x = np.where(has[v].values)[0]; ax.barh(i, 1, left=x, height=0.72, color=VCOL[v], lw=0)
    ax.text(len(order) + 6, i, f"N = {int(has[v].sum())}   D = {D_[v]:,}", va="center", fontsize=6)
ax.set_yticks(range(3)); ax.set_yticklabels(list(VCOL)); ax.set_ylim(2.6, -0.6); ax.set_xlim(0, len(order)); ax.set_xticks([0, 100, 200, 300, 400, 494])
ax.set_xlabel(f"Tumours ({len(order)}; {int(has.all(1).sum())} with all three views)"); [ax.spines[s_].set_visible(False) for s_ in ("top", "right")]
ax.set_title("Data overview (MOFA2 plot_data_overview): tumours without a view enter through the others", loc="left")
# b correlation with methylome summaries
ax = fig.add_subplot(G[1, 0]); P.append(ax)
im = ax.imshow(Rs.values, cmap="RdBu_r", vmin=-1, vmax=1, aspect="auto")
for i in range(Rs.shape[0]):
    for j in range(Rs.shape[1]):
        v = Rs.values[i, j]
        if abs(v) >= 0.3: ax.text(j, i, f"{v:.2f}".replace("0.", ".").replace("-.", "−."), ha="center", va="center", fontsize=4.8, color="w" if abs(v) > 0.6 else "k")
ax.set_xticks(range(13)); ax.set_xticklabels([f"F{i}" for i in range(1, 14)], fontsize=5.6)
for i, t in enumerate(ax.get_xticklabels()):
    if i + 1 in stable: t.set_fontweight("bold")
ax.set_yticks(range(3)); ax.set_yticklabels(Rs.index, fontsize=5.8)
cax_b = ax.inset_axes([0.25, -0.2, 0.75, 0.035]); cb = fig.colorbar(im, cax=cax_b, orientation="horizontal"); cb.set_label("Spearman ρ (values shown where |ρ| ≥ 0.3)", fontsize=5.8); cb.ax.tick_params(labelsize=5.5)
ax.set_title(f"Factors vs methylome summaries ({len(Sm)} tumours)", loc="left")
# c factor 3 vs island score
ax = fig.add_subplot(G[1, 1]); P.append(ax); d = Sm.join(F).join(A.subtype)
for k in ["Classical", "Basal", "Secretory", "Primitive"]:
    m = d.subtype == k; ax.scatter(d.Factor3[m], d.island_hyper[m], s=4, color=LUSC[k], alpha=0.65, lw=0, label=k)
r3 = stats.spearmanr(d.Factor3, d.island_hyper)[0]; ax.text(0.97, 0.97, f"ρ = {r3:.2f}\nn = {len(d)}", transform=ax.transAxes, ha="right", va="top", fontsize=6)
ax.set_xlabel("Factor 3 score"); ax.set_ylabel("Island hypermethylation score (β)"); ax.legend(frameon=False, fontsize=5.4, markerscale=1.8, loc="lower left", handletextpad=0.1)
ax.set_title("Factor 3 is the island-hypermethylation axis", loc="left"); [ax.spines[s_].set_visible(False) for s_ in ("top", "right")]
# d CpG context of top-correlated CpGs
ax = fig.add_subplot(G[2, 0]); P.append(ax); CTX = ["Island", "Shore", "Shelf", "OpenSea"]; CC = {"Island": "#1b7837", "Shore": "#7fbf7b", "Shelf": "#d9f0d3", "OpenSea": "#d0d0d0"}
bars = [("All CpGs", isl)]
for f in (1, 2, 3):
    r = Rm[f"Factor{f}"]; bars += [(f"F{f} +", isl[r.nlargest(NPOLE).index]), (f"F{f} −", isl[r.nsmallest(NPOLE).index])]
left = np.zeros(len(bars)); comp = []
for c in CTX:
    v = np.array([100 * (b == c).mean() for _, b in bars]); ax.barh(range(len(bars)), v, left=left, color=CC[c], label={"OpenSea": "Open sea"}.get(c, c), height=0.72); left += v
    comp.append(v)
ax.set_yticks(range(len(bars))); ax.set_yticklabels([b for b, _ in bars], fontsize=6); ax.set_ylim(len(bars) - 0.5, -0.5); ax.set_xlim(0, 100)
ax.set_xlabel("CpGs (%)"); ax.legend(frameon=False, fontsize=5.4, ncol=4, loc="upper center", bbox_to_anchor=(0.45, -0.17), handlelength=1, columnspacing=0.8)
ax.set_title(f"CpG context of the top {NPOLE} CpGs per pole", loc="left"); [ax.spines[s_].set_visible(False) for s_ in ("top", "right")]
# e microRNAs
ax = fig.add_subplot(G[2, 1]); P.append(ax); rows = []
for f in (1, 2, 3):
    r = Rq[f"Factor{f}"]; rows += [(f, m, r[m]) for m in r.nlargest(3).index] + [(f, m, r[m]) for m in r.nsmallest(3).index[::-1]]
y = np.arange(len(rows))
ax.barh(y, [v for _, _, v in rows], color=[OI["vermillion"] if v > 0 else OI["blue"] for _, _, v in rows], height=0.7)
ax.set_yticks(y); ax.set_yticklabels([m.replace("hsa-", "") for _, m, _ in rows], fontsize=5.6); ax.set_ylim(len(rows) - 0.5, -0.5); ax.axvline(0, color=GREY, lw=0.6)
for k in (6, 12): ax.axhline(k - 0.5, color=LIGHT, lw=0.6, ls="--")
for k, f in enumerate((1, 2, 3)): ax.text(1.02, 2.5 + 6 * k, f"Factor {f}", transform=ax.get_yaxis_transform(), va="center", fontsize=6, rotation=270, fontweight="bold" if f in stable else None)
ax.set_xlim(-0.65, 0.65); ax.set_xlabel(f"Pearson r with factor score ({Q.shape[1]} tumours)")
ax.set_title("microRNAs most correlated with factors 1–3", loc="left"); [ax.spines[s_].set_visible(False) for s_ in ("top", "right")]
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for a_, l in zip(P, "abcde"):
    tb = a_._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted()); fig.text(tb.x0 - 0.012, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for e in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_mofa_views.{e}"), dpi=600, bbox_inches="tight")
print("views", has.sum().to_dict(), "| all three", int(has.all(1).sum()))
print(Rs.round(2).to_string())
print("context %:", {b: dict(zip(CTX, [round(float(c[i]), 0) for c in comp])) for i, (b, _) in enumerate(bars)})
print("miRNA:", [(f, m.replace('hsa-', ''), round(v, 2)) for f, m, v in rows])
print("top CpGs F2-, F3-:", [(c, gname[c]) for c in Rm.Factor2.nsmallest(5).index], [(c, gname[c]) for c in Rm.Factor3.nsmallest(5).index])
