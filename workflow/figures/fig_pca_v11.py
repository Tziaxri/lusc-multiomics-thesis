"""Principal component analysis of the benchmark views (thesis v11, Chapter 3): a, RNA tumours and normals; b-c, RNA tumours by
expression subtype and by NRF2-pathway status; d, methylation (autosomal CpGs, M-values) tumours and normals.
Inputs: benchmark exp / methy matrices, verification table, v11/nrf2_labels.tsv, v11/cpg_annotation.tsv.
Usage: python fig_pca_v11.py <ws> <benchmark_dir> <v11_dir> <out_dir>"""
import sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_auc_score
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC, TISSUE

W, B, V, OD = sys.argv[1:5]
apply_style(sizes=(8, 7, 6))
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t")
ov.index = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").patient
L = pd.read_csv(os.path.join(V, "nrf2_labels.tsv"), sep="\t", index_col=0)

def pca(X, n=5000):
    v = X.var(1).sort_values(ascending=False).index[:n]; Z = X.loc[v].T; Z = (Z - Z.mean()) / Z.std().replace(0, 1)
    U, S, Vt = np.linalg.svd(Z.values, full_matrices=False); return pd.DataFrame(U[:, :2] * S[:2], index=Z.index, columns=["PC1", "PC2"]), S ** 2 / (S ** 2).sum()

R = pd.read_csv(os.path.join(B, "exp"), sep=r"\s+", index_col=0)
R = R[~R.index.str.startswith("?|")]; st = R.columns.str.split(".").str[3].str[:2]
pid = R.columns.str.replace(".", "-").str[:12]
keep = ((st == "01") & pid.isin(ov.index)) | (st == "11")
R = R.loc[:, keep]; tis = np.where(st[keep] == "01", "Tumour", "Normal"); R = np.log2(R[((R >= 1).mean(1) >= 0.2)] + 1)
pa, va = pca(R)
Rt = R.loc[:, tis == "Tumour"]; Rt.columns = Rt.columns.str.replace(".", "-").str[:12]
pt, vt = pca(Rt); sub = ov.subtype.reindex(pt.index).str.capitalize(); nrf = L.nrf2_altered.reindex(pt.index)
M = pd.read_csv(os.path.join(B, "methy"), sep=r"\s+", index_col=0)
ann = pd.read_csv(os.path.join(V, "cpg_annotation.tsv"), sep="\t").set_index("cpg")
auto = ann.index[~ann.chr.isin(["chrX", "chrY"])]
M = M.loc[M.index.intersection(auto)]; mst = M.columns.str.split(".").str[3].str[:2]; mpid = M.columns.str.replace(".", "-").str[:12]
mk = ((mst == "01") & mpid.isin(ov.index)) | (mst == "11"); M = M.loc[:, mk]; mtis = np.where(mst[mk] == "01", "Tumour", "Normal")
eps = 1e-3; Mv = np.log2((M + eps) / (1 - M + eps)); pm, vm = pca(Mv, n=len(Mv))

fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.25), gridspec_kw=dict(wspace=0.45))
def sc(ax, P, groups, cols, title, ve):
    for g, c in cols.items():
        m = (groups == g)
        if g == "Not profiled":   # tumours without mutation calls: open markers, distinct from wild type
            ax.scatter(P.PC1[m], P.PC2[m], s=7, facecolors="none", edgecolors=c, lw=0.5, label=f"{g} ({int(m.sum())})", rasterized=True)
            continue
        ax.scatter(P.PC1[m], P.PC2[m], s=4 if g != "Normal" else 7, color=c, lw=0, alpha=0.8, label=f"{g} ({int(m.sum())})", rasterized=True)
    ax.set_xlabel(f"PC1 ({100 * ve[0]:.1f}%)"); ax.set_ylabel(f"PC2 ({100 * ve[1]:.1f}%)"); ax.set_xticks([]); ax.set_yticks([])
    ax.set_title(title, loc="left"); ax.legend(frameon=False, fontsize=5.3, markerscale=1.8, handletextpad=0.1, loc="upper left", bbox_to_anchor=(-0.02, -0.12), ncol=2, columnspacing=0.6)
sc(axes[0], pa, np.array(tis), {"Tumour": TISSUE["Tumour"], "Normal": TISSUE["Normal"]}, "RNA", va)
sc(axes[1], pt, sub.values, {k: LUSC[k] for k in ["Classical", "Basal", "Primitive", "Secretory"]}, "RNA tumours", vt)
g = np.where(nrf == 1, "Altered", np.where(nrf == 0, "Wild type", "Not profiled"))
sc(axes[2], pt, g, {"Wild type": LIGHT, "Altered": OI["vermillion"], "Not profiled": "#000000"}, "RNA: NRF2 status", vt)
sc(axes[3], pm, np.array(mtis), {"Tumour": TISSUE["Tumour"], "Normal": TISSUE["Normal"]}, "Methylation", vm)
fig.canvas.draw(); rr = fig.canvas.get_renderer()
for ax, l in zip(axes, "abcd"):
    tb = ax._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted())
    fig.text(tb.x0 - 0.008, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OD, f"fig_pca_v11.{ext}"), dpi=600, bbox_inches="tight")
m = nrf.notna()
print("RNA all: n", R.shape[1], "PC1/2 %", np.round(100 * va[:2], 1), "| tumour PC1/2 %", np.round(100 * vt[:2], 1), "n", len(pt),
      "| meth n", M.shape[1], "CpGs", M.shape[0], "PC1/2 %", np.round(100 * vm[:2], 1))
print("AUC NRF2 vs tumour PC1", round(roc_auc_score(nrf[m], pt.PC1[m]), 3), "PC2", round(roc_auc_score(nrf[m], pt.PC2[m]), 3))
print("tissue separation PC1 AUC RNA", round(roc_auc_score(np.array(tis) == "Tumour", pa.PC1), 3), "meth", round(roc_auc_score(np.array(mtis) == "Tumour", pm.PC1), 3))
