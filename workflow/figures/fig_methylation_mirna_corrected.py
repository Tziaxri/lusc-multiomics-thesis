"""Figure on methylation context, cis coupling and microRNA targets with the corrected values (thesis v11.9, Section 3.5; Figure 3.7).
a, CpG-island context and b, gene region of gained and lost CpGs, odds ratio vs the remaining tested CpGs (stage s49); c, Spearman correlation of
each gene-annotated CpG with its gene (stage s32); d, excess of anticorrelated predicted targets per microRNA, all correlations recomputed
(stage s50); e, the strongest promoter pair; f, the miR-200 family and mir-205 against ZEB1 and ZEB2. All panels are drawn from tables and the
benchmark matrices; the v11.8 version reused the vector artwork of v7 for panels c-f. fig_methylation_mirna.py draws the v7 values.
Usage: python fig_methylation_mirna_corrected.py <code_repo> <bench_data> <out_dir>"""
import os, sys
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
from scipy.stats import gaussian_kde, spearmanr
from lusc.figstyle import apply_style, thesis_figure, panel_letters, gene, signed, OI, GREY, LIGHT

V, BD, OD = sys.argv[1].rstrip("/") + "/results/v12/", *sys.argv[2:4]
rd = lambda p, **k: pd.read_csv(p, sep="\t", **k)
C = rd(V + "robustness/corrections/methylation_context.tsv"); K = rd(V + "robustness/corrections/mirna_target_control.tsv"); X = rd(V + "omics/methylation_cis.tsv", index_col=0)
R, Q, M = (rd(os.path.join(BD, f), index_col=0) for f in ("rna_log2rsem.tsv.gz", "mirna_log2.tsv.gz", "methylation_mvalues.tsv.gz")); N = len(R)
assert list(R.index) == list(Q.index) == list(M.index)
apply_style(sizes=(8, 7, 6.5)); GA, LO = OI["vermillion"], OI["blue"]
fig, box = thesis_figure(6.75); P = []


def forest(ax, axis, cats, labels):
    for dirn, c, off, mk in (("gained", GA, -0.16, "o"), ("lost", LO, 0.16, "s")):
        t = C[(C.axis == axis) & (C.direction == dirn)].set_index("category").loc[cats]; y = np.arange(len(cats)) + off
        ax.errorbar(t.OR, y, xerr=[t.OR - t.lo, t.hi - t.OR], fmt=mk, ms=3.2, color=c, lw=0.9, capsize=0, label=f"{dirn.capitalize()} ({int(t.n_dmp.sum()):,})")
    ax.axvline(1, color=GREY, lw=0.6, ls="--"); ax.set_xscale("log"); ax.set_xlim(0.1, 10); ax.set_xticks([0.1, 0.3, 1, 3, 10]); ax.set_xticklabels(["0.1", "0.3", "1", "3", "10"]); ax.xaxis.set_minor_formatter(mpl.ticker.NullFormatter())
    ax.set_yticks(range(len(cats))); ax.set_yticklabels(labels); ax.set_ylim(len(cats) - 0.5, -0.5); ax.set_xlabel("Odds ratio vs remaining CpGs (95% CI)", fontsize=7)


ax = box(0.85, 0.27, 2.1, 1.5); P.append((ax, "a", 0.03)); forest(ax, "CpG-island context", ["Island", "Shore", "Shelf", "OpenSea"], ["Island", "Shore", "Shelf", "Open sea"])
ax.set_title("Changed CpGs by island context"); ax.legend(fontsize=6.5, loc="center right", bbox_to_anchor=(1.02, 0.61))
ax = box(4.05, 0.27, 2.1, 1.5); P.append((ax, "b", 3.2)); forest(ax, "Gene region", ["TSS1500", "TSS200", "5'UTR", "1stExon", "Body", "3'UTR", "Intergenic"], ["TSS1500", "TSS200", "5′UTR", "First exon", "Gene body", "3′UTR", "Intergenic"])
ax.set_title("Changed CpGs by gene region")
# c cis correlation
ax = box(0.85, 2.53, 2.1, 1.5); P.append((ax, "c", 0.03)); xs = np.linspace(-1, 1, 300); top = 0
for sel, lab, c, ls in ((X.promoter, "Promoter", GA, "-"), (X.region == "Body", "Gene body", LO, (0, (4, 1)))):
    r = X.rho[sel].dropna(); k = gaussian_kde(r)(xs); top = max(top, k.max()); ax.fill_between(xs, k, color=c, alpha=0.18, lw=0)
    ax.plot(xs, k, color=c, lw=1.2, ls=ls, label=signed(f"{lab}: {len(r):,} CpGs, median {r.median():+.2f},") + f"\n{100 * (r < 0).mean():.0f}% negative")
ax.axvline(0, ymax=1 / 1.62, color=GREY, lw=0.6, ls="--"); ax.set_xlim(-1, 1); ax.set_xticks([-1, -0.5, 0, 0.5, 1]); ax.set_ylim(0, top * 1.62)
ax.set_xlabel("Spearman ρ, methylation vs expression", fontsize=7); ax.set_ylabel("Density", fontsize=7); ax.legend(fontsize=6.2, loc="upper left"); ax.set_title(f"CpG–gene correlation ({N} tumours)")
# d target control
ax = box(4.05, 2.53, 2.1, 1.5); P.append((ax, "d", 3.2)); K["d"] = 100 * (K.frac_target_rho_le_m03 - K.frac_nontarget_rho_le_m03); sig = (K.q < 0.05) & (K.OR > 1)
ax.scatter(K.mirna_logFC[sig], K.d[sig], s=34, marker="D", color=GA, lw=0, label="q < 0.05"); ax.scatter(K.mirna_logFC[~sig], K.d[~sig], s=9, color="#8C8C8C", lw=0, label="q ≥ 0.05")   # circles on top: mir-200c lies on mir-200b
at = {"429": (2.5, 7.4), "200b": (-0.35, 5.7), "141": (3.0, 5.9), "200c": (3.3, 4.35), "200a": (3.0, 2.9), "205": (5.35, 5.9)}
for m, (x, y) in at.items():
    r = K[K.mirna == f"hsa-mir-{m}"].iloc[0]; ax.annotate(f"mir-{m}", (r.mirna_logFC, r.d), xytext=(x, y), fontsize=6.2, ha="right" if m == "200b" else "left", va="center", arrowprops=dict(arrowstyle="-", lw=0.4, color=GREY, shrinkA=1, shrinkB=2))
ax.axhline(0, color=GREY, lw=0.6, ls="--"); ax.set_ylim(-5.8, 8.6); ax.set_xlim(-4, 7.6); ax.set_xlabel("microRNA log$_2$FC, tumour vs normal", fontsize=7); ax.set_ylabel("Anticorrelated genes (%),\ntargets minus other genes", fontsize=7)
ax.legend(fontsize=6.5, loc="lower right"); ax.set_title(f"Targets of {len(K)} changed microRNAs")
# e strongest promoter pair
cg = X[X.promoter].rho.idxmin(); g = X.loc[cg, "gene"]; ax = box(0.85, 4.79, 2.1, 1.5); P.append((ax, "e", 0.03)); rho = spearmanr(M[cg], R[g])[0]
ax.scatter(M[cg], R[g], s=5, color=GREY, alpha=0.55, lw=0, rasterized=True); ax.margins(0.05); ax.set_ylim(top=R[g].max() * 1.12)
ax.set_xlabel(f"{cg} M-value ({X.loc[cg, 'region'].replace('1stExon', 'first exon')})", fontsize=7); ax.set_ylabel(gene(g) + ", log$_2$(RSEM + 1)", fontsize=7)
ax.text(0.98, 0.98, signed(f"ρ = {rho:.2f}, n = {N}"), transform=ax.transAxes, ha="right", va="top", fontsize=6.5); ax.set_title("Strongest promoter pair: " + gene(g))
# f ZEB1, ZEB2
MIRS = ["200a", "200b", "200c", "141", "429", "205"]; Z = pd.DataFrame([[spearmanr(Q[f"hsa-mir-{m}"], R[z])[0] for z in ("ZEB1", "ZEB2")] for m in MIRS], index=MIRS, columns=["ZEB1", "ZEB2"])
ax = box(4.05, 4.79, 1.62, 1.5); P.append((ax, "f", 3.2)); im = ax.imshow(Z.values, cmap="RdBu_r", vmin=-0.7, vmax=0.7, aspect="auto")
for i in range(6):
    for j in range(2): ax.text(j, i, signed(f"{Z.values[i, j]:.2f}"), ha="center", va="center", fontsize=6.5, color="w" if abs(Z.values[i, j]) > 0.45 else "k")
ax.set_xticks([0, 1]); ax.set_xticklabels([gene("ZEB1"), gene("ZEB2")], fontsize=7); ax.set_yticks(range(6)); ax.set_yticklabels([f"mir-{m}" for m in MIRS]); ax.axhline(4.5, color="w", lw=2); ax.tick_params(length=0)
for s in ax.spines.values(): s.set_visible(False)
cb = fig.colorbar(im, cax=box(5.77, 5.04, 0.08, 1.0), ticks=[-0.6, -0.3, 0, 0.3, 0.6]); cb.set_label("Spearman ρ", fontsize=6.5); cb.outline.set_linewidth(0.4); ax.set_title(f"miR-200 family and mir-205 vs ZEB genes")
panel_letters(fig, P)
for e in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_methylation_mirna.{e}"), dpi=600)
print("e", cg, g, round(rho, 3), N); print(Z.round(2).to_string()); print("significant", K.mirna[sig].tolist(), K.d[sig].round(1).tolist())
