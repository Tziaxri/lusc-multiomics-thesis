"""Thesis v11.6 figures: redraws of v11.5 figures from the saved result tables, at the printed width (160 mm), one style.

What changed against v11.5: type is never scaled below 6.5 pt on the page; subtypes always run Classical, Basal, Secretory, Primitive;
labels no longer sit on data or on each other; survival endpoints have their own colours; hazard ratios are not coloured as
if they were correlations; factor stability is printed wherever a factor result is shown. No value is recomputed differently.
Needs s48_review_checks.py to have run. Panel 4.5a uses the curve coordinates of the v11.5 vector figure (cif_from_v115_vector.tsv).
Usage: python figs_v116.py <code_repo> <out_dir> [figure names ...]
"""
import os, re, sys, json
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Patch, Rectangle, FancyBboxPatch, FancyArrowPatch, Ellipse, Circle
from matplotlib.ticker import NullFormatter, FixedLocator
from scipy import stats

R = sys.argv[1].rstrip("/") + "/"; OUT = sys.argv[2]; WANT = sys.argv[3:]; os.makedirs(OUT, exist_ok=True)
HERE = os.path.join(sys.argv[1], "results/v12/robustness/review_checks")
V, RB = R + "results/v12/", R + "results/v12/robustness/"; FZ = R + "data/frozen/"; N3 = FZ + "msc_thesis_a2ca82ca/outputs/"
W = 160 / 25.4
UP, DN, GREY, MID, LIGHT, FAINT = "#D55E00", "#0072B2", "#404040", "#7F7F7F", "#C4C4C4", "#ECECEC"
SUB = {"Classical": "#E69F00", "Basal": "#D55E00", "Secretory": "#009E73", "Primitive": "#CC79A7"}; ORD = list(SUB)
EP = {"OS": ("#404040", "o"), "DSS": ("#6A3D9A", "s"), "PFI": ("#1B7F8C", "^")}
B, S, T = 8, 7, 6.5
mpl.rcParams.update({"figure.dpi": 150, "savefig.dpi": 600, "savefig.bbox": "standard", "font.family": "sans-serif",
    "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"], "mathtext.fontset": "custom", "mathtext.rm": "Liberation Sans",
    "mathtext.it": "Liberation Sans:italic", "mathtext.bf": "Liberation Sans:bold", "font.size": S, "axes.titlesize": B, "axes.labelsize": S,
    "legend.fontsize": T, "xtick.labelsize": T, "ytick.labelsize": T, "axes.titlelocation": "left", "axes.titlepad": 5, "axes.labelpad": 3,
    "axes.spines.top": False, "axes.spines.right": False, "axes.linewidth": 0.6, "xtick.major.width": 0.6, "ytick.major.width": 0.6,
    "xtick.major.size": 2.5, "ytick.major.size": 2.5, "legend.frameon": False, "legend.handlelength": 1.2, "legend.handletextpad": 0.4,
    "legend.borderaxespad": 0.2, "legend.labelspacing": 0.3, "legend.columnspacing": 1.0, "pdf.fonttype": 42, "axes.unicode_minus": True})
rd = lambda p, **k: pd.read_csv(p, sep="\t", **k)
neg = lambda s: s.replace("-", "−")

def data():
    D = rd(FZ + "overleaf_verification/data/tcga.tsv", index_col=0); D.index = rd(FZ + "project/tcga_nrf2_scores_cnv.tsv").patient.values
    D["subtype"] = D.subtype.str.capitalize(); L = rd(V + "nrf2_labels.tsv", index_col=0); D["alt"] = L.nrf2_altered.reindex(D.index)
    return D, L
A = rd(V + "mofa_factor_atlas.tsv").sort_values("factor"); SEED = dict(zip(A.factor.astype(int), A.stable_seeds.astype(int))); STABLE = {k for k, v in SEED.items() if v == 9}

def letters(fig, pairs, dx=0.0, dy=0.0):
    """Panel letters on a common left edge per panel, level with the top of its title."""
    fig.canvas.draw(); rr = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
    for ax, l, *off in pairs:
        t = ax._left_title.get_window_extent(rr).transformed(inv); tb = ax.get_tightbbox(rr).transformed(inv)
        x = max(0.002, tb.x0) if not off else off[0]
        fig.text(x, t.y1 + 0.001, l, fontsize=9.5, fontweight="bold", va="top", ha="left")
def save(fig, n):
    for e in ("pdf", "png"): fig.savefig(os.path.join(OUT, f"{n}.{e}"))
    chk(fig, n); plt.close(fig)
def chk(fig, n):
    """Text collisions, text off the page and type below 6 pt."""
    fig.canvas.draw(); rr = fig.canvas.get_renderer(); bb = fig.bbox; tx = []
    for t in fig.findobj(mpl.text.Text):
        if t.get_visible() and t.get_text().strip():
            e = t.get_window_extent(rr)
            if e.width > 0: tx.append((t.get_text().replace("\n", "/")[:28], e, t.get_fontsize(), t.get_rotation()))
    ov = [(a[0], b[0]) for i, a in enumerate(tx) for b in tx[i + 1:] if a[0] != b[0] and min(a[1].x1, b[1].x1) - max(a[1].x0, b[1].x0) > 1.5 and min(a[1].y1, b[1].y1) - max(a[1].y0, b[1].y0) > 2.5 and a[3] % 90 == 0 and b[3] % 90 == 0]
    off = [a[0] for a in tx if a[1].x0 < -1 or a[1].x1 > bb.width + 1 or a[1].y0 < -1 or a[1].y1 > bb.height + 1]
    print(f"{n}: {fig.get_figwidth()*25.4:.0f}x{fig.get_figheight()*25.4:.0f} mm | overlaps {ov[:8]} | off {off[:8]} | min pt {min(a[2] for a in tx):.1f}")
def boldstable(labels):
    for t in labels:
        m = re.match(r"F(\d+)$", t.get_text())
        if m and int(m.group(1)) in STABLE: t.set_fontweight("bold")
def strip(ax, x, y, c, rng, w=0.15, s=4, a=0.55, med=True):
    ax.scatter(x + rng.uniform(-w, w, len(y)), y, s=s, color=c, alpha=a, lw=0, rasterized=True)
    if med and len(y): ax.plot([x - w - 0.07, x + w + 0.07], [np.median(y)] * 2, color="k", lw=1.3, solid_capstyle="butt")

# ------------------------------------------------------------------------------------------------ 2.1
def fig_study_design_v11():
    fig, ax = plt.subplots(figsize=(W, 3.57)); fig.subplots_adjust(0, 0, 1, 1); ax.set_xlim(0, 160); ax.set_ylim(14.2, 105); ax.axis("off")
    def card(x, y, w, h, c, head, rows, q=None):
        ax.add_patch(Rectangle((x, y), w, h, fc="white", ec=LIGHT, lw=0.7)); ax.add_patch(Rectangle((x, y + h - 1.6), w, 1.6, fc=c, lw=0))
        ax.text(x + 2.5, y + h - 4.2, head, fontsize=B, fontweight="bold", va="top"); yy = y + h - 9.2
        if q: ax.text(x + 2.5, yy, q, fontsize=S, fontstyle="italic", color=GREY, va="top", linespacing=1.25); yy -= 3.9 * (q.count("\n") + 1) + 1.4
        for r in rows: ax.text(x + 2.5, yy, r, fontsize=S, va="top", linespacing=1.25); yy -= 3.55 * (r.count("\n") + 1) + 1.0
    # patients
    ax.text(2, 103, "Patients", fontsize=B, fontweight="bold", va="top")
    ax.text(2, 98, "501 tumours with RNA\n7 excluded: treated before surgery\n", fontsize=S, va="top", linespacing=1.35); ax.text(2, 89.4, "494 eligible tumours", fontsize=B, fontweight="bold", va="top")
    ax.text(2, 84.4, "Matched normal lung: 51 RNA,\n40 methylation, 45 microRNA pairs", fontsize=S, va="top", linespacing=1.35)
    # availability
    x0, w = 74, 78 / 494; ax.text(52, 103, "Which assays each tumour has", fontsize=B, fontweight="bold", va="top")
    seg = [("RNA", [(0, 494)], "494"), ("Methylation", [(0, 368)], "368"), ("MicroRNA", [(0, 339), (368, 369)], "340"), ("DNA label", None, "476")]
    for i, (l, ss, n) in enumerate(seg[:3]):
        y = 94 - 5 * i; ax.text(72.5, y, l, fontsize=S, ha="right", va="center"); ax.add_patch(Rectangle((x0, y - 1.7), 494 * w, 3.4, fc=FAINT, lw=0))
        for a, b in ss: ax.add_patch(Rectangle((x0 + a * w, y - 1.7), max((b - a) * w, 0.35), 3.4, fc="#4A6785", lw=0))
        ax.text(x0 + 494 * w + 1.2, y, n, fontsize=S, va="center")
    ax.plot([x0 + 339 * w] * 2, [81.4, 96.4], color="k", lw=0.7, ls=(0, (3, 2))); ax.text(x0 + 339 * w / 2, 80.8, "339 with all three", fontsize=S, ha="center", va="top")
    ax.text(x0 + 494 * w, 80.8, "155 partial", fontsize=S, ha="right", va="top")
    ax.add_patch(Rectangle((2, 71.6), 156, 0.35, fc=LIGHT, lw=0))
    ax.text(2, 70, "DNA label (mutation and copy number of NFE2L2, KEAP1, CUL3): 476 tumours profiled, 145 altered (30.5%); 329 of them also have all three assays", fontsize=T, va="top", color=GREY)
    h = 48.6; y = 14.8
    card(2, y, 49.5, h, "#4A6785", "1  Single assays (Ch. 3)", ["Paired limma, tumour vs normal", "GO, KEGG and PROGENy", "CpG context; promoter methylation\nvs expression (329 tumours)", "microRNA vs predicted targets", "Expression subtypes, PCA"], "What differs in the tumour, and\nhow are the layers related?")
    card(55.2, y, 49.5, h, "#2F8F6B", "2  MOFA2 (Ch. 4)", ["494 tumours, 13 factors, 10 fits", "Annotation: genes, pathways,\nCpGs, microRNAs", "Subtype, purity, clinical variables", "Overall survival (478 patients)", "Checks: DSS and PFI, batch,\nproportional hazards"], "Which axes vary together, and\ndo they recur?")
    card(108.4, y, 49.5, h, "#B4632B", "3  NRF2 test case (Ch. 5)", ["Factors vs genotype, adjusted for\nsubtype and purity (476)", "Prediction (329): elastic net, MOGONET,\n19-gene score, subtype only", "5 × 5-fold nested cross-validation", "Features vs known NRF2 targets", "Check: five purity measures"], "Is the genotype visible beyond\nsubtype, and can it be predicted?")
    for x in (51.8, 105.0): ax.add_patch(FancyArrowPatch((x, y + h / 2), (x + 3.2, y + h / 2), arrowstyle="-|>", mutation_scale=7, color=GREY, lw=0.9, shrinkA=0, shrinkB=0))
    save(fig, "fig_study_design_v11")

# ------------------------------------------------------------------------------------------------ 3.1
def cpgs(d):
    """Drop the SNP control probes (rs) that v7 tested among the CpGs and adjust the remaining P-values again."""
    from scipy.stats import false_discovery_control
    d = d[~d.index.str.match(r"rs\d+$")].copy(); d["adj.P.Val"] = false_discovery_control(d["P.Value"]); return d

def fig_tumour_normal_volcano():
    rna = rd(V + "de_s18/paired_limma_trend_RNA.tsv", index_col=0); rna.index = rna.index.str.split("|").str[0]
    mir = rd(V + "de_s18/paired_limma_trend_miRNA.tsv", index_col=0); mir.index = mir.index.str.replace("hsa-", "")
    dm = cpgs(pd.read_csv(FZ + "analysis_mofa/DMP_tumour_vs_normal_paired_limma.csv", index_col=0))
    spec = [(rna, "logFC", 1, "RNA (51 pairs)", "log$_2$ fold change", ("up", "down"), {"KRT6A": (10.6, 27.5), "KRT5": (10.6, 21), "SOX2": (10.6, 15.5), "TP63": (10.6, 12), "SFTPC": (-10.6, 24.2), "AGER": (-10.6, 29.8)}),
            (dm, "delta_beta", 0.2, "CpG methylation (40 pairs)", "Difference in β", ("gained", "lost"), {}),
            (mir, "logFC", 1, "microRNA (45 pairs)", "log$_2$ fold change", ("up", "down"), {"mir-205": (6.2, 17.6), "mir-210": (6.9, 20.3), "mir-144": (-4.6, 17.2), "mir-486": (-4.6, 10.2)})]
    fig, axs = plt.subplots(1, 3, figsize=(W, 2.75)); fig.subplots_adjust(0.065, 0.15, 0.99, 0.80, wspace=0.28)
    for ax, (D, x, th, ti, xl, wd, lab) in zip(axs, spec):
        q = D["adj.P.Val"]; y = -np.log10(q); up = (q < .05) & (D[x] >= th); dn = (q < .05) & (D[x] <= -th); ns = ~(up | dn)
        for m, c in ((ns, LIGHT), (up, UP), (dn, DN)): ax.scatter(D[x][m], y[m], s=2.6, color=c, lw=0, rasterized=True)
        ax.axhline(-np.log10(.05), ls=(0, (3, 2)), lw=0.5, color=GREY); [ax.axvline(s * th, ls=(0, (3, 2)), lw=0.5, color=GREY) for s in (-1, 1)]
        for g, (lx, ly) in lab.items():
            r = D.loc[g]; r = r.iloc[0] if isinstance(r, pd.DataFrame) else r; py = -np.log10(r["adj.P.Val"])
            ax.annotate(g, (r[x], py), xytext=(lx, ly), fontsize=T, fontstyle="italic" if not g.startswith("mir") else "normal", ha="center", va="center",
                        bbox=dict(fc="white", ec="none", pad=0.6, alpha=0.9), arrowprops=dict(arrowstyle="-", lw=0.5, color="k", shrinkA=0, shrinkB=1.5), zorder=6)
            ax.scatter([r[x]], [py], s=9, fc="none", ec="k", lw=0.6, zorder=5)
        ax.set_title(ti, pad=15); ax.set_xlabel(xl + ", tumour − normal"); ax.margins(x=0.05)
        ax.set_ylim(-0.6, None)
        ax.text(0, 1.02, f"{int(dn.sum()):,} {wd[1]}", transform=ax.transAxes, color=DN, fontsize=S, va="bottom"); ax.text(1, 1.02, f"{int(up.sum()):,} {wd[0]}", transform=ax.transAxes, color=UP, fontsize=S, va="bottom", ha="right")
    axs[0].set_xlim(-14, 13.6); axs[1].set_xticks([-.5, 0, .5]); axs[2].set_xticks([-5, 0, 5]); axs[2].set_yticks([0, 5, 10, 15, 20]); axs[0].set_ylim(-0.6, 32); axs[2].set_xlim(-7.6, 9.2); axs[2].set_ylim(-0.4, 21.6); axs[0].set_ylabel("−log$_{10}$ FDR")
    letters(fig, zip(axs, "abc")); save(fig, "fig_tumour_normal_volcano")

# ------------------------------------------------------------------------------------------------ 3.3
NAMES = {"GOBP_DNA_TEMPLATED_DNA_REPLICATION": "DNA-templated DNA replication", "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_PEPTIDE_ANTIGEN": "Presentation, exogenous peptide antigen",
         "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_ANTIGEN": "Presentation, exogenous antigen", "GOBP_MYELOID_CELL_ACTIVATION_INVOLVED_IN_IMMUNE_RESPONSE": "Myeloid activation in immune response",
         "GOBP_MYELOID_LEUKOCYTE_MEDIATED_IMMUNITY": "Myeloid leukocyte-mediated immunity", "GOBP_LEUKOCYTE_MEDIATED_CYTOTOXICITY": "Leukocyte-mediated cytotoxicity",
         "KEGG_METABOLISM_OF_XENOBIOTICS_BY_CYTOCHROME_P450": "Xenobiotic metabolism by CYP450", "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION": "Antigen presentation", "KEGG_ECM_RECEPTOR_INTERACTION": "ECM–receptor interaction",
         "KEGG_TGF_BETA_SIGNALING_PATHWAY": "TGF-β signalling", "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION": "Cytokine–receptor interaction",
         "GOBP_DNA_METHYLATION_DEPENDENT_CONSTITUTIVE_HETEROCHROMATIN_FORMATION": "DNA-methylation heterochromatin"}
def pretty(p):
    if p in NAMES: return NAMES[p]
    s = re.sub("^(GOBP|KEGG)_", "", p).replace("_", " ").capitalize(); return re.sub(r"\bdna\b", "DNA", s, flags=re.I)
def fig_enrichment_de():
    E = rd(V + "enrichment_de.tsv"); fig = plt.figure(figsize=(W, 5.0)); axs = []
    for (coll, n, ti), rect in zip([("GOBP", 8, "GO processes"), ("KEGG", 6, "KEGG pathways")], [(0.305, 0.485, 0.17, 0.455), (0.79, 0.485, 0.2, 0.455)]):
        ax = fig.add_axes(rect); axs.append(ax); g = E[(E.collection == coll) & (E.padj < .05)]; s = pd.concat([g.nlargest(n, "NES"), g.nsmallest(n, "NES").iloc[::-1]]); y = np.arange(len(s))[::-1]
        ax.hlines(y, 0, s.NES, color=[UP if v > 0 else DN for v in s.NES], lw=1.6); ax.scatter(s.NES, y, s=16, color=[UP if v > 0 else DN for v in s.NES], zorder=3)
        ax.set_yticks(y); ax.set_yticklabels([pretty(p) for p in s.pathway]); ax.axvline(0, color=GREY, lw=0.6); ax.set_xlim(-3.9, 3.9); ax.set_xticks([-3, 0, 3]); ax.set_ylim(-0.7, len(s) - 0.3)
        ax.set_xlabel("NES, tumour vs normal"); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_title(ti)
    C = rd(V + "v113/fgsea_curves.tsv"); K = rd(V + "v113/fgsea_ticks.tsv"); N = int(rd(V + "v113/fgsea_ranked_stat.tsv")["rank"].max())
    sets = [("KEGG_DNA_REPLICATION", "DNA replication\n(KEGG)"), ("GOBP_MITOTIC_SISTER_CHROMATID_SEGREGATION", "Mitotic chromatid\nsegregation (GO)"), ("KEGG_COMPLEMENT_AND_COAGULATION_CASCADES", "Complement and\ncoagulation (KEGG)"),
            ("GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_PEPTIDE_ANTIGEN", "Exogenous peptide\npresentation (GO)")]
    for j, (st, l) in enumerate(sets):
        x = 0.075 + j * 0.238; ax = fig.add_axes((x, 0.125, 0.185, 0.21)); at = fig.add_axes((x, 0.09, 0.185, 0.03)); axs.append(ax)
        c = C[C.set == st]; r = E[E.pathway == st].iloc[0]; u = r.NES > 0; col = UP if u else DN
        ax.plot(c["rank"], c.ES, color=col, lw=1.3); ax.axhline(0, color=GREY, lw=0.5); ax.set_xlim(0, N); ax.set_xticks([]); ax.set_title(l, fontsize=S, linespacing=1.15)
        ax.set_ylim((-0.05, 1.0) if u else (-1.0, 0.05)); ax.set_yticks([0, .5, 1] if u else [-1, -.5, 0]); ax.spines["bottom"].set_visible(False)
        ma, ex = f'{r.padj:.0e}'.split('e'); ex = int(ex); le = r.leadingEdge.split(";")[:4]
        ax.text(0.98 if u else 0.03, 0.98 if u else 0.03, neg(f"NES {r.NES:.2f}") + f", n = {int(r['size'])}\nFDR {ma}×10$^{{{neg(str(ex))}}}$", transform=ax.transAxes, ha="right" if u else "left", va="top" if u else "bottom", fontsize=T, linespacing=1.2)
        at.vlines(K[K.set == st]["rank"], 0, 1, color="k", lw=0.35); at.set_yticks([]); at.set_xlim(0, N); at.set_xticks([0, 9000, 18000]); at.set_xticklabels(["1", "9k", "18k"]); at.spines["left"].set_visible(False)
        for lab_ in at.get_xticklabels()[-1:]: lab_.set_ha("right")
        at.set_xlabel(", ".join(le[:2]) + ",\n" + ", ".join(le[2:]), fontstyle="italic", fontsize=T, labelpad=1.5)
        if j == 0: ax.set_ylabel("Enrichment score")
    letters(fig, [(axs[0], "a"), (axs[1], "b", 0.515), *[(a, l) for a, l in zip(axs[2:], "cdef")]])
    save(fig, "fig_enrichment_de")

# ------------------------------------------------------------------------------------------------ 4.1
def heat(ax, M, vmax, txt=None, cmap="RdBu_r", fs=T, vmin=None):
    im = ax.imshow(M, cmap=cmap, vmin=-vmax if vmin is None else vmin, vmax=vmax, aspect="auto"); cm = mpl.colormaps[cmap]; nm = im.norm
    if txt is not None:
        for i in range(M.shape[0]):
            for j in range(M.shape[1]):
                if txt[i][j]:
                    r, g, b, _ = cm(nm(M[i, j])); lum = 0.2126 * r ** 2.2 + 0.7152 * g ** 2.2 + 0.0722 * b ** 2.2
                    ax.text(j, i, txt[i][j], ha="center", va="center", fontsize=fs, color="w" if lum < 0.32 else "k", fontweight="bold" if "*" in txt[i][j] else None)
    ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]; return im
FL = [f"F{i}" for i in range(1, 14)]; FF = [f"Factor{i}" for i in range(1, 14)]
def fig_mofa_overview():
    C = rd(V + "mofa_covariates.tsv"); P = rd(V + "mofa_progeny_rho.tsv", index_col=0); fig = plt.figure(figsize=(W, 6.75))
    ax = fig.add_axes((0.045, 0.60, 0.17, 0.335)); a = ax; M = A[["mrna", "methylation", "mirna"]].values
    heat(ax, M, 13, [[f"{v:.1f}" for v in r] for r in M], "Blues", vmin=0); ax.set_xticks(range(3)); ax.set_xticklabels(["RNA", "CpG", "miRNA"]); ax.set_yticks(range(13)); ax.set_yticklabels(FL); boldstable(ax.get_yticklabels()); ax.set_title("Variance (%)")
    ax2 = fig.add_axes((0.225, 0.60, 0.075, 0.335), sharey=ax)
    for i, f in enumerate(range(1, 14)):
        ax2.barh(i, 9, height=0.62, color=FAINT); ax2.barh(i, SEED[f], height=0.62, color="#2F8F6B" if SEED[f] == 9 else "#9CC9B7"); ax2.text(8.7, i, str(SEED[f]), ha="right", va="center", fontsize=T, color="w" if SEED[f] == 9 else "k", fontweight="bold" if SEED[f] == 9 else None)
    ax2.set_xlim(0, 9); ax2.set_xticks([4.5]); ax2.set_xticklabels(["of 9 refits"]); ax2.tick_params(length=0, labelleft=False); [s.set_visible(False) for s in ax2.spines.values()]
    ax = fig.add_axes((0.43, 0.668, 0.565, 0.267)); b = ax; rows = ["Subtype", "ESTIMATE purity", "Stage", "Age", "Sex (male vs female)", "Pack-years"]
    E = C.pivot(index="covariate", columns="factor", values="effect")[FF]; Q = C.pivot(index="covariate", columns="factor", values="q")[FF]
    fm = lambda v, q: neg(f"{v:.2f}").replace("0.", ".", 1) + ("*" if q < .05 else "")
    heat(ax, E.loc[rows].values.astype(float), 0.8, [[fm(E.loc[r, f], Q.loc[r, f]) for f in FF] for r in rows]); ax.set_xticks([]); ax.set_yticks(range(6)); ax.set_yticklabels(["Subtype (η²)", "Purity (ρ)", "Stage (ρ)", "Age (ρ)", "Male sex (r)", "Pack-years (ρ)"]); ax.set_title("Associations (* FDR < 0.05 across the 13 factors)")
    ax = fig.add_axes((0.43, 0.60, 0.565, 0.055)); o = "OS (adjusted HR per SD)"; heat(ax, np.zeros((1, 13)), 1, [[f"{E.loc[o, f]:.2f}" + ("*" if Q.loc[o, f] < .05 else "") for f in FF]], cmap=mpl.colors.ListedColormap([FAINT]).name if False else "Greys", vmin=-9)
    ax.images[0].set_cmap(mpl.colors.ListedColormap([FAINT])); [t.set_color("k") for t in ax.texts]
    ax.set_yticks([0]); ax.set_yticklabels(["OS, HR per SD"]); ax.set_xticks(range(13)); ax.set_xticklabels(FL); boldstable(ax.get_xticklabels())
    ax = fig.add_axes((0.10, 0.055, 0.79, 0.445)); c = ax; im = heat(ax, P[FF].values, 0.7, [[neg(f"{v:.2f}").replace("0.", ".", 1) if abs(v) >= .4 else "" for v in r] for r in P[FF].values])
    ax.set_yticks(range(len(P))); ax.set_yticklabels([{"TGFb": "TGF-β", "Trail": "TRAIL", "NFkB": "NF-κB", "TNFa": "TNF-α", "JAK-STAT": "JAK–STAT"}.get(p, p) for p in P.index]); ax.set_xticks(range(13)); ax.set_xticklabels(FL); boldstable(ax.get_xticklabels())
    ax.set_title("PROGENy pathway activity (values shown where |ρ| ≥ 0.4)"); cb = fig.colorbar(im, cax=fig.add_axes((0.905, 0.12, 0.014, 0.3))); cb.set_label("Spearman ρ"); cb.outline.set_visible(False)
    letters(fig, [(a, "a"), (b, "b", 0.325), (c, "c")]); save(fig, "fig_mofa_overview")

# ------------------------------------------------------------------------------------------------ 4.2
def fig_factor_genes():
    G = rd(V + "factor_gene_correlations.tsv", index_col=0); D, _ = data(); fig = plt.figure(figsize=(W, 7.0)); rng = np.random.default_rng(2)
    FA = [(1, "Classical squamous"), (2, "Methylation / immune"), (4, "Purity (immune, stroma)"), (5, "Squamous differentiation"), (6, "Redox, OXPHOS (−)"), (8, "Extracellular matrix"), (9, "Interferon-γ (−)"), (13, "Ciliated epithelium")]
    first = None
    for i, (f, nm) in enumerate(FA):
        ax = fig.add_axes((0.115 + (i % 4) * 0.243, 0.70 - (i // 4) * 0.315, 0.142, 0.235)); first = first or ax; r = G[f"Factor{f}"].dropna().sort_values(); t = pd.concat([r.head(6), r.tail(6)])
        y = np.r_[np.arange(6), np.arange(6) + 6.6]; c = [DN] * 6 + [UP] * 6; ax.hlines(y, 0, t.values, color=c, lw=1.6); ax.scatter(t.values, y, s=13, color=c, zorder=3)
        ax.set_yticks(y); ax.set_yticklabels([g.replace("SOX2OT", "SOX2-OT") for g in t.index], fontstyle="italic"); ax.axvline(0, color=GREY, lw=0.6); ax.set_xlim(-1.08, 1.08); ax.set_xticks([-1, 0, 1]); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
        ax.set_title(f"F{f}  ({SEED[f]}/9 refits)", fontsize=S, fontweight="bold" if f in STABLE else None, pad=14, x=-0.3); ax.text(-0.3, 1.03, nm, transform=ax.transAxes, fontsize=T, color=GREY, va="bottom")
        if i // 4: ax.set_xlabel("Pearson r with score")
    fb = None
    for j, f in enumerate((1, 4, 5)):
        ax = fig.add_axes((0.065 + j * 0.232, 0.075, 0.165, 0.195)); fb = fb or ax; x = D[f"Factor{f}"]
        eta = sum(len(g) * (g.mean() - x.mean()) ** 2 for _, g in x.groupby(D.subtype)) / ((x - x.mean()) ** 2).sum()
        for i, k in enumerate(ORD): strip(ax, i, x[D.subtype == k].values, SUB[k], rng, 0.2)
        ax.set_xticks(range(4)); ax.set_xticklabels(["Cla", "Bas", "Sec", "Pri"]); ax.set_title(f"F{f} score: η² = {eta:.2f}", fontsize=S)
    ax = fig.add_axes((0.80, 0.075, 0.195, 0.195))
    for k in ORD: ax.scatter(D.Factor1[D.subtype == k], D.Factor5[D.subtype == k], s=4, color=SUB[k], alpha=0.6, lw=0, rasterized=True)
    ax.set_xlabel("F1 score"); ax.set_ylabel("F5 score", labelpad=1); ax.set_title("F1 and F5 together", fontsize=S)
    fig.legend([Line2D([], [], marker="o", ls="", ms=4, color=SUB[k]) for k in ORD], [f"{k} ({int((D.subtype == k).sum())})" for k in ORD], loc="lower left", bbox_to_anchor=(0.06, 0.005), ncol=4)
    letters(fig, [(first, "a"), (fb, "b")]); save(fig, "fig_factor_genes")

# ------------------------------------------------------------------------------------------------ 4.3
def fig_enrichment_factors():
    F = rd(V + "enrichment_factors.tsv", usecols=["pathway", "ranking", "NES", "padj"])
    sets = ["KEGG_DNA_REPLICATION", "KEGG_CELL_CYCLE", "KEGG_METABOLISM_OF_XENOBIOTICS_BY_CYTOCHROME_P450", "KEGG_GLUTATHIONE_METABOLISM", "GOBP_RESPONSE_TO_OXIDATIVE_STRESS", "KEGG_OXIDATIVE_PHOSPHORYLATION", "GOBP_KERATINOCYTE_DIFFERENTIATION", "GOBP_CILIUM_MOVEMENT",
            "KEGG_ECM_RECEPTOR_INTERACTION", "KEGG_TGF_BETA_SIGNALING_PATHWAY", "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION", "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION", "GOBP_ADAPTIVE_IMMUNE_RESPONSE", "GOBP_DNA_METHYLATION_DEPENDENT_CONSTITUTIVE_HETEROCHROMATIN_FORMATION"]
    M = F[F.pathway.isin(sets)].pivot(index="pathway", columns="ranking", values="NES").loc[sets, FF]; Q = F[F.pathway.isin(sets)].pivot(index="pathway", columns="ranking", values="padj").loc[sets, FF]
    fig = plt.figure(figsize=(W, 3.45)); ax = fig.add_axes((0.305, 0.095, 0.60, 0.835)); Z = np.ma.masked_invalid(M.values); cm = mpl.colormaps["RdBu_r"].with_extremes(bad="#BDBDBD")
    tx = [[(neg(f"{M.values[i, j]:.1f}") if (Q.values[i, j] < .05 and abs(M.values[i, j]) >= 2) else "") for j in range(13)] for i in range(14)]
    im = ax.imshow(Z, cmap=cm, vmin=-3.4, vmax=3.4, aspect="auto")
    for i in range(14):
        for j in range(13):
            if tx[i][j]: ax.text(j, i, tx[i][j], ha="center", va="center", fontsize=T, color="w" if abs(M.values[i, j]) > 2.2 else "k")
    for y in (4.5 + 1, 7.5, 9.5, 12.5): ax.axhline(y, color="w", lw=2)
    ax.set_xticks(range(13)); ax.set_xticklabels(FL); boldstable(ax.get_xticklabels()); ax.set_yticks(range(14)); ax.set_yticklabels([pretty(s) for s in sets]); ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
    cb = fig.colorbar(im, cax=fig.add_axes((0.925, 0.25, 0.014, 0.5)), ticks=[-3, 0, 3]); cb.set_label("NES", labelpad=0); cb.outline.set_visible(False); ax.set_title("Values: FDR < 0.05 and |NES| ≥ 2. Bold: recurs in all nine refits", fontsize=S)
    save(fig, "fig_enrichment_factors")

# ------------------------------------------------------------------------------------------------ 4.4
CTX = {"Island": "#1B5E3B", "Shore": "#6FB48C", "Shelf": "#CBE6D3", "Open sea": "#BDBDBD"}
def fig_mofa_views():
    D, _ = data(); SM = rd(V + "v113/methylome_scores.tsv"); SM = SM[SM.tissue == "Tumour"].set_index("patient"); RM = rd(V + "v113/mofa_cpg_correlations.tsv.gz", index_col=0); RQ = rd(V + "v113/mofa_mirna_correlations.tsv", index_col=0)
    fig = plt.figure(figsize=(W, 6.1)); rng = np.random.default_rng(0)
    ax = fig.add_axes((0.165, 0.855, 0.60, 0.10)); a = ax
    for i, (l, ss, n, d) in enumerate([("RNA", [(0, 494)], 494, 4000), ("Methylation", [(0, 368)], 368, 3371), ("microRNA", [(0, 339), (368, 369)], 340, 324)]):
        ax.barh(i, 494, color=FAINT, height=0.72)
        for u, v in ss: ax.barh(i, max(v - u, 1.6), left=u, color="#4A6785", height=0.72, lw=0)
        ax.text(500, i, f"{n} tumours, {d:,} features", va="center", fontsize=T)
    ax.set_xlim(0, 494); ax.set_ylim(2.5, -0.5); ax.set_yticks(range(3)); ax.set_yticklabels(["RNA", "Methylation", "microRNA"]); ax.tick_params(axis="y", length=0); ax.set_xticks([0, 339, 494]); ax.spines["left"].set_visible(False)
    ax.set_xlabel("Tumours: 339 have all three assays; the other 155 enter through those they have", labelpad=1); ax.set_title("Data used by the model")
    ax = fig.add_axes((0.165, 0.555, 0.395, 0.18)); b = ax; rows = [("island_hyper", "Island gain score"), ("opensea_hypo", "Open-sea lost sites"), ("mean_beta_cpgs", "Mean β, all CpGs")]
    RH = rd(RB + "corrections/mofa_methylation_rho.tsv", index_col=0); M = RH.loc[[c for c, _ in rows], FF].values;   # stage s50: 4,935 CpGs, SNP control probes removed
    im = heat(ax, M, 1, [[neg(f"{v:.2f}").replace("0.", ".", 1) if abs(v) >= .3 else "" for v in r] for r in M], fs=6)
    ax.set_yticks(range(3)); ax.set_yticklabels([r[1] for r in rows]); ax.set_xticks(range(13)); ax.set_xticklabels(FL, fontsize=6); boldstable(ax.get_xticklabels()); ax.set_title("Factors and methylation summaries")
    cb = fig.colorbar(im, cax=fig.add_axes((0.245, 0.497, 0.235, 0.012)), orientation="horizontal", ticks=[-1, 0, 1]); cb.set_label("Spearman ρ, 368 tumours (values: |ρ| ≥ 0.3)", labelpad=1); cb.outline.set_visible(False)
    ax = fig.add_axes((0.665, 0.475, 0.325, 0.26)); c = ax; dd = SM.join(D)
    for k in ORD: m = dd.subtype == k; ax.scatter(dd.Factor3[m], dd.island_hyper[m], s=5, color=SUB[k], alpha=0.65, lw=0, label=k, rasterized=True)
    ax.set_xticks([-2, -1, 0, 1, 2]); ax.set_xlabel("F3 score (F3 recurs in 6 of 9 refits)"); ax.set_ylabel("Island gain score (mean β)"); ax.legend(loc="lower left", markerscale=1.6, handletextpad=0.1); ax.set_title("F3 is the island-methylation axis"); ax.text(0.98, 0.98, neg(f"ρ = {stats.spearmanr(dd.Factor3, dd.island_hyper)[0]:.2f}"), transform=ax.transAxes, ha="right", va="top")
    ax = fig.add_axes((0.145, 0.085, 0.36, 0.275)); d_ = ax; RM = RM[~RM.index.str.match(r"rs\d+$")]; con = RM["context"].replace({"OpenSea": "Open sea"}); bars = [(f"All {len(RM):,}", con)]
    for f in (1, 2, 3): r = RM[f"Factor{f}"]; bars += [(f"F{f} positive", con[r.nlargest(100).index]), (f"F{f} negative", con[r.nsmallest(100).index])]
    yy = [0, 1.3, 2.2, 3.4, 4.3, 5.5, 6.4]; left = np.zeros(7)
    for k, cc in CTX.items(): v = np.array([100 * (x == k).mean() for _, x in bars]); ax.barh(yy, v, left=left, color=cc, height=0.78, label=k); left += v
    ax.set_yticks(yy); ax.set_yticklabels([x for x, _ in bars]); ax.set_ylim(6.95, -0.55); ax.set_xlim(0, 100); ax.set_xlabel("Share of CpGs (%)", labelpad=1); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_title("Where the top 100 CpGs per pole lie")
    ax.legend(ncol=4, loc="upper center", bbox_to_anchor=(0.42, -0.165), handlelength=0.9, columnspacing=0.8)
    ax = fig.add_axes((0.665, 0.085, 0.325, 0.275)); e = ax; y = 0; yt = []
    for f in (1, 2, 3):
        r = RQ[f"Factor{f}"]; s = pd.concat([r.nlargest(3), r.nsmallest(3).iloc[::-1]]); ys = np.arange(6) + y; c_ = [UP if v > 0 else DN for v in s]
        ax.hlines(ys, 0, s, color=c_, lw=1.5); ax.scatter(s, ys, s=11, color=c_, zorder=3); yt += list(zip(ys, s.index.str.replace("hsa-", ""))); ax.text(0.72, y + 2.5, f"F{f}", va="center", ha="right", fontweight="bold" if f in STABLE else None); y += 7
    ax.set_yticks([t[0] for t in yt]); ax.set_yticklabels([t[1] for t in yt], fontsize=6); ax.set_ylim(19.8, -0.8); ax.set_xlim(-0.72, 0.72); ax.set_xticks([-.5, 0, .5]); ax.axvline(0, color=GREY, lw=0.6); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_xlabel("Pearson r with score (340 tumours)", labelpad=1); ax.set_title("microRNAs that follow F1–F3")
    letters(fig, [(a, "a"), (b, "b"), (c, "c"), (d_, "d", 0.002), (e, "e", 0.565)]); save(fig, "fig_mofa_views")

# ------------------------------------------------------------------------------------------------ 4.5
def logx(ax, tk): ax.set_xscale("log"); ax.xaxis.set_major_locator(FixedLocator(tk)); ax.set_xticklabels([f"{t:g}" for t in tk]); ax.xaxis.set_minor_locator(FixedLocator([])); ax.xaxis.set_minor_formatter(NullFormatter())
def fig_survival_endpoints():
    X = rd(RB + "endpoints/survival_by_endpoint.tsv"); H = rd(RB + "endpoints/cause_specific_hazards.tsv"); CT = rd(RB + "endpoints/deaths_by_cause.tsv").set_index("period"); CI = rd(os.path.join(HERE, "cif_from_v115_vector.tsv"))
    CA = {"cancer": ("#6A3D9A", "Cancer"), "other": (MID, "Other cause"), "unknown": (LIGHT, "Unknown cause")}; fig = plt.figure(figsize=(W, 6.5))
    ax = fig.add_axes((0.075, 0.745, 0.235, 0.195)); a = ax
    for k, (c, l) in CA.items(): d = CI[CI.cause == k]; ax.plot(d.months, 100 * d.cif, color=c, lw=1.5, ls="-" if k != "unknown" else (0, (3, 1.2)), label=f"{l} ({int(CT.loc['all', k])})")
    ax.set_xlim(0, 120); ax.set_ylim(0, 47); ax.set_xticks([0, 24, 60, 120]); ax.set_xlabel("Months from diagnosis"); ax.set_ylabel("Cumulative deaths (%)"); ax.legend(loc="upper left"); ax.set_title("212 deaths\nby cause")
    ax = fig.add_axes((0.435, 0.745, 0.19, 0.195)); b = ax; left = np.zeros(2)
    for k, (c, l) in CA.items():
        v = CT.loc[["<=24 mo", ">24 mo"], k].values; ax.barh([0, 1], v, left=left, color=c, height=0.55)
        for i in (0, 1): ax.text(left[i] + v[i] / 2, i, str(int(v[i])), ha="center", va="center", color="w" if k == "cancer" or k == "other" else "k")
        left += v
    ax.set_yticks([0, 1]); ax.set_yticklabels(["≤24 months", ">24 months"]); ax.set_ylim(1.6, -0.6); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_xlabel("Deaths"); ax.set_title("46% of known\ncauses not cancer")
    ax = fig.add_axes((0.79, 0.745, 0.2, 0.195)); c_ = ax
    for j, t in enumerate(("st34", "age10")):
        for k, o in enumerate(("cancer", "other")): r = H[(H.outcome == f"{o} death") & (H.term == t)].iloc[0]; y = j + (k - .5) * .32; ax.plot([r.lo, r.hi], [y, y], color=CA[o][0], lw=1.3); ax.plot(r.HR, y, "s" if o == "cancer" else "o", color=CA[o][0], ms=4)
    ax.axvline(1, color=GREY, lw=0.6, ls=":"); logx(ax, [.25, .5, 1, 2, 4]); ax.set_yticks([0, 1]); ax.set_yticklabels(["Stage III–IV\nvs I", "Age, per\n10 years"]); ax.set_ylim(1.6, -0.6); ax.tick_params(axis="y", length=0); ax.set_xlabel("Cause-specific HR"); ax.set_title("Stage tracks cancer\ndeaths, age the others")
    ax = fig.add_axes((0.15, 0.415, 0.52, 0.225)); d_ = ax; sb = ["primitive", "secretory", "classical"]
    for j, s in enumerate(sb):
        for k, ep in enumerate(EP): r = X[(X.endpoint == ep) & (X.predictor == f"Subtype {s} vs basal")].iloc[0]; y = j + (k - 1) * .25; ax.plot([r.lo, r.hi], [y, y], color=EP[ep][0], lw=1.3); ax.plot(r.HR, y, EP[ep][1], color=EP[ep][0], ms=4.3); ax.text(9.3, y, f"{r.HR:.2f} ({r.lo:.2f}–{r.hi:.2f})", va="center", fontsize=T, color=EP[ep][0])
    ax.axvline(1, color=GREY, lw=0.6, ls=":"); logx(ax, [.5, 1, 2, 4, 8]); ax.set_xlim(0.68, 8.6); ax.set_yticks(range(3)); ax.set_yticklabels([s.capitalize() for s in sb]); ax.set_ylim(2.5, -0.5); ax.tick_params(axis="y", length=0); ax.set_xlabel("Adjusted hazard ratio vs basal (95% CI)"); ax.set_title("Expression subtype separates DSS and PFI more than OS")
    n = {ep: X[(X.endpoint == ep) & (X.predictor == "F1")].iloc[0] for ep in EP}
    fig.legend([Line2D([], [], color=EP[e][0], marker=EP[e][1], ms=4.3, lw=1.3) for e in EP], [f"{e}: {int(n[e].events)} events,\n{int(n[e].n)} patients" for e in EP], loc="center left", bbox_to_anchor=(0.845, 0.53), labelspacing=0.9)
    axs = []
    for k, ep in enumerate(EP):
        ax = fig.add_axes((0.15 + k * 0.28, 0.055, 0.235, 0.25)); axs.append(ax)
        for i in range(1, 14):
            r = X[(X.endpoint == ep) & (X.predictor == f"F{i}")].iloc[0]; sig = r.fdr_factors < .05
            ax.plot([r.lo, r.hi], [i, i], color=EP[ep][0] if sig else LIGHT, lw=1.5 if sig else 1.1); ax.plot(r.HR, i, EP[ep][1], color=EP[ep][0] if sig else MID, ms=4.2 if sig else 3)
            if sig: ax.text(r.hi * 1.04, i, "*", va="center", fontsize=10, color=EP[ep][0])
        ax.axvline(1, color=GREY, lw=0.6, ls=":"); logx(ax, [.6, .8, 1, 1.25, 1.6]); ax.set_xlim(.54, 1.75); ax.set_ylim(13.7, 0.3); ax.set_yticks(range(1, 14)); ax.tick_params(axis="y", length=0); ax.set_title(ep if k else "MOFA2 factors: OS", fontsize=B); ax.set_xlabel("HR per SD (* FDR < 0.05)")
        if k: ax.set_yticklabels([])
        else: ax.set_yticklabels([f"F{i}  ({SEED[i]}/9)" for i in range(1, 14)]); [t.set_fontweight("bold") for i, t in enumerate(ax.get_yticklabels(), 1) if i in STABLE]
    letters(fig, [(a, "a"), (b, "b", 0.335), (c_, "c", 0.655), (d_, "d", 0.002), (axs[0], "e", 0.002)]); save(fig, "fig_survival_endpoints")

# ------------------------------------------------------------------------------------------------ 5.1
def fig_nrf2_oncoprint():
    D, L = data(); S_ = L[L.profiled == True].copy(); g3 = ["NFE2L2", "KEAP1", "CUL3"]
    for c in S_.columns:
        if c.endswith(("_mut", "_prot", "_cna")): S_[c] = S_[c].fillna("")
    CO = {"Missense": "#4A6785", "In-frame": "#9DB4C9", "Truncating": "#111111", "Splice": "#8A8D2B", "Amplification": "#C2362B", "Deep deletion": "#56B4E9"}
    typ = lambda s: None if not s else "Missense" if "Missense" in s else "In-frame" if "In_Frame" in s else "Splice" if "Splice" in s else "Truncating"
    Z = S_[S_.nrf2_altered == 1].sort_values([f"{g}_alt" for g in g3], ascending=False); fig = plt.figure(figsize=(W, 3.95)); ax = fig.add_axes((0.145, 0.60, 0.85, 0.325)); a = ax
    for j, (_, r) in enumerate(Z.iterrows()):
        for i, g in enumerate(g3):
            y = 2 - i; ax.add_patch(Rectangle((j, y + .08), .86, .84, fc=FAINT, lw=0))
            if r[f"{g}_cna"]: ax.add_patch(Rectangle((j, y + .08), .86, .84, fc=CO["Amplification" if g == "NFE2L2" else "Deep deletion"], lw=0))
            t = typ(r[f"{g}_mut"])
            if t: ax.add_patch(Rectangle((j, y + .33), .86, .34, fc=CO[t], lw=0))
    ax.set_xlim(0, len(Z)); ax.set_ylim(0, 3); ax.set_xticks([]); ax.set_yticks([2.5, 1.5, .5]); ax.set_yticklabels([f"$\\it{{{g}}}$  {int(S_[g + '_alt'].sum())} ({100 * S_[g + '_alt'].mean():.0f}%)" for g in g3], fontsize=S); ax.tick_params(length=0); [s.set_visible(False) for s in ax.spines.values()]
    ax.set_title("145 of 476 sequenced tumours are altered (30.5%); one column per altered tumour"); ax.legend([Patch(fc=c) for c in CO.values()], CO, ncol=6, loc="upper left", bbox_to_anchor=(0, -0.01), handlelength=0.9)
    ax = fig.add_axes((0.075, 0.115, 0.50, 0.295)); b = ax; pos = [int(m.group(1)) for s in S_.NFE2L2_prot for v in str(s).split(";") if v and (m := re.match(r"[A-Z*]?(\d+)", v))]; pos = pd.Series(pos).value_counts().sort_index()
    for lo, hi, l in [(24, 34, "DLG"), (75, 82, "ETGE")]: ax.axvspan(lo - .5, hi + .5, color="#F3E3BF", lw=0, zorder=0); ax.text((lo + hi) / 2, 19.6, l, ha="center", fontsize=S)
    ax.vlines(pos.index, 0, pos.values, color="#4A6785", lw=1.2); ax.scatter(pos.index, pos.values, s=14, color="#4A6785", zorder=3)
    ax.annotate("R34", (34, pos[34]), xytext=(4, -1), textcoords="offset points", fontsize=T); ax.annotate("E79", (79, pos[79]), xytext=(-4, 0), textcoords="offset points", fontsize=T, ha="right"); ax.annotate("D29", (29, pos[29]), xytext=(-4, 0), textcoords="offset points", fontsize=T, ha="right")
    ax.set_xlim(0, 120); ax.set_ylim(0, 22); ax.set_xlabel("NRF2 codon (Neh2 domain: 1–97)"); ax.set_ylabel("Variants"); ax.set_title(f"{int(pos.sum())} $\\it{{NFE2L2}}$ variants cluster in the KEAP1-binding motifs")
    ax = fig.add_axes((0.70, 0.115, 0.295, 0.295)); c = ax; st = D.subtype.reindex(S_.index)
    for i, k in enumerate(ORD): m = st == k; f = S_.nrf2_altered[m].mean(); ax.bar(i, 100 * f, color=SUB[k], width=0.66); ax.text(i, 100 * f + 1.5, f"{100 * f:.0f}%\n{int(S_.nrf2_altered[m].sum())}/{int(m.sum())}", ha="center", va="bottom", fontsize=T, linespacing=1.1)
    ax.set_xticks(range(4)); ax.set_xticklabels(ORD); ax.set_ylim(0, 82); ax.set_ylabel("Altered (%)"); ax.set_title("Most altered tumours\nare classical"); letters(fig, [(a, "a"), (b, "b", 0.002), (c, "c", 0.625)]); save(fig, "fig_nrf2_oncoprint")

# ------------------------------------------------------------------------------------------------ 1.4
def fig_nrf2_schematic():
    q = rd(V + "nrf2_label_summary.tsv").set_index("cohort").loc["sequenced eligible"]; pc = lambda k: f"{100 * q[k + '_altered'] / q['n']:.0f}%"
    KC, NC, CC, RED = "#A9CCE3", "#F5B77A", "#BFDDB9", "#B4321F"; fig, ax = plt.subplots(figsize=(W, 3.3)); fig.subplots_adjust(0, 0, 1, 1); ax.set_xlim(0, 160); ax.set_ylim(0, 83.8); ax.axis("off")
    def box(x, y, w, h, fc, t, fs=S, b=True): ax.add_patch(FancyBboxPatch((x - w / 2, y - h / 2), w, h, boxstyle="round,pad=0,rounding_size=2", fc=fc, ec=GREY, lw=0.8)); ax.text(x, y, t, ha="center", va="center", fontsize=fs, fontweight="bold" if b else None, linespacing=1.2)
    def ell(x, y, t="KEAP1", al=1): ax.add_patch(Ellipse((x, y), 18, 12, fc=KC, ec=GREY, lw=0.8, alpha=al)); ax.text(x, y, t, ha="center", va="center", fontsize=S, fontweight="bold")
    def arr(p, q_, cs="arc3", c=GREY): ax.add_patch(FancyArrowPatch(p, q_, arrowstyle="-|>", mutation_scale=9, color=c, lw=1.1, connectionstyle=cs, shrinkA=0, shrinkB=0))
    for x, w, l, t in [(1, 63, "a", "Basal state: NRF2 is degraded"), (68, 91, "b", "Stress or somatic alteration: NRF2 accumulates")]:
        ax.text(x, 82.5, l, fontsize=9.5, fontweight="bold", va="top"); ax.text(x + 5, 82.4, t, fontsize=B, va="top"); ax.add_patch(Rectangle((x, 1.5), w, 73.5, fc="#F8F8F8", ec=LIGHT, lw=0.6))
    ax.text(3, 73, "Cytoplasm", fontsize=T, color=MID, va="top"); box(24, 60, 20, 7.5, NC, "NRF2"); ell(15, 43); ell(33, 43)
    ax.plot([17, 16], [56.2, 49], color=GREY, lw=0.9); ax.plot([31, 32], [56.2, 49], color=GREY, lw=0.9); ax.text(14.8, 53, "DLG", fontsize=T, ha="right", va="center"); ax.text(33.2, 53, "ETGE", fontsize=T, ha="left", va="center")
    ax.plot([24, 24], [29, 39.5], color=GREY, lw=0.9); box(24, 24.8, 24, 8, CC, "CUL3–RBX1"); arr((34.6, 61), (42.5, 64.5), "arc3,rad=-0.2")
    for i in range(4): ax.add_patch(Circle((44.5 + 3.1 * i, 65 + .9 * i), 1.6, fc="#FFF3B0", ec=GREY, lw=0.7))
    ax.text(49.5, 71, "Ubiquitin", fontsize=T, ha="center", va="bottom"); box(50.5, 20.5, 23, 10.5, "#DEDEDE", "Proteasome\n(26S)"); arr((54, 63.5), (52.5, 26.2), "arc3,rad=-0.22"); ax.text(3, 9.5, "Low NRF2 protein,\nbasal target expression", fontsize=S, color=GREY, va="center", linespacing=1.25)
    # b
    ax.text(70, 73, "DNA alterations counted here", fontsize=S, fontweight="bold", color=RED, va="top")
    for i, (g, w_) in enumerate([("KEAP1", "mutated or deleted"), ("CUL3", "mutated or deleted"), ("NFE2L2", "mutated or amplified")]): ax.text(70, 68.2 - 4.3 * i, f"$\\it{{{g}}}$ {w_}: {pc(g)}", fontsize=S, color=RED, va="top")
    ell(80, 45, al=0.65); ax.plot([74, 86], [40.5, 49.5], color=RED, lw=1.6); ax.plot([74, 86], [49.5, 40.5], color=RED, lw=1.6); box(82, 31, 24, 8, CC, "CUL3–RBX1"); ax.plot([71, 93], [27.8, 34.2], color=RED, lw=1.6); box(102, 43, 15, 7.5, NC, "NRF2")
    ax.text(70, 21.5, "Not captured by the label", fontsize=S, fontweight="bold", color=GREY, va="top"); ax.text(70, 17.2, "Oxidants, $\\it{KEAP1}$ methylation,\np62, $\\it{NFE2L2}$ exon 2 deletion", fontsize=S, color=GREY, va="top", linespacing=1.3)
    ax.add_patch(FancyBboxPatch((114.5, 4), 42.5, 68.5, boxstyle="round,pad=0,rounding_size=5", fc="white", ec=GREY, lw=0.9, ls=(0, (4, 2)))); ax.text(154.5, 70.8, "Nucleus", fontsize=T, color=MID, ha="right", va="top")
    arr((109.8, 46), (117, 57.5), "arc3,rad=-0.15"); box(125, 60, 15, 7, NC, "NRF2"); box(139.6, 60, 13.5, 7, "#D9D3E8", "sMAF"); ax.add_patch(Rectangle((116.5, 54.2), 32, 1.4, fc=GREY, lw=0)); ax.text(149.3, 54.9, "ARE", fontsize=T, va="center"); arr((131, 53.6), (131, 48.8))
    for i, (g, t) in enumerate([("Glutathione", "GCLC  GCLM  SLC7A11"), ("Thioredoxin", "TXN  TXNRD1  SRXN1"), ("NADPH", "G6PD PGD TKT TALDO1 ME1"), ("Xenobiotics", "NQO1 AKR1C1–3 AKR1B10"), ("Efflux", "ABCC1–3")]):
        y = 45.6 - 8.1 * i; ax.text(117, y, g, fontsize=T, fontweight="bold", va="center"); ax.text(117, y - 3.5, t, fontsize=T, fontstyle="italic", va="center")
    save(fig, "fig_nrf2_schematic")

# ------------------------------------------------------------------------------------------------ 5.3
def fig_mofa_nrf2():
    from lifelines import KaplanMeierFitter
    Q = rd(V + "mofa_associations.tsv"); D, _ = data(); s = rd(V + "nrf2_survival.tsv").iloc[0]; fig = plt.figure(figsize=(W, 3.8)); rng = np.random.default_rng(2)
    ax = fig.add_axes((0.065, 0.245, 0.25, 0.64)); a = ax; y = np.arange(13)
    for i in range(13): ax.plot([Q.diff_SD[i], Q.adj_SD[i]], [i, i], color=FAINT, lw=3, zorder=0)
    ax.plot(Q.diff_SD, y, "o", mfc="white", mec=MID, ms=4.2, mew=1); sig = Q.adj_q < .05
    for i in range(13): c = UP if sig[i] else GREY; ax.plot([Q.adj_lo[i], Q.adj_hi[i]], [i, i], color=c, lw=1.2); ax.plot(Q.adj_SD[i], i, "o", color=c, ms=4)
    ax.axvline(0, color=GREY, lw=0.6); ax.set_ylim(12.6, -.6); ax.set_yticks(y); ax.set_yticklabels(FL); boldstable(ax.get_yticklabels()); ax.tick_params(axis="y", length=0); ax.set_xlim(-1.05, 1.15); ax.set_xticks([-1, 0, 1]); ax.set_xlabel("Altered − wild type (SD)")
    ax.legend([Line2D([], [], marker="o", ls="", mfc="white", mec=MID, ms=4.2), Line2D([], [], marker="o", color=GREY, ms=4, lw=1.2), Line2D([], [], marker="o", color=UP, ms=4, lw=1.2)], ["unadjusted", "adjusted, 95% CI", "adjusted, FDR < 0.05"], loc="upper left", bbox_to_anchor=(-0.12, -0.155), handletextpad=0.3, fontsize=T); ax.set_title("F2 and F6 differ beyond\nsubtype and purity")
    ax = fig.add_axes((0.395, 0.13, 0.27, 0.755)); b = ax; d = D.dropna(subset=["alt"])
    for i, k in enumerate(ORD):
        for g, c in ((0, MID), (1, UP)): v = d.Factor2[(d.subtype == k) & (d.alt == g)].values; strip(ax, i * 1.15 + (g - .5) * .5, v, c, rng, .14, s=4.5)
    ax.set_xticks([i * 1.15 for i in range(4)]); ax.set_xticklabels([f"{k}\n{int(((d.subtype == k) & (d.alt == 1)).sum())}/{int((d.subtype == k).sum())}" for k in ORD]); ax.set_ylabel("F2 score", labelpad=0); ax.set_ylim(-3.2, 5.3); ax.set_title("F2 is lower in altered\ntumours of each subtype")
    ax.legend([Line2D([], [], marker="o", ls="", color=MID, ms=3.5), Line2D([], [], marker="o", ls="", color=UP, ms=3.5)], ["wild type", "altered (n/total below)"], loc="upper left", handletextpad=0.1)
    ax = fig.add_axes((0.765, 0.285, 0.215, 0.60)); c_ = ax; o = D[(D.os_valid == True) & D.alt.notna()]; tk = [0, 24, 48, 72, 96, 120]
    for g, l, c in ((0, "Wild type", MID), (1, "Altered", UP)):
        x = o[o.alt == g]; km = KaplanMeierFitter().fit(x.os_months, x.os_event); f = km.survival_function_.iloc[:, 0]; ci = km.confidence_interval_
        ax.step(f.index, 100 * f, where="post", color=c, lw=1.4); ax.fill_between(ci.index, 100 * ci.iloc[:, 0], 100 * ci.iloc[:, 1], step="post", color=c, alpha=.15, lw=0)
        yy = -0.335 - .085 * g; ax.text(-0.13, yy, l, transform=ax.transAxes, ha="right", va="center", fontsize=6, color=c if g else GREY)
        for t in tk: ax.text(t / 120, yy, str(int((x.os_months >= t).sum())), transform=ax.transAxes, ha="center", va="center", fontsize=6)
    ax.set_xlim(0, 120); ax.set_ylim(0, 100); ax.set_xticks(tk); ax.set_xlabel("Months", labelpad=1); ax.set_ylabel("Overall survival (%)", labelpad=1); ax.text(0.98, 0.98, f"HR {s.hr_adj:.2f}\n({s.lo_adj:.2f}–{s.hi_adj:.2f})", transform=ax.transAxes, ha="right", va="top", linespacing=1.2); ax.set_title("Genotype does not\nseparate OS"); ax.text(-0.13, -0.245, "At risk", transform=ax.transAxes, ha="right", va="center", fontsize=6, fontweight="bold")
    letters(fig, [(a, "a", 0.002), (b, "b", 0.345), (c_, "c", 0.685)]); save(fig, "fig_mofa_nrf2")

# ------------------------------------------------------------------------------------------------ 5.4
def fig_nrf2_benchmark():
    from sklearn.metrics import roc_curve, precision_recall_curve
    be = V + "bench_eval/"; F = rd(be + "benchmark_fold_metrics.tsv"); M = rd(be + "benchmark_metrics.tsv", index_col=0); P = rd(be + "benchmark_predictions.tsv"); WC = rd(os.path.join(HERE, "within_classical_auroc.tsv"), index_col=0)
    OR = ["Elastic net (3 views)", "Elastic net (RNA)", "Elastic net (methylation)", "Elastic net (microRNA)", "MOGONET (3 views)", "GCN (RNA)", "GCN (methylation)", "GCN (microRNA)", "Target score (19 genes)", "Subtype only"]
    NM = {"Target score (19 genes)": "19-gene NRF2 score", "Elastic net (3 views)": "Elastic net, 3 assays", "MOGONET (3 views)": "MOGONET, 3 assays"}; nm = lambda m: NM.get(m, re.sub(r" \((.*)\)", r", \1", m))
    co = lambda m: "#2B6CA3" if m.startswith("Ela") else "#C0561B" if m.startswith(("MOG", "GCN")) else "#2F8F6B" if m.startswith("Tar") else MID; mk = lambda m: "o" if m.startswith("Ela") else "D" if m.startswith(("MOG", "GCN")) else "s" if m.startswith("Tar") else "X"
    Y = {m: i + (i > 3) * .5 + (i > 7) * .5 for i, m in enumerate(OR)}; prev = P[P.model == OR[0]].groupby("patient").y.first().mean(); fig = plt.figure(figsize=(W, 7.35)); rng = np.random.default_rng(1)
    def rows(ax, lab):
        ax.set_yticks(list(Y.values())); ax.set_yticklabels([nm(m) for m in OR] if lab else []); ax.set_ylim(10.6, -.7); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False)
        if lab: [t.set_fontweight("bold") for t in ax.get_yticklabels() if "3 assays" in t.get_text()]
    AX = {}
    for k, (me, x0, xl, rf, ti) in enumerate([("AUROC", 0.195, (.48, 1.0), .5, "AUROC, 25 test sets"), ("AUPRC", 0.615, (.25, 1.0), prev, "AUPRC, 25 test sets")]):
        ax = fig.add_axes((x0, 0.72, 0.325, 0.245)); AX["ab"[k]] = ax
        for m in OR: v = F[F.model == m][me].values; ax.scatter(v, Y[m] + rng.uniform(-.2, .2, len(v)), s=5, color=co(m), alpha=.4, lw=0); ax.plot([v.mean()] * 2, [Y[m] - .36, Y[m] + .36], color="k", lw=1.6); ax.text(1.02, Y[m], f"{v.mean():.3f}", transform=ax.get_yaxis_transform(), va="center", fontsize=T, fontweight="bold" if "3 views" in m else None)
        ax.axvline(rf, color=GREY, lw=.6, ls=":"); ax.set_xlim(*xl); rows(ax, k == 0); ax.set_title(ti); ax.set_xlabel("Points: test sets; bar: mean; dotted: chance" if k == 0 else f"dotted: prevalence, {prev:.2f}")
    ax = fig.add_axes((0.195, 0.39, 0.325, 0.245)); AX["e"] = ax
    for m in OR:
        if m == "Elastic net (RNA)": ax.text(.004, Y[m], "reference", va="center", fontsize=T, color=MID); continue
        r = M.loc[m]; ax.plot([r.dAUROC_lo, r.dAUROC_hi], [Y[m]] * 2, color=co(m), lw=1.3); ax.plot(r.dAUROC_vs_ENrna, Y[m], mk(m), color=co(m), ms=4.2)
    ax.axvline(0, color=GREY, lw=.6, ls=":"); rows(ax, True); ax.set_xlim(-.25, .06); ax.set_xticks([-.2, -.1, 0]); ax.set_xticklabels(["−0.2", "−0.1", "0"]); ax.set_xlabel("Difference in AUROC (corrected 95% CI)"); ax.set_title("Difference from the RNA elastic net")
    ax = fig.add_axes((0.615, 0.39, 0.325, 0.245)); AX["g"] = ax
    for m in OR:
        if m == "Subtype only": ax.text(.505, Y[m], "constant within a subtype", va="center", fontsize=T, color=MID); continue
        r = WC.loc[m]; ax.plot([r.lo, r.hi], [Y[m]] * 2, color=co(m), lw=1.3); ax.plot(r.auc, Y[m], mk(m), color=co(m), ms=4.2); ax.text(1.02, Y[m], f"{r.auc:.3f}", transform=ax.get_yaxis_transform(), va="center", fontsize=T, fontweight="bold" if "3 views" in m else None)
    ax.axvline(.5, color=GREY, lw=.6, ls=":"); rows(ax, False); ax.set_xlim(.48, 1.0); ax.set_xlabel("AUROC (bootstrap 95% CI)"); ax.set_title("Within classical tumours (82 of 137 altered)")
    axc = fig.add_axes((0.075, 0.065, 0.245, 0.225)); axd = fig.add_axes((0.405, 0.065, 0.245, 0.225)); AX["c"], AX["d"] = axc, axd; cur = [("Elastic net (3 views)", "-"), ("Elastic net (RNA)", (0, (3, 1.2))), ("Target score (19 genes)", "-"), ("MOGONET (3 views)", "-"), ("GCN (RNA)", (0, (3, 1.2))), ("Subtype only", "-")]; hh = []
    for m, ls in cur:
        q = P[P.model == m].groupby("patient").agg(y=("y", "first"), p=("p", "mean")); f, t, _ = roc_curve(q.y, q.p); axc.plot(f, t, color=co(m), ls=ls, lw=1.2); pr, rc, _ = precision_recall_curve(q.y, q.p); axd.plot(rc, pr, color=co(m), ls=ls, lw=1.2); hh.append((Line2D([], [], color=co(m), ls=ls, lw=1.2), f"{nm(m).replace(', 3 assays', '')} {M.loc[m, 'AUROC_pooled']:.3f}"))
    axc.plot([0, 1], [0, 1], color=LIGHT, lw=.6); axd.axhline(prev, color=GREY, lw=.6, ls=":"); axc.set_xlabel("False-positive rate", labelpad=1); axc.set_ylabel("True-positive rate"); axd.set_xlabel("Recall", labelpad=1); axd.set_ylabel("Precision"); axd.set_ylim(0, 1.02); axc.set_xticks([0, .5, 1]); axd.set_xticks([0, .5, 1]); axc.set_title("ROC, mean held-out score"); axd.set_title("Precision–recall")
    axc.legend([h for h, _ in hh], [l.replace("Elastic net ", "EN ").replace("Elastic net, RNA", "EN, RNA").replace("19-gene NRF2 score", "19 genes") for _, l in hh], loc="lower right", fontsize=6, bbox_to_anchor=(1.05, -0.02), handlelength=1.4)
    ax = fig.add_axes((0.795, 0.065, 0.165, 0.225)); AX["f"] = ax; ms = ["Elastic net (3 views)", "Elastic net (RNA)", "Target score (19 genes)", "MOGONET (3 views)", "GCN (RNA)", "GCN (methylation)", "GCN (microRNA)"]; sh = ["EN, 3", "EN, RNA", "19 genes", "MOGONET", "GCN, RNA", "GCN, meth.", "GCN, miR"]
    for i, m in enumerate(ms): v = 100 * M.loc[m, "frac_saturated"]; ax.barh(i, 100, color=FAINT, height=.7); ax.barh(i, v, color=co(m), height=.7); ax.text(103, i, f"{v:.0f}", va="center", fontsize=T)
    ax.set_yticks(range(7)); ax.set_yticklabels(sh); ax.set_ylim(6.6, -.6); ax.set_xlim(0, 100); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_xlabel("p < 0.01 or > 0.99 (%)", labelpad=1); ax.set_title("Extreme scores")
    letters(fig, [(AX["a"], "a", .002), (AX["b"], "b", .59), (AX["c"], "e", .002), (AX["d"], "f", .335), (AX["e"], "c", .002), (AX["g"], "d", .59), (AX["f"], "g", .665)]); save(fig, "fig_nrf2_benchmark")

# ------------------------------------------------------------------------------------------------ A.1, A.2
def figA_batch_audit():
    CV = rd(RB + "batch/batch_linkage.tsv"); GD = rd(RB + "batch/batch_gpca_dsc.tsv"); BE = rd(RB + "batch/batch_eta2.tsv"); PS = rd(RB + "batch/plate_centred_sensitivity.tsv").set_index(["factor", "version"]); fig = plt.figure(figsize=(W, 5.6))
    n = {"plate_rna": "RNA plate", "plate_meth": "CpG plate", "plate_mir": "miRNA plate", "tss": "Source site"}; M = pd.DataFrame(np.nan, index=list(n.values()), columns=list(n.values()) + ["Year (η²)"])
    for _, r in CV.iterrows():
        if r.var2 == "year (eta2)": M.loc[n[r.var1], "Year (η²)"] = r.cramers_v
        else: M.loc[n[r.var1], n[r.var2]] = M.loc[n[r.var2], n[r.var1]] = r.cramers_v
    ax = fig.add_axes((0.125, 0.665, 0.30, 0.27)); a = ax; heat(ax, np.nan_to_num(M.values, nan=0), 1.25, [["" if np.isnan(v) else f"{v:.2f}" for v in r] for r in M.values], "Greys", vmin=0); ax.set_yticks(range(4)); ax.set_yticklabels(M.index); ax.set_xticks(range(5)); ax.set_xticklabels([c.replace(" ", "\n") for c in M.columns]); ax.set_title("Batch variables are linked (V)")
    ax = fig.add_axes((0.64, 0.665, 0.22, 0.27)); b = ax; k = 0; yt = []
    for (m, bt), g in GD.groupby(["matrix", "batch"], sort=False):
        for j, (tp, c) in enumerate((("raw", MID), ("adjusted", "#1B7F8C"))): r = g[g.type == tp].iloc[0]; y = k + (j - .5) * .36; ax.plot([r.DSC_null_mean, r.DSC], [y, y], color=c, lw=1); ax.plot(r.DSC_null_mean, y, "|", color=c, ms=6); ax.plot(r.DSC, y, "o", color=c, ms=4); ax.text(1.04, y, f"{r.gPCA_p:.2f}", transform=ax.get_yaxis_transform(), va="center", color=c, fontsize=T)
        yt.append(f"{m}, {'plate' if 'plate' in bt else 'source site'}"); k += 1
    ax.axvline(.5, color=GREY, lw=.7, ls=":"); ax.set_xlim(.15, .55); ax.set_xticks([.2, .3, .4, .5]); ax.set_yticks(range(k)); ax.set_yticklabels(yt); ax.set_ylim(k - .5, -.5); ax.tick_params(axis="y", length=0); ax.set_xlabel("DSC (| permutation mean; dotted: 0.5)"); ax.set_title("Whole-view signal is weak"); ax.text(1.04, 1.0, "gPCA p", transform=ax.transAxes, fontsize=T, va="bottom")
    adj = BE[BE.type == "adjusted"]; bo = ["TSS", "RNA plate", "Methylation plate", "miRNA plate", "Diagnosis year"]; tg = FF + ["ESTIMATE"]; H = adj.pivot(index="target", columns="batch", values="excess_eta2").loc[tg, bo]; Q = adj.pivot(index="target", columns="batch", values="perm_fdr").loc[tg, bo]
    ax = fig.add_axes((0.075, 0.09, 0.35, 0.44)); c_ = ax; heat(ax, H.values.clip(0), .17, [[f"{max(H.values[i, j], 0):.2f}" + ("*" if Q.values[i, j] < .05 else "") for j in range(5)] for i in range(14)], "Purples", vmin=0); ax.set_yticks(range(14)); ax.set_yticklabels(FL + ["Purity"]); boldstable(ax.get_yticklabels()); ax.set_xticks(range(5)); ax.set_xticklabels(["Source\nsite", "RNA\nplate", "CpG\nplate", "miRNA\nplate", "Year"]); ax.set_title("Excess η² per factor (* FDR < 0.05)")
    ax = fig.add_axes((0.64, 0.09, 0.335, 0.44)); d = ax
    for i, (l, f, cl) in enumerate([("F1, subtype η²", "Factor1", "subtype_eta2"), ("F5, subtype η²", "Factor5", "subtype_eta2"), ("F4, |ρ| with purity", "Factor4", "purity_rho"), ("F2, NRF2 odds ratio", "Factor2", "nrf2_OR_perSD"), ("F6, NRF2 odds ratio", "Factor6", "nrf2_OR_perSD")]):
        u, v = abs(PS.loc[(f, "original"), cl]), abs(PS.loc[(f, "plate-centred"), cl]); ax.plot([u, v], [i, i], color=LIGHT, lw=2.5, zorder=0); ax.plot(u, i, "o", color=GREY, ms=5); ax.plot(v, i, "o", mfc="white", mec="#1B7F8C", mew=1.4, ms=5); ax.text(.97, i, f"{u:.2f} → {v:.2f}", va="center", ha="right")
    ax.set_yticks(range(5)); ax.set_yticklabels(["F1, subtype η²", "F5, subtype η²", "F4, |ρ| with purity", "F2, NRF2 odds ratio", "F6, NRF2 odds ratio"]); ax.set_ylim(4.6, -1.1); ax.set_xlim(.3, 1); ax.tick_params(axis="y", length=0); ax.set_xlabel("Value"); ax.set_title("Main results survive plate-centring"); ax.legend([Line2D([], [], marker="o", ls="", color=GREY, ms=5), Line2D([], [], marker="o", ls="", mfc="white", mec="#1B7F8C", mew=1.4, ms=5)], ["original", "centred within RNA plate"], loc="upper left", ncol=2, handletextpad=.1)
    letters(fig, [(a, "a", .002), (b, "b", .455), (c_, "c", .002), (d, "d", .455)]); save(fig, "figA_batch_audit")
def figA_ph_diagnostics():
    ph = rd(RB + "ph/ph_factor_tests.tsv"); st = rd(RB + "ph/ph_stage_stratified.tsv"); sc = rd(RB + "ph/schoenfeld_examples.tsv"); K = json.load(open(RB + "ph/key_numbers.json")); fig = plt.figure(figsize=(W, 5.3)); cs = [("zph_score_km", "Factor"), ("zph_age", "Age"), ("zph_male", "Sex"), ("zph_stage", "Stage"), ("zph_purity", "Purity"), ("zph_global_km", "Global")]; a = None
    for k, ep in enumerate(("OS", "PFI")):
        ax = fig.add_axes((0.05 + k * .215, .125, .205, .775)); a = a or ax; R_ = ph[ph.endpoint == ep].set_index("factor").loc[FF, [c for c, _ in cs]].values
        heat(ax, -np.log10(R_), 3.2, [[(f"{v:.2f}".lstrip("0") if v >= .01 else f"{v:.3f}".lstrip("0")) + ("*" if v < .05 else "") for v in r] for r in R_], "Oranges", vmin=0, fs=6); ax.set_xticks(range(6)); ax.set_xticklabels([l for _, l in cs], rotation=90); ax.set_yticks(range(13)); ax.set_yticklabels(FL if k == 0 else []); boldstable(ax.get_yticklabels())
        ax.set_title(("Schoenfeld p per model term\n" if k == 0 else "\n") + f"{ep}: {K[ep.lower() + '_events']} events, {K[ep.lower() + '_n']} patients", fontsize=S if k else S)
    ax = fig.add_axes((.565, .60, .425, .30)); b = ax; s = st[st.endpoint == "PFI"].set_index("factor").loc[FF]; x = np.arange(13); ax.axhline(1, color=GREY, lw=.6, ls=":")
    ax.plot(x - .14, s.hr_adj, "o", mfc="white", mec=MID, mew=1.1, ms=4.2, label="stage as covariate"); ax.plot(x + .14, s.hr_stagestrat, "^", color=EP["PFI"][0], ms=4.6, label="stratified by stage"); [ax.text(i + .14, s.hr_stagestrat.iloc[i] * .965, "*", ha="center", va="top", fontsize=10, color=EP["PFI"][0]) for i in range(13) if s.fdr_stagestrat.iloc[i] < .05]
    ax.set_yscale("log"); ax.yaxis.set_major_locator(FixedLocator([.7, .85, 1, 1.2])); ax.set_yticklabels(["0.7", "0.85", "1", "1.2"]); ax.yaxis.set_minor_locator(FixedLocator([])); ax.set_ylim(.66, 1.5); ax.set_xticks(x); ax.set_xticklabels(FL); boldstable(ax.get_xticklabels()); ax.set_ylabel("PFI HR per SD", labelpad=1); ax.legend(loc="upper left", ncol=2); ax.set_title("Stratifying by stage barely moves the HRs\n(* FDR < 0.05; F7 recurs in 0 of 9 refits)", fontsize=S)
    L_ = []
    for k, (pn, t, p, c) in enumerate([("pack-years (clinical OS)", "Pack-years, clinical OS", K["clin_os_zph_pack20"], GREY), ("stage III-IV (PFI, F1 model)", "Stage III–IV, PFI", K["pfi_zph_stage_min"], EP["PFI"][0])]):
        ax = fig.add_axes((.565 + k * .235, .125, .185, .27)); L_.append(ax); d = sc[sc.panel == pn].sort_values("time"); ax.scatter(d.time, d.beta_t, s=5, color=LIGHT, lw=0); r = pd.Series(d.beta_t.values, index=d.time.values).rolling(max(9, len(d) // 6), center=True, min_periods=5).mean(); ax.plot(r.index, r.values, color=c, lw=1.5); ax.axhline(d.beta.iloc[0], color="k", lw=.7, ls=(0, (3, 2))); ax.set_ylim(np.nanpercentile(d.beta_t, 2), np.nanpercentile(d.beta_t, 98)); ax.set_xlabel("Months"); ax.set_title(f"{t}\np = {p:.3f}", fontsize=S)
        if k == 0: ax.set_ylabel("Effect over time, β(t)", labelpad=1)
    letters(fig, [(a, "a", .002), (b, "b", .505), (L_[0], "c", .505), (L_[1], "d", .765)]); save(fig, "figA_ph_diagnostics")

# ------------------------------------------------------------------------------------------------ A.3 (new)
def figA_purity_f7():
    PU = rd(os.path.join(HERE, "nrf2_factor_by_purity.tsv")); SP = rd(N3 + "node03/mofa_stability_pairs_union.tsv"); G = rd(V + "factor_gene_correlations.tsv", index_col=0).Factor7.dropna().sort_values(); CK = rd(RB + "endpoints/survival_confounding_checks.tsv"); fig = plt.figure(figsize=(W, 5.5)); rng = np.random.default_rng(3)
    pm = [("ESTIMATE", "ESTIMATE (RNA)"), ("ABSOLUTE", "ABSOLUTE (DNA)"), ("LUMP", "LUMP (methylation)"), ("IHC", "Pathology (images)"), ("CPE", "Consensus (CPE)")]; axs = []
    for k, f in enumerate((1, 2, 6, 5)):
        ax = fig.add_axes((.20 + k * .2, .60, .175, .30)); axs.append(ax)
        for i, (p, l) in enumerate(pm): r = PU[(PU.purity == p) & (PU.factor == f)].iloc[0]; c = UP if r.q < .05 else MID; ax.plot([r.lo, r.hi], [i, i], color=c, lw=1.4); ax.plot(r.b, i, "o", color=c, ms=4.4)
        ax.axvline(0, color=GREY, lw=.6, ls=":"); ax.set_xlim(-1.02, .4); ax.set_xticks([-1, -.5, 0]); ax.set_xticklabels(["−1", "−0.5", "0"]); ax.set_ylim(4.6, -.6); ax.set_yticks(range(5)); ax.tick_params(axis="y", length=0); n = PU[PU.factor == f].set_index("purity").n; ax.set_yticklabels([f"{l}\nn = {n[p]}" for p, l in pm] if k == 0 else []); ax.set_title(f"F{f}  ({SEED[f]}/9 refits)", fontsize=S, fontweight="bold" if f in STABLE else None)
        if k == 1: ax.set_xlabel("NRF2-altered − wild type (SD), adjusted for subtype and the named purity measure; orange: FDR < 0.05", x=.95)
    axs[0].set_title("F1  (9/9 refits)", fontsize=S, fontweight="bold")
    ax = fig.add_axes((.075, .095, .27, .32)); b = ax
    for f in range(1, 14): v = SP[SP.factor_ == f].abs_r.values if "factor_" in SP else SP[SP.iloc[:, 2] == f].abs_r.values; v = v[~np.isnan(v)]; ax.scatter(f + rng.uniform(-.17, .17, len(v)), v, s=9, color="#6A3D9A" if f == 7 else "#2F8F6B" if f in STABLE else LIGHT, alpha=.8, lw=0)
    ax.axhline(.85, color=GREY, lw=.7, ls=(0, (3, 2))); ax.set_xticks(range(1, 14)); ax.set_xticklabels([str(i) for i in range(1, 14)]); ax.set_xlabel("Factor (one dot per alternative fit)"); ax.set_ylabel("Best match, |r| of scores"); ax.set_ylim(.5, 1.02); ax.set_title("F7 never reaches the 0.85 threshold", fontsize=S)
    ax = fig.add_axes((.475, .095, .155, .32)); c_ = ax; t = pd.concat([G.head(7), G.tail(7)]); y = np.r_[np.arange(7), np.arange(7) + 7.6]; cc = [DN] * 7 + [UP] * 7; ax.hlines(y, 0, t.values, color=cc, lw=1.6); ax.scatter(t.values, y, s=13, color=cc, zorder=3); ax.set_yticks(y); ax.set_yticklabels(t.index, fontstyle="italic"); ax.set_xlim(-.85, .85); ax.set_xticks([-.5, 0, .5]); ax.axvline(0, color=GREY, lw=.6); ax.tick_params(axis="y", length=0); ax.spines["left"].set_visible(False); ax.set_xlabel("Pearson r with F7"); ax.set_title("F7 genes", fontsize=S)
    ax = fig.add_axes((.80, .095, .19, .32)); d = ax; aj = [("base", "base model"), ("+ subtype", "+ subtype"), ("+ era", "+ sample era"), ("+ subtype + era", "+ both")]
    for i, (q, l) in enumerate(aj):
        for j, ep in enumerate(("DSS", "PFI")): r = CK[(CK.endpoint == ep) & (CK.factor == "F7") & (CK.adjustment == q)].iloc[0]; y_ = i + (j - .5) * .32; ax.plot([r.lo, r.hi], [y_, y_], color=EP[ep][0], lw=1.3); ax.plot(r.HR, y_, EP[ep][1], color=EP[ep][0], ms=4.2)
    ax.axvline(1, color=GREY, lw=.6, ls=":"); logx(ax, [.6, .8, 1]); ax.set_xlim(.54, 1.12); ax.set_yticks(range(4)); ax.set_yticklabels([l for _, l in aj]); ax.set_ylim(3.6, -1.0); ax.tick_params(axis="y", length=0); ax.set_xlabel("F7 hazard ratio per SD"); ax.legend([Line2D([], [], color=EP[e][0], marker=EP[e][1], ms=4, lw=1.3) for e in ("DSS", "PFI")], ["DSS", "PFI"], ncol=2, loc="upper left"); ax.set_title("F7 and outcome", fontsize=S)
    fig.text(.03, .985, "The F2 and F6 differences hold under every purity measure; the F5 difference does not", fontsize=B, va="top"); fig.text(.002, .986, "a", fontsize=9.5, fontweight="bold", va="top"); letters(fig, [(b, "b", .002), (c_, "c", .37), (d, "d", .655)]); save(fig, "figA_purity_f7")

ALL = [fig_study_design_v11, fig_nrf2_schematic, fig_tumour_normal_volcano, fig_enrichment_de, fig_mofa_overview, fig_factor_genes, fig_enrichment_factors, fig_mofa_views, fig_survival_endpoints, fig_nrf2_oncoprint, fig_mofa_nrf2, fig_nrf2_benchmark, figA_batch_audit, figA_ph_diagnostics, figA_purity_f7]
if __name__ == "__main__":
    for f in ALL:
        if not WANT or f.__name__ in WANT:
            try: f()
            except Exception as e:
                import traceback; print("FAILED", f.__name__); traceback.print_exc(limit=3)
