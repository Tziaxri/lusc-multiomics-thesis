"""Functional enrichment (thesis v11): a, GO:BP sets most enriched among genes up/down in tumour vs paired normal (fgsea NES);
b, NES of selected GO:BP/KEGG sets along each MOFA2 factor (gene-factor correlation ranking).
c-f (v11.3), running enrichment-score curves in the style of fgsea::plotEnrichment for four sets (stage s37 curve data).
Inputs: enrichment_de.tsv, enrichment_factors.tsv (stage s24); fgsea_curves.tsv, fgsea_ticks.tsv (s37).
Usage: python fig_enrichment.py <dir> <out_dir> <curve_dir>"""
import sys, os, textwrap
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from lusc.figstyle import apply_style, OI, GREY

D, OD = sys.argv[1], sys.argv[2]; CD = sys.argv[3] if len(sys.argv) > 3 else None
apply_style(sizes=(8, 7, 6))
E = pd.read_csv(os.path.join(D, "enrichment_de.tsv"), sep="\t"); F = pd.read_csv(os.path.join(D, "enrichment_factors.tsv"), sep="\t")
SHORT = {"ANTIGEN_PROCESSING_AND_PRESENTATION": "ANTIGEN_PRESENTATION", "METABOLISM_OF_XENOBIOTICS_BY_CYTOCHROME_P450": "XENOBIOTIC_METABOLISM_BY_CYP450",
         "DNA_METHYLATION_DEPENDENT_CONSTITUTIVE_HETEROCHROMATIN_FORMATION": "DNA_METHYLATION-DEPENDENT_HETEROCHROMATIN",
         "INVOLVED_IN_IMMUNE_RESPONSE": "IN_IMMUNE_RESPONSE", "CYTOKINE_CYTOKINE_RECEPTOR": "CYTOKINE-RECEPTOR", "TGF_BETA": "TGF-BETA"}
ACR = {"Dna": "DNA", "dna": "DNA", "Ecm": "ECM", "ecm": "ECM", "Tgf-beta": "TGF-β", "tgf-beta": "TGF-β", "Cyp450": "CYP450", "cyp450": "CYP450",
       "Rna": "RNA", "rna": "RNA", "Mhc": "MHC", "mhc": "MHC", "Ii": "II", "ii": "II"}
def pretty(s, n=40):
    s = s.replace("GOBP_", "").replace("KEGG_", "")
    for k, v in SHORT.items(): s = s.replace(k, v)
    s = s.replace("_", " ").capitalize()
    s = " ".join(ACR.get(w, w) for w in s.split(" "))
    return s if len(s) <= n else "\n".join(textwrap.wrap(s, n))
def bars(ax, coll, n, title):
    g = E[(E.collection == coll) & (E.padj < 0.05)]
    sel = pd.concat([g.nlargest(n, "NES"), g.nsmallest(n, "NES").iloc[::-1]]); y = np.arange(len(sel))[::-1]
    ax.barh(y, sel.NES, color=[OI["vermillion"] if v > 0 else OI["blue"] for v in sel.NES], height=0.7)
    ax.set_yticks(y); ax.set_yticklabels([pretty(p) for p in sel.pathway], fontsize=5.8)
    ax.axvline(0, color="#888", lw=0.6); ax.set_xlabel("NES (tumour vs paired normal)"); ax.set_title(title, loc="left")

def letters(fig, axes, ls):
    fig.canvas.draw(); rr = fig.canvas.get_renderer()
    for ax, l in zip(axes, ls):
        tb = ax._left_title.get_window_extent(rr).transformed(fig.transFigure.inverted())
        fig.text(tb.x0 - 0.01, tb.y1, l, fontsize=9, fontweight="bold", va="top", ha="right")

# Figure for Chapter 3: tumour vs normal (a, b bars; c-f running-score curves)
fig = plt.figure(figsize=(7.2, 6.4)); G = fig.add_gridspec(2, 1, height_ratios=[1.05, 0.8], hspace=0.42)
gt = G[0].subgridspec(1, 2, wspace=1.25, width_ratios=[1, 0.8]); axes = [fig.add_subplot(gt[0]), fig.add_subplot(gt[1])]
bars(axes[0], "GOBP", 8, "GO biological processes")
bars(axes[1], "KEGG", 6, "KEGG pathways")
LET = list(axes)
if CD:
    Cv = pd.read_csv(os.path.join(CD, "fgsea_curves.tsv"), sep="\t"); Tk = pd.read_csv(os.path.join(CD, "fgsea_ticks.tsv"), sep="\t")
    N = int(pd.read_csv(os.path.join(CD, "fgsea_ranked_stat.tsv"), sep="\t")["rank"].max())
    SETS = [("KEGG_DNA_REPLICATION", "DNA replication (KEGG)"), ("GOBP_MITOTIC_SISTER_CHROMATID_SEGREGATION", "Mitotic sister chromatid\nsegregation (GO)"),
            ("KEGG_COMPLEMENT_AND_COAGULATION_CASCADES", "Complement and coagulation\ncascades (KEGG)"),
            ("GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_PEPTIDE_ANTIGEN", "Antigen presentation of\nexogenous peptide (GO)")]
    gb = G[1].subgridspec(1, 4, wspace=0.42)
    for j, (st, lab) in enumerate(SETS):
        sg = gb[j].subgridspec(2, 1, height_ratios=[1, 0.16], hspace=0.05)
        ax = fig.add_subplot(sg[0]); axt = fig.add_subplot(sg[1], sharex=ax); LET.append(ax)
        c = Cv[Cv.set == st]; r = E[(E.pathway == st)].iloc[0]; col = OI["vermillion"] if r.NES > 0 else OI["blue"]
        ax.plot(c["rank"], c.ES, color=col, lw=1.1); ax.axhline(0, color=GREY, lw=0.5)
        es = c.ES.max() if r.NES > 0 else c.ES.min(); ax.axhline(es, color=col, lw=0.6, ls="--")
        ax.set_title(lab, loc="left", fontsize=6.5); ax.set_xlim(0, N); ax.tick_params(axis="x", labelbottom=False)
        le = r.leadingEdge.split(";")[:5]
        ax.text(0.97 if r.NES > 0 else 0.03, 0.95 if r.NES > 0 else 0.05, f"NES {r.NES:.2f}\nFDR {r.padj:.0e}\n{int(r['size'])} genes",
                transform=ax.transAxes, ha="right" if r.NES > 0 else "left", va="top" if r.NES > 0 else "bottom", fontsize=5.5)
        ax.text(0.1 if r.NES > 0 else 0.42, 0.45 if r.NES > 0 else 0.93, "\n".join(le[:4]), transform=ax.transAxes, ha="left",
                va="top", fontsize=5, fontstyle="italic", color=GREY)
        if j == 0: ax.set_ylabel("Running enrichment score")
        axt.vlines(Tk[Tk.set == st]["rank"], 0, 1, color="k", lw=0.3); axt.set_yticks([]); axt.set_xlim(0, N)
        axt.set_xticks([0, 6000, 12000, 18000]); axt.set_xticklabels(["0", "6k", "12k", "18k"], fontsize=5.5)
        if j == 0: axt.set_xlabel("Gene rank (increased → decreased in tumour)", fontsize=6, loc="left")
        for s_ in ("top", "right"): ax.spines[s_].set_visible(False)
letters(fig, LET, "abcdef"[:len(LET)])
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OD, f"fig_enrichment_de.{ext}"), dpi=600, bbox_inches="tight")

# Figure for Chapter 4: factors
fig, ax = plt.subplots(figsize=(5.6, 3.6))
sets = ["KEGG_DNA_REPLICATION", "KEGG_CELL_CYCLE", "KEGG_METABOLISM_OF_XENOBIOTICS_BY_CYTOCHROME_P450", "KEGG_GLUTATHIONE_METABOLISM",
        "GOBP_RESPONSE_TO_OXIDATIVE_STRESS", "GOBP_KERATINOCYTE_DIFFERENTIATION", "GOBP_CILIUM_MOVEMENT", "KEGG_OXIDATIVE_PHOSPHORYLATION",
        "KEGG_ECM_RECEPTOR_INTERACTION", "KEGG_TGF_BETA_SIGNALING_PATHWAY", "KEGG_ANTIGEN_PROCESSING_AND_PRESENTATION",
        "KEGG_CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION", "GOBP_ADAPTIVE_IMMUNE_RESPONSE", "GOBP_DNA_METHYLATION_DEPENDENT_CONSTITUTIVE_HETEROCHROMATIN_FORMATION"]
facs = [f"Factor{i}" for i in range(1, 14)]
M = F[F.pathway.isin(sets)].pivot_table(index="pathway", columns="ranking", values="NES").reindex(index=sets, columns=facs)
Q = F[F.pathway.isin(sets)].pivot_table(index="pathway", columns="ranking", values="padj").reindex(index=sets, columns=facs)
im = ax.imshow(M.values, cmap="RdBu_r", vmin=-3, vmax=3, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if Q.values[i, j] < 0.05 and abs(M.values[i, j]) >= 2: ax.text(j, i, "•", ha="center", va="center", fontsize=6, color="w" if abs(M.values[i, j]) > 2.4 else "k")
ax.set_xticks(range(13)); ax.set_xticklabels([f.replace("Factor", "F") for f in facs])
for i in (0, 1, 4, 12): ax.get_xticklabels()[i].set_fontweight("bold")
ax.set_yticks(range(len(sets))); ax.set_yticklabels([pretty(s) for s in sets], fontsize=5.8)
cb = fig.colorbar(im, ax=ax, fraction=0.03, pad=0.02); cb.set_label("NES")
ax.set_title("Gene-set enrichment along each factor (• FDR < 0.05 and |NES| ≥ 2; bold: stable in 9/9 seeds)", loc="left", fontsize=6.5)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OD, f"fig_enrichment_factors.{ext}"), dpi=600, bbox_inches="tight")
