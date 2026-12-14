"""Study design of thesis v11 (Figure 2.1): cohort, data views, NRF2 ground truth and the three analysis parts.
Usage: python fig_study_design_v11.py <out_dir> [denominators.tsv inputs_manifest.tsv nrf2_label_summary.tsv mofa_fit_summary.tsv factor_refits.tsv]
v7: all counts are read from the pipeline tables when the five optional arguments are given (run_v12.sh passes them)."""
import sys, os
import pandas as pd
import matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.patches import FancyBboxPatch
from lusc.figstyle import apply_style, OI, GREY

OD = sys.argv[1]
if len(sys.argv) > 6:
    den = pd.read_csv(sys.argv[2], sep="\t", index_col=0)["n"]; man = pd.read_csv(sys.argv[3], sep="\t").set_index("quantity").value
    lab = pd.read_csv(sys.argv[4], sep="\t", index_col=0); mf = pd.read_csv(sys.argv[5], sep="\t").set_index("quantity").value
    fr = pd.read_csv(sys.argv[6], sep="\t"); fr = fr[(fr.endpoint == "OS") & (fr.cohort == "all")]
    N = dict(union=int(den["nUnionTumours"]), neo=int(den["nNeoadjuvantExcluded"]), elig=int(den["nEligible"]), three=int(den["nCompleteMolecular"]),
             rna=int(mf["n_mRNA"]), meth=int(man["CpG eligible tumours"]), mir=int(man["microRNA eligible tumours"]),
             prna=int(man["RNA pairs"]), pcpg=int(man["CpG pairs"]), pmir=int(man["microRNA pairs"]),
             prof=int(lab.loc["sequenced eligible", "n"]), alt=int(lab.loc["sequenced eligible", "altered"]), bench=int(lab.loc["three-view", "n"]),
             k=int(mf["active_factors_best"]), cox=int(fr.n_adj.iloc[0]))
else:
    N = dict(union=501, neo=7, elig=494, three=339, rna=494, meth=368, mir=340, prna=51, pcpg=40, pmir=45, prof=476, alt=145, bench=329, k=13, cox=478)
N["pct"] = 100 * N["alt"] / N["prof"]
apply_style(sizes=(8, 7, 6))
fig, ax = plt.subplots(figsize=(7.2, 4.6)); ax.set_xlim(0, 100); ax.set_ylim(0, 64); ax.axis("off")

def box(x, y, w, h, title, body, fc, ec="#9aa5b1"):
    ax.add_patch(FancyBboxPatch((x, y), w, h, boxstyle="round,pad=0.25,rounding_size=1.2", fc=fc, ec=ec, lw=0.8))
    ax.text(x + w / 2, y + h - 1.6, title, ha="center", va="top", fontsize=7.2, fontweight="bold", color="#1f2d3d")
    ax.text(x + w / 2, y + h - 5.4, body, ha="center", va="top", fontsize=6.1, color="#1f2d3d", linespacing=1.35)

def arrow(x0, y0, x1, y1):
    ax.annotate("", xy=(x1, y1), xytext=(x0, y0), arrowprops=dict(arrowstyle="-|>", color="#6b7785", lw=0.8, mutation_scale=7))

box(2, 50, 30, 12, "TCGA-LUSC benchmark", f"{N['union']} tumours with RNA\n{N['neo']} neoadjuvant excluded → {N['elig']} eligible", "#eef2f6")
box(36, 50, 30, 12, "Molecular views (tumours)", f"RNA {N['rna']} · methylation {N['meth']}\nmicroRNA {N['mir']} · all three {N['three']}\npaired normals {N['prna']} / {N['pcpg']} / {N['pmir']}", "#eaf2fb")
box(70, 50, 28, 12, "DNA-level test case", f"MC3 mutations + GISTIC2 CNA\nNFE2L2 · KEAP1 · CUL3\n{N['prof']} profiled · {N['alt']} altered ({N['pct']:.1f}%)", "#fdf0e6")
arrow(32.5, 56, 35.5, 56); arrow(66.5, 56, 69.5, 56)
box(2, 6, 30, 36, "1 · Single-omic landscape", "Paired tumour–normal contrasts\n(limma; RNA, CpGs, microRNA)\n\nPCA · GO / KEGG enrichment\nPROGENy pathway activity\n\nCpG-island context, cis\nmethylation–expression coupling\n\nmicroRNA–target relationships\n\nChapter 3", "#f4f8fc", OI["blue"])
box(36, 6, 30, 36, "2 · Unsupervised (MOFA2)", f"{N['elig']} tumours, {N['k']} factors\n\nVariance per view, seed stability\n\nAnnotation: top genes, gene–factor\nGSEA, PROGENy correlations\n\nSubtype, purity, stage, age,\nsex, smoking\n\nOS: Cox per factor ({N['cox']})\n\nChapter 4", "#f3faf6", OI["green"])
box(70, 6, 28, 36, "3 · NRF2-axis case study", f"Alteration landscape, target\nexpression; factors adjusted for\nsubtype and purity ({N['prof']})\n\nPrediction, {N['bench']} tumours:\nMOGONET vs elastic net,\ntarget score, subtype only\n(5 × 5-fold nested CV)\n\nBiomarkers vs MOFA2 factors\n\nChapter 5", "#fdf6ef", OI["vermillion"])
for x in (17, 51): arrow(x, 49.5, x, 42.5)
arrow(84, 49.5, 84, 42.5); arrow(66.4, 24, 69.6, 24)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(OD, f"fig_study_design_v11.{ext}"), dpi=600, bbox_inches="tight")
