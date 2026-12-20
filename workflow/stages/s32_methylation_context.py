"""Methylation context and cis coupling with expression (thesis v11, Chapter 3).
1. Enrichment of gained and lost DMPs (paired limma on M-values; FDR < 0.05, |delta beta| >= 0.2) in CpG-island context
   (island, shore, shelf, open sea) and gene region (first UCSC_RefGene_Group; promoter = TSS1500, TSS200, 5'UTR, 1stExon),
   Fisher's exact test against all tested CpGs, BH within axis.
2. Cis coupling: Spearman correlation between the M-value of each gene-annotated CpG and the expression of its gene across the
   329 three-view tumours; promoter versus gene-body CpGs, and DMPs.
Usage: python s32_methylation_context.py <dmp_csv> <cpg_annotation.tsv> <bench_data> <out_dir>"""
import sys, os
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, mannwhitneyu, spearmanr
from statsmodels.stats.multitest import multipletests
DMP, ANN, D, O = sys.argv[1:5]; os.makedirs(O, exist_ok=True)
d = pd.read_csv(DMP, index_col=0); A = pd.read_csv(ANN, sep="\t").set_index("cpg")
if "--require-annotation" in sys.argv:
    if (not d.index.is_unique or not A.index.is_unique or not d.index.isin(A.index).all()
            or not d.index.str.fullmatch(r"cg[0-9]+").all()):
        raise ValueError("Every tested position must be an annotated CpG")
d = d.join(A[["Relation_to_Island", "UCSC_RefGene_Group", "UCSC_RefGene_Name"]], how="left")
d["dir"] = np.where((d["adj.P.Val"] < 0.05) & (d.delta_beta >= 0.2), "gained", np.where((d["adj.P.Val"] < 0.05) & (d.delta_beta <= -0.2), "lost", "ns"))
isl = d.Relation_to_Island.fillna("OpenSea").replace({"N_Shore": "Shore", "S_Shore": "Shore", "N_Shelf": "Shelf", "S_Shelf": "Shelf", "": "OpenSea"})
grp = d.UCSC_RefGene_Group.fillna("").str.split(";").str[0].replace({"": "Intergenic"})
d["island"], d["region"] = isl, grp
d["promoter"] = d.region.isin(["TSS1500", "TSS200", "5'UTR", "1stExon"])
rows = []
for axis, col, cats in (("CpG-island context", "island", ["Island", "Shore", "Shelf", "OpenSea"]),
                        ("Gene region", "region", ["TSS1500", "TSS200", "5'UTR", "1stExon", "Body", "3'UTR", "Intergenic"])):
    for direction in ("gained", "lost"):
        for c in cats:
            a = ((d.dir == direction) & (d[col] == c)).sum(); b = ((d.dir == direction) & (d[col] != c)).sum()
            cc = ((d.dir != direction) & (d[col] == c)).sum(); dd = ((d.dir != direction) & (d[col] != c)).sum()
            orr, p = fisher_exact([[a, b], [cc, dd]])
            se = np.sqrt(sum(1 / max(v, 0.5) for v in (a, b, cc, dd)))
            rows.append((axis, direction, c, a, (d[col] == c).sum(), orr, np.exp(np.log(max(orr, 1e-9)) - 1.96 * se), np.exp(np.log(max(orr, 1e-9)) + 1.96 * se), p))
C = pd.DataFrame(rows, columns=["axis", "direction", "category", "n_dmp", "n_tested", "OR", "lo", "hi", "p"])
C["q"] = C.groupby("axis").p.transform(lambda x: multipletests(x, method="fdr_bh")[1])
C.to_csv(os.path.join(O, "methylation_context.tsv"), sep="\t", index=False)
print("tested", len(d), "gained", (d.dir == "gained").sum(), "lost", (d.dir == "lost").sum())
print(C[["axis", "direction", "category", "n_dmp", "OR", "q"]].round(3).to_string())
# cis coupling in tumours
M = pd.read_csv(os.path.join(D, "methylation_mvalues.tsv.gz"), sep="\t", index_col=0)
R = pd.read_csv(os.path.join(D, "rna_log2rsem.tsv.gz"), sep="\t", index_col=0)
pts = M.index.intersection(R.index); M, R = M.loc[pts], R.loc[pts]
A2 = A.loc[A.index.intersection(M.columns)].copy()
A2["gene"] = A2.UCSC_RefGene_Name.fillna("").str.split(";").str[0]
A2["region"] = A2.UCSC_RefGene_Group.fillna("").str.split(";").str[0]
A2 = A2[(A2.gene != "") & A2.gene.isin(R.columns)]
A2 = A2[R[A2.gene].std().reindex(A2.gene).values > 0]
res = []
for cpg, r in A2.iterrows():
    rho, p = spearmanr(M[cpg], R[r.gene]); res.append((cpg, r.gene, r.region, rho, p))
X = pd.DataFrame(res, columns=["cpg", "gene", "region", "rho", "p"]).set_index("cpg")
X["q"] = multipletests(X.p, method="fdr_bh")[1]
X["promoter"] = X.region.isin(["TSS1500", "TSS200", "5'UTR", "1stExon"])
X["dmp"] = d.dir.reindex(X.index).fillna("not tested")
X.to_csv(os.path.join(O, "methylation_cis.tsv"), sep="\t")
pr, bo = X[X.promoter], X[X.region == "Body"]
S = pd.DataFrame([
    ("promoter", len(pr), pr.rho.median(), (pr.rho < 0).mean(), ((pr.rho < 0) & (pr.q < 0.05)).mean()),
    ("body", len(bo), bo.rho.median(), (bo.rho < 0).mean(), ((bo.rho < 0) & (bo.q < 0.05)).mean()),
    ("promoter, gained DMP", (pr.dmp == "gained").sum(), pr[pr.dmp == "gained"].rho.median(), (pr[pr.dmp == "gained"].rho < 0).mean(), ((pr.dmp == "gained") & (pr.rho < 0) & (pr.q < 0.05)).sum() / max((pr.dmp == "gained").sum(), 1)),
], columns=["set", "n", "median_rho", "frac_negative", "frac_negative_fdr05"])
S["p_promoter_vs_body"] = mannwhitneyu(pr.rho, bo.rho).pvalue
S.to_csv(os.path.join(O, "methylation_cis_summary.tsv"), sep="\t", index=False)
print("patients", len(pts)); print(S.round(4).to_string())
print("top negative promoter pairs:", X[X.promoter].sort_values("rho").head(10)[["gene", "rho"]].round(2).values.tolist())
