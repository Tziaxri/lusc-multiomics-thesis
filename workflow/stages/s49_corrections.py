"""Corrections to two v7 results, computed from the saved tables (thesis v11.8, Sections 2.2, 3.4 and 3.5).

1. Methylation context. The 4,621 probes tested in v7 included 57 SNP control probes (rs identifiers). They are removed,
   Benjamini-Hochberg is applied to the remaining 4,564 CpGs, and the enrichment of gained and lost CpGs is recomputed.
   The limma fit itself is not repeated: the P-values are those of the saved fit.
2. MicroRNA-target pairs. Stage s33 standardised gene ranks with the n-1 standard deviation and microRNA ranks with the n
   standard deviation, so every rank correlation was too large by sqrt(n / (n - 1)), n = 329. The saved correlations are
   divided by this factor and the threshold rho <= -0.3 is applied again. The other criteria (FDR, reciprocal change) are
   unaffected for the pairs that remain, because all pass FDR by a wide margin at this threshold.

The v7 tables are left as they were. Usage: python s49_corrections.py <code_repo>"""
import os, sys
import numpy as np, pandas as pd
from scipy.stats import fisher_exact
from statsmodels.stats.multitest import multipletests

R = sys.argv[1].rstrip("/") + "/"; V = R + "results/v12/"; O = V + "robustness/corrections/"; os.makedirs(O, exist_ok=True)
N = 329
AXES = {"CpG-island context": ("island", ["Island", "Shore", "Shelf", "OpenSea"]),
        "Gene region": ("region", ["TSS1500", "TSS200", "5'UTR", "1stExon", "Body", "3'UTR", "Intergenic"])}
bh = lambda p: multipletests(p, method="fdr_bh")[1]


def context(d, A):
    d = d.join(A[["Relation_to_Island", "UCSC_RefGene_Group"]], how="left"); q = bh(d["P.Value"])
    d["dir"] = np.where((q < 0.05) & (d.delta_beta >= 0.2), "gained", np.where((q < 0.05) & (d.delta_beta <= -0.2), "lost", "ns")); d["q"] = q
    d["island"] = d.Relation_to_Island.fillna("OpenSea").replace({"N_Shore": "Shore", "S_Shore": "Shore", "N_Shelf": "Shelf", "S_Shelf": "Shelf", "": "OpenSea"})
    d["region"] = d.UCSC_RefGene_Group.fillna("").str.split(";").str[0].replace({"": "Intergenic"}); rows = []
    for axis, (col, cats) in AXES.items():
        for direction in ("gained", "lost"):
            for c in cats:
                s, k = d.dir == direction, d[col] == c; t = [(s & k).sum(), (s & ~k).sum(), (~s & k).sum(), (~s & ~k).sum()]
                o, p = fisher_exact([t[:2], t[2:]]); se = np.sqrt(sum(1 / max(v, 0.5) for v in t))
                rows.append((axis, direction, c, t[0], k.sum(), o, np.exp(np.log(o) - 1.96 * se), np.exp(np.log(o) + 1.96 * se), p))
    C = pd.DataFrame(rows, columns=["axis", "direction", "category", "n_dmp", "n_tested", "OR", "lo", "hi", "p"]); C["q"] = C.groupby("axis").p.transform(bh)
    return d, C


D = pd.read_csv(R + "data/frozen/analysis_mofa/DMP_tumour_vs_normal_paired_limma.csv", index_col=0)
A = pd.read_csv(V + "cpg_annotation.tsv", sep="\t").set_index("cpg")
old = pd.read_csv(V + "omics/methylation_context.tsv", sep="\t"); _, C0 = context(D, A)
assert np.allclose(C0.OR, old.OR) and np.allclose(C0.q, old.q), "this code must reproduce the v7 table before it corrects it"
snp = D.index.str.match(r"rs\d+$"); d, C = context(D[~snp], A)
C.insert(6, "OR_v7", old.OR.values); C.to_csv(O + "methylation_context.tsv", sep="\t", index=False)
P = pd.read_csv(V + "omics/mirna_target_pairs.tsv", sep="\t"); P["rho_v7"] = P.rho; P["rho"] = P.rho * np.sqrt((N - 1) / N)
K = P[P.rho <= -0.3].drop(columns=["p", "q"]); K.to_csv(O + "mirna_target_pairs.tsv", sep="\t", index=False)
S = pd.DataFrame([("probes_tested_v7", len(D)), ("snp_probes_removed", int(snp.sum())), ("cpgs_tested", len(d)), ("cpgs_fdr05", int((d.q < 0.05).sum())),
                  ("cpgs_gained", int((d.dir == "gained").sum())), ("cpgs_lost", int((d.dir == "lost").sum())), ("mirna_pairs_v7", len(P)), ("mirna_pairs", len(K)),
                  ("mirna_pairs_mirnas", K.mirna.nunique()), ("mirna_pairs_genes", K.gene.nunique())], columns=["quantity", "value"])
S.to_csv(O + "summary.tsv", sep="\t", index=False); print(S.to_string(index=False)); print(C[["direction", "category", "OR_v7", "OR", "lo", "hi"]].round(2).to_string())
