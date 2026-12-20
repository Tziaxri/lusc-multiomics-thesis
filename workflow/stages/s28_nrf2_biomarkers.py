# Historical v7 replay only. For new analyses use workflow/v116/feature_sets.py for complete BH families.
"""Biomarkers of the NRF2-status classifiers and their overlap with MOFA2 (thesis v11, Chapter 5).

MOGONET (3 views): feature-ablation importance per outer test set (importance_r*_f*.tsv), averaged over all test sets with
importance 0 where a feature was not selected. Elastic net (3 views): selection frequency (non-zero coefficient) over the 25
outer fits and the mean coefficient when selected. Overlap of the top-100 RNA features of each method with (i) the WikiPathways
NRF2 pathway (MSigDB WP_NRF2_PATHWAY) and (ii) the 200 genes most correlated with MOFA2 factors in the NRF2-altered direction
(factor 2 and factor 6 negative; factor 1 positive as subtype-axis comparison), hypergeometric tests within the RNA-view universe;
GO:BP/KEGG over-representation of the top-100 genes (BH within collection).
Usage: python s28_nrf2_biomarkers.py <bench_data> <mogonet_run_dir> <enet_dir> <v11_dir> <out_dir>
"""
import sys, os, glob
import numpy as np, pandas as pd
from scipy.stats import hypergeom, spearmanr
from statsmodels.stats.multitest import multipletests

D, MG, EN, V, O = sys.argv[1:6]; os.makedirs(O, exist_ok=True)
nfold = 25
I = pd.concat([pd.read_csv(f, sep="\t") for f in glob.glob(os.path.join(MG, "importance_r*_f*.tsv"))])
nf_done = I.groupby(["repeat", "outer_fold"]).ngroups
M = I.groupby(["view", "feature"]).agg(importance_sum=("importance", "sum"), n_selected=("importance", "size")).reset_index()
M["importance"] = M.importance_sum / nf_done; M = M.drop(columns="importance_sum")
C = pd.read_csv(os.path.join(EN, "enet_rna+meth+mirna_coef.tsv"), sep="\t")
C["view"] = C.feature.str.split(":").str[0]; C["feature"] = C.feature.str.split(":", n=1).str[1]
E = C.groupby(["view", "feature"]).agg(n_nonzero=("coef", "size"), mean_coef=("coef", "mean")).reset_index()
E["sel_freq"] = E.n_nonzero / nfold
ann = pd.read_csv(os.path.join(V, "cpg_annotation.tsv"), sep="\t").set_index("cpg")
gs = pd.read_csv(os.path.join(V, "genesets_gobp_kegg_wpnrf2.tsv.gz"), sep="\t")
nrf2set = set(gs.gene_symbol[gs.gs_name == "WP_NRF2_PATHWAY"])
def gene_of(view, f):
    if view == "meth":
        g = str(ann.UCSC_RefGene_Name.get(f, "")); return ";".join(sorted(set(g.split(";")))) if g and g != "nan" else ""
    return f if view == "rna" else ""
for T in (M, E):
    T["gene"] = [gene_of(v, f) for v, f in zip(T.view, T.feature)]
    T["NRF2_pathway_gene"] = [any(x in nrf2set for x in g.split(";")) if g else False for g in T.gene]
M = M.sort_values(["view", "importance"], ascending=[True, False]); M["rank"] = M.groupby("view").cumcount() + 1
E = E.sort_values(["view", "sel_freq", "mean_coef"], ascending=[True, False, False], key=lambda s: s.abs() if s.name == "mean_coef" else s)
E["rank"] = E.groupby("view").cumcount() + 1
M.to_csv(os.path.join(O, "biomarkers_mogonet.tsv"), sep="\t", index=False); E.to_csv(os.path.join(O, "biomarkers_enet.tsv"), sep="\t", index=False)
top = pd.concat([M[M["rank"] <= 20].assign(method="MOGONET")[["method", "view", "rank", "feature", "gene", "importance", "n_selected", "NRF2_pathway_gene"]],
                 E[E["rank"] <= 20].assign(method="Elastic net")[["method", "view", "rank", "feature", "gene", "sel_freq", "mean_coef", "NRF2_pathway_gene"]]])
top.to_csv(os.path.join(O, "biomarkers_top20.tsv"), sep="\t", index=False)

# overlap tests
rna_univ = set(pd.read_csv(os.path.join(D, "rna_log2rsem.tsv.gz"), sep="\t", index_col=0, nrows=1).columns)
R = pd.read_csv(os.path.join(V, "factor_gene_correlations.tsv"), sep="\t", index_col=0)
univ = rna_univ & set(R.index); N = len(univ)
refs = {"WikiPathways NRF2 pathway": nrf2set & univ,
        "Factor 2, negative pole": set(R.loc[list(univ), "Factor2"].nsmallest(200).index),
        "Factor 6, negative pole": set(R.loc[list(univ), "Factor6"].nsmallest(200).index),
        "Factor 1, positive pole": set(R.loc[list(univ), "Factor1"].nlargest(200).index)}
tops = {"MOGONET": [g for g in M[M.view == "rna"].feature if g in univ][:100],
        "Elastic net": [g for g in E[E.view == "rna"].feature if g in univ][:100]}
rows = []
for mth, tg in tops.items():
    for rn, rs in refs.items():
        k = len(set(tg) & rs); exp = len(tg) * len(rs) / N
        rows.append(dict(method=mth, reference=rn, n_top=len(tg), n_ref=len(rs), overlap=k, expected=exp, fold=k / exp,
                         p=hypergeom.sf(k - 1, N, len(rs), len(tg)), genes=";".join(sorted(set(tg) & rs))))
OV = pd.DataFrame(rows); OV.to_csv(os.path.join(O, "biomarker_overlap.tsv"), sep="\t", index=False)
print("universe", N); print(OV.drop(columns="genes").round(4).to_string(index=False))
print("shared top-100 MOGONET/EN RNA:", len(set(tops["MOGONET"]) & set(tops["Elastic net"])))
mi = M[M.view == "rna"].set_index("feature").importance
for f in ("Factor1", "Factor2", "Factor6"):
    g = [x for x in mi.index if x in R.index and mi[x] != 0]
    print("Spearman MOGONET importance vs", f, "correlation (selected genes):", round(spearmanr(mi[g], R.loc[g, f])[0], 3), len(g))
# GO/KEGG over-representation
sets = gs[gs.gs_name != "WP_NRF2_PATHWAY"].groupby("gs_name").gene_symbol.apply(lambda s: set(s) & univ)
sets = sets[sets.apply(len).between(15, 500)]
orows = []
for mth, tg in tops.items():
    tgs = set(tg)
    for name, s in sets.items():
        k = len(tgs & s)
        if k >= 2: orows.append(dict(method=mth, set=name, collection="KEGG" if name.startswith("KEGG") else "GOBP", size=len(s), overlap=k,
                                     p=hypergeom.sf(k - 1, N, len(s), len(tgs)), genes=";".join(sorted(tgs & s))))
OR = pd.DataFrame(orows)
OR["q"] = OR.groupby(["method", "collection"]).p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
OR = OR.sort_values(["method", "p"]); OR.to_csv(os.path.join(O, "biomarker_ora.tsv"), sep="\t", index=False)
for mth in tops: print(mth, "ORA top:", OR[OR.method == mth].head(6)[["set", "overlap", "q"]].round(4).values.tolist())
for v in ("rna", "meth", "mirna"):
    print("MOGONET top", v, M[M.view == v].head(12)[["feature", "gene", "importance", "NRF2_pathway_gene"]].values.tolist())
    print("EN top", v, E[E.view == v].head(12)[["feature", "gene", "sel_freq", "mean_coef"]].round(2).values.tolist())
print("MOGONET folds with importance:", nf_done)
