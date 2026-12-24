"""Are the 19 genes of the NRF2 target score higher in NRF2-altered tumours, gene by gene? (thesis v11.9, Section 5.2)

For each gene, in the 476 sequenced tumours: difference in mean log2 expression between NRF2-altered and wild-type tumours with the
Mann-Whitney p, and the same difference adjusted for expression subtype alone and for subtype and ESTIMATE purity (OLS, HC3 95% CI, the
model of the factor analysis in Section 5.3). BH correction across the 19 genes, separately for each of the three comparisons.
This is an association in tumour tissue; it does not show that NRF2 binds or directly activates the genes in these tumours.

It stops unless the genes reproduce the saved target score of each tumour (nrf2_target_score.tsv).

Usage: python s52_target_gene_expression.py <code_repo> <rna_parquet>      (<rna_parquet> from stage s01)
Output: results/v12/robustness/target_score/target_gene_expression.tsv"""
import sys
import numpy as np, pandas as pd, statsmodels.formula.api as smf
from scipy.stats import mannwhitneyu
from statsmodels.stats.multitest import multipletests

R, RNA = sys.argv[1].rstrip("/") + "/", sys.argv[2]
V = R + "results/v12/"; O = V + "robustness/target_score/"; FZ = R + "data/frozen/"
rd = lambda p, **k: pd.read_csv(p, sep="\t", **k)
genes = rd(O + "target_gene_sources.tsv").gene.tolist(); saved = rd(V + "nrf2_target_score.tsv", index_col=0)
X = pd.read_parquet(RNA); X.index = X.index.str.replace(".", "-", regex=False).str[:12]; X.columns = [c.split("|")[0] for c in X.columns]
X = X.loc[saved.index, ~X.columns.duplicated()][genes]
gap = (((X - X.mean()) / X.std()).mean(axis=1) - saved.score).abs().max(); print(f"{len(X)} tumours; largest difference from the saved target score: {gap:.1e}")
if not gap < 1e-9: sys.exit("The genes do not reproduce the saved target score; nothing written.")
D = pd.DataFrame({"alt": saved.nrf2, "subtype": saved.subtype, "purity": rd(FZ + "msc_thesis_a2ca82ca/outputs/node02/purity_estimates.tsv").set_index("participant").ESTIMATE.reindex(X.index)})
assert D.notna().all().all() and len(D) == 476 and D.alt.sum() == 145
rows = []
for g in genes:
    d = D.assign(y=X[g]); a, w = d.y[d.alt == 1], d.y[d.alt == 0]; r = [g, len(a), len(w), a.mean() - w.mean(), mannwhitneyu(a, w).pvalue]
    for f in ("y ~ alt + C(subtype)", "y ~ alt + C(subtype) + purity"):
        m = smf.ols(f, d).fit(cov_type="HC3"); r += [m.params["alt"], *m.conf_int().loc["alt"], m.pvalues["alt"]]
    rows.append(r)
S = pd.DataFrame(rows, columns=["gene", "n_altered", "n_wild_type", "diff_log2", "p", "diff_subtype", "subtype_lo", "subtype_hi", "p_subtype", "diff_subtype_purity", "subtype_purity_lo", "subtype_purity_hi", "p_subtype_purity"])
for c in ("p", "p_subtype", "p_subtype_purity"): S[c.replace("p", "q", 1)] = multipletests(S[c], method="fdr_bh")[1]
S.to_csv(O + "target_gene_expression.tsv", sep="\t", index=False, float_format="%.6g")
pd.set_option("display.width", 260, "display.max_columns", 30); print(S.drop(columns=["n_altered", "n_wild_type", "p", "p_subtype", "p_subtype_purity"]).round(4).to_string(index=False))
