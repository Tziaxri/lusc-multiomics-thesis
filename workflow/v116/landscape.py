"""Reconstruct selected-panel, subtype, cis, microRNA and PCA summaries.

Usage: python workflow/v116/landscape.py LUNG RESULTS
All plots subsequently read the exported analysis tables. Quantities for
different selections are named separately to keep the tested universes clear.
"""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn.metrics import roc_auc_score
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

from lusc.omics import standardised_ranks, subtype_statistics

FACTORS = [f"Factor{i}" for i in range(1, 14)]
ORDER = ["Classical", "Basal", "Secretory", "Primitive"]


def read_source(path, eligible):
    d = pd.read_table(path, sep=r"\s+", index_col=0)
    d.columns = d.columns.str.replace(".", "-", regex=False)
    t = d.columns.str[13:15]
    ok = ((t == "01") & d.columns.str[:12].isin(eligible)) | (t == "11")
    d = d.loc[:, ok]
    if not d.columns.is_unique or not d.index.is_unique:
        raise ValueError(f"{path.name} has duplicate labels")
    return d


def tumours(mat):
    x = mat.loc[:, mat.columns.str[13:15] == "01"].copy()
    x.columns = x.columns.str[:12]
    if not x.columns.is_unique:
        raise ValueError("Multiple tumours per patient")
    return x


def factor_correlations(x, annot):
    f = annot.loc[x.columns, FACTORS]
    if not np.isfinite(x.values).all() or not np.isfinite(f.values).all():
        raise ValueError("Non-finite molecular profile or factor")
    z = x.sub(x.mean(1), axis=0).div(x.std(1), axis=0)
    return z.dot((f - f.mean()) / f.std()) / (len(f) - 1)


def pca(mat, name, out, summary, limit=None):
    if limit is not None:
        mat = mat.loc[mat.var(1).nlargest(limit).index]
    data = mat.T
    z = (data - data.mean()) / data.std()
    if not np.isfinite(z.values).all():
        raise ValueError("PCA input must have finite variance")
    u, s, vt = np.linalg.svd(z.values, full_matrices=False)
    # Choose the sign with the largest absolute loading positive.
    signs = np.sign(vt[np.arange(2), np.abs(vt[:2]).argmax(axis=1)])
    pc = pd.DataFrame(u[:, :2] * s[:2] * signs, columns=["PC1", "PC2"], index=z.index)
    pc["patient"] = pc.index.str[:12]
    pc["tissue"] = np.where(pc.index.str[13:15] == "11", "Adjacent", "Tumour")
    pc.to_csv(out / f"pca_{name}.tsv", sep="\t", index=False)
    load = pd.DataFrame(vt[:2].T * signs, columns=["PC1", "PC2"], index=z.columns)
    load.to_csv(out / f"loadings_{name}.tsv", sep="\t", index_label="feature")
    frac = s ** 2 / (s ** 2).sum()
    auc = np.nan
    if pc.tissue.nunique() == 2:
        value = roc_auc_score(pc.tissue == "Tumour", pc.PC1)
        auc = max(value, 1 - value)
    summary.append(dict(input=name, n=len(pc), features=len(load), PC1=frac[0], PC2=frac[1],
                        tissue_auroc_absolute=auc))


def methylation(beta, ann, dmp, clinical, out):
    if set(beta.index) != set(ann.index) or not dmp.index.isin(ann.index).all():
        raise ValueError("Every CpG must have a matching annotation")
    island = ann.Relation_to_Island.fillna("OpenSea").str.replace(r"^[NS]_", "", regex=True)
    gained = dmp.index[dmp.direction == "up"]
    lost = dmp.index[dmp.direction == "down"]
    gi = gained[island.loc[gained] == "Island"]
    lo = lost[island.loc[lost] == "OpenSea"]
    scores = pd.DataFrame({"patient": beta.columns.str[:12],
                           "tissue": np.where(beta.columns.str[13:15] == "01", "Tumour", "Normal"),
                           "island_hyper": beta.loc[gi].mean().values, "opensea_hypo": beta.loc[lo].mean().values,
                           "mean_beta_all": beta.mean().values})
    scores.to_csv(out / "methylome_scores.tsv", sep="\t", index=False)
    bins = np.linspace(0, 1, 101)
    density = pd.DataFrame({"lower": bins[:-1], "upper": bins[1:]})
    for tissue in ("Tumour", "Normal"):
        vals = beta.loc[:, scores.tissue.eq(tissue).values].to_numpy().ravel()
        density[tissue] = np.histogram(vals, bins=bins)[0]
    density.to_csv(out / "beta_histogram.tsv", sep="\t", index=False)
    subset = scores.loc[scores.tissue == "Tumour"].set_index("patient")
    joined = subset.join(clinical)
    joined["classical"] = joined.subtype.eq("Classical").astype(int)
    models = {"subtype+purity": "island_hyper ~ C(subtype, Treatment('Basal')) + ESTIMATE",
              "binary+purity+age": "island_hyper ~ classical + ESTIMATE + age"}
    estimates = []
    for model, formula in models.items():
        fit = smf.ols(formula, data=joined).fit(cov_type="HC3", use_t=False)
        estimates.append(pd.DataFrame(dict(term=fit.params.index, coef=fit.params.values,
                                           lo=fit.conf_int()[0].values, hi=fit.conf_int()[1].values,
                                           p=fit.pvalues.values, n=int(fit.nobs), model=model)))
    pd.concat(estimates).to_csv(out / "methylome_hyper_models.tsv", sep="\t", index=False)
    rows = []
    for feature in ["island_hyper", "opensea_hypo", "mean_beta_all"]:
        for covar in [*FACTORS, "ESTIMATE", "age"]:
            d = joined[[feature, covar]].dropna()
            rho, p = stats.spearmanr(d[feature], d[covar])
            rows.append(dict(summary=feature, covariate=covar, n=len(d), rho=rho, p=p))
    pd.DataFrame(rows).to_csv(out / "methylation_associations.tsv", sep="\t", index=False)
    # Historical annotation used the additive offset. This is separate from
    # clipping in the differential analysis and the frozen model transform.
    m = np.log2((beta + .001) / (1 - beta + .001))
    corr = factor_correlations(tumours(m), clinical)
    corr["context"] = island
    corr["gene"] = ann.UCSC_RefGene_Name.fillna("").str.split(";").str[0]
    corr.to_csv(out / "mofa_cpg_correlations.tsv.gz", sep="\t", index_label="cpg",
                compression={"method": "gzip", "mtime": 0})
    print("Selected island gains", len(gi), "open-sea losses", len(lo), "mean over", len(beta))
    print("Tumours above largest adjacent score", (joined.island_hyper >
          scores[scores.tissue == "Normal"].island_hyper.max()).sum())
    return scores, m


def check_cis(beta, rna, root):
    """Repeat the first-symbol comparison on all eligible co-assayed cases.

    Keep the same measurable CpG–gene pairs to isolate the sample restriction.
    Original predictor matrices were rounded to four decimals.
    """
    pairs = pd.read_table(root / "omics/methylation_cis.tsv", index_col="cpg")
    m = tumours(beta)
    x = tumours(rna)
    x.index = x.index.str.split("|", regex=False).str[0]
    x = x.loc[~x.index.duplicated(keep="first")]
    if not set(pairs.gene) <= set(x.index):
        raise ValueError("Unmatched expression symbols in cis audit")
    z = standardised_ranks(m.loc[pairs.index].T.values)
    t = standardised_ranks(x.loc[pairs.gene, m.columns].T.values)
    pairs["rho_all"] = (z * t).sum(axis=0) / (len(t) - 1)
    pairs["n_all"] = len(t)
    pairs.to_csv(root / "omics/cis_sensitivity.tsv", sep="\t")
    print("Cis sensitivity, promoter medians",
          pairs.loc[pairs.promoter, ["rho", "rho_all"]].median().to_dict())


def micro_rna(mirna, annotation, out):
    r = tumours(np.log2(mirna + 1))
    exp = r.loc[(r >= 1).mean(axis=1) >= .2]
    factor_correlations(exp, annotation).to_csv(out / "mofa_mirna_correlations.tsv",
                                                sep="\t", index_label="mirna")
    family = ["hsa-mir-" + tag for tag in ("200a", "200b", "200c", "141", "429", "205")]
    info = annotation.loc[r.columns, ["subtype", "ESTIMATE"]].copy()
    rows = []
    for mi in family:
        info["y"] = r.loc[mi]
        z = (info.y - info.y.mean()) / info.y.std()
        rho, pp = stats.spearmanr(info.y, info.ESTIMATE)
        lm = smf.ols("y ~ C(subtype) + ESTIMATE", data=info).fit(cov_type="HC3", use_t=False)
        select = np.eye(len(lm.params))[[term.startswith("C(subtype)") for term in lm.params.index]]
        p_adjusted = float(lm.wald_test(select, scalar=True).pvalue)
        kw = stats.kruskal(*(info.loc[info.subtype == group, "y"] for group in ORDER))
        rows.append(dict(mirna=mi, rho_purity=rho, p_purity=pp, n=int(lm.nobs), p=kw.pvalue,
                         p_subtype_given_purity=p_adjusted,
                         **{g: z[info.subtype == g].median() for g in ORDER},
                         **{g + "_log2": info.y[info.subtype == g].median() for g in ORDER}))
    d = pd.DataFrame(rows)
    for endpoint in ("", "_purity", "_subtype_given_purity"):
        d["q" + endpoint] = multipletests(d["p" + endpoint], method="fdr_bh")[1]
    d.to_csv(out / "mirna_subtype_medians.tsv", sep="\t", index=False)
    r.loc[family].T.to_csv(out / "mirna_marker_levels.tsv", sep="\t", index_label="patient")


def analyse(lung, root):
    out = root / "v113"
    ta = pd.read_table(out / "tumour_annotation.tsv", index_col=0)
    ann = pd.read_table(root / "cpg_annotation.tsv", index_col="cpg")
    qc = pd.read_table(root / "omics/probe_qc.tsv", index_col="cpg")
    dmp = pd.read_csv(root / "omics/dmp.csv", index_col=0)
    if set(qc.index[qc.decision == "test"]) != set(dmp.index):
        raise ValueError("DMP and QC tables disagree")
    beta = read_source(lung / "methy", ta.index)
    beta = beta.loc[beta.index.str.fullmatch(r"cg[0-9]+")]
    scores, m = methylation(beta, ann, dmp, ta, out)
    complete, summary = subtype_statistics(ta, scores)
    complete.to_csv(out / "patient_tracks.tsv", sep="\t")
    summary.to_csv(out / "subtype_tracks.tsv", sep="\t", index=False)
    print(summary[["track", "n", "Classical", "Basal", "Secretory", "Primitive", "q"]].round(5).to_string(index=False))
    micro_rna(read_source(lung / "mirna", ta.index), ta, out)
    rna = read_source(lung / "exp", ta.index)
    rna = np.log2(rna.loc[~rna.index.str.startswith("?|")] + 1)
    check_cis(beta, rna, root)
    rna = rna.loc[(rna >= 1).mean(axis=1) >= .2]
    summaries = []
    pca(rna, "rna", out, summaries, 5000)
    pca(tumours(rna), "tumours", out, summaries, 5000)
    pca(m.loc[m.index.intersection(ann.index[~ann.chr.isin(["chrX", "chrY"])])], "cpg", out, summaries)
    pca(m.loc[dmp.index], "cpg_qc", out, summaries)
    pd.DataFrame(summaries).to_csv(out / "pca_summary.tsv", sep="\t", index=False)
    print(pd.DataFrame(summaries).round(5).to_string(index=False))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("lung", type=Path)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    analyse(args.lung, args.results)
