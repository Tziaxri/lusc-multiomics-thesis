"""Re-estimate feature ranks, overlap and complete-family over-representation.

Use genes that passed an outer training variance filter at least once as the
principal universe, with the original broad universe as a sensitivity. Treat
the tests as descriptive, since feature selection and gene expression are
dependent. No patient-level predictions are changed.
"""
from argparse import ArgumentParser
from itertools import combinations
from math import comb
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from lusc.omics import overrepresentation


def ranks(root):
    paths = sorted((root / "bench_mogonet").glob("rna+meth+mirna_*/importance_r*_f*.tsv"))
    if len(paths) != 25:
        raise ValueError(f"Expected 25 three-view ablations, got {len(paths)}")
    imp = pd.concat([pd.read_table(p) for p in paths], ignore_index=True)
    folds = ["repeat", "outer_fold"]
    index = ["view", "feature"]
    coef = pd.read_table(root / "bench_enet/enet_rna+meth+mirna_coef.tsv")
    coef[index] = coef.feature.str.split(":", n=1, expand=True)
    union = imp[index + folds].merge(coef[index + folds], how="right", indicator=True, validate="one_to_one")
    if not union._merge.eq("both").all():
        raise ValueError("Elastic-net coefficients outside graph variance screen")
    for x in (imp, coef):
        if x.groupby(folds).ngroups != 25 or x.duplicated(index + folds).any():
            raise ValueError("Incomplete or duplicated features")
    counts = imp.groupby(folds + ["view"]).size().unstack()
    if not counts.eq(pd.Series({"rna": 2000, "meth": 2000, "mirna": 300})).all().all():
        raise ValueError("Unexpected feature dimensions")
    mg = imp.groupby(index).agg(importance_sum=("importance", "sum"),
                                n_selected=("importance", "size")).reset_index()
    mg["importance"] = mg.pop("importance_sum") / 25
    mg = mg.sort_values(["view", "importance", "feature"], ascending=[True, False, True])
    en = coef.groupby(index).agg(n_nonzero=("coef", "size"), mean_coef=("coef", "mean")).reset_index()
    en["sel_freq"] = en.n_nonzero / 25
    en = en.sort_values(["view", "sel_freq", "mean_coef", "feature"], ascending=[True, False, False, True],
                        key=lambda s: s.abs() if s.name == "mean_coef" else s)
    return mg, en


def test_references(tops, references, universe):
    rows = []
    for model, chosen in tops.items():
        for name, members in references.items():
            ref = members & universe
            shared = chosen & ref
            expected = len(chosen) * len(ref) / len(universe)
            rows.append(dict(method=model, reference=name, universe_size=len(universe), n_top=len(chosen),
                             n_ref=len(ref), overlap=len(shared), expected=expected, fold=len(shared)/expected,
                             p=stats.hypergeom.sf(len(shared) - 1, len(universe), len(ref), len(chosen)),
                             genes=";".join(sorted(shared))))
    result = pd.DataFrame(rows)
    result["q"] = multipletests(result.p, method="fdr_bh")[1]
    return result


def cutoff_sensitivity(ranked, tops, references, universe):
    """Enumerate all subsets tied at the graph cutoff, retaining the other comparisons for BH."""
    g = ranked.loc[ranked.feature.isin(universe)].sort_values("importance", ascending=False)
    m = len(tops["MOGONET"])
    if m == 0 or len(g) < m or g.feature.duplicated().any() or not np.isfinite(g.importance).all():
        raise ValueError("Invalid graph ranking")
    cut = g.importance.iloc[m-1]
    fixed = set(g.loc[g.importance > cut, "feature"])
    boundary = sorted(g.loc[g.importance == cut, "feature"])
    slots = m - len(fixed)
    if not fixed <= tops["MOGONET"] <= fixed.union(boundary):
        raise ValueError("The chosen genes do not match the ranking")
    # Group admissible alternatives by their overlap pattern. Only counts enter the tests.
    seen = set()
    values = []
    for choice in combinations(boundary, slots):
        chosen = fixed.union(choice)
        key = tuple(len(chosen & s) for s in references.values())
        if key in seen:
            continue
        seen.add(key)
        table = test_references(dict(tops, MOGONET=chosen), references, universe)
        values.append(table.loc[table.method == "MOGONET"])
    v = pd.concat(values).groupby("reference", sort=False)
    out = v.agg(min_hits=("overlap", "min"), max_hits=("overlap", "max"),
                min_fold=("fold", "min"), max_fold=("fold", "max"),
                min_q=("q", "min"), max_q=("q", "max")).reset_index()
    return out.assign(universe_size=len(universe), tied=len(boundary), slots=slots,
                      lists=comb(len(boundary), slots), distinct_patterns=len(seen))


def analyse(root):
    out = root / "bench_biomarkers"
    out.mkdir(exist_ok=True, parents=True)
    mg, en = ranks(root)
    ann = pd.read_table(root / "cpg_annotation.tsv", index_col="cpg").UCSC_RefGene_Name.fillna("")
    sets = pd.read_table(root / "genesets_gobp_kegg_wpnrf2.tsv.gz").groupby("gs_name").gene_symbol.agg(set).to_dict()
    wp = sets.pop("WP_NRF2_PATHWAY")
    tables = {"mogonet": mg, "enet": en}
    for model, df in tables.items():
        df["rank"] = df.groupby("view").cumcount() + 1
        df["gene"] = [";".join(sorted(set(ann.loc[g].split(";")))) if v == "meth"
                      else g if v == "rna" else "" for v, g in zip(df.view, df.feature)]
        df["NRF2_pathway_gene"] = [bool(set(g.split(";")) & wp) for g in df.gene]
        df.to_csv(out / f"biomarkers_{model}.tsv", sep="\t", index=False)
    rna = pd.read_table(root / "bench_data/rna_log2rsem.tsv.gz", index_col=0)
    fc = pd.read_table(root / "factor_gene_correlations.tsv", index_col=0)
    broad = set(rna.columns) & set(fc.index)
    eligible = set(mg.loc[mg.view == "rna", "feature"]) & broad
    # Keep the factor axes and top lists fixed when changing the background.
    refs = {"WikiPathways NRF2 pathway": wp & broad}
    for k in (1, 2, 6):
        order = fc.loc[sorted(broad), f"Factor{k}"].sort_values(ascending=k != 1, kind="stable")
        refs[f"Factor {k}, {'positive' if k == 1 else 'negative'} pole"] = set(order.head(200).index)
    tops = {model: set(t.loc[(t.view == "rna") & t.feature.isin(broad)].head(100).feature)
            for model, t in zip(["MOGONET", "Elastic net"], (mg, en))}
    if not all(len(genes) == 100 and genes <= eligible for genes in tops.values()):
        raise ValueError("Invalid feature list")
    print("Shared genes in top 100", len(set.intersection(*tops.values())))
    for universe, suffix in ((eligible, ""), (broad, "_all")):
        ties = cutoff_sensitivity(mg.loc[mg.view == "rna"], tops, refs, universe)
        ties.to_csv(out / f"cutoff_sensitivity{suffix}.tsv", sep="\t", index=False)
        overlap = test_references(tops, refs, universe)
        overlap.to_csv(out / f"biomarker_overlap{suffix}.tsv", sep="\t", index=False)
        ora = overrepresentation(sets, universe, tops)
        ora.to_csv(out / f"biomarker_ora{suffix}.tsv", sep="\t", index=False)
        print(f"N = {len(universe)}")
        print(ora.assign(hit=ora.q < .05).groupby(["method", "collection"]).hit.agg(["sum", "size"]))
        print(overlap[["method", "reference", "overlap", "fold", "q"]].round(5).to_string(index=False))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    analyse(parser.parse_args().results)
