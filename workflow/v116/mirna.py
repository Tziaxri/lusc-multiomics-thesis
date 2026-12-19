"""Re-evaluate precursor targets with tied ranks and a patient permutation check.

Usage: python workflow/v116/mirna.py RESULTS [--permutations 9999]
The permutation statistic is the difference of mean rank correlations
(targets minus other genes). It is distinct from the original threshold test.
"""
from argparse import ArgumentParser
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

from lusc.omics import standardised_ranks, matched_targets


def patient_permutations(x, contrast, groups, b=9999, seed=20261219):
    """Shuffle whole patient rows jointly across precursors within each stratum.

    Each column of contrast is the patient profile of mean standardised RNA
    ranks in the target set minus the corresponding profile of other genes.
    This preserves dependence among genes. Return a one-sided lower-tail p.
    """
    if x.shape != contrast.shape or x.shape[0] != len(groups) or pd.isna(groups).any():
        raise ValueError("Invalid patient alignment")
    parts = [np.flatnonzero(groups == g) for g in np.unique(groups)]
    rng = np.random.default_rng(seed)
    n = len(groups)
    obs = np.einsum("ij,ij->j", x, contrast) / (n - 1)
    count = np.zeros(x.shape[1], dtype=int)
    total = np.zeros_like(obs)
    for start in range(0, b, 64):
        index = np.tile(np.arange(n), (min(64, b - start), 1))
        for idx in parts:
            index[:, idx] = rng.permuted(index[:, idx], axis=1)
        null = np.einsum("kij,ij->kj", x[index], contrast) / (n - 1)
        count += (null <= obs + 1e-14).sum(axis=0)
        total += null.sum(axis=0)
    return obs, total / b, (1 + count) / (b + 1)


def analyse(path, permutations):
    out = path / "omics"
    out.mkdir(exist_ok=True, parents=True)
    data = path / "bench_data"
    dr = pd.read_table(path / "de_s18/paired_limma_trend_RNA.tsv", index_col=0)
    dr.index = dr.index.str.split("|", regex=False).str[0]
    dr = dr[~dr.index.duplicated(keep="first")]
    dm = pd.read_table(path / "de_s18/paired_limma_trend_miRNA.tsv", index_col=0)
    sig = dm[(dm["adj.P.Val"] < .05) & (dm.logFC.abs() >= 1)]
    sets = pd.read_table(path / "mirdb_targets.tsv.gz").groupby("gs_name").gene_symbol.agg(set).to_dict()
    rna = pd.read_table(data / "rna_log2rsem.tsv.gz", index_col=0)
    mi = pd.read_table(data / "mirna_log2.tsv.gz", index_col=0)
    if not rna.index.is_unique or not mi.index.is_unique or set(mi.index) != set(rna.index):
        raise ValueError("Expected matched unique molecular profiles")
    mi = mi.loc[rna.index]
    rna = rna.loc[:, (rna.mean() > 1) & (rna.std() > 0)]
    anno = pd.read_table(path / "v113/tumour_annotation.tsv", index_col=0).loc[rna.index]
    mapping = []
    tested = {}
    for precursor in sig.index:
        tg, names = matched_targets(precursor, sets)
        reason = "eligible"
        if len(dr.index.intersection(tg)) < 20:
            reason = "fewer than 20 tested genes"
        elif precursor not in mi or mi[precursor].std() == 0:
            reason = "absent or invariant"
        else:
            tested[precursor] = tg
        mapping.append(dict(mirna=precursor, sets=";".join(names), decision=reason,
                            targets_in_paired_rna=len(dr.index.intersection(tg)),
                            targets_in_benchmark=int(rna.columns.isin(tg).sum())))
    pd.DataFrame(mapping).to_csv(out / "mirna_mapping.tsv", sep="\t", index=False)
    n = len(mi)
    x = standardised_ranks(mi[list(tested)].values)
    z = standardised_ranks(rna.values)
    corr = np.clip(x.T @ z / (n - 1), -1, 1)
    contrast = np.empty_like(x)
    controls, shifts, pairs = [], [], []
    for i, (p, tg) in enumerate(tested.items()):
        targets = dr.index.intersection(tg)
        contrast_fc = dr.loc[targets, "logFC"]
        background_fc = dr.loc[dr.index.difference(tg), "logFC"]
        fc = dm.loc[p, "logFC"]
        shifts.append(dict(mirna=p, mirna_logFC=fc, n_targets=len(targets),
                           median_shift=contrast_fc.median() - background_fc.median(),
                           p=stats.mannwhitneyu(contrast_fc, background_fc).pvalue))
        mask = rna.columns.isin(tg)
        contrast[:, i] = z[:, mask].mean(axis=1) - z[:, ~mask].mean(axis=1)
        tr, bg = corr[i, mask], corr[i, ~mask]
        a, c = int((tr <= -.3).sum()), int((bg <= -.3).sum())
        odds, pf = stats.fisher_exact([[a, len(tr) - a], [c, len(bg) - c]])
        controls.append(dict(mirna=p, mirna_logFC=fc, n_targets_expressed=len(tr),
                             n_other=len(bg), anticorrelated_targets=a, anticorrelated_other=c,
                             frac_target_rho_le_m03=a / len(tr), frac_nontarget_rho_le_m03=c / len(bg),
                             OR=odds, p=pf, median_rho_targets=np.median(tr), median_rho_nontargets=np.median(bg)))
        matched = dr.reindex(rna.columns[mask])
        pairs.append(pd.DataFrame(dict(mirna=p, gene=matched.index, rho=tr, mirna_logFC=fc,
                                       gene_logFC=matched.logFC.values, gene_fdr=matched["adj.P.Val"].values)))
    ctrl = pd.DataFrame(controls)
    shift = pd.DataFrame(shifts)
    df = pd.concat(pairs, ignore_index=True)
    for strata, groups in [("all", np.zeros(n)), ("subtype", anno.subtype.values)]:
        obs, means, p = patient_permutations(x, contrast, groups, permutations)
        ctrl["mean_rho_difference"] = obs
        ctrl[f"null_mean_{strata}"] = means
        ctrl[f"p_perm_{strata}"] = p
        ctrl[f"q_perm_{strata}"] = multipletests(p, method="fdr_bh")[1]
    ctrl["permutations"] = permutations
    t = df.rho * np.sqrt((n - 2) / ((1 - df.rho) * (1 + df.rho)))
    df["p"] = 2 * stats.t.sf(abs(t), n - 2)
    for d in (df, shift, ctrl):
        d["q"] = multipletests(d.p, method="fdr_bh")[1]
    df["reciprocal"] = ((np.sign(df.mirna_logFC) != np.sign(df.gene_logFC))
                        & (df.gene_logFC.abs() >= 1) & (df.gene_fdr < .05))
    df["candidate"] = (df.rho <= -.3) & (df.q < .05) & df.reciprocal
    selected = df.loc[df.candidate].sort_values("rho")
    for title, table in [("shift", shift), ("control", ctrl), ("pairs", selected), ("all", df)]:
        table.to_csv(out / f"mirna_target_{title}.tsv", sep="\t", index=False)
    family = ["hsa-mir-" + tag for tag in ("200a", "200b", "200c", "141", "429")]
    markers = []
    for precursor in family:
        for gene in ("ZEB1", "ZEB2"):
            rho, p = stats.spearmanr(mi[precursor], rna[gene])
            markers.append(dict(mirna=precursor, gene=gene, rho=rho, p=p, n=n,
                                predicted=gene in matched_targets(precursor, sets)[0]))
    marker = pd.DataFrame(markers)
    marker["q"] = multipletests(marker.p, method="fdr_bh")[1]
    marker.to_csv(out / "mirna_zeb.tsv", sep="\t", index=False)
    print(f"{len(sig)} differential precursors, {len(ctrl)} eligible, {len(df)} pairs, "
          f"{len(selected)} candidates ({selected.mirna.nunique()} precursors, {selected.gene.nunique()} genes)")
    print(ctrl[ctrl.mirna.isin(family)].round(5).to_string(index=False))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--permutations", type=int, default=9999)
    args = parser.parse_args()
    if args.permutations < 1:
        parser.error("Choose a positive number of permutations")
    analyse(args.results, args.permutations)
