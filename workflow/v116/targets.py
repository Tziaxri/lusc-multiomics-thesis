"""Descriptive RNA scores in DNA-profiled tumours, separate from fold scaling."""
from argparse import ArgumentParser
from pathlib import Path
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

TARGETS = ["GCLC", "GCLM", "SLC7A11", "TXN", "TXNRD1", "SRXN1", "G6PD", "PGD", "TKT", "TALDO1",
           "ME1", "NQO1", "AKR1C1", "AKR1C2", "AKR1C3", "AKR1B10", "ABCC1", "ABCC2", "ABCC3"]


def describe(frame, rng, draws=5000):
    """Fixed-score, stratified patient bootstrap. No uncertainty in the target list."""
    pos, neg = [frame.score[frame.nrf2 == y].values for y in (1, 0)]
    a, b = len(pos), len(neg)
    u, p = stats.mannwhitneyu(pos, neg)
    rx = rng.choice(pos, (draws, a))
    ry = rng.choice(neg, (draws, b))
    ranks = stats.rankdata(np.hstack([rx, ry]), axis=1)
    auc = (ranks[:, :a].sum(axis=1) - a * (a + 1) / 2) / (a * b)
    diff = np.median(rx, axis=1) - np.median(ry, axis=1)
    return dict(n_altered=a, n_reference=b, AUROC=u / (a * b),
                auc_lo=np.quantile(auc, .025), auc_hi=np.quantile(auc, .975), p=p,
                median_diff=np.median(pos) - np.median(neg),
                diff_lo=np.quantile(diff, .025), diff_hi=np.quantile(diff, .975),
                high_reference=int((neg > .5).sum()), score_sd=frame.score.std(), draws=draws)


def run(root, expression):
    labels = pd.read_table(root / "nrf2_labels.tsv", index_col=0)
    labels = labels[labels.profiled.astype(bool)].copy()
    annotations = pd.read_table(root / "v113/tumour_annotation.tsv", index_col=0).loc[labels.index]
    rna = pd.read_parquet(expression)
    rna.index = rna.index.str.replace(".", "-", regex=False).str[:12]
    if not rna.index.is_unique or not labels.index.is_unique:
        raise ValueError("Duplicated patient")
    rna.columns = rna.columns.str.split("|", regex=False).str[0]
    rna = rna.loc[labels.index, ~rna.columns.duplicated()]
    z = rna[TARGETS]
    z = (z - z.mean()) / z.std()
    if not np.isfinite(z.values).all():
        raise ValueError("Missing or constant target")
    status = labels.nrf2_altered.astype(int)
    # A display priority only. Membership of the composite uses every qualifying call.
    category = np.select([status == 0, labels.NFE2L2_mut.notna(), labels.NFE2L2_alt.eq(1), labels.KEAP1_alt.eq(1)],
                         ["No qualifying call", "NFE2L2 mutation", "NFE2L2 gain", "KEAP1"], default="CUL3")
    result = pd.DataFrame(dict(nrf2=status, subtype=annotations.subtype, category=category, score=z.mean(axis=1)))
    result.to_csv(root / "nrf2_target_score.tsv", sep="\t")
    z.to_csv(root / "nrf2_target_z.tsv", sep="\t")
    transcripts = rna[["NFE2L2", "KEAP1", "CUL3"]]
    reference = transcripts[status == 0]
    trans_z = (transcripts - reference.mean()) / reference.std()
    trans_z.join(result.category).to_csv(root / "label_transcripts.tsv", sep="\t")
    rng = np.random.default_rng(20261219)
    rows = [dict(subtype="All", **describe(result, rng))]
    for subtype, df in result.groupby("subtype"):
        rows.append(dict(subtype=subtype, **describe(df, rng)))
    summary = pd.DataFrame(rows)
    summary.loc[1:, "q_by_subtype"] = multipletests(summary.p.iloc[1:], method="fdr_bh")[1]
    summary.to_csv(root / "nrf2_target_score_stats.tsv", sep="\t", index=False)
    print(summary.round(4).to_string(index=False))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("expression", type=Path)
    args = parser.parse_args()
    run(args.results, args.expression)
