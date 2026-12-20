"""Proximal expression coupling on the quality-filtered panel, using both assays only."""
from pathlib import Path
import sys

import numpy as np
import pandas as pd
from scipy import stats

if __package__:
    from .landscape import read_source, tumours
else:
    from landscape import read_source, tumours


def projected_correlations(x, y, design):
    if (x.shape != y.shape or len(x) != len(design) or
            np.linalg.matrix_rank(design) != design.shape[1]):
        raise ValueError("Invalid rank model")
    q, _ = np.linalg.qr(design, mode="reduced")

    def get(v):
        ranks = stats.rankdata(v, axis=0)
        return ranks - ranks.mean(axis=0), ranks - q @ (q.T @ ranks)

    def corr(a, b):
        values = (a*b).sum(axis=0) / np.sqrt((a*a).sum(axis=0)*(b*b).sum(axis=0))
        if not np.isfinite(values).all():
            raise ValueError("Constant feature or missing rank")
        return values

    return tuple(corr(a, b) for a, b in zip(get(x), get(y)))


def analyse(lung, root):
    dest = root / "omics"
    tracks = pd.read_table(root / "v113/patient_tracks.tsv", index_col="patient")
    raw = pd.read_table(dest / "cis_sensitivity.tsv", index_col="cpg")
    qc = pd.read_table(dest / "probe_qc.tsv", index_col="cpg")
    pairs = raw.loc[qc.loc[raw.index, "decision"] == "test"].copy()
    beta = tumours(read_source(lung / "methy", tracks.index)).loc[pairs.index]
    rna = tumours(read_source(lung / "exp", tracks.index))
    rna.index = rna.index.str.split("|", regex=False).str[0]
    rna = rna.loc[~rna.index.duplicated(keep="first")]
    people = beta.columns
    t = tracks.loc[people]
    if t[["subtype", "ESTIMATE"]].isna().any().any() or not people.is_unique:
        raise ValueError("Missing or repeated covariates")
    design = np.column_stack([np.ones(len(t)), pd.get_dummies(t.subtype, drop_first=True, dtype=float),
                              stats.rankdata(t.ESTIMATE)])
    x = beta.T.to_numpy()
    y = rna.loc[pairs.gene, people].T.to_numpy()
    rho, residual = projected_correlations(x, y, design)
    np.testing.assert_allclose(rho, pairs.rho_all, rtol=0, atol=1e-12)
    benchmark = pd.read_table(root / "bench_data/labels.tsv", index_col=0)
    sel = people.isin(benchmark.index)
    if sel.sum() != len(benchmark):
        raise ValueError("Missing benchmark patients")
    for suffix, values in [("primary", rho), ("restricted", projected_correlations(x[sel], y[sel], design[sel])[0])]:
        n = len(t) if suffix == "primary" else int(sel.sum())
        stat = values*np.sqrt((n-2) / ((1-values)*(1+values)))
        p = 2*stats.t.sf(np.abs(stat), n-2)
        pairs["rho_"+suffix] = values
        pairs["q_"+suffix] = stats.false_discovery_control(p)
    pairs["rho_partial"] = residual
    pairs.to_csv(dest / "cis_filtered.tsv", sep="\t")
    rows = []
    for sample, size, data, field, qcol in [
            ("primary", len(t), pairs, "rho_primary", "q_primary"),
            ("restricted", sel.sum(), pairs, "rho_restricted", "q_restricted"),
            ("partial", len(t), pairs, "rho_partial", None),
            ("unfiltered", sel.sum(), raw, "rho", "q")]:
        for group, mask in [("promoter", data.promoter), ("body", data.region == "Body")]:
            z = data.loc[mask, field]
            rows.append(dict(sample=sample, patients=size, region=group, family=len(data), pairs=len(z),
                             median=z.median(), negative=int((z < 0).sum()), fraction=(z < 0).mean(),
                             negative_q=int(((z < 0) & (data.loc[mask, qcol] < .05)).sum()) if qcol else None))
    result = pd.DataFrame(rows)
    result.to_csv(dest / "cis_summary.tsv", sep="\t", index=False)
    print(result.to_string(index=False))


if __name__ == "__main__":
    analyse(*map(Path, sys.argv[1:]))
