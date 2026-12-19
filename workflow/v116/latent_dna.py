"""Participant-keyed associations of oriented, fixed MOFA scores with the DNA label."""
from __future__ import annotations

import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

if __package__:
    from . import latent_inputs as data
else:
    import latent_inputs as data

GENES = ["NFE2L2", "KEAP1", "CUL3"]


def read_labels(results: Path, clinical: pd.DataFrame, audit: data.Inputs):
    """Check dual DNA coverage independently of the precomputed exposure column."""
    path = audit.checked(results / "nrf2_labels.tsv")
    labels = data.align(pd.read_csv(path, sep="\t", index_col="patient"), clinical.index, "DNA participant")
    name = "data/frozen/msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal/genes_and_lists.json"
    lists = json.loads(audit.checked(data.ROOT / name, name, audit.frozen_hash.at[name]).read_text())["lists"]

    def primaries(suffix):
        return {s[:12] for s in lists["lusc_tcga_pan_can_atlas_2018_" + suffix] if s.endswith("-01")}

    profiled = clinical.index.isin(primaries("sequenced") & primaries("cna"))
    data.require(np.array_equal(labels.profiled, profiled), "Dual DNA coverage disagreement")
    data.require(np.array_equal(labels.nrf2_altered.isna(), ~profiled), "An unknown label was recoded")
    data.require(np.array_equal(labels.three_view, clinical.n_views.eq(3)), "Inconsistent three-view status")
    known = labels.loc[profiled]
    calls = pd.DataFrame(index=known.index)
    mutation = pd.Series(False, index=known.index)
    for gene in GENES:
        mut = known[gene + "_mut"].notna()
        cn = known[gene + "_cna"]
        code = "AMP" if gene == "NFE2L2" else "DEL"
        data.require(cn.dropna().eq(code).all(), "Unexpected qualifying CNA direction")
        calls[gene] = mut | cn.eq(code)
        data.require(np.array_equal(calls[gene].astype(int), known[gene + "_alt"]),
                     f"Inconsistent {gene} alteration")
        mutation |= mut
    altered = calls.any(axis=1)
    data.require(np.array_equal(altered.astype(int), known.nrf2_altered), "Composite DNA label mismatch")
    data.require((len(known), int(altered.sum()), int(mutation.sum())) == (476, 145, 130),
                 "Unexpected DNA denominator or number of events")
    return altered, mutation, calls


def hc3(outcomes: pd.DataFrame, design: pd.DataFrame) -> pd.DataFrame:
    """OLS across multiple outcomes with HC3 normal intervals for the common exposure.

    The first derivative of the fitted coefficient with respect to each
    outcome row is the corresponding row of the Moore-Penrose inverse. The
    single-deletion changes below are exact for the fixed, full-rank design.
    """
    design = data.align(design, outcomes.index, "regression participant")
    data.require(design.columns.is_unique and "altered" in design, "Missing or duplicated predictor")
    j = design.columns.get_loc("altered")
    x = design.to_numpy(float)
    y = outcomes.to_numpy(float)
    data.require(np.isfinite(x).all() and np.isfinite(y).all(), "Nonfinite regression input")
    data.require(x.shape[0] > x.shape[1] and np.linalg.matrix_rank(x) == x.shape[1],
                 "Regression design lacks full rank")
    q, r = np.linalg.qr(x, mode="reduced")
    projection = np.linalg.solve(r, q.T)
    beta = projection @ y
    resid = y - x @ beta
    h = (q**2).sum(axis=1)
    data.require(np.max(h) < 1 - 1e-10, "HC3 unavailable for unit leverage")
    adjustment = projection[j, :, None] * resid / (1 - h[:, None])
    se = np.sqrt((adjustment**2).sum(axis=0))
    data.require((se > 0).all(), "Degenerate HC3 standard error")
    coeff = beta[j]
    half = stats.norm.ppf(.975) * se
    p = 2 * stats.norm.sf(np.abs(coeff/se))
    fit = pd.DataFrame({
        "difference_sd": coeff, "se": se, "lo": coeff-half, "hi": coeff+half, "p": p,
        "q": stats.false_discovery_control(p, method="bh"),
        "max_delete_one_shift": np.max(np.abs(adjustment), axis=0),
    }, index=outcomes.columns)
    return fit.rename_axis("factor")


def raw_contrasts(outcomes: pd.DataFrame, altered: pd.Series, group: str) -> pd.DataFrame:
    """Raw differences and rank separation in a named group. Positive class first."""
    relevant = outcomes.loc[altered.index]
    pos = relevant.loc[altered]
    neg = relevant.loc[~altered]
    data.require(len(pos) > 0 and len(neg) > 0, "One class absent in raw contrast")
    method = ("exact" if min(len(pos), len(neg)) <= 8
              and relevant.nunique().eq(len(relevant)).all() else "asymptotic")
    u, p = stats.mannwhitneyu(pos, neg, alternative="two-sided", axis=0, method=method)
    return pd.DataFrame({
        "group": group,
        "factor": outcomes.columns,
        "n": len(relevant),
        "n_altered": len(pos),
        "difference_sd": (pos.mean() - neg.mean()).to_numpy(),
        "auc": u / (len(pos)*len(neg)),
        "mw_method": method,
        "p_mw": p,
        "q_mw": stats.false_discovery_control(p, method="bh"),
    })


def associations(results: Path, clinical: pd.DataFrame, scores: pd.DataFrame,
                 subtype: pd.Series, audit: data.Inputs) -> dict[str, pd.DataFrame]:
    """Apply identical 476-patient outcome scaling to every sensitivity analysis.

    The primary adjusted model uses a common exposure effect, subtype
    indicators and a linear ESTIMATE term. Each family has 13 outcomes.
    """
    altered, mutation, calls = read_labels(results, clinical, audit)
    z = data.align(scores, altered.index, "profiled score", allow_extra=True)
    y = (z - z.mean()) / z.std(ddof=1)
    sub = data.align(subtype, y.index, "profiled subtype", allow_extra=True)
    purity = data.align(audit.table("node02/purity_estimates.tsv"), y.index, "profiled purity", allow_extra=True)
    data.require(purity.ESTIMATE.notna().all(), "Missing ESTIMATE purity")
    complete = clinical.loc[y.index, "n_views"].eq(3)
    methylated = clinical.loc[y.index, "has_methy"].eq(1)
    classical = sub.eq("Classical")
    absolute = purity.ABSOLUTE.notna()
    dummies = pd.get_dummies(sub, dtype=float).drop(columns="Basal")
    regressions, raw = [], []

    def fit(name, *, mask=None, exposure=altered, adjust_sub=True, purity_col="ESTIMATE"):
        ids = y.index if mask is None else y.index[mask]
        x = pd.DataFrame({"intercept": 1., "altered": exposure.loc[ids].astype(float)}, index=ids)
        if adjust_sub:
            x = x.join(dummies)
        if purity_col:
            x = x.join(purity[purity_col])
        values = hc3(y.loc[ids], x).reset_index()
        design_info = pd.DataFrame({
            "model": name,
            "role": "primary" if name == "subtype_estimate" else "descriptive" if name == "unadjusted" else "sensitivity",
            "adjust_subtype": adjust_sub, "purity": purity_col or "none",
            "n": len(x), "n_altered": int(x.altered.sum()),
        }, index=values.index)
        regressions.append(pd.concat([design_info, values], axis=1))

    fit("unadjusted", adjust_sub=False, purity_col=None)
    fit("subtype_estimate")
    fit("subtype_only", purity_col=None)
    fit("estimate_only", adjust_sub=False)
    fit("subtype_absolute", mask=absolute, purity_col="ABSOLUTE")
    fit("matched_estimate", mask=absolute)
    fit("within_classical", mask=classical, adjust_sub=False)
    fit("methylation_observed", mask=methylated)
    fit("benchmark", mask=complete)
    fit("mutation_only", exposure=mutation)
    for gene in GENES:
        # Keep single-gene hits and the same DNA-negative comparator.
        single = calls[gene] & calls.sum(axis=1).eq(1)
        fit(gene + "_only", mask=(single | ~altered))
    raw.append(raw_contrasts(y, altered, "overall"))
    for name in data.SUBTYPES:
        raw.append(raw_contrasts(y, altered[sub.eq(name)], name))
    raw.append(raw_contrasts(y, altered[methylated], "methylation_observed"))
    for gene in GENES:
        # Non-exclusive gene groups reproduce the original raw comparisons.
        raw.append(raw_contrasts(y, altered[calls[gene] | ~altered], gene + "_any"))
    return {
        "mofa_nrf2_sensitivities.tsv": pd.concat(regressions, ignore_index=True),
        "mofa_nrf2_unadjusted.tsv": pd.concat(raw, ignore_index=True),
    }
