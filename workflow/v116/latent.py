"""Audit the archived Gaussian MOFA2 solution without training.

The checkout supplies Z, W, run and matching records, an aggregate comparison
with the 339-case fit and the DNA labels. Supplying --lung additionally rebuilds
the observed entries for every R². An archived HDF5 and the complete-case score
matrix are optional independent checks. Only --private-dir exports individual data.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

if __package__:
    from . import latent_inputs as data
    from .latent_dna import associations, hc3
    from .latent_reconstruction import VIEWS, reconstruction, scale_view, variance
else:
    import latent_inputs as data
    from latent_dna import associations, hc3
    from latent_reconstruction import VIEWS, reconstruction, scale_view, variance


THRESHOLD = .85
COMPLETE_SHA256 = "1bf98fdf91a7d5072e4d2caeec829560accc754021440812b4504ae69881b698"


def match_factors(primary: pd.DataFrame, alternative: pd.DataFrame) -> pd.DataFrame:
    """One-to-one maximum absolute correlation. Leave unmatched factors explicitly missing."""
    data.require(primary.columns.is_unique and alternative.columns.is_unique, "Duplicate factor")
    a = data.align(primary, alternative.index, "matching participant", allow_extra=True)
    data.require(len(a) >= 3, "Too few common participants")
    data.require(np.isfinite(a.values).all() and np.isfinite(alternative.values).all()
                 and (a.std() > 0).all() and (alternative.std() > 0).all(), "Invalid matching score")
    x = (a - a.mean()) / a.std(ddof=1)
    y = (alternative - alternative.mean()) / alternative.std(ddof=1)
    corr = x.values.T @ y.values / (len(a)-1)
    left, right = linear_sum_assignment(-np.abs(corr))
    matched = pd.DataFrame({"matched_factor": alternative.columns[right],
                            "signed_r": corr[left, right],
                            "abs_r": np.abs(corr[left, right])}, index=primary.columns[left])
    return matched.reindex(primary.columns).rename_axis("factor")


def complete_matches(clinical: pd.DataFrame, scores: pd.DataFrame, signs: pd.Series,
                     complete_scores: Path | None, audit: data.Inputs) -> pd.DataFrame:
    """Use a 13-row aggregate unless a trusted 339-person score matrix is supplied."""
    row = data.read_key("complete_matches.tsv", audit).set_index("factor")
    row = data.align(row, scores.columns, "complete comparison factor")
    row["archive_sign"] = row.archive_sign.astype(int)
    row["abs_r"] = row.abs_r.astype(float)
    expected = clinical.index[clinical.n_views.eq(3)]
    data.require(len(expected) == 339 and row.matched_factor.is_unique
                 and row.archive_sign.isin([-1, 1]).all() and row.abs_r.between(0, 1).all(),
                 "Invalid complete-case correspondence table")
    summary = data.align(audit.table("node03/factor_summary.tsv"), scores.columns, "summary factor")
    data.require(("Factor"+summary.complete_factor.astype(str)).eq(row.matched_factor).all()
                 and np.allclose(summary.abs_r_complete, row.abs_r, atol=1e-12, rtol=0),
                 "Complete-case matches differ from the frozen summary")
    source = "archived_aggregate"
    if complete_scores is not None:
        path = audit.checked(complete_scores, "complete_scores.tsv", COMPLETE_SHA256)
        other = data.align(pd.read_csv(path, sep="\t", index_col=0), expected, "complete-case participant")
        m = match_factors(scores, other)
        data.require(m.matched_factor.eq(row.matched_factor).all() and
                     np.allclose(m.signed_r, row.abs_r*row.archive_sign, atol=1e-12, rtol=0),
                     "Fresh complete-case Hungarian assignment differs from the aggregate")
        source = "verified_from_scores"
    row["align_to_oriented_union"] = row.archive_sign * signs
    row["above_threshold"] = row.abs_r.gt(THRESHOLD)
    row["n_common"] = len(expected)
    row["source"] = source
    return row.rename_axis("factor").reset_index()


def seed_stability(z: pd.DataFrame, signs: pd.Series, config: dict, audit: data.Inputs):
    """Check all union runs and recount recovery from the preserved pair records."""
    summary = config["designs"]["union"]
    best = summary["best_seed"]
    runs = pd.read_csv(audit.frozen("node03/mofa_runs_union.tsv"), sep="\t").set_index("seed")
    runs = data.align(runs, pd.Index(config["seeds"]), "run seed")
    data.require(runs.elbo.idxmax() == best and len(runs) == 10 and runs["round"].eq(1).all(),
                 "Run count, selected seed or optimisation rounds disagree")
    for col, key in [("elbo", "elbo_per_seed"), ("iterations", "iterations_per_seed"),
                     ("factors", "factors_per_seed")]:
        expected = [summary[key][str(s)] for s in runs.index]
        data.require(np.allclose(runs[col], expected, atol=1e-7, rtol=0), f"Seed record mismatch in {col}")
    data.require((runs.iterations.lt(config["maxiter"]) == runs.converged).all(),
                 "Convergence flags disagree with the historical stopping rule")
    pairs = pd.read_csv(audit.frozen("node03/mofa_stability_pairs_union.tsv"), sep="\t")
    others = runs.index.drop(best)
    data.require(set(pairs.seed) == set(others) and pairs.sign.isin([-1, 1]).all()
                 and pairs.abs_r.between(0, 1).all(), "Invalid matched-pair evidence")
    similarity = audit.table("node03/mofa_seed_similarity_union.tsv")
    similarity.columns = similarity.columns.astype(int)
    similarity = data.align(similarity, runs.index, "seed similarity")
    similarity = data.align(similarity.T, runs.index, "seed similarity").T
    data.require(np.allclose(similarity, similarity.T) and np.allclose(np.diag(similarity), 1.),
                 "Invalid seed similarity matrix")
    for seed, g in pairs.groupby("seed"):
        k = runs.at[seed, "factors"]
        data.require(g.best_factor.is_unique and g.matched_factor.is_unique
                     and g.best_factor.between(1, z.shape[1]).all()
                     and g.matched_factor.between(1, k).all() and len(g) == min(z.shape[1], k),
                     "Repeated, missing or invalid Hungarian match")
        data.require(abs(g.abs_r.mean() - similarity.at[best, seed]) < 1e-12, "Seed similarity disagreement")
    numbers = pd.RangeIndex(1, z.shape[1]+1)
    grouped = pairs.groupby("best_factor").abs_r
    tab = pd.DataFrame({
        "matched": grouped.size(),
        "recovered": pairs.abs_r.gt(THRESHOLD).groupby(pairs.best_factor).sum(),
        "min_abs_r": grouped.min(),
        "median_abs_r": grouped.median(),
    }).reindex(numbers, fill_value=0)
    tab["alternatives"] = len(others)
    tab["unmatched"] = tab.alternatives - tab.matched
    tab["stable_all"] = tab.recovered.eq(len(others))
    reference = pd.read_csv(audit.frozen("node03/mofa_stability_union.tsv"), sep="\t").set_index("factor")
    reference = data.align(reference, numbers, "seed stability")
    for col, key in [("alternatives", "seeds_compared"), ("matched", "seeds_matched"),
                     ("recovered", "n_above"), ("stable_all", "reproducible"),
                     ("min_abs_r", "min_abs_r"), ("median_abs_r", "median_abs_r")]:
        data.require(np.allclose(tab[col], reference[key], atol=1e-12, rtol=0), f"Stability mismatch for {col}")
    leverage = z**2 / (z**2).sum()
    tab["max_leverage"] = leverage.max().values
    tab["top5_leverage"] = np.sort(leverage.values, axis=0)[-5:].sum(axis=0)
    frozen = data.align(audit.table("node03/mofa_leverage_union.tsv"), numbers, "leverage factor")
    data.require(np.allclose(tab.max_leverage, frozen.max_sample_leverage, atol=1e-12, rtol=0)
                 and np.allclose(tab.top5_leverage, frozen.top5_leverage, atol=1e-12, rtol=0),
                 "Leverage mismatch")
    tab.index = z.columns
    tab.insert(0, "orientation", signs)
    # Avoid exposing cached local file names from the original run log.
    summary_runs = runs[["iterations", "factors", "elbo", "converged"]].copy()
    summary_runs["retained"] = runs.index == best
    summary_runs["mean_matched_abs_r"] = similarity.loc[best]
    return tab.rename_axis("factor").reset_index(), summary_runs.rename_axis("seed").reset_index()


def missing_variation(clinical: pd.DataFrame, scores: pd.DataFrame) -> pd.DataFrame:
    """Summarise the dispersion of fixed scores under different view availability."""
    clinical = data.align(clinical, scores.index, "missing-view participant")
    observed = clinical.has_methy.eq(1)
    complete = clinical.n_views.eq(3)
    sd_observed = scores.loc[observed].std(ddof=1)
    sd_missing = scores.loc[~observed].std(ddof=1)
    sd_complete = scores.loc[complete].std(ddof=1)
    return pd.DataFrame({
        "n_methylation_observed": int(observed.sum()),
        "n_methylation_missing": int((~observed).sum()),
        "n_rna_only": int(clinical.n_views.eq(1).sum()),
        "n_all_views": int(complete.sum()),
        "sd_observed": sd_observed,
        "sd_missing": sd_missing,
        "sd_all_views": sd_complete,
        "sd_ratio_missing_over_complete": sd_missing / sd_complete,
    }).rename_axis("factor").reset_index()


def recorded_sensitivity(audit: data.Inputs) -> pd.DataFrame:
    """Summarise the separate approximate fits without presenting them as reruns."""
    label = "results/robustness_cached/k_sensitivity_matches.csv"
    file = audit.checked(data.ROOT / label, label)
    cache = pd.read_csv(file)
    names = [f"F{i}" for i in range(1, 14)]
    data.require(cache.fit.is_unique and not cache.duplicated(["K_init", "drop", "seed"]).any(),
                 "Duplicate approximate sensitivity fit")
    data.require((cache[names].abs() <= 1).where(cache[names].notna(), True).all().all(),
                 "Invalid sensitivity match")
    rows = []
    for (initial, drop), family in cache.groupby(["K_init", "drop"], sort=True):
        for f in names:
            r = family[f].abs()
            rows.append(dict(factor="Factor"+f[1:], initial_k=initial, drop_r2=drop,
                             fits=len(family), matched=r.count(), recovered=r.gt(THRESHOLD).sum(),
                             median_abs_r=r.median() if r.notna().any() else np.nan,
                             source="archived_approximate_sensitivity"))
    return pd.DataFrame(rows)


def archived_variance(config: dict, r2: pd.DataFrame) -> pd.DataFrame:
    """Describe each archived fit. Marginal sums are included to show non-additivity."""
    rows = []
    for design, model in config["designs"].items():
        for view in VIEWS:
            rows.append(dict(design=design, view=view, n_people=model["n_samples_per_view"][view],
                             n_features=model["n_features"][view], seed=model["best_seed"],
                             active_factors=model["factors"], total_pct=model["r2_total"][view],
                             summed_marginal_pct=r2.loc[view].sum() if design == "union" else np.nan,
                             source="archived_summary"))
    return pd.DataFrame(rows)


def run(out: Path, *, results: Path = data.ROOT / "results/v12", lung: Path | None = None,
        fit_hdf5: Path | None = None, complete_scores: Path | None = None,
        private_dir: Path | None = None) -> None:
    if private_dir is not None:
        data.require(private_dir.resolve() != out.resolve() and out.resolve() not in private_dir.resolve().parents,
                     "Use a separate private output directory outside the aggregate folder")
        data.require(lung is not None or fit_hdf5 is not None, "Private matrix export requires assays or HDF5")
    audit = data.Inputs()
    clinical, source = data.cohort(audit)
    config = json.loads(audit.frozen("node03/node03a_summary.json").read_text())
    summary = config["designs"]["union"]
    data.require(config["scale_views"] and config["num_factors"] == 15
                 and config["drop_factor_threshold"] == .01 and config["maxiter"] == 5000
                 and config["convergence_mode"] == "slow" and config["likelihoods"] == "gaussian x3",
                 "Unexpected MOFA design")
    scores = data.align(audit.table("node03/mofa_Z_union.tsv"), clinical.index, "score participant")
    factors = pd.Index([f"Factor{i}" for i in range(1, summary["factors"]+1)])
    scores = data.align(scores.T, factors, "factor").T
    signs = data.align(audit.table("node03/factor_orientation.tsv"), factors, "oriented factor").sign
    data.require(signs.isin([-1, 1]).all() and scores.shape == (494, 13)
                 and np.isfinite(scores.values).all(), "Invalid factor scores or signs")
    weights = {}
    for view in VIEWS:
        w = audit.table(f"node03/mofa_W_union_{view}.tsv.gz")
        w = data.align(w.T, factors, "weight factor").T
        data.require(len(w) == summary["n_features"][view] and np.isfinite(w.values).all(),
                     f"Invalid {view} weight matrix")
        weights[view] = w
    archived_r2 = data.align(audit.table("node03/mofa_r2_union.tsv"), pd.Index(VIEWS), "variance view")
    archived_r2 = data.align(archived_r2.T, factors, "variance factor").T
    stability, runs = seed_stability(scores, signs, config, audit)
    complete = complete_matches(clinical, scores, signs, complete_scores, audit)
    for view in VIEWS:
        stability["pct_" + view] = archived_r2.loc[view, stability.factor].values
    products = {
        "mofa_stability.tsv": stability,
        "mofa_runs.tsv": runs,
        "mofa_complete_matches.tsv": complete,
        "mofa_missing_views.tsv": missing_variation(clinical, scores),
        "mofa_sensitivity_matches.tsv": recorded_sensitivity(audit),
        "mofa_variance.tsv": archived_variance(config, archived_r2),
    }
    products.update(associations(results, clinical, scores.mul(signs, axis="columns"), source.subtype, audit))
    extra, facts = reconstruction(lung, fit_hdf5, clinical, scores, weights, signs,
                                  archived_r2, summary, audit, private_dir=private_dir)
    products.update(extra)
    products["mofa_audit.json"] = audit.report(
        refit=False, preserved_best_seed=summary["best_seed"], n_participants=len(clinical),
        threshold=THRESHOLD, threshold_rule="strictly greater absolute Pearson correlation",
        seed_evidence="Recounted best-to-alternative assignments from stored pairs",
        complete_evidence=complete.source.iloc[0],
        dna_primary="subtype_estimate",
        dna_outcome_scale="Mean and sample SD among all 476 dual-profiled cases",
        multiplicity="BH separately across 13 factors for each regression or rank comparison",
        **facts)
    data.write_outputs(out, products)
    print(f"MOFA archive checked, {int(stability.stable_all.sum())} stable factors, "
          f"{int(complete.above_threshold.sum())} complete-case matches, "
          f"observed-entry reconstruction {'mofa_reconstruction.tsv' in products}")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Fresh directory for aggregate products")
    parser.add_argument("--results", "--v7", type=Path, default=data.ROOT / "results/v12",
                        help="Directory containing nrf2_labels.tsv")
    parser.add_argument("--lung", type=Path, help="Original benchmark directory with exp, methy and mirna")
    parser.add_argument("--fit-hdf5", type=Path, help="Optional trusted original winning MOFA HDF5")
    parser.add_argument("--complete-scores", type=Path, help="Optional trusted original complete-case Z table")
    parser.add_argument("--private-dir", type=Path, help="Optional separate location for the individual-level mofa_scaled.npz")
    args = parser.parse_args()
    run(args.out, results=args.results, lung=args.lung, fit_hdf5=args.fit_hdf5,
        complete_scores=args.complete_scores, private_dir=args.private_dir)


if __name__ == "__main__":
    main()
