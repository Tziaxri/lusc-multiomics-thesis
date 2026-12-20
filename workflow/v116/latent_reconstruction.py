"""Rebuild the observed data matrix for a preserved, fixed MOFA solution.

The original clinical inclusion, named features, sample masks and both
orientation matrices must match. No parameter estimation or refitting occurs.
"""
from __future__ import annotations

from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
from scipy import stats

if __package__:
    from . import latent_inputs as data
else:
    import latent_inputs as data


FIT_SHA256 = "236e97f2b5be745be2fd13053ce46896a66a24fc4aa1bad819f9f7ca0628062e"
VIEWS = ("mRNA", "methylation", "miRNA")
HAS = dict(zip(VIEWS, ("has_exp", "has_methy", "has_mirna")))


def scale_view(matrix: pd.DataFrame) -> pd.DataFrame:
    """Centre each feature over observed rows and scale by one pooled population SD."""
    data.require(matrix.notna().any(axis=0).all(), "Wholly missing feature")
    centred = matrix - matrix.mean(axis=0)
    scale = np.nanstd(centred.to_numpy(float))
    data.require(np.isfinite(scale) and scale > 0, "Degenerate pooled SD")
    return centred / scale


def variance(matrix: pd.DataFrame, scores: pd.DataFrame, weights: pd.DataFrame) -> pd.DataFrame:
    """Return observed-entry R² for the full fit, each factor and fixed-fit deletions.

    Rows of X correspond to people, columns to features. Deleting a term
    holds the other contributions fixed. Neither deletion nor marginal R²
    generally sums to the complete fitted model's R².
    """
    matrix = data.align(matrix, scores.index, "participant")
    matrix = data.align(matrix.T, weights.index, "feature").T
    weights = data.align(weights.T, scores.columns, "factor").T
    x = matrix.to_numpy(float)
    z = scores.to_numpy(float)
    w = weights.to_numpy(float)
    data.require(np.isfinite(z).all() and np.isfinite(w).all(), "Nonfinite parameter")
    data.require(not np.isinf(x).any(), "Infinite observed value")
    ss = np.nansum(x**2)
    data.require(ss > 0, "No positive observed sum of squares")
    residual = x - z @ w.T
    sse = np.nansum(residual**2)
    total = 100 * (1 - sse / ss)
    n = np.isfinite(x).sum()
    rows = []
    for k, name in enumerate(scores):
        term = np.outer(z[:, k], w[:, k])
        single = np.nansum((x - term)**2)
        removed = np.nansum((residual + term)**2)
        rows.append(dict(factor=name, n_observed=n, sum_squares=ss, total_pct=total,
                         marginal_pct=100*(1 - single/ss), drop_one_pp=100*(removed-sse)/ss))
    return pd.DataFrame(rows).set_index("factor")


def keep_precursor(rpm: np.ndarray) -> bool:
    """Original Node 1 rule on RPM before log transformation."""
    _, counts = np.unique(np.round(rpm, 6), return_counts=True)
    if len(counts) < 2 or len(counts)/len(rpm) < .10:
        return False
    top = np.sort(counts)[-2:]
    return bool(top[1] / top[0] <= 19)


def raw_view(lung: Path, clinical: pd.DataFrame, view: str, features: pd.Index,
             audit: data.Inputs) -> pd.DataFrame:
    if view == "mRNA":
        y, _ = data.rna(lung, clinical, audit)
        mad = y.sub(y.median(axis=1), axis=0).abs().median(axis=1)
        selected = mad.nlargest(4000).index
        data.require(set(selected) == set(features), "Top MAD RNA features differ from the archive")
        observed = y.loc[features]
    elif view == "methylation":
        beta, _ = data.assay(lung, "methy", clinical, audit)
        # Reuse the archived probe IDs after the original hg19 and hg38 checks.
        # This is not a new mask inferred from the differential-testing universe.
        data.require(len(features) == 3371 and features.str.fullmatch(r"cg[0-9]+").all(),
                     "Unexpected identity or number of fitted CpGs")
        beta = data.align(beta, features, "fitted CpG", allow_extra=True)
        observed = np.log2((beta + 1e-6)/(1 - beta + 1e-6)).round(5)
    elif view == "miRNA":
        rpm, _ = data.assay(lung, "mirna", clinical, audit)
        expressed = rpm.loc[rpm.ge(1).mean(axis=1).ge(.2)]
        selected = expressed.index[[keep_precursor(row) for row in expressed.values]]
        data.require(len(expressed) == 416 and set(selected) == set(features),
                     "Precursor expression or frequency filter differs from archive")
        observed = np.log2(rpm.loc[features] + 1.).round(5)
    else:
        raise ValueError(f"Unknown view {view}")
    # pipeline/node01d_assemble.R rounds the transform to five decimals before export.
    return scale_view(observed.T.reindex(clinical.index))


def feature_correlations(x: pd.DataFrame, z: pd.DataFrame) -> pd.DataFrame:
    """Observed-sample Pearson correlations within a view with whole-view missingness."""
    x = data.align(x, z.index, "observed participant").dropna(how="all")
    data.require(np.isfinite(x.values).all(), "Unexpected partially missing view")
    z = z.loc[x.index]
    a = (x - x.mean()).to_numpy(float)
    b = (z - z.mean()).to_numpy(float)
    denominator = np.outer(np.linalg.norm(a, axis=0), np.linalg.norm(b, axis=0))
    data.require((denominator > 0).all(), "Constant feature or score")
    return pd.DataFrame((a.T @ b) / denominator, index=x.columns, columns=z.columns)


def rank_annotations(view: str, weights: pd.DataFrame, z: pd.DataFrame, signs: pd.Series,
                     measured: pd.Series, correlations: pd.DataFrame | None = None,
                     top: int = 10) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Signed weights after the same orientation change as Z. Rank within each pole."""
    rows, agreement = [], []
    for name in weights.columns:
        w = weights[name].sort_index()
        ordinal = w.abs().rank(method="min", ascending=False)
        score_sd = z.loc[measured, name].std(ddof=1)
        if correlations is not None:
            corr = correlations.loc[w.index, name]
            agreement.append(dict(view=view, factor=name, n_observed_people=int(measured.sum()),
                                  n_features=len(w), spearman=float(stats.spearmanr(w, corr).statistic)))
        for pole, meaning in (("positive", 1), ("negative", -1)):
            values = w * meaning
            rank = values[values > 0].nlargest(top, keep="first")
            if correlations is not None:
                corr_top = (corr * meaning).nlargest(top).index
                agreement[-1][f"overlap_{pole}_top{top}"] = len(rank.index.intersection(corr_top))
            for i, feature in enumerate(rank.index, 1):
                rows.append(dict(
                    view=view, factor=name, pole=pole, pole_rank=i,
                    feature=feature, abs_rank=int(ordinal[feature]),
                    orientation=int(signs[name]), weight=w[feature],
                    contribution_per_score_sd=w[feature] * score_sd,
                    n_observed_people=int(measured.sum()),
                    observed_pearson_r=corr[feature] if correlations is not None else np.nan,
                ))
    return pd.DataFrame(rows), pd.DataFrame(agreement)


def binary_views(path: Path, scores: pd.DataFrame, weights: dict[str, pd.DataFrame],
                 summary: dict, audit: data.Inputs) -> tuple[dict[str, pd.DataFrame], dict]:
    """Optional independent binary check, using unflipped historical Z and W."""
    import h5py

    path = audit.checked(path, "archived_fit.hdf5", FIT_SHA256)
    def decode(ds):
        return [s.decode() for s in ds[()]]

    matrices = {}
    with h5py.File(path, "r") as model:
        z = model["expectations/Z/tumours"][()].T
        samples = pd.Index(decode(model["samples/tumours"]))
        data.require(samples.equals(scores.index) and np.allclose(z, scores.values, atol=1e-12, rtol=0),
                     "Archive score or participant order mismatch")
        data.require(tuple(decode(model["views/views"])) == VIEWS, "Unexpected view order")
        for view in VIEWS:
            w = weights[view]
            ids = pd.Index(decode(model["features/" + view]))
            fitted = model["expectations/W/" + view][()].T
            data.require(ids.equals(w.index) and np.allclose(fitted, w.values, atol=1e-12, rtol=0),
                         f"Archive feature or weight mismatch in {view}")
            matrices[view] = pd.DataFrame(model["data/" + view + "/tumours"][()], index=samples, columns=ids)
        elbo = model["training_stats/elbo"][()]
        k = model["training_stats/number_factors"][()]
        training = model["training_opts"]
        settings = {n.decode(): float(v) for n, v in zip(training.attrs["names"], training[()])}
        data.require(settings == {"maxiter": 5000., "freqELBO": 1., "start_elbo": 1., "gpu_mode": 0.,
                                  "stochastic": 0., "seed": float(summary["best_seed"])},
                     "Unexpected training settings")
        priors = {k: model["model_options/" + k][()].decode() for k in
                  ["ard_factors", "ard_weights", "spikeslab_factors", "spikeslab_weights"]}
        data.require(priors == {"ard_factors": "False", "ard_weights": "True",
                                "spikeslab_factors": "False", "spikeslab_weights": "True"},
                     "Unexpected prior switches")
        data.require(decode(model["model_options/likelihoods"]) == ["gaussian"]*3,
                     "Unexpected likelihoods")
        data.require(int(k[0]) == 15 and int(k[-1]) == scores.shape[1], "Unexpected factor count")
        expected = summary["iterations_per_seed"][str(summary["best_seed"])]
        data.require(len(elbo) == expected and np.isfinite(elbo).all()
                     and abs(float(elbo[-1])-summary["best_elbo"]) < 1e-7, "Unexpected ELBO history")
        facts = dict(n_elbo=len(elbo), final_elbo=float(elbo[-1]),
                     n_elbo_decreases=int((np.diff(elbo) < 0).sum()),
                     min_elbo_step=float(np.diff(elbo).min()), training=settings,
                     priors=priors, h5py=h5py.__version__)
    return matrices, facts


def reconstruction(lung: Path | None, fit_hdf5: Path | None, clinical: pd.DataFrame,
                   scores: pd.DataFrame, weights: dict[str, pd.DataFrame], signs: pd.Series,
                   archived_r2: pd.DataFrame, summary: dict, audit: data.Inputs,
                   private_dir: Path | None = None):
    """Distinguish scores-only checks, assay replay, and the optional fitted object."""
    binary, facts = {}, {"assays_rebuilt": lung is not None, "binary_verified": fit_hdf5 is not None}
    if fit_hdf5 is not None:
        binary, facts["binary"] = binary_views(fit_hdf5, scores, weights, summary, audit)
    z = scores.mul(signs, axis="columns")
    selections, recon, agreement = [], [], []
    arrays = {"samples": clinical.index.to_numpy(dtype=str)}
    for view in VIEWS:
        w = weights[view].mul(signs, axis="columns")
        available = clinical[HAS[view]].eq(1)
        x = binary.get(view)
        if lung is not None:
            rebuilt = raw_view(lung, clinical, view, w.index, audit)
            if x is not None:
                data.require(np.allclose(x.values, rebuilt.values, equal_nan=True, atol=1e-11, rtol=0),
                             f"Assay and binary matrix differ for {view}")
                facts.setdefault("binary", {})[view + "_max_abs_error"] = float(
                    np.nanmax(np.abs(x.values - rebuilt.values)))
            x = rebuilt
        rho = None
        if x is not None:
            data.require((x.notna().all(axis=1) == available).all() and x.loc[~available].isna().all().all(),
                         "Missing view pattern mismatch")
            value = variance(x, z, w)
            value.insert(0, "view", view)
            value["archived_pct"] = archived_r2.loc[view]
            value["n_people"] = int(available.sum())
            value["n_features"] = len(w)
            data.require(np.allclose(value.archived_pct, value.marginal_pct, atol=1e-9, rtol=0)
                         and np.allclose(value.total_pct, summary["r2_total"][view], atol=1e-9, rtol=0),
                         f"Recomputed R-squared differs for {view}")
            if private_dir is not None:
                arrays[view] = x.to_numpy(dtype=float)
                arrays["features_" + view] = x.columns.to_numpy(dtype=str)
            recon.append(value.reset_index())
            rho = feature_correlations(x, z)
        selection, correlation = rank_annotations(view, w, z, signs, available, rho)
        selections.append(selection)
        if rho is not None:
            agreement.append(correlation)
    products = {"mofa_top_weights.tsv": pd.concat(selections, ignore_index=True)}
    if recon:
        products["mofa_reconstruction.tsv"] = pd.concat(recon, ignore_index=True)
        products["mofa_weight_correlations.tsv"] = pd.concat(agreement, ignore_index=True)
    if private_dir is not None:
        data.require(all(v in arrays for v in VIEWS), "Input matrices required for private export")
        private_dir.mkdir(parents=True, mode=0o700, exist_ok=True)
        with tempfile.NamedTemporaryFile(dir=private_dir, delete=False) as handle:
            tmp = Path(handle.name)
            try:
                np.savez_compressed(handle, **arrays)
            except Exception:
                tmp.unlink(missing_ok=True)
                raise
        tmp.replace(private_dir / "mofa_scaled.npz")
    return products, facts
