"""MOFA solution, observed-entry reconstruction and DNA sensitivity checks."""
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
import statsmodels.api as sm

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from workflow.v116 import latent
from workflow.v116 import latent_inputs as data


def test_pooled_observed_scaling_keeps_relative_feature_variance():
    x = pd.DataFrame([[2., 4.], [1., 2.], [np.nan, np.nan], [3., 6.]])
    z = latent.scale_view(x)
    np.testing.assert_allclose(z.mean(), 0, atol=1e-14)
    assert np.nanstd(z) == pytest.approx(1)
    assert z.iloc[2].isna().all()
    assert z.iloc[:, 1].std() / z.iloc[:, 0].std() == pytest.approx(2)
    assert np.nansum(z.values**2) == pytest.approx(6)
    with pytest.raises(ValueError):
        latent.scale_view(x.assign(a=np.nan))


def test_observed_entry_variance_and_sign_flip():
    # The missing fourth patient and isolated NA are both excluded from SSE.
    rng = np.random.default_rng(116)
    z = pd.DataFrame(rng.normal(size=(6, 2)), columns=["F1", "F2"])
    w = pd.DataFrame(rng.normal(size=(3, 2)), columns=z.columns, index=["a", "b", "c"])
    x = z @ w.T
    x.iloc[3] = np.nan
    x.iloc[1, 0] = np.nan
    result = latent.variance(x.iloc[::-1], z, w.iloc[::-1])
    flipped = latent.variance(x, z * [-1, 1], w * [-1, 1])
    pd.testing.assert_frame_equal(result, flipped, atol=1e-12, rtol=0)
    assert result.n_observed.eq(14).all()
    assert result.total_pct.iloc[0] == pytest.approx(100.)
    assert not np.isclose(result.marginal_pct.sum(), 100.)
    denominator = np.nansum(x.values**2)
    a = z.iloc[:, [0]] @ w.iloc[:, [0]].T
    b = z.iloc[:, [1]] @ w.iloc[:, [1]].T
    assert result.at["F1", "marginal_pct"] == pytest.approx(100*(1-np.nansum((x-a).values**2)/denominator))
    assert result.at["F1", "drop_one_pp"] == pytest.approx(100*np.nansum((x-b).values**2)/denominator)
    with pytest.raises(ValueError):
        latent.variance(x, z.iloc[:-1], w)


def test_hungarian_reorders_columns_and_scores_and_tracks_missing_match():
    rng = np.random.default_rng(118)
    z = pd.DataFrame(rng.normal(size=(40, 3)), columns=["a", "b", "c"])
    alt = z.iloc[5:, [2, 0]].copy()
    alt.columns = ["x", "y"]
    alt["x"] *= -1
    match = latent.match_factors(z, alt.iloc[::-1])
    assert match.at["a", "matched_factor"] == "y"
    assert match.at["c", "signed_r"] == pytest.approx(-1)
    assert pd.isna(match.at["b", "matched_factor"])
    with pytest.raises(ValueError):
        latent.match_factors(z, pd.concat([alt, alt.iloc[[-1]]]))


def test_hc3_matches_independent_statsmodels():
    rng = np.random.default_rng(128)
    x = pd.DataFrame({"intercept": np.ones(73), "altered": rng.binomial(1, .3, 73), "age": rng.normal(size=73)})
    outcomes = pd.DataFrame(rng.normal(size=(73, 2)), columns=["F1", "F2"])
    outcomes.F1 += .4*x.altered + x.age
    result = latent.hc3(outcomes, x.iloc[::-1])
    for key in outcomes:
        fit = sm.OLS(outcomes[key], x).fit(cov_type="HC3")
        assert result.at[key, "difference_sd"] == pytest.approx(fit.params.altered)
        assert result.at[key, "se"] == pytest.approx(fit.bse.altered)
        assert result.at[key, "p"] == pytest.approx(fit.pvalues.altered)
    with pytest.raises(ValueError):
        latent.hc3(outcomes, x.assign(duplicate=x.altered))


def test_only_named_identifiers_and_integer_dna_calls():
    with pytest.raises(ValueError):
        data.align(pd.DataFrame({"v": [1, 2]}, index=["x", "x"]), pd.Index(["x", "y"]), "sample")
    with pytest.raises(ValueError):
        data.align(pd.DataFrame({"v": [1, 2]}, index=["x", "z"]), pd.Index(["x", "y"]), "sample")


def test_solution_tables_without_original_hdf5(tmp_path):
    latent.run(tmp_path)
    s = pd.read_csv(tmp_path / "mofa_stability.tsv", sep="\t", index_col=0)
    assert s.index[s.recovered.eq(9)].tolist() == ["Factor1", "Factor2", "Factor5", "Factor13"]
    assert s.at["Factor6", "recovered"] == 5
    assert s.at["Factor12", "matched"] == 4
    a = pd.read_csv(tmp_path / "mofa_nrf2_sensitivities.tsv", sep="\t")
    main = a[a.model.eq("subtype_estimate")].set_index("factor")
    assert len(main) == 13 and main.n.eq(476).all() and main.n_altered.eq(145).all()
    assert main.at["Factor1", "difference_sd"] == pytest.approx(.007582, abs=1e-6)
    assert main.index[main.q < .05].tolist() == ["Factor2", "Factor5", "Factor6"]
    assert a[a.model.eq("subtype_absolute")].n.eq(311).all()
    assert a[a.model.eq("mutation_only")].n_altered.eq(130).all()
    w = pd.read_csv(tmp_path / "mofa_top_weights.tsv", sep="\t")
    assert len(w) == 13 * 3 * 2 * 10
    assert w.query("factor == 'Factor6' and view == 'mRNA' and pole == 'negative'").iloc[0].feature == "AKR1B10"
    assert not (tmp_path / "mofa_reconstruction.tsv").exists()
    assert all("TCGA-" not in f.read_text() for f in tmp_path.iterdir())


@pytest.mark.skipif(not os.environ.get("LUNG"), reason="Set LUNG to the local unmodified benchmark")
def test_reconstruction_from_raw_without_fitted_binary(tmp_path):
    latent.run(tmp_path, lung=Path(os.environ["LUNG"]))
    a = pd.read_csv(tmp_path / "mofa_reconstruction.tsv", sep="\t")
    assert len(a) == 39
    assert (a.marginal_pct - a.archived_pct).abs().max() < 1e-9
    for v, n, p, total in [("mRNA", 494, 4000, 44.0857474980107),
                            ("methylation", 368, 3371, 44.88657536219917),
                            ("miRNA", 340, 324, 31.538126862623095)]:
        row = a[a.view.eq(v)].iloc[0]
        assert row.n_observed == n*p
        assert row.total_pct == pytest.approx(total, abs=1e-9)
    assert all("TCGA-" not in f.read_text() for f in tmp_path.iterdir())
