"""Independent arithmetic and archived checks for the harmonised PROGENy analysis."""
import os
from pathlib import Path
import sys

import numpy as np
import pandas as pd
import pytest
from scipy import stats

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from workflow.v116 import latent_inputs as data
from workflow.v116 import progeny


def test_joint_mlm_matches_gene_level_ols_and_retains_background_rows():
    # Four background genes without a non-zero pathway weight still enter the fit.
    rng = np.random.default_rng(216)
    expr = pd.DataFrame(rng.normal(size=(25, 8)))
    w = pd.DataFrame(rng.normal(size=(25, 3)), columns=list("abc"))
    w.iloc[:4, :] = 0
    z = ((expr.T - expr.T.mean()) / expr.T.std()).T
    design = np.column_stack((np.ones(len(w)), w))
    fit = progeny.mlm(expr, w.iloc[::-1])
    expected = []
    for sample in z.T.to_numpy():
        coef, rss, _, _ = np.linalg.lstsq(design, sample, rcond=None)
        se = np.sqrt(np.linalg.inv(design.T @ design).diagonal() * rss[0] / 21)
        expected.append((coef / se)[1:])
    np.testing.assert_allclose(fit, expected, rtol=1e-12, atol=1e-12)
    assert fit.index.equals(expr.columns)
    assert fit.columns.equals(w.columns)
    with pytest.raises(ValueError, match="gene"):
        progeny.mlm(expr, w.iloc[:-1])
    with pytest.raises(ValueError, match="rank"):
        progeny.mlm(expr, w.assign(b=w.a))


def test_alias_collapse_has_one_mean_weight_per_edge():
    network = pd.DataFrame({
        "source": ["P", "P", "Q", "Q"],
        "target": ["present", "old", "missing", "old"],
        "mor": [1., 3., 6., -1.]
    })
    w, coverage = progeny.footprints(network, pd.Index(["present", "background"]), {"old": "present"})
    assert w.at["present", "P"] == 2
    assert w.at["present", "Q"] == -1
    assert (w.loc["background"] == 0).all()
    assert coverage["edges"] == 2
    with pytest.raises(ValueError, match="alias"):
        progeny.footprints(network, w.index, {"present": "background"})


def test_distribution_free_interval_for_51_pairs():
    lo, hi, coverage = progeny.median_interval(np.arange(1, 52))
    assert (lo, hi) == (19, 33)
    assert coverage == pytest.approx(1 - 2 * stats.binom.cdf(18, 51, .5))
    assert coverage >= .95
    assert 1 - 2 * stats.binom.cdf(19, 51, .5) < .95


def test_paired_contrast_aligns_by_identifier_and_rejects_mismatches():
    idx = pd.Index([f"pair{i}" for i in range(10)])
    t = pd.DataFrame({"a": np.arange(10.)}, index=idx)
    n = pd.DataFrame({"a": np.arange(10.) / 2}, index=idx)
    d = progeny.paired_difference(t, n.iloc[::-1])
    np.testing.assert_allclose(d.a, np.arange(10.) / 2)
    with pytest.raises(ValueError):
        progeny.paired_difference(t, n.iloc[:-1])
    with pytest.raises(ValueError):
        progeny.paired_difference(t, pd.concat([n, n.iloc[:1]]))


def test_archived_subtypes_need_no_local_assay(tmp_path):
    progeny.run(tmp_path)
    f = pd.read_csv(tmp_path / "progeny_subtype_medians.tsv", sep="\t", index_col=0)
    assert f.shape[0] == 14
    assert f.at["JAK-STAT", "Secretory"] == pytest.approx(4.484890082916374)
    assert f.at["Hypoxia", "q"] == pytest.approx(0.0009743039588234066)
    assert (f.q < .05).sum() == 14
    np.testing.assert_allclose(f.q, stats.false_discovery_control(f.p))
    assert not (tmp_path / "progeny_tumour_normal.tsv").exists()
    assert all("TCGA-" not in f.read_text() for f in tmp_path.iterdir())


def test_changes_and_aliases_are_identifier_only():
    changes = data.read_key("rna_symbol_changes.tsv")
    aliases = data.read_key("progeny_aliases.tsv")
    assert changes.action.value_counts().to_dict() == {"rename": 2679, "exclude": 116}
    assert aliases.shape[0] == 197
    assert aliases.set_index("target").at["C5orf56", "symbol"] == "IRF1-AS1"
    assert changes.set_index("raw_id").at["C5orf56|441108", "symbol"] == "IRF1-AS1"


@pytest.mark.skipif(not os.environ.get("LUNG"), reason="Set LUNG to the local unmodified benchmark")
def test_full_progeny_reconstruction(tmp_path):
    out, local = tmp_path / "aggregates", tmp_path / "private"
    progeny.run(out, lung=Path(os.environ["LUNG"]), private_dir=local)
    pairs = pd.read_csv(out / "progeny_tumour_normal.tsv", sep="\t", index_col=0)
    assert len(pairs) == 14 and pairs.n_pairs.eq(51).all()
    assert pairs.at["MAPK", "mean_diff"] == pytest.approx(9.01031596401651, abs=1e-10)
    assert pairs.at["JAK-STAT", "mean_diff"] == pytest.approx(-6.85771794562679, abs=1e-10)
    assert pairs.at["WNT", "median_diff"] == pytest.approx(-0.27033, abs=1e-5)
    assert pairs.at["WNT", "q"] == pytest.approx(.239079245285454)
    assert pairs.at["MAPK", "q"] == pytest.approx(6.35445885710493e-9, rel=1e-7)
    assert (pairs.q < .05).sum() == 10
    assert (pairs.lo <= pairs.median_diff).all() and (pairs.median_diff <= pairs.hi).all()
    assert all("TCGA-" not in f.read_text() for f in out.iterdir())
    differences = pd.read_csv(local / "progeny_pair_differences.tsv", sep="\t", index_col=0)
    assert differences.shape == (51, 14)
    np.testing.assert_allclose(differences[pairs.index].median(), pairs.median_diff, atol=1e-11)
