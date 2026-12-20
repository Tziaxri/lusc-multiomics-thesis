"""Checks for the within- and between-subtype decomposition of fold AUROC."""
from pathlib import Path
import sys
import os

import numpy as np
import pandas as pd
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow.v116.strata import pairs, combine, analyse


def test_ties_and_subtype_only():
    obs = pairs([1, 0, 1, 0], [.8, .8, .3, .3], ["a", "a", "b", "b"])
    assert obs == (4, 2, 1., 1.)
    assert combine([obs])["within"] == .5


def test_equal_fold_weight_with_different_pair_counts():
    # A perfect two-pair fold and an inverted six-pair fold.
    result = combine([(2, 1, 1., 1.), (6, 2, 0., 0.)])
    assert np.isclose(result["overall"], .5)
    assert np.isclose(result["within_fraction"], 5/12)
    assert np.isclose(result["within"], .6)
    assert np.isclose(result["between"], 3/7)


def test_empty_subgroups_and_single_class():
    assert np.isnan(combine([(3, 0, 0., 1.)])["within"])
    assert np.isnan(combine([(3, 3, 2., 0.)])["between"])
    with pytest.raises(ValueError):
        pairs([1, 1], [.1, .2], ["a", "b"])
    with pytest.raises(ValueError):
        pairs([1, 0], [.1, np.nan], ["a", "b"])
    with pytest.raises(ValueError):
        pairs([1, 0], [.1, .2], ["a", None])


@pytest.mark.skipif(not os.environ.get("LUSC_V116"), reason="Requires completed prediction results")
def test_fold_and_subtype_consistency():
    base = Path(os.environ["LUSC_V116"])
    result = analyse(base)
    assert len(result) == 12
    published = pd.read_table(base / "benchmark/summary.tsv").set_index("model")
    for record in result.itertuples():
        assert record.pairs == 22230
        assert np.isclose(record.overall, published.at[record.model, "AUROC"])
        assert np.isclose(record.within * record.within_fraction +
                          record.between * (1-record.within_fraction), record.overall)
    assert np.allclose(result.loc[result.model.str.startswith("Subtype"), "within"], .5)
