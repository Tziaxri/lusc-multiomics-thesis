"""Small, input-independent regression examples for v11.6."""
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import pytest
from scipy.stats import hypergeom, spearmanr

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "workflow" / "v116"))
from lusc.omics import (combined_event, matched_targets, overrepresentation,
                        standardised_ranks, subtype_statistics)
from probes import classify


def test_controls_and_hg38_exclusions_are_disjoint():
    assert classify("rs123", "chr1", False) == "non-CpG"
    assert classify("cg0123", "NA", False) == "unmapped"
    assert classify("cg0123", "chrY", True) == "sex chromosome"
    assert classify("cg0123", "chr12", True) == "masked"
    assert classify("cg0123", "chr1", False) == "test"


def test_correlations_use_identical_divisors_and_midrank_ties():
    x = np.array([4, 0, 0, 3, 5, 6])
    y = np.array([5, 1, 1, 6, 4, 2])
    z = standardised_ranks(np.column_stack((x, -x, y)))
    calc = z.T @ standardised_ranks(x) / (len(x) - 1)
    np.testing.assert_allclose(calc, [1, -1, spearmanr(x, y).statistic])
    with pytest.raises(ValueError):
        standardised_ranks(np.ones(6))


def test_precursor_matches_both_arms_without_similarly_named_genes():
    sets = {"MIR200B_5P": {"a"}, "MIR200B_3P": {"b"}, "MIR200A_3P": {"c"},
            "MIR429": {"d"}, "MIR4290": {"e"}, "LET_7A_2_3P": {"f"},
            "LET_7A_5P_LET_7E_5P": {"g"}}
    assert matched_targets("hsa-mir-200b", sets)[0] == {"a", "b"}
    assert matched_targets("hsa-mir-429", sets)[0] == {"d"}
    assert matched_targets("hsa-let-7a-1", sets)[0] == {"g"}
    assert matched_targets("hsa-let-7a-2", sets)[0] == {"f", "g"}


def test_missing_assay_is_not_wild_type():
    mut = pd.Series([1., 0., 0., np.nan, np.nan, 1.])
    cna = pd.Series([0., -2., 0., 0., -2., np.nan])
    obs = combined_event(mut, cna)
    np.testing.assert_equal(obs.values, np.array([1., 1., 0., np.nan, np.nan, np.nan]))


def test_no_hit_sets_count_towards_adjustment():
    universe = set(range(100))
    terms = {"GOBP_A": set(range(15)), "GOBP_B": set(range(20, 35)),
             "GOBP_C": set(range(14, 30)), "GOBP_D": set(range(14))}
    res = overrepresentation(terms, universe, {"model": set(range(15))})
    assert sorted(res.overlap) == [0, 1, 15]
    np.testing.assert_allclose(res.set_index("set").loc["GOBP_A", "q"],
                               3 * hypergeom.sf(14, 100, 15, 15), atol=0)
