from pathlib import Path
import sys
import os

import numpy as np
import pandas as pd
import pytest
from scipy.stats import hypergeom

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "src"))
from workflow.v116.feature_sets import cutoff_sensitivity


def test_equal_importance_compares_every_admissible_list():
    d = pd.DataFrame({"feature": list("ABCDE"), "importance": [4., 3., 3., 3., 1.]})
    refs = {"set": {"B", "D"}}
    base = set(d.feature)
    alt = {"MOGONET": set("AB"), "Elastic net": set("AD")}
    x = cutoff_sensitivity(d, alt, refs, base).iloc[0]
    assert (x.tied, x.slots, x.lists, x.min_hits, x.max_hits) == (3, 1, 3, 0, 1)
    assert x.min_fold == 0 and x.max_fold == pytest.approx(1.25)
    y = cutoff_sensitivity(d.iloc[::-1], alt, refs, base).iloc[0]
    pd.testing.assert_series_equal(x, y)


def test_no_cutoff_tie_has_one_solution():
    d = pd.DataFrame({"feature": list("ABC"), "importance": [3., 2., 1.]})
    x = cutoff_sensitivity(d, {"MOGONET": {"A", "B"}}, {"set": {"A"}}, set(d.feature)).iloc[0]
    assert x.lists == x.min_hits == x.max_hits == 1
    assert x.min_q == x.max_q == pytest.approx(hypergeom.sf(0, 3, 1, 2))


@pytest.mark.skipif(not os.environ.get("LUSC_V116"), reason="Requires a completed release")
def test_graph_rank_tie_does_not_reverse_target_overrepresentation():
    a = Path(os.environ["LUSC_V116"]) / "bench_biomarkers"
    row = pd.read_table(a / "cutoff_sensitivity.tsv").iloc[0]
    assert row.reference == "WikiPathways NRF2 pathway"
    assert (row.tied, row.slots, row.lists, row.min_hits, row.max_hits) == (11, 7, 330, 5, 6)
    assert row.max_q < .05
    np.testing.assert_allclose([row.min_fold, row.max_fold], np.array([5, 6])*2227/(100*41))
