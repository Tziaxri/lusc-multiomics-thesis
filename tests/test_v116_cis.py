"""Independent validation of the two rank projections used for the cis analysis."""
from pathlib import Path
import sys
import numpy as np
from scipy import stats

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow.v116.cis import projected_correlations


def test_rank_projection_with_ties():
    x = np.array([[1, 1, 3, 5, 6, 8, 8, 8], [2, 1, 8, 8, 9, 2, 2, 1]]).T
    y = np.array([[3, 5, 6, 8, 8, 8, 1, 1], [1, 1, 2, 5, 0, 0, 1, 3]]).T
    z = np.column_stack([np.ones(8), np.arange(8), np.arange(8) % 2])
    raw, adj = projected_correlations(x, y, z)
    for k in range(2):
        residuals = []
        for v in (x[:, k], y[:, k]):
            a = stats.rankdata(v)
            residuals.append(a - z @ np.linalg.lstsq(z, a, rcond=None)[0])
        np.testing.assert_allclose(raw[k], stats.spearmanr(x[:, k], y[:, k]).statistic, atol=1e-14)
        np.testing.assert_allclose(adj[k], stats.pearsonr(*residuals).statistic, atol=1e-14)
