"""Regression tests for the revised molecular and prediction checks."""
from pathlib import Path
import sys
import os
import numpy as np
import pandas as pd
import pytest
from scipy import stats

root = Path(__file__).resolve().parents[1]
for folder in [root / "src", root / "workflow" / "v116", root / "workflow" / "benchmark"]:
    sys.path.insert(0, str(folder))
from batch import gpca, ratios, grouped
from mirna import patient_permutations
from seeded_enet import prepare
from validation import corrected, per_fold, verify_predictions


def test_pooled_variance_selection_cannot_use_test_variation():
    frame = pd.DataFrame([[0, 0], [1, 0], [3, 0], [1, 1e5]], columns=["a", "b"])
    train, test, names = prepare({"rna": frame}, "rna", [0, 1, 2], [3])
    assert names == ["rna:a"]
    np.testing.assert_allclose(train.std(axis=0), [1])
    np.testing.assert_allclose(test[0, 0], (1 - 4/3) / np.std([0, 1, 3]))


def test_ties_have_half_credit_and_ap_groups_equal_scores():
    x = pd.DataFrame({"p": [.01, .5, .5, .99], "y": [0, 0, 1, 1]})
    row = per_fold(x)
    assert row["AUROC"] == .875 and row["ties"] == 1
    assert row["AP"] == pytest.approx((1 + 2/3) / 2)
    assert row["trapezoidal_pr"] != row["AP"]
    assert row["F1"] == pytest.approx(.8)
    assert row["extreme"] == 0


def test_repeated_folds_are_not_independent():
    d = np.linspace(-.1, .2, 25)
    row = corrected(d, .25)
    assert row["se"] == pytest.approx(np.sqrt(.29 * d.var(ddof=1)))
    assert row["lo"] == pytest.approx(d.mean() - stats.t.ppf(.975, 24) * row["se"])
    assert row["se"] > d.std(ddof=1) / 5


def test_misalignment_or_missing_probability_fails():
    labels = pd.Series([0, 1], index=["p", "q"])
    split = pd.DataFrame({"repeat": 1, "outer_fold": 1, "set": "test", "patient": labels.index})
    pred = split.assign(model="unit", p=[.1, .9], y=[0, 1])
    verify_predictions(pred, split, labels)
    for bad in [pred.iloc[[0]], pred.assign(y=[1, 0]), pred.assign(p=np.nan), pd.concat([pred, pred])]:
        with pytest.raises(ValueError):
            verify_predictions(bad, split, labels)


def test_guided_pca_agrees_with_direct_svd_and_group_means():
    rng = np.random.default_rng(16)
    x = rng.normal(size=(42, 87))
    x -= x.mean(axis=0)
    g = rng.integers(0, 3, size=len(x))
    kernel = x @ x.T
    v = np.linalg.svd(x, full_matrices=False)[2][0]
    guided = np.linalg.svd(np.eye(3)[g].T @ x, full_matrices=False)[2][0]
    expected = np.var(x @ guided) / np.var(x @ v)
    assert gpca(kernel, np.linalg.eigvalsh(kernel)[-1], g) == pytest.approx(expected)
    means = np.vstack([x[g == i].mean(axis=0) for i in np.unique(g)])
    np.testing.assert_allclose(ratios(x, g), means[g].var(axis=0) / x.var(axis=0))


def test_small_and_missing_batches_excluded_before_coding():
    keep, levels = grouped(pd.Series(["first"] * 5 + ["few"] * 4 + [None] + ["last"] * 6))
    assert keep.sum() == 11 and np.unique(levels).size == 2


def test_within_stratum_permutations_do_not_break_stratum_means():
    group = np.repeat(np.arange(3), 10)
    x = group[:, None].astype(float)
    obs, means, p = patient_permutations(x, -x, group, b=199)
    np.testing.assert_allclose(obs, means)
    assert p[0] == 1
    _, _, shuffled = patient_permutations(x, -x, group * 0, b=199)
    assert shuffled[0] == .005


def test_seeded_checkpoints_require_single_writer_and_intact_folds(tmp_path):
    from seeded_enet import writer, checkpoint_digest, validate_checkpoint
    with writer(tmp_path):
        with pytest.raises(RuntimeError, match="another process"):
            with writer(tmp_path):
                pass
    with writer(tmp_path):
        for name in ("coef", "pred", "grid", "hyperparameters"):
            (tmp_path / (name + ".tsv")).write_text("a\n1\n")
        (tmp_path / "sha256").write_text(checkpoint_digest(tmp_path))
        validate_checkpoint(tmp_path)
        (tmp_path / "grid.tsv").write_text("a\n2\n")
        with pytest.raises(ValueError, match="checksum"):
            validate_checkpoint(tmp_path)


def test_extreme_errors_and_squared_loss_are_observation_level():
    x = pd.DataFrame({"p": [0., 1., .99, .01, .005, .995], "y": [1, 0, 0, 1, 0, 0]})
    row = per_fold(x)
    assert row["extreme"] == 4 and row["extreme_wrong"] == 3
    assert row["Brier"] == pytest.approx((2 + 2*.99**2 + .005**2 + .995**2)/6)


@pytest.mark.skipif(not os.environ.get("LUSC_V116"), reason="Provide the evaluated benchmark")
@pytest.mark.parametrize("reference", ["Elastic net (3 views)", "Target score (19 genes)"])
def test_direct_graph_comparison(reference):
    """Reconstruct both exploratory contrasts from equally weighted paired folds."""
    from workflow.v116.tables import Book, prediction
    base = Path(os.environ["LUSC_V116"])
    book = Book(base)
    prediction(book)
    label = "MOGONET vs " + ("all EN" if reference.startswith("Elastic") else "score")
    lines = [s for s in book.files["contrasts"].splitlines() if s.startswith(label + " &")]
    assert len(lines) == 1
    folds = pd.read_table(base / "benchmark/fold_metrics.tsv")
    for metric in ("AUROC", "AP"):
        m = folds.pivot(index=["repeat", "outer_fold"], columns="model", values=metric)
        d = m["MOGONET (3 views)"] - m[reference]
        assert len(d) == d.count() == 25
        se = d.std(ddof=1) * np.sqrt(.29)
        low, high = stats.t.interval(.95, 24, loc=d.mean(), scale=se)
        for value in (d.mean(), low, high):
            assert f"${value:.3f}$" in lines[0]
        if metric == "AUROC":
            assert f" & {(d > 0).sum()} & " in lines[0]
            assert f"${2*stats.t.sf(abs(d.mean()/se), 24):.3f}$" in lines[0]
