"""Independent checks for the v11.6 LUSC cohort audit. No participant data in fixtures."""
import sys
from pathlib import Path

import numpy as np
import pandas as pd
import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from workflow.v116 import cohort as audit


def test_primary_and_normal_are_distinct_but_pairable():
    columns = audit.sample_ids(["tcga.00.zzzz.01", "TCGA-00-ZZZZ-11"])
    assert columns.tolist() == ["TCGA-00-ZZZZ-01", "TCGA-00-ZZZZ-11"]
    assert columns[0][:12] == columns[1][:12]


@pytest.mark.parametrize("names", [
    ["TCGA-00-ZZZZ-01", "TCGA.00.ZZZZ.01"],
    ["TCGA-00-ZZZZ-01A"],
    ["TCGA-00-ZZZZ-06"],
    ["TCGA-0-ZZZZ-01"],
])
def test_duplicate_invalid_or_foreign_tissue_is_not_silently_truncated(names):
    with pytest.raises(ValueError):
        audit.sample_ids(names)


def test_survival_duplicates_must_agree():
    t = pd.DataFrame({"PatientID": ["TCGA.00.ZZZZ", "TCGA-00-ZZZZ"], "Survival": [6.0, 6.0], "Death": [1, 1]})
    assert len(audit.unique_survival(t)) == 1
    t.loc[1, "Survival"] = np.nan
    with pytest.raises(ValueError, match="conflicting"):
        audit.unique_survival(t)


def test_disjoint_centroids_do_not_learn_from_query_patients():
    rng = np.random.default_rng(116)
    labels = pd.Series(np.repeat(audit.CLASSES, 4), index=[f"ref{i}" for i in range(16)])
    ids = list(labels.index) + ["one", "two"]
    genes = pd.Index(["NFE2L2", "GCLC", "m1", "m2", "m3", "m4", "test_only"])
    x = pd.DataFrame(rng.lognormal(size=(len(genes), len(ids))) + 1, index=genes, columns=ids)
    x.loc["test_only", labels.index] = 0
    x.loc["test_only", "two"] = 1e6
    kwargs = dict(reference=labels, training=labels.index, symbols=genes,
                  excluded=audit.OMIT, top=4)
    first, weights, _ = audit.fit_subtypes(x, **kwargs)
    x.loc[:, "two"] = np.linspace(1e5, 1e7, num=len(x))
    second, refit, _ = audit.fit_subtypes(x, **kwargs)
    pd.testing.assert_frame_equal(weights, refit)
    assert first["one"] == second["one"]
    assert set(weights.index) == {"m1", "m2", "m3", "m4"}


def test_pearson_match_is_invariant_to_positive_rescaling_and_offset():
    x = np.array([[0, 5, 8, 3], [8, 2, 1, 7]], dtype=float)
    np.testing.assert_allclose(audit.unit_rows(50 + 11 * x), audit.unit_rows(x))
    with pytest.raises(ValueError):
        audit.unit_rows(np.array([[1.0, 1.0]]))


def test_direction_aware_calls():
    assert audit.qualifies("NFE2L2", "In_Frame_Del")
    assert not audit.qualifies("NFE2L2", "Nonsense_Mutation")
    assert audit.qualifies("CUL3", "Splice_Site")
    assert not audit.qualifies("KEAP1", "Silent")
    assert len(audit.TARGETS) == 19 and len(audit.OMIT) == 22


def test_treatment_criterion_uses_both_sources_and_preserves_no_unknown():
    xena = pd.Series(["No", "Yes", "Yes, Pharmaceutical Treatment Prior to Resection", None, "No"])
    portal = pd.Series(["No", None, "No", None, "Yes"])
    assert audit.treatment_exclusions(xena, portal).tolist() == [False, True, True, False, True]


def test_survival_requires_known_status_and_positive_followup():
    status = pd.Series([1, 0, np.nan, 0, 0])
    time = pd.Series([0, 1, 10, np.nan, -1])
    assert audit.endpoint_valid(time, status).tolist() == [False, True, False, False, False]
    with pytest.raises(ValueError, match="non-binary"):
        audit.endpoint_valid(time, status.fillna(2))


def test_sample_flow_ignores_isolated_normals_and_does_not_count_them_as_pairs():
    header = {
        "rna": audit.sample_ids(["TCGA-00-AAA0-01", "TCGA-00-AAA0-11", "TCGA-00-AAA1-01", "TCGA-00-AAA2-01"]),
        "methylation": audit.sample_ids(["TCGA-00-AAA0-01", "TCGA-00-AAA1-11", "TCGA-00-AAA9-11"]),
        "mirna": audit.sample_ids(["TCGA-00-AAA0-01", "TCGA-00-AAA1-01", "TCGA-00-AAA1-11"]),
    }
    raw = audit.inventory(header)
    assert raw.three_view.tolist() == [True, False, False]
    assert raw.paired_rna.sum() == 1
    assert raw.paired_methylation.sum() == 0
    assert raw.paired_mirna.sum() == 1
    e = raw.iloc[:2].copy()
    e["mc3"] = e["dna"] = [True, False]
    e["cna"] = [True, True]
    e["altered"] = [1, np.nan]
    h = pd.DataFrame(dict(os_valid=[True, False], os_event=[1, 0]), index=e.index)
    tab = audit.overlaps(raw, e, h)
    assert len(tab) == 8
    assert tab[["raw", "eligible", "dna", "altered", "events"]].sum().tolist() == [3, 2, 1, 1, 1]
    assert tab.query("methylation == 0 and mirna == 1").cna.sum() == 1


def test_composite_counts_mixed_hits_once_and_leaves_incomplete_dna_unlabelled():
    mut = pd.DataFrame({"KEAP1": [True, False, False, False], "NFE2L2": [False, False, False, False]})
    cna = pd.DataFrame({"KEAP1": [True, True, False, False], "NFE2L2": [True, False, False, True]})
    typed = pd.Series([True, False, True, True])
    genes, any_hit = audit.composite(mut, cna, typed)
    assert genes.iloc[0].sum() == 2
    assert genes.iloc[1].isna().all()
    np.testing.assert_equal(any_hit.to_numpy(), np.array([1.0, np.nan, 0.0, 1.0]))
    with pytest.raises(ValueError, match="unmatched"):
        audit.composite(mut, cna.iloc[::-1], typed)


def test_paired_log_expression_is_aligned_by_patient_before_subtraction():
    ids = pd.Index(["person_A", "person_B"])
    x = pd.DataFrame({"person_B-11": [15], "person_A-01": [7], "person_B-01": [1], "person_A-11": [3]})
    t, n, d = audit.logged_pairs(x, ids)
    assert t.iloc[0].tolist() == [3, 1]
    assert n.iloc[0].tolist() == [2, 4]
    assert d.iloc[0].tolist() == [1, -3]
    with pytest.raises(ValueError):
        audit.logged_pairs(x, pd.Index(["person_A", "person_A"]))


def test_molecular_package_transforms_and_filter_order():
    x = pd.DataFrame({"a": [0.2, 0.2, 0.8], "b": [0.8, 0.2, 0.6],
                      "outside": [0.4, 0.6, 0.4]}, index=["cg0", "cg1", "rs0"])
    y = audit.transformed_package(x, ["a", "b"], "methylation")
    assert y.columns.tolist() == ["cg0"]
    np.testing.assert_allclose(y.cg0.to_numpy(), [-2, 2])
    z = audit.transformed_package(x, ["a", "b"], "mirna")
    np.testing.assert_allclose(z.cg0.to_numpy(), np.log2([1.2, 1.8]))
    x.loc["cg0", "b"] = 1.0
    with pytest.raises(ValueError):
        audit.transformed_package(x, ["a", "b"], "methylation")


def test_identifier_modes_remain_distinct():
    frame = pd.DataFrame({"a": [3.0, 9.0, 0.2, 8.0]}, index=["?|1", "AB|2", "AB|3", "CD|4"])
    named = audit.named_rna(frame)
    assert named.index.tolist() == ["AB", "CD"]
    assert named.a.tolist() == [9, 8]
    assert len(frame) == 4


def test_mirna_nzv_uses_strict_boundaries():
    assert not audit.near_constant(pd.Series([0.0] * 19 + [1.0]))
    assert audit.near_constant(pd.Series([0.0] * 20 + [1.0]))
    assert audit.near_constant(pd.Series([1.0, 1.00000001]))


def test_checks_are_keyed_and_missingness_sensitive():
    a = pd.Series([1.0, np.nan])
    with pytest.raises(ValueError, match="key order"):
        audit.same(a, a.iloc[::-1], "shuffled")
    with pytest.raises(ValueError, match="mismatch"):
        audit.same(a, a.fillna(0), "unlabelled")


def test_restricted_output_has_private_mode(tmp_path):
    file = tmp_path / "sensitive.tsv"
    file.write_text("obsolete")
    file.chmod(0o644)
    audit.save(pd.DataFrame({"call": ["basal"]}), tmp_path, "sensitive", private=True)
    assert file.stat().st_mode & 0o777 == 0o600
    assert file.read_text() == "call\nbasal\n"
