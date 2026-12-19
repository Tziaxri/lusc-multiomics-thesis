"""Regression tests for the harmonised survival analysis. No individual records required."""
from pathlib import Path
import importlib.util
import os

import numpy as np
import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]
spec = importlib.util.spec_from_file_location("cdr_module", ROOT / "workflow/v116/survival.py")
cdr = importlib.util.module_from_spec(spec)
spec.loader.exec_module(cdr)


def small_cdr():
    """Artificial records include one death with no date and a zero-day non-event."""
    f = pd.DataFrame({
        "OS": [1, 1, 1, 1, 0, 0],
        "OS.time": [np.nan, 730, 731, 20, 0, 100],
        "DSS": [0, 1, 0, np.nan, 0, 0],
        "DSS.time": [np.nan, 730, 731, 20, 0, 100],
        "DFI": [np.nan, 1, 0, np.nan, np.nan, 0],
        "DFI.time": [np.nan, 300, 731, np.nan, np.nan, 100],
        "PFI": [1, 1, 0, 0, 0, 0],
        "PFI.time": [5, 600, 731, 20, 0, 100],
        "tumor_status": ["TUMOR FREE", "WITH TUMOR", "TUMOR FREE", None, None, "TUMOR FREE"],
        "vital_status": ["Dead"] * 4 + ["Alive"] * 2,
        "cause_of_death": ["[Not Available]"] * 6,
        "death_days_to": [np.nan, 730, 731, 20, np.nan, np.nan],
        "last_contact_days_to": [np.nan, np.nan, np.nan, np.nan, 0, 100],
    })
    return f


def test_endpoint_specific_gates_and_undated_deaths():
    d = cdr.endpoints(small_cdr())
    flow = cdr.endpoint_flow(d).set_index("endpoint")
    assert flow.loc["OS", ["eligible_time", "events", "missing_time", "nonpositive_time"]].tolist() == [4, 3, 1, 1]
    assert flow.loc["DSS", ["eligible_time", "events"]].tolist() == [3, 1]
    assert flow.loc["PFI", ["eligible_time", "events"]].tolist() == [5, 2]
    counts = cdr.death_counts(d).set_index("period")
    assert counts.loc["undated_or_nonpositive", "tumour_free"] == 1
    assert counts.loc["through_24_months", "tumour_free"] == 0
    assert counts.loc["through_24_months", "with_tumour"] == 1
    assert counts.loc["after_24_months", "tumour_free"] == 1
    assert counts.loc["positive_time", "unknown"] == 1
    assert counts.loc["all_recorded", "total"] == 4


@pytest.mark.parametrize("column,value", [
    ("OS", 2), ("DFI", -1), ("PFI.time", "undated"), ("OS.time", 6.5),
    ("DSS", 1), ("vital_status", "Alive"), ("tumor_status", "WITH TUMOR"),
])
def test_bad_event_or_proxy_code_is_rejected(column, value):
    d = small_cdr()
    d[column] = d[column].astype(object)
    d.loc[0, column] = value
    with pytest.raises(ValueError):
        cdr.endpoints(d)


def test_primary_patient_join_cannot_silently_drop_or_duplicate_rows():
    patients = pd.Index(["TCGA-00-0001", "TCGA-00-0002"])
    d = pd.DataFrame({"patient": patients[::-1], "x": [1, 2]})
    assert cdr.by_patient(d, "patient", patients, "test").x.tolist() == [2, 1]
    for broken in [d.iloc[:1], pd.concat([d, d.iloc[:1]], ignore_index=True)]:
        with pytest.raises(ValueError):
            cdr.by_patient(broken, "patient", patients, "test")


def test_event_time_ties_preserve_probability_mass():
    d = pd.DataFrame({"OS_days": [1., 1., 1., 2., 3., 4.],
                      "OS": [1, 1, 0, 1, 0, 1],
                      "death_status": ["with_tumour", "unknown", "censored",
                                       "tumour_free", "censored", "with_tumour"]})
    x = cdr.aj_check(d).set_index("days")
    np.testing.assert_allclose(x.loc[1, ["survival", "with_tumour", "unknown"]], [2/3, 1/6, 1/6])
    np.testing.assert_allclose(x.loc[2, "tumour_free"], 2/9)
    np.testing.assert_allclose(x.sum(axis=1), 1.0, atol=1e-14)
    pd.testing.assert_frame_equal(cdr.aj_check(d), cdr.aj_check(d.iloc[::-1]))


def test_replayed_aggregate_survival_tables():
    """Set LUSC_V116_ENDPOINTS to the generated endpoints directory for the data check."""
    location = os.environ.get("LUSC_V116_ENDPOINTS")
    if not location:
        pytest.skip("Set LUSC_V116_ENDPOINTS to check harmonised TCGA-CDR results")
    directory = Path(location)

    def table(name):
        return pd.read_csv(directory / (name + ".tsv"), sep="\t")

    summary = table("endpoint_summary").set_index("endpoint")
    for ep, (n, event, percent) in {
        "OS": (487, 208, 47.8), "DSS": (437, 85, 69.4),
        "PFI": (488, 144, 54.4), "DFI": (294, 59, 68.9),
    }.items():
        row = summary.loc[ep]
        assert (row.n, row.events) == (n, event)
        assert np.isclose(row.surv_5y * 100, percent, atol=.05)
        assert row.lo_5y < row.surv_5y < row.hi_5y
    deaths = table("death_proxy_counts").set_index("period")
    assert deaths.loc["positive_time", ["with_tumour", "tumour_free", "unknown"]].tolist() == [85, 73, 50]
    assert deaths.loc["through_24_months", ["with_tumour", "tumour_free", "unknown"]].tolist() == [51, 49, 24]
    cox = table("survival_by_endpoint")
    factors = cox[cox.predictor.str.fullmatch(r"F\d+")].copy()
    assert len(factors) == 39
    for ep, n, events in [("OS", 478, 206), ("DSS", 428, 84), ("PFI", 479, 141)]:
        f = factors[factors.endpoint == ep]
        assert len(f) == 13 and f.n.eq(n).all() and f.events.eq(events).all()
        assert f.fdr_factors.between(0, 1).all()
    assert not (factors[factors.endpoint == "OS"].fdr_factors < .05).any()
    assert not (factors[factors.endpoint == "DSS"].fdr_factors < .05).any()
    assert factors[factors.endpoint.isin(["DSS", "PFI"])].stage_stratified.all()
    assert factors.q_secondary_26.notna().sum() == 26 and factors.q_secondary_26.min() > .05
    both = table("stage_sensitivity")
    assert set(both[(both.endpoint == "DSS") & (both.q_covariate < .05)].predictor) == {"F5", "F7"}
    np.testing.assert_allclose(
        both.loc[(both.endpoint == "DSS") & (both.predictor == "F7"), "q_stratified"],
        .0627635, atol=1e-6)
    assert set(factors[(factors.endpoint == "PFI") & (factors.fdr_factors < .05)].predictor) == {"F7"}
    checks = table("nonlinearity")
    base = checks[(checks.endpoint == "OS") & (checks.model == "factor") & (checks.term == "score")]
    assert len(base) == 13 and base.df.eq(2).all() and base.p.min() < .05
    assert base.q.min() > .05
    ph = table("ph_tests")
    pfi = ph[(ph.endpoint == "PFI") & (ph.model == "factor")]
    assert pfi.n.eq(479).all() and pfi.events.eq(141).all()
    assert "stage3" not in set(pfi.term)
    assert "GLOBAL" in set(pfi.term)
    assert not ph[(ph.endpoint=="DSS") & (ph.model=="factor")].term.eq("stage3").any()
    vif = table("collinearity")
    assert len(vif) == 39 and vif.score_vif.ge(1).all()
    assert vif.loc[(vif.endpoint=="OS") & (vif.predictor=="F4"), "purity_rho"].iloc[0] < -.70
    leave = table("deletion_ranges")
    assert len(leave) == 39 and leave.n.sum() == 18005
    assert (leave.min_HR <= leave.max_HR).all()
    assert leave.q_below_05.le(leave.n).all()
    splits = table("split_effects")
    assert len(splits[splits.model == "factor"]) == 78
    assert splits[splits.model == "factor"].q_factor.between(0, 1).all()
    cv = table("clinical_cv")
    assert len(cv) == 50 and cv.groupby("repeat_id").n_test.sum().eq(334).all()
    assert cv.groupby("repeat_id").events.sum().eq(136).all()
    assert cv.legacy_abs_error.max() < 1e-8
    for file in directory.glob("*.tsv"):
        assert "TCGA-" not in file.read_text(), file.name
