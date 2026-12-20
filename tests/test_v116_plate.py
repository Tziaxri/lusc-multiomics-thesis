"""Prefer unambiguous plate records and a matched subset for both contrasts."""
import pandas as pd
import numpy as np
from workflow.v116.plate_adjust import analyse, unique_plates


def test_tissue_and_ambiguity():
    df = pd.DataFrame(dict(assay=["rna"]*6 + ["mirna"], sample_type=[1]*5+[11, 1],
                           patient=list("aabbcbc"), plate=list("AABCDCE")))
    assert unique_plates(df).to_dict() == {"a": "A", "c": "D"}


def test_plate_recovery_and_common_scale():
    import statsmodels.api as sm
    ids = list(range(104))
    rng = np.random.default_rng(42)
    df = pd.DataFrame({"nrf2_altered": rng.integers(2, size=len(ids)),
                       "ESTIMATE": rng.uniform(size=len(ids)),
                       "subtype": rng.choice(list("abc"), size=len(ids))})
    plate = pd.Series(["I"]*50 + ["II"]*50 + ["III"]*4)
    df["Factor1"] = 20*(plate == "I") + rng.normal(size=len(ids)) - df.nrf2_altered
    actual = analyse(df, plate)
    assert list(actual.n) == [100, 100]
    y = (df.Factor1 - df.Factor1.mean()) / df.Factor1.std()
    x = pd.get_dummies(df[["nrf2_altered", "subtype", "ESTIMATE"]], drop_first=True, dtype=float)
    x["plate"] = (plate == "I").astype(float)
    ref = sm.OLS(y[:100], sm.add_constant(x[:100])).fit(cov_type="HC3")
    np.testing.assert_allclose(actual.iloc[-1][["difference_sd", "se"]].astype(float),
                               [ref.params.nrf2_altered, ref.bse.nrf2_altered], rtol=1e-10)
