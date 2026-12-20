"""Independent checks against indexed upstream inputs and Python's PHReg.

For real data, supply LUSC_V116_ENDPOINTS (new output directory),
LUSC_V116_CDR (supplemental workbook), LUSC_V116_LABELS (DNA label table)
and optionally LUSC_V116_HISTORY (the frozen archive).
"""
import os
from pathlib import Path

import numpy as np
import pandas as pd
import pytest


ROOT = Path(__file__).resolve().parents[1]


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def indexed_sources(history, workbook, labels):
    """Use native participant keys rather than the numbered verification table."""
    node = history / "outputs"
    h = read(node / "node00/clinical_harmonised.tsv", index_col="participant")
    h = h[h.eligible]
    assert len(h) == 494 and h.index.is_unique
    z = read(node / "node03/mofa_Z_union.tsv", index_col=0)
    sign = read(node / "node03/factor_orientation.tsv", index_col="factor").sign
    scores = z.mul(sign)
    purity = read(node / "node02/purity_estimates.tsv", index_col="participant").ESTIMATE
    scores["purity"] = purity.loc[scores.index]
    assert set(scores.index) == set(h.index)
    scores = (scores - scores.mean()) / scores.std()
    status = pd.read_excel(workbook, sheet_name="TCGA-CDR")
    status = status[status.type.eq("LUSC")].set_index("bcr_patient_barcode")
    d = status.loc[h.index, ["OS", "DSS", "PFI", "OS.time", "DSS.time", "PFI.time",
                             "age_at_initial_pathologic_diagnosis", "gender",
                             "ajcc_pathologic_tumor_stage", "tumor_status"]].join(scores)
    d["dna"] = read(labels, index_col="patient").nrf2_altered
    d["age10"] = d.age_at_initial_pathologic_diagnosis / 10
    d["male"] = d.gender.map({"MALE": 1., "FEMALE": 0.})
    d["pack20"] = h.pack_years / 20
    d["stage"] = d.ajcc_pathologic_tumor_stage.str.extract(r"Stage (I+|IV)(?:A|B)?$", expand=False)
    d["stage"] = d.stage.replace("IV", "III")
    d["stage3II"] = d.stage.eq("II").astype(int)
    d["stage3III-IV"] = d.stage.eq("III").astype(int)
    subtype = read(node / "node02/tumour_scores.tsv", index_col="participant").subtype
    d = d.join(pd.get_dummies(subtype, prefix="subtype", prefix_sep="", dtype=float))
    return d


def test_indexed_cox_and_multiplicity():
    required = ("LUSC_V116_ENDPOINTS", "LUSC_V116_CDR", "LUSC_V116_LABELS")
    if not all(os.environ.get(key) for key in required):
        pytest.skip("Set " + ", ".join(required) + " to enable the independent archive check")
    from scipy.stats import false_discovery_control
    from statsmodels.duration.hazard_regression import PHReg

    out, workbook, labels = [Path(os.environ[key]) for key in required]
    history = Path(os.environ.get("LUSC_V116_HISTORY", ROOT / "data/frozen/msc_thesis_a2ca82ca"))
    d = indexed_sources(history, workbook, labels)
    models = read(out / "cox_models.tsv")
    if models.model.eq("target").any():
        target = read(labels.parent / "nrf2_target_score.tsv", index_col=0).score
        d["target"] = (target - target.mean()) / target.std()

    discrepancies = []
    fields = ["log_hr", "se", "HR", "lo", "hi", "p"]

    def verify(ep, model, predictor, covariates, *, stage="adjust", proxy=None, known=False):
        cols = list(covariates)
        subset = models[(models.model == model) & (models.endpoint == ep)
                        & (models.predictor == predictor)].set_index("term")
        time = ep + ".time"
        keep = d[time].gt(0) & d[ep].notna()
        if stage != "none":
            keep &= d.stage.notna()
        if stage == "adjust":
            cols += ["stage3II", "stage3III-IV"]
        if known:
            keep &= d.DSS.notna()
        x = d.loc[keep].dropna(subset=cols)
        status = x[ep].to_numpy()
        if proxy:
            code = {"with_tumour": "WITH TUMOR", "tumour_free": "TUMOR FREE", "unknown": "-"}
            status = (x.OS.eq(1) & x.tumor_status.fillna("-").eq(code[proxy])).astype(int).to_numpy()
        assert len(subset) == len(cols)
        assert subset.n.eq(len(x)).all() and subset.events.eq(status.sum()).all()
        f = PHReg(x[time].to_numpy(), x[cols].to_numpy(float), status=status,
                  strata=x.stage.to_numpy() if stage=="strata" else None, ties="efron").fit()
        alt = np.column_stack((f.params, f.bse, np.exp(f.params), np.exp(f.conf_int()), f.pvalues))
        reference = subset.loc[cols, fields].to_numpy(float)
        np.testing.assert_allclose(alt, reference, rtol=2e-6, atol=2e-7,
                                   err_msg=f"{ep} {model} {predictor}")
        discrepancies.append(np.abs(alt-reference))

    for ep in ("OS", "DSS", "PFI"):
        main = "adjust" if ep=="OS" else "strata"
        alternate = "strata" if ep=="OS" else "adjust"
        other_model = "factor_stage_stratified" if ep=="OS" else "factor_stage_covariate"
        for k in range(1,14):
            d["score"] = d[f"Factor{k}"]
            cols = ["score", "age10", "male", "purity"]
            verify(ep, "factor", f"F{k}", cols, stage=main)
            verify(ep, other_model, f"F{k}", cols, stage=alternate)
        verify(ep, "clinical", "clinical", ["age10","male","pack20"], stage=main)
        verify(ep, "dna_unadjusted", "NRF2 altered", ["dna"], stage="none")
        verify(ep, "dna_age_stage", "NRF2 altered", ["dna", "age10"], stage=main)
        verify(ep, "dna_full", "NRF2 altered", ["dna", "age10", "male", "purity"], stage=main)
        if "target" in d:
            verify(ep, "target", "NRF2 target score", ["target", "age10", "male", "purity"], stage=main)
        verify(ep, "subtype", "subtype",
               ["subtypeclassical", "subtypeprimitive", "subtypesecretory", "age10", "male", "purity"],
               stage=main)
    for proxy in ("with_tumour", "tumour_free", "unknown"):
        verify("OS", "status_specific", proxy, ["age10","male","pack20"], proxy=proxy)
        if proxy != "unknown":
            verify("OS", "status_known_only", proxy, ["age10","male","pack20"], proxy=proxy, known=True)

    scores = models[(models.model=="factor") & (models.term=="score")]
    for _, x in scores.groupby("endpoint"):
        np.testing.assert_allclose(x.fdr_factors, false_discovery_control(x.p), rtol=1e-12)
    secondary = scores[scores.endpoint.isin(["DSS", "PFI"])]
    np.testing.assert_allclose(secondary.q_secondary_26, false_discovery_control(secondary.p), rtol=1e-12)
    np.testing.assert_allclose(scores.q_all_39, false_discovery_control(scores.p), rtol=1e-12)
    errors = np.vstack(discrepancies)
    maximum = {k:float(v) for k,v in zip(fields, errors.max(axis=0))}
    print(f"Cross-checked {len(discrepancies)} Cox fits, {len(errors)} terms. Maximum errors {maximum}.")
