"""Harmonise TCGA-CDR outcomes and run the v11.6 survival analysis.

The legacy verification table has numbered rows, so check the mapping against
the participant-indexed upstream clinical and oriented factor records. Use
TCGA-CDR days for all event models. The legacy months are retained solely for
a comparator replay. All exported tables omit participant identifiers.
"""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import platform
import subprocess
from tempfile import TemporaryDirectory

import numpy as np
import pandas as pd

ENDPOINTS = ("OS", "DSS", "PFI", "DFI")
CAUSES = ("with_tumour", "tumour_free", "unknown")
FACTORS = [f"Factor{k}" for k in range(1, 14)]
DAYS_MONTH = 365.25 / 12


def read(path, **kwargs):
    return pd.read_csv(path, sep="\t", float_precision="round_trip", **kwargs)


def require(condition, message):
    if not condition:
        raise ValueError(message)


def by_patient(frame, column, patients, name, *, allow_extra=False):
    """Enforce one-to-one linkage, including all requested patients in the given order."""
    keys = frame[column]
    require(keys.notna().all() and keys.is_unique, f"{name}: ambiguous participant keys")
    require(patients.is_unique and patients.isin(keys).all(), f"{name}: missing participant")
    require(allow_extra or len(frame) == len(patients), f"{name}: unexpected participant")
    return frame.set_index(column).loc[patients].copy()


def number(series):
    result = pd.to_numeric(series, errors="raise")
    require(np.isfinite(result.dropna()).all(), f"Nonfinite {series.name}")
    return result


def same(x, y, name):
    """Compare values after alignment, treating missing pairs as equal."""
    require(x.isna().equals(y.isna()) and x.dropna().eq(y.dropna()).all(),
            f"Inconsistent {name}")


def endpoints(cdr):
    """Read the released event indicator and time independently for each endpoint."""
    out = pd.DataFrame(index=cdr.index)
    for endpoint in ENDPOINTS:
        event = number(cdr[endpoint])
        time = number(cdr[endpoint + ".time"])
        require(event.dropna().isin([0, 1]).all(), f"Invalid {endpoint} event code")
        require(time.dropna().mod(1).eq(0).all(), f"Non-integer {endpoint} time in days")
        out[endpoint] = event
        out[endpoint + "_days"] = time

    vital = cdr.vital_status.map({"Dead": 1, "Alive": 0})
    same(out.OS, vital, "OS coding")
    observed = number(cdr.death_days_to).where(out.OS.eq(1), number(cdr.last_contact_days_to))
    same(out.OS_days, observed, "OS day and vital-status records")
    same(out.DSS_days, out.OS_days, "DSS and OS dates")
    require(not out.PFI_days.gt(out.OS_days).any() and not out.DFI_days.gt(out.OS_days).any(),
            "Interval exceeds recorded follow-up")
    # In this LUSC release, no direct cause of death is available. If this
    # changes, an updated coding review is needed before using the same proxy.
    direct = cdr.cause_of_death.dropna()
    require(direct.isin(["[Not Available]", "[Unknown]"]).all(), "A direct cause of death is recorded. Recheck proxy definitions.")
    tumour = cdr.tumor_status
    require(tumour.dropna().isin(["WITH TUMOR", "TUMOR FREE"]).all(), "Unexpected tumour status")
    dss_proxy = tumour.map({"WITH TUMOR": 1, "TUMOR FREE": 0}).where(out.OS.eq(1), 0)
    same(out.DSS, dss_proxy, "DSS and tumour-status proxy")
    out["death_status"] = np.select(
        [out.OS.eq(0), out.DSS.eq(1), out.DSS.eq(0)],
        ["censored", "with_tumour", "tumour_free"], default="unknown")
    return out


def valid(d, endpoint):
    return d[endpoint].notna() & d[endpoint + "_days"].gt(0)


def endpoint_flow(d):
    """Mutually exclusive reasons for exclusion, event field checked first."""
    records = []
    for endpoint in ENDPOINTS:
        y = d[endpoint]
        t = d[endpoint + "_days"]
        use = valid(d, endpoint)
        tied = d.loc[use].groupby(endpoint + "_days")[endpoint]
        records.append(dict(
            endpoint=endpoint, total=len(d),
            missing_event=y.isna().sum(),
            missing_time=(y.notna() & t.isna()).sum(),
            nonpositive_time=(y.notna() & t.le(0)).sum(),
            eligible_time=use.sum(), events=y[use].sum(), censored=y[use].eq(0).sum(),
            tied_event_days=tied.sum().gt(1).sum(), simultaneous_event_censor_days=tied.nunique().gt(1).sum(),
            time_zero=t.eq(0).sum(), negative_time=t.lt(0).sum(),
        ))
    flow = pd.DataFrame(records)
    require(flow[["missing_event", "missing_time", "nonpositive_time", "eligible_time"]]
            .sum(axis=1).eq(len(d)).all(), "Endpoint exclusions do not reconcile")
    return flow


def death_counts(d):
    deaths = d[d.OS.eq(1)]
    days = deaths.OS_days
    observed = days.gt(0)
    rows = []
    for label, mask in (
        ("all_recorded", pd.Series(True, index=days.index)),
        ("undated_or_nonpositive", ~observed),
        ("positive_time", observed),
        ("through_24_months", observed & days.le(24 * DAYS_MONTH)),
        ("after_24_months", days.gt(24 * DAYS_MONTH)),
    ):
        counts = deaths.loc[mask, "death_status"].value_counts().reindex(CAUSES, fill_value=0)
        known = counts.with_tumour + counts.tumour_free
        rows.append(dict(period=label, **counts.to_dict(), total=int(counts.sum()), known=known,
                         proportion_tumour_free_known=counts.tumour_free / known if known else np.nan))
    return pd.DataFrame(rows)


def aj_check(d):
    """Independent Aalen–Johansen recursion with a shared risk set at each death day."""
    x = d.loc[valid(d, "OS"), ["OS_days", "death_status"]]
    cells = pd.crosstab(x.OS_days, x.death_status).reindex(columns=["censored", *CAUSES], fill_value=0)
    at_risk = len(x) - cells.sum(axis=1).cumsum().shift(1, fill_value=0)
    hazards = cells[list(CAUSES)].div(at_risk, axis=0)
    surv = (1 - hazards.sum(axis=1)).cumprod()
    cif = hazards.mul(surv.shift(1, fill_value=1), axis=0).cumsum()
    return cif.assign(survival=surv).rename_axis("days").reset_index()


def verify_history(history, t, patients):
    """Check positional identifiers with independent archival keys and measurements."""
    source = history / "outputs"
    files = {
        "clinical": source / "node00/clinical_harmonised.tsv",
        "factor_scores": source / "node03/mofa_Z_union.tsv",
        "orientation": source / "node03/factor_orientation.tsv",
        "purity": source / "node02/purity_estimates.tsv",
        "subtype": source / "node02/tumour_scores.tsv",
    }
    source_clinical = read(files["clinical"], dtype={"tss": str})
    h = by_patient(source_clinical[source_clinical.eligible.eq(True)], "participant",
                   patients, "archive clinical")
    for col in ["age", "stage", "sex", "pack_years", "has_methy", "tss", "os_valid", "in_intersect"]:
        same(h[col], t[col], col)
    subtype = by_patient(read(files["subtype"]), "participant", patients, "archive subtype")
    same(subtype.subtype, t.subtype, "subtype")
    pur = by_patient(read(files["purity"]), "participant", patients, "archive purity")
    same(pur.ESTIMATE, t.ESTIMATE, "purity")
    factors = read(files["factor_scores"], index_col=0)
    orient = read(files["orientation"], index_col="factor")
    require(factors.index.is_unique and set(factors.index) == set(patients), "Factor keys differ")
    require(orient.index.is_unique and set(orient.index) == set(FACTORS)
            and orient.sign.isin([1, -1]).all(), "Factor orientation differs")
    oriented = factors.loc[patients, FACTORS].mul(orient.sign)
    np.testing.assert_allclose(t[FACTORS], oriented[FACTORS], rtol=1e-13, atol=1e-13,
                               err_msg="Oriented scores do not agree by patient")
    return files


def assemble(args):
    """Assemble records in cohort order and validate all cross-source identifiers."""
    inputs = {
        "verification": args.verification / "tcga.tsv",
        "cv_reference": args.verification / "mprs_cv_folds.tsv",
        "mapping": args.patients, "labels": args.labels, "cdr": args.cdr,
    }
    patients = pd.Index(read(args.patients).patient)
    require(patients.is_monotonic_increasing and patients.is_unique and len(patients) == 494
            and patients.str.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}").all(),
            "Expected 494 sorted unique TCGA participant barcodes")
    t = read(inputs["verification"], dtype={"tss": str})
    require(np.array_equal(t.row, np.arange(1, len(patients) + 1)), "Unexpected verification row order")
    t.index = patients
    require(t.tss.eq(patients.str[5:7]).all(), "Barcode site conflicts with clinical record")
    history = args.history or args.patients.parent.parent / "msc_thesis_a2ca82ca"
    inputs.update(verify_history(history, t, patients))

    raw = pd.read_excel(args.cdr, sheet_name="TCGA-CDR")
    cdr = by_patient(raw[raw.type.eq("LUSC")], "bcr_patient_barcode", patients,
                     "TCGA-CDR LUSC", allow_extra=True)
    require(cdr.Redaction.isna().all(), "Redacted CDR case in cohort")
    raw_stage = cdr.ajcc_pathologic_tumor_stage.replace("[Discrepancy]", np.nan)
    stage = raw_stage.str.extract(r"^Stage (IV|III|II|I)[AB]?$", expand=False)
    require(stage.notna().equals(raw_stage.notna()), "Unrecognised CDR stage")
    same(stage, t.stage, "CDR stage")
    same(cdr.gender.str.title(), t.sex, "CDR sex")
    same(number(cdr.age_at_initial_pathologic_diagnosis), t.age, "CDR age")
    require(t.sex.isin(["Male", "Female"]).all(), "Missing or unexpected sex")
    require(t.subtype.isin(["classical", "primitive", "basal", "secretory"]).all(),
            "Unrecognised expression subtype")
    require(np.isfinite(t[FACTORS]).all().all() and t.ESTIMATE.between(0, 1).all(),
            "Missing factor or invalid estimated purity")
    require(t.pack_years.dropna().ge(0).all(), "Negative pack-years")
    e = endpoints(cdr)
    # Legacy OS status is checked only where a time is available. PFI
    # eligibility is defined from CDR alone and never inherits an OS filter.
    same(t.os_valid, valid(e, "OS"), "OS-valid membership")
    same(t.loc[t.os_valid, "os_event"], e.loc[t.os_valid, "OS"], "OS events")
    keys = ["age", "sex", "stage", "pack_years", "ESTIMATE", "subtype", "has_methy",
            "os_months", *FACTORS, "GCLC", "GCLM", "TXNRD1"]
    d = t[keys].join(e, validate="one_to_one")
    lab = by_patient(read(args.labels), "patient", patients, "DNA labels")
    d["dna"] = number(lab.nrf2_altered)
    require(d.dna.dropna().isin([0, 1]).all() and lab.profiled.equals(d.dna.notna()),
            "Inconsistent DNA ascertainment")
    require(lab.three_view.dtype == bool, "Expected Boolean three-view indicator")
    d["three_view"] = lab.three_view.astype(int)
    same(t.in_intersect, lab.three_view & valid(e, "OS"), "Three-view OS population")
    d["year_dx"] = number(cdr.initial_pathologic_dx_year)
    if args.clinical:
        inputs["clinical_matrix"] = args.clinical
        c = read(args.clinical, usecols=["sampleID", "tissue_prospective_collection_indicator",
                                        "year_of_initial_pathologic_diagnosis"])
        c = c[c.sampleID.str.endswith("-01")].copy()
        c["patient"] = c.sampleID.str[:12]
        c = by_patient(c, "patient", patients, "Benchmark primary clinical data", allow_extra=True)
        same(d.year_dx, number(c.year_of_initial_pathologic_diagnosis), "Diagnosis year")
        prospective = c.tissue_prospective_collection_indicator
        require(prospective.dropna().isin(["NO", "YES"]).all(), "Unexpected collection indicator")
        d["prospective"] = prospective.map({"NO": 0, "YES": 1})
    if args.targets:
        inputs["target_score"] = args.targets
        score = read(args.targets, index_col=0)
        require(score.index.is_unique and set(score.index) == set(d.dna.dropna().index),
                "Target scores and DNA population differ")
        score = score.reindex(patients)
        same(d.dna, score.nrf2, "Target-score labels")
        same(t.subtype[lab.profiled], score.subtype.str.lower()[lab.profiled], "Target-score subtype")
        d["target"] = number(score.score)
        require(d.target.notna().equals(lab.profiled), "Missing target score")
    return d, inputs


def validate_outputs(d, dest):
    """Check all step estimates independently of R, including exact tied days."""
    summary = read(dest / "endpoint_summary.tsv").set_index("endpoint")
    curve = read(dest / "km_curve.tsv")
    for ep in ENDPOINTS:
        v = d.loc[valid(d, ep)]
        row = summary.loc[ep]
        require(row.n == len(v) and row.events == v[ep].sum(), f"{ep} summary differs")
        day = v.groupby(ep + "_days")[ep].agg(["size", "sum"])
        risk = len(v) - day["size"].cumsum().shift(1, fill_value=0)
        survival = (1 - day["sum"] / risk).cumprod()
        km = curve[(curve.endpoint == ep) & (curve.group == "all") & (curve.days > 0)]
        np.testing.assert_array_equal(km.days, day.index)
        np.testing.assert_array_equal(km.at_risk, risk)
        np.testing.assert_allclose(km.survival, survival, rtol=0, atol=1e-12)
        np.testing.assert_allclose(row.surv_5y, survival.asof(5 * 365.25), rtol=0, atol=1e-12)
        # Reverse Kaplan–Meier estimates potential follow-up from the same
        # patients, exchanging events and censors at each observed day.
        rev = (1 - (day["size"] - day["sum"]) / risk).cumprod()
        below = rev[rev <= .5]
        if len(below) and abs(below.iloc[0] - .5) > 1e-8:
            np.testing.assert_allclose(row.reverse_km_months, below.index[0] / DAYS_MONTH, atol=1e-9)
    aj = read(dest / "aj_curve.tsv")
    expected = aj_check(d).set_index("days")
    np.testing.assert_array_equal(aj.loc[aj.days > 0, "days"], expected.index)
    np.testing.assert_allclose(aj.loc[aj.days > 0, expected.columns], expected, rtol=0, atol=1e-12)
    np.testing.assert_allclose(aj[["survival", *CAUSES]].sum(axis=1), 1, atol=1e-12)
    models = read(dest / "survival_by_endpoint.tsv")
    for ep in ("OS", "DSS", "PFI"):
        f = models[(models.endpoint == ep) & models.predictor.str.fullmatch(r"F\d+")]
        use = valid(d, ep) & d[["age", "stage", "sex", "ESTIMATE", *FACTORS]].notna().all(axis=1)
        require(len(f) == len(FACTORS) and f.n.eq(use.sum()).all()
                and f.events.eq(d.loc[use, ep].sum()).all(), f"Unexpected {ep} factor population")
        require(f.fdr_factors.between(0, 1).all(), f"Invalid {ep} BH values")
    for file in dest.glob("*.tsv"):
        require(b"TCGA-" not in file.read_bytes(), "Unexpected participant identifier in output")


def arguments(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--verification", type=Path, required=True, help="Preprocessed verification directory")
    parser.add_argument("--patients", type=Path, required=True, help="Archived participant order file")
    parser.add_argument("--labels", type=Path, required=True, help="Stage s23 DNA labels")
    parser.add_argument("--cdr", type=Path, required=True, help="TCGA-CDR supplemental Table S1 workbook")
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--rscript", default="Rscript")
    parser.add_argument("--history", type=Path,
                        help="Upstream archive, default msc_thesis_a2ca82ca next to project/")
    parser.add_argument("--clinical", type=Path,
                        help="Optional benchmark clinical matrix including prospective collection")
    parser.add_argument("--targets", type=Path,
                        help="Optional 19-gene target score table for the DNA-profiled cohort")
    return parser.parse_args(argv)


def main(argv=None):
    args = arguments(argv)
    d, inputs = assemble(args)
    rfile = Path(__file__).with_suffix(".R")
    args.out.parent.mkdir(parents=True, exist_ok=True)
    with TemporaryDirectory(prefix=".endpoints-", dir=args.out.parent) as tmp:
        tmp = Path(tmp)
        stage = tmp / "results"
        stage.mkdir()
        aligned = tmp / "records.tsv"
        d.to_csv(aligned, sep="\t", index=False, na_rep="NA")
        endpoint_flow(d).to_csv(stage / "endpoint_flow.tsv", sep="\t", index=False)
        death_counts(d).to_csv(stage / "death_proxy_counts.tsv", sep="\t", index=False)
        subprocess.run([args.rscript, "--vanilla", str(rfile), str(aligned),
                        str(inputs["cv_reference"]), str(stage)], check=True)
        validate_outputs(d, stage)
        inputs.update({"analysis_python": Path(__file__), "analysis_R": rfile})
        audit = dict(
            python=platform.python_version(), numpy=np.__version__, pandas=pd.__version__,
            n=len(d), days_per_month=DAYS_MONTH, label_profiled=int(d.dna.notna().sum()),
            three_view=int(d.three_view.sum()), recorded_direct_causes=0,
            has_prospective_collection=args.clinical is not None, has_target_score=args.targets is not None,
            sha256={k: sha256(v.read_bytes()).hexdigest() for k, v in inputs.items()},
            checks=["participant alignment", "archived oriented factors", "CDR clinical fields",
                    "positive-time event cohorts", "tied-day KM and AJ from independent recursion",
                    "reverse KM medians", "clinical CV replay"],
        )
        (stage / "audit.json").write_text(json.dumps(audit, indent=2, sort_keys=True) + "\n")
        args.out.mkdir(exist_ok=True)
        for out in sorted(stage.iterdir()):
            out.replace(args.out / out.name)
    print("Validated harmonised TCGA-CDR tables on", len(d), "eligible patients.")


if __name__ == "__main__":
    main()
