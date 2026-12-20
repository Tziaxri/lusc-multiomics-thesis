"""Independent, local audit of TCGA-LUSC samples, eligibility and subtype assignment.

Provide a private output directory. With the optional primary subtype materials,
centroids.tsv contains participant identifiers and must stay in the local build.
The command neither downloads data nor changes the inputs.
"""
from __future__ import annotations

import argparse
import hashlib
from itertools import product
import json
import os
from pathlib import Path
import sqlite3
import subprocess

import numpy as np
import pandas as pd
from scipy import stats

ROOT = Path(__file__).resolve().parents[2]
SOURCES = {"rna": "exp", "methylation": "methy", "mirna": "mirna"}
PATIENT = r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}"
CLASSES = ("basal", "classical", "primitive", "secretory")
GENES = {"NFE2L2": 4780, "KEAP1": 9817, "CUL3": 8452}
TARGETS = ("GCLC", "GCLM", "SLC7A11", "TXN", "TXNRD1", "SRXN1", "G6PD", "PGD",
           "TKT", "TALDO1", "ME1", "NQO1", "AKR1C1", "AKR1C2", "AKR1C3",
           "AKR1B10", "ABCC1", "ABCC2", "ABCC3")
OMIT = frozenset(GENES) | frozenset(TARGETS)
MARKERS = ("SFTPC", "AGER", "CLDN18", "SFTPA1", "SFTPA2", "KRT5", "KRT6A", "TP63",
           "SOX2", "KIF23", "PLK1", "ESAM", "HMOX1", "ZEB1", "ZEB2", "PRC1", "S1PR1",
           "ACVRL1", "TEK", "EMCN", "CA4", "NAPSA", "SFTPD", "SFTPB", "NKX2-1", "SCGB1A1") + TARGETS
STUDY = "lusc_tcga_pan_can_atlas_2018"


def require(condition, message):
    if not condition:
        raise ValueError(message)


def table(path, **kwargs):
    return pd.read_csv(path, sep="\t", **kwargs)


def save(frame, out, stem, *, private=False):
    """Emit complete tables, with a restrictive mode before writing keyed output."""
    path = out / f"{stem}.tsv"
    if private:
        fd = os.open(path, os.O_CREAT | os.O_WRONLY | os.O_TRUNC | os.O_NOFOLLOW, 0o600)
        with os.fdopen(fd, "w", encoding="utf-8") as handle:
            os.fchmod(handle.fileno(), 0o600)
            frame.to_csv(handle, sep="\t", index=False, na_rep="NA")
    else:
        frame.to_csv(path, sep="\t", index=False, na_rep="NA")


def normalise(ids):
    return pd.Index(ids, dtype="string").str.strip().str.strip('"').str.upper().str.replace(".", "-", regex=False)


def sample_ids(ids):
    names = normalise(ids)
    require(names.notna().all() and names.str.fullmatch(PATIENT + r"-(01|11)").all(),
            "expected one primary tumour or solid normal sample code per benchmark column")
    require(names.is_unique, "duplicate patient and tissue code in one molecular view")
    return names


def check_keys(index, label, expected=None):
    idx = pd.Index(index)
    require(idx.is_unique and idx.notna().all() and idx.str.fullmatch(PATIENT).all(),
            f"invalid or duplicated patient keys in {label}")
    if expected is not None:
        require(set(idx) == set(expected), f"patient set differs in {label}")


def aligned(path, key, expected=None):
    frame = table(path, index_col=key, low_memory=False)
    frame.index = normalise(frame.index)
    check_keys(frame.index, path.name, expected)
    return frame if expected is None else frame.reindex(expected)


def same(left, right, label, atol=1e-8):
    """Compare keyed quantities including their missingness, without logging IDs."""
    require(left.index.equals(right.index), f"key order mismatch for {label}")
    if pd.api.types.is_numeric_dtype(left) and pd.api.types.is_numeric_dtype(right):
        matched = np.isclose(left.to_numpy(dtype=float), right.to_numpy(dtype=float),
                             rtol=0, atol=atol, equal_nan=True)
    else:
        equal = left.astype("string").eq(right.astype("string")).fillna(False)
        matched = (equal | (left.isna() & right.isna())).to_numpy(dtype=bool)
    require(bool(np.all(matched)), f"{label} mismatch in {np.sum(~matched)} rows")


def view_headers(lung):
    result = {}
    for view, fname in SOURCES.items():
        with (lung / fname).open() as fp:
            result[view] = sample_ids(next(fp).split())
    return result


def view_values(path, names):
    frame = pd.read_csv(path, sep=r"\s+", index_col=0)
    require(sample_ids(frame.columns).equals(names), "molecular column order differs from raw header")
    frame.columns = names
    require(frame.index.is_unique and frame.index.notna().all(), "duplicate or missing molecular feature IDs")
    values = frame.to_numpy()
    require(np.isfinite(values).all() and values.min() >= 0, "unexpected missing or negative measurements")
    return frame


def unique_survival(raw):
    s = raw[["Survival", "Death"]].copy()
    s.index = normalise(raw.PatientID)
    conflicts = s.groupby(level=0).nunique(dropna=False).gt(1)
    require(not conflicts.any().any(), "conflicting duplicate survival records")
    s = s[~s.index.duplicated()].copy()
    check_keys(s.index, "benchmark survival")
    require(s.Death.dropna().isin([0, 1]).all(), "non-binary survival event")
    return s


def unit_rows(matrix):
    centred = matrix - matrix.mean(axis=1, keepdims=True)
    norm = np.linalg.norm(centred, axis=1, keepdims=True)
    require(np.all(norm > 0) and np.isfinite(norm).all(), "undefined Pearson correlation")
    return centred / norm


def current_symbols(raw_ids, orgdb):
    """Read the Entrez-to-symbol map from the local org.Hs.eg.db SQLite database."""
    with sqlite3.connect(orgdb.resolve().as_uri() + "?mode=ro", uri=True) as db:
        lookup = dict(db.execute("SELECT gene_id, symbol FROM genes JOIN gene_info USING(_id)"))
        metadata = dict(db.execute("SELECT name, value FROM metadata"))
    require(metadata.get("ORGANISM") == "Homo sapiens", "expected a human annotation database")
    return raw_ids.str.split("|", regex=False).str[-1].map(lookup), metadata.get("EGSOURCEDATE")


def fit_subtypes(rna, reference, training, symbols, excluded=(), top=200):
    """Refit the four-class Pearson rule. All adaptive filters use 'training' only.

    The historical median reference uses the whole eligible cohort. The disjoint
    variant restricts every fit step to labelled patients outside the benchmark.
    The reference Series supplies the labels for ANOVA and class means.
    """
    require(reference.index.is_unique and pd.Index(training).is_unique, "non-unique reference")
    require(set(reference.index) <= set(training) <= set(rna.columns), "invalid reference membership")
    require(set(reference) == set(CLASSES), "all four reference subtypes are required")
    train = rna[training]
    symbols = pd.Index(symbols)
    keep = (symbols.notna() & ~symbols.isin(excluded) &
            train.ge(1).mean(axis=1).ge(0.20).to_numpy() & train.std(axis=1).gt(0).to_numpy())
    expr = np.log2(rna.loc[keep] + 1.0)
    expr.index = symbols[keep]
    means = expr[training].mean(axis=1)
    expr = expr[means.eq(means.groupby(level=0).transform("max"))]
    require(expr.index.is_unique, "tied expression for repeated reference gene")
    centred = expr.sub(expr[training].median(axis=1), axis=0)
    x = centred[reference.index].to_numpy()
    y = reference.to_numpy()
    global_mean = x.mean(axis=1)
    class_means, between, within = [], np.zeros(len(x)), np.zeros(len(x))
    for label in CLASSES:
        group = x[:, y == label]
        mean = group.mean(axis=1)
        class_means.append(mean)
        between += group.shape[1] * (mean - global_mean) ** 2
        within += np.square(group - mean[:, None]).sum(axis=1)
    # A gene constant in the labelled subset cannot support this ANOVA.
    f = np.divide(between * (len(y) - len(CLASSES)), within * (len(CLASSES) - 1),
                  out=np.full(len(x), -np.inf), where=within > 0)
    require(np.isfinite(f).sum() >= top, "insufficient variable genes in reference")
    rank = np.argsort(-f, kind="stable")[:top]
    centroids = np.asarray(class_means)[:, rank]
    corr = unit_rows(centred.iloc[rank].to_numpy().T) @ unit_rows(centroids).T
    calls = pd.Series(np.asarray(CLASSES)[corr.argmax(axis=1)], index=rna.columns)
    gap = np.diff(np.sort(corr, axis=1)[:, -2:], axis=1)
    weights = pd.DataFrame(centroids.T, columns=CLASSES, index=expr.index[rank])
    weights.insert(0, "F", f[rank])
    info = dict(training_n=len(training), reference_n=len(reference), candidates=len(expr),
                top_n=len(rank), min_margin=float(gap.min()), ties=int(np.sum(gap == 0)))
    return calls, weights, info


def subtype_sensitivity(rna, frozen, benchmark, published_path, orgdb, out):
    ref = aligned(published_path, "patient")["Expression.Subtype"]
    require(ref.isin(CLASSES).all(), "unexpected published subtype name")
    published = ref.loc[ref.index.isin(rna.columns)]
    disjoint = published.loc[~published.index.isin(benchmark)]
    symbols, date = current_symbols(rna.index, orgdb)
    calls = pd.DataFrame(index=rna.columns)
    summary, panels, training_rows = [], [], []
    for model in ("original", "minus_genes", "disjoint", "disjoint_minus_genes"):
        strict = model.startswith("disjoint")
        labels = disjoint if strict else published
        training = labels.index if strict else rna.columns
        remove = OMIT if model.endswith("minus_genes") else ()
        call, panel, info = fit_subtypes(rna, labels, training, symbols, excluded=remove)
        if model == "original":
            same(call, frozen.reindex(call.index), "reconstructed historical subtypes")
        if strict:
            require(set(training).isdisjoint(benchmark), "benchmark member entered disjoint fit")
        if remove:
            require(set(panel.index).isdisjoint(OMIT), "withheld gene in sensitivity centroid")
        calls[model] = call
        info.update(model=model, annotation_date=date, published_n=len(ref),
                    reference_in_benchmark=int(labels.index.isin(benchmark).sum()),
                    agreement_with_reference=int(call[labels.index].eq(labels).sum()),
                    changed_all=int(call.ne(calls.original).sum()),
                    changed_benchmark=int(call[benchmark].ne(calls.original[benchmark]).sum()),
                    label_genes=int(panel.index.isin(GENES).sum()),
                    target_genes=int(panel.index.isin(TARGETS).sum()))
        summary.append(info)
        panel = panel.rename_axis("gene").reset_index()
        panel.insert(0, "model", model)
        panel.insert(1, "rank", range(1, len(panel) + 1))
        panel["target_gene"] = panel.gene.isin(TARGETS)
        panel["label_gene"] = panel.gene.isin(GENES)
        panels.append(panel)
        for label in CLASSES:
            training_rows.append(dict(model=model, subtype=label, reference_n=int(labels.eq(label).sum()),
                                      eligible=int(call.eq(label).sum()), prediction=int(call[benchmark].eq(label).sum())))
    save(calls.rename_axis("patient").reset_index(), out, "centroids", private=True)
    save(pd.DataFrame(summary), out, "centroid_summary")
    save(pd.DataFrame(training_rows), out, "centroid_counts")
    save(pd.concat(panels, ignore_index=True), out, "centroid_genes")


def inventory(headers):
    """Match only after preserving the separate primary and solid-tissue-normal sets."""
    primary, normal = {}, {}
    for view, barcodes in headers.items():
        primary[view] = set(barcodes[barcodes.str.endswith("-01")].str[:12])
        normal[view] = set(barcodes[barcodes.str.endswith("-11")].str[:12])
    union = pd.Index(sorted(set.union(*primary.values())), name="patient", dtype="string")
    check_keys(union, "primary union")
    frame = pd.DataFrame(index=union)
    for view in headers:
        frame[view] = union.isin(primary[view])
        frame["paired_" + view] = union.isin(primary[view] & normal[view])
    frame["three_view"] = frame[list(headers)].all(axis=1)
    return frame


def audit_tissues(headers, raw, eligible, out):
    counts = []
    for view, barcodes in headers.items():
        normal = barcodes[barcodes.str.endswith("-11")].str[:12]
        matched = "paired_" + view
        counts.append(dict(view=view, columns=len(barcodes), tumour=int(raw[view].sum()),
                           normal=len(normal), duplicate_per_tissue=int(barcodes.duplicated().sum()),
                           different_tissue_same_person=int(raw[matched].sum()),
                           unmatched_normal=int(len(normal) - raw[matched].sum()),
                           eligible_tumour=int(eligible[view].sum()),
                           eligible_pairs=int(eligible[matched].sum()),
                           excluded_tumour=int(raw[view].sum() - eligible[view].sum()),
                           missing_in_eligible=int((~eligible[view]).sum())))
    save(pd.DataFrame(counts), out, "tissues")


def treatment_exclusions(xena, portal):
    return (xena.str.startswith("Yes", na=False) | portal.eq("Yes").fillna(False))


def endpoint_valid(time, event):
    require(event.dropna().isin([0, 1]).all(), "non-binary endpoint")
    return time.gt(0) & event.notna()


def clinical(raw, lung, node, study_data, out):
    x = table(lung / "lung", dtype=str)
    ids = sample_ids(x.sampleID)
    x.index = ids
    tumour = x.loc[ids.str.endswith("-01")].copy()
    tumour.index = tumour.index.str[:12]
    check_keys(tumour.index, "clinical primary tumour")
    require(set(raw.index) <= set(tumour.index), "primary tumour lacks a clinical row")
    b = table(lung / "survival")
    u = unique_survival(b)
    unique_n = len(u)
    repeated_n = normalise(b.PatientID).value_counts().gt(1).sum()
    check_keys(u.index, "benchmark survival", raw.index)
    tx = tumour.history_of_neoadjuvant_treatment.reindex(raw.index)
    portal_tx = pd.Series(index=raw.index, dtype="object")
    if study_data:
        portal = pd.DataFrame(json.loads((study_data / "cbioportal/clinical_patient.json").read_bytes()))
        portal = portal.pivot(index="patientId", columns="clinicalAttributeId", values="value")
        check_keys(portal.index, "portal clinical")
        portal_tx = portal.HISTORY_NEOADJUVANT_TRTYN.reindex(raw.index)
    drop = treatment_exclusions(tx, portal_tx)
    e = raw[~drop].copy()
    h = aligned(node / "node00/clinical_harmonised.tsv", "participant", e.index)
    x = tumour.reindex(e.index)
    for view, column in SOURCES.items():
        same(e[view], h["has_" + column], column + " membership")
    same(e[list(SOURCES)].sum(axis=1), h.n_views, "number of assays")
    same(x.history_of_neoadjuvant_treatment, h.neoadjuvant, "treatment history")
    u = u.reindex(e.index)
    same(u.Survival, h.shamir_os_days, "survival days")
    same(u.Death, h.shamir_os_event, "survival events")
    for src, dst in (("age_at_initial_pathologic_diagnosis", "age"),
                     ("year_of_initial_pathologic_diagnosis", "year_dx"),
                     ("_OS", "xena_os_days"), ("_OS_IND", "xena_os_event")):
        same(pd.to_numeric(x[src], errors="coerce"), h[dst], dst)
    smoking = pd.to_numeric(x.tobacco_smoking_history, errors="coerce")
    pack = pd.to_numeric(x.number_pack_years_smoked, errors="coerce")
    filled = smoking.eq(1) & pack.isna()
    same(pack.mask(filled, 0), h.pack_years, "pack years")
    same(smoking, h.smoking_code, "smoking code")
    same(x.gender.str.title(), h.sex, "sex")
    same(x.pathologic_stage.str.extract(r"^Stage (IV|III|II|I)[ABC]?$", expand=False),
         h.stage, "stage")
    same(pd.Series(e.index.str[5:7], index=e.index), h.tss, "tissue source site")
    if study_data:
        same(pd.Series(e.index.isin(portal.index), index=e.index), h.in_pancanatlas,
             "clinical portal coverage")
        portal = portal.reindex(e.index)
        same(portal.HISTORY_NEOADJUVANT_TRTYN, h.pca_neoadjuvant, "second treatment source")
        for src, dst in (("OS", "os"), ("DSS", "dss"), ("PFS", "pfi")):
            time = pd.to_numeric(portal[src + "_MONTHS"], errors="coerce")
            event = pd.to_numeric(portal[src + "_STATUS"].str.split(":").str[0], errors="coerce")
            same(time, h["pca_" + dst + "_months"], "portal " + dst + " time")
            same(event, h["pca_" + dst + "_event"], "portal " + dst + " event")
            if src != "OS":
                same(time, h[dst + "_months"], dst + " months")
                same(event, h[dst + "_event"], dst + " event")
    use_portal = h.pca_os_months.notna()
    months = h.pca_os_months.where(use_portal, u.Survival / (365.25 / 12))
    event = h.pca_os_event.where(use_portal, u.Death).where(months.notna())
    source = pd.Series(np.select([use_portal, months.notna()], ["PanCanAtlas", "Shamir"], "none"),
                       index=e.index)
    same(months, h.os_months, "hybrid OS months")
    same(event, h.os_event, "hybrid OS events")
    same(source, h.os_source, "hybrid OS sources")
    valid = endpoint_valid(months, event)
    same(valid, h.os_valid, "valid OS")
    same(valid & e.three_view, h.in_intersect, "historical survival intersection")
    delta = (months * (365.25 / 12) - u.Survival).abs()
    x_delta = (h.xena_os_days - u.Survival).abs()
    qc = dict(clinical_rows=len(ids), primary_clinical=len(tumour),
              normal_clinical=len(ids) - len(tumour), clinical_extras=len(tumour) - len(raw),
              exclusion_xena=int(tx.str.startswith("Yes", na=False).sum()),
              exclusion_portal=int(portal_tx.eq("Yes").sum()) if study_data else None,
              exclusion_either=int(drop.sum()), excluded_with_three_views=int(raw.three_view[drop].sum()),
              missing_neoadjuvant_xena=int(tx.isna().sum()), portal_eligible=int(h.in_pancanatlas.sum()),
              pack_years_filled=int(filled.sum()), survival_rows=len(b), survival_unique=unique_n,
              repeated_survival_rows=len(b) - unique_n, patients_repeated=repeated_n,
              conflicting_survival_records=0, continuous_os_time_max_delta_days=float(delta.max()),
              xena_shared_time=int(x_delta.notna().sum()), different_xena_time=int(x_delta.gt(0).sum()),
              xena_time_max_delta_days=float(x_delta.max()), tissue_source_sites=h.tss.nunique())
    save(pd.DataFrame([qc]), out, "clinical_qc")
    os_rows = []
    for name in ("PanCanAtlas", "Shamir", "none"):
        subset = source.eq(name)
        os_rows.append(dict(source=name, n=int(subset.sum()), valid=int((valid & subset).sum()),
                            events=int(event[valid & subset].sum()), nonpositive=int((months.le(0) & subset).sum()),
                            missing_time=int((months.isna() & subset).sum())))
    save(pd.DataFrame(os_rows), out, "os_sources")
    return e, h, x


def endpoints(h, purity, cdr, out):
    variables = ["age", "sex", "stage", "year_dx", "smoking_code", "pack_years", "pca_os_months",
                 "os_months", "os_event", "dss_months", "dss_event", "pfi_months", "pfi_event"]
    data = h[variables].join(purity[["ESTIMATE", "ABSOLUTE", "ESTIMATE_Aran", "CPE", "IHC", "LUMP"]])
    require(data.ESTIMATE.notna().all(), "incomplete ESTIMATE for the factor analysis")
    covariates = data[["age", "sex", "stage"]].notna().all(axis=1)
    rows = []
    def add(source, endpoint, time, status):
        valid = endpoint_valid(time, status)
        rows.append(dict(source=source, endpoint=endpoint, n=int(valid.sum()),
                         events=int(status[valid].sum()), clinical_n=int((valid & covariates).sum()),
                         clinical_events=int(status[valid & covariates].sum()),
                         missing_time=int(time.isna().sum()), missing_status=int(status.isna().sum()),
                         nonpositive_time=int(time.le(0).sum()),
                         outside_valid_os=int((valid & ~h.os_valid).sum())))
    for endpoint in ("os", "dss", "pfi"):
        add("historical", endpoint.upper(), h[endpoint + "_months"], h[endpoint + "_event"])
    if cdr:
        sheet = pd.read_excel(cdr)
        events = sheet[sheet.type.eq("LUSC")].set_index("bcr_patient_barcode")
        check_keys(events.index, "TCGA-CDR")
        require(set(h.index) <= set(events.index), "incomplete CDR membership")
        for endpoint in ("OS", "DSS", "PFI", "DFI"):
            time = pd.to_numeric(events[endpoint + ".time"].reindex(h.index), errors="coerce")
            status = pd.to_numeric(events[endpoint].reindex(h.index), errors="coerce")
            if endpoint == "OS":
                same(time, h.shamir_os_days, "CDR vs benchmark days")
                same(status[h.os_valid], h.os_event[h.os_valid], "CDR vs historical events")
            add("TCGA-CDR", endpoint, time, status)
    save(pd.DataFrame(rows), out, "endpoints")
    missing = pd.DataFrame(dict(known=data.notna().sum(), missing=data.isna().sum(),
                                missing_given_os=data[h.os_valid].isna().sum()))
    save(missing.rename_axis("field").reset_index(), out, "missingness")
    return covariates


def aliquots(path, headers, e, x, out):
    g = table(path, dtype=str)
    barcode = PATIENT + r"-(01|11)[A-Z]-[0-9]{2}[A-Z]-[0-9A-Z]{4}-[0-9A-Z]{2}"
    require(g.aliquot.notna().all() and g.aliquot.str.fullmatch(barcode).all(), "invalid GDC aliquot")
    require(g.file_id.is_unique and g.file_id.notna().all() and not g.duplicated(["assay", "aliquot"]).any(),
            "duplicated GDC file or within-assay aliquot")
    for field, a, b in (("patient", 0, 12), ("sample_type", 13, 15), ("analyte", 19, 20),
                        ("plate", 21, 25), ("centre", 26, 28)):
        same(g[field], g.aliquot.str[a:b], "GDC " + field)
    require(set(g.assay) == set(headers), "unexpected assay in GDC lookup")
    summary = []
    for (view, tissue), group in g.groupby(["assay", "sample_type"]):
        source = headers[view]
        wanted = set(source[source.str.endswith("-" + tissue)].str[:12])
        candidates = group[group.patient.isin(e.index)]
        selected = candidates[candidates.patient.isin(wanted)]
        require(set(selected.patient) == wanted.intersection(e.index), "missing eligible GDC candidate")
        summary.append(dict(view=view, tissue=tissue, workflow="|".join(sorted(set(group.workflow))),
                            retrieved="|".join(sorted(set(group.retrieved))),
                            files=len(group), unique_aliquots=group.aliquot.nunique(),
                            patients=group.patient.nunique(), raw_matching=len(wanted & set(group.patient)),
                            eligible_candidates=candidates.patient.nunique(),
                            eligible_matching=selected.patient.nunique(),
                            eligible_absent_from_assay=int(candidates.loc[~candidates.patient.isin(wanted),
                                                                          "patient"].nunique()),
                            eligible_multiple=int(selected.groupby("patient").size().gt(1).sum()),
                            eligible_multiple_plates=int(selected.groupby("patient").plate.nunique().gt(1).sum()),
                            candidate_plates=selected.plate.nunique(),
                            candidate_centres=selected.centre.nunique()))
    save(pd.DataFrame(summary), out, "gdc_coverage")
    hm = x["_GENOMIC_ID_TCGA_LUSC_hMethyl450"]
    hiseq = x["_GENOMIC_ID_TCGA_LUSC_miRNA_HiSeq"]
    ga = x["_GENOMIC_ID_TCGA_LUSC_miRNA_GA"]
    same(hm.notna(), e.methylation, "Xena HM450 sample membership")
    recorded = g.loc[g.assay.eq("methylation") & g.sample_type.eq("01")].set_index("patient")
    require(recorded.index.is_unique, "ambiguous HM450 GDC match")
    same(recorded.aliquot.reindex(e.index[hm.notna()]), hm.dropna(), "Xena/GDC HM450 full aliquots")
    for source in (hiseq, ga):
        require((source.dropna() == source.dropna().index + "-01").all(), "Xena miRNA mismatched ID")
    hi = x["_GENOMIC_ID_TCGA_LUSC_exp_HiSeqV2"]
    coverage = dict(files=len(g), distinct_aliquots=g.aliquot.nunique(),
                    across_assay_repeats=len(g) - g.aliquot.nunique(),
                    hm450_full_aliquots_matching=int(hm.notna().sum()),
                    xena_rna_id=int(hi.notna().sum()), xena_rna_multiple=int(hi.str.len().gt(36).sum()),
                    xena_mirna_hiseq=int(hiseq.notna().sum()), xena_mirna_ga=int(ga.notna().sum()),
                    mirna_with_hiseq=int((hiseq.notna() & e.mirna).sum()),
                    mirna_with_ga=int((ga.notna() & e.mirna).sum()),
                    mirna_platform_unknown=int((hiseq.isna() & ga.isna() & e.mirna).sum()))
    save(pd.DataFrame([coverage]), out, "aliquots")


def purity_check(purity, scores, study_data, out):
    total = scores.ESTIMATE_ImmuneScore + scores.ESTIMATE_StromalScore
    same(total, scores.ESTIMATE_ESTIMATEScore, "ESTIMATE total")
    estimate = np.cos(0.6049872018 + 0.0001467884 * total)
    estimate = estimate.where(estimate.ge(0))
    same(estimate, scores.ESTIMATE_TumorPurity, "ESTIMATE transform")
    same(estimate, purity.ESTIMATE, "ESTIMATE purity")
    if study_data:
        aran = table(study_data / "resources/aran2015_purity_lusc.tsv")
        aran = aran[aran["Sample.ID"].str[13:16].eq("01A")].copy()
        aran.index = aran["Sample.ID"].str[:12]
        check_keys(aran.index, "published 01A purities")
        for col in ("ABSOLUTE", "LUMP", "CPE", "IHC", "ESTIMATE"):
            dst = "ESTIMATE_Aran" if col == "ESTIMATE" else col
            same(aran[col].reindex(purity.index), purity[dst], dst)
    records = []
    for col in ("ESTIMATE", "ABSOLUTE", "ESTIMATE_Aran", "CPE", "IHC", "LUMP"):
        y = purity[col].dropna()
        present = estimate[y.index]
        records.append(dict(measure=col, n=len(y), missing=purity[col].isna().sum(), minimum=y.min(),
                            median=y.median(), maximum=y.max(), n_paired=present.notna().sum(),
                            spearman_with_estimate=present.corr(y, method="spearman"),
                            pearson_with_estimate=present.corr(y)))
    save(pd.DataFrame(records), out, "purity")


def verification_join(path, node, h, scores, purity, patients):
    """The exported table uses ordinals. Check order against every frozen factor and clinical row."""
    v = table(path / "tcga.tsv")
    require(v.row.tolist() == list(range(1, len(h) + 1)), "unexpected verification row numbers")
    v.index = h.index
    for frame, fields in (
        (h, ("age", "sex", "stage", "pack_years", "has_methy", "in_intersect", "os_valid",
             "os_months", "os_event", "pfi_months", "pfi_event", "tss")),
        (scores, ("subtype", "TF_NFE2L2", "EPIC_CAFs", "EPIC_Macrophages")),
        (purity, ("ESTIMATE", "ABSOLUTE")),
        (patients, ("mutation",)),
    ):
        for col in fields:
            same(frame[col], v[col], col + " in verification rows")
    z = aligned(node / "node03/mofa_Z_union.tsv", 0, h.index)
    orientation = table(node / "node03/factor_orientation.tsv", index_col="factor").sign
    require(orientation.index.is_unique and set(orientation.index) == set(z) and
            orientation.isin([-1, 1]).all(), "missing or invalid factor orientation")
    for col in z:
        same(orientation.loc[col] * z[col], v[col], col + " in verification rows")
    return v


def qualifies(gene, variant):
    coding = {"Missense_Mutation", "In_Frame_Del", "In_Frame_Ins"}
    loss = {"Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "Splice_Site",
            "Translation_Start_Site", "Nonstop_Mutation"}
    require(gene in GENES, "unexpected gene for direction-aware composite")
    return variant in coding or (gene != "NFE2L2" and variant in loss)


def composite(mutated, copy_changed, profiled):
    """Missing either assay makes the entire outcome unobserved, even with one hit."""
    require(mutated.index.equals(copy_changed.index) and mutated.index.equals(profiled.index) and
            mutated.columns.equals(copy_changed.columns), "unmatched event indicators")
    require(not (mutated.isna() | copy_changed.isna()).any().any() and not profiled.isna().any(),
            "event and coverage indicators must be explicit")
    calls = (mutated | copy_changed).astype(float).where(profiled, axis=0)
    return calls, calls.max(axis=1).where(profiled)


def molecular_coverage(data, e, patients, labels, out):
    catalog = json.loads((data / "genes_and_lists.json").read_bytes())
    require(all(catalog["g2e"][gene] == eid for gene, eid in GENES.items()), "gene identifier mismatch")
    eligible = e.index
    samples = {}
    for kind, suffix in (("mc3", "sequenced"), ("cna", "cna")):
        ids = sample_ids(catalog["lists"][STUDY + "_" + suffix])
        require(ids.str.endswith("-01").all(), "DNA list contains non-primary sample")
        samples[kind] = ids
        e[kind] = eligible.isin(ids.str[:12])
    e["dna"] = e.mc3 & e.cna
    same(e.dna, labels.profiled, "DNA profiling")
    same(e.mc3, patients.mutation.notna(), "MC3 membership")
    same(e.cna, patients.cnv_alt.notna(), "GISTIC membership")
    same(e.three_view, labels.three_view, "three-view membership")
    inverse = {v: k for k, v in GENES.items()}

    def records(kind, filename, profile):
        source = pd.DataFrame(json.loads((data / filename).read_bytes()))
        panel = source.loc[source.entrezGeneId.isin(inverse)].copy()
        require(panel.studyId.eq(STUDY).all() and panel.molecularProfileId.eq(STUDY + "_" + profile).all(),
                "unexpected study or molecular profile")
        require(panel.sampleId.isin(samples[kind]).all() and panel.sampleId.str[:12].eq(panel.patientId).all(),
                "unprofiled sample or inconsistent participant key in panel")
        panel["symbol"] = panel.entrezGeneId.map(inverse)
        return panel

    m = records("mc3", "mutations_panel.json", "mutations")
    c = records("cna", "gistic_panel.json", "gistic")
    require(c.alteration.isin(range(-2, 3)).all(), "unexpected GISTIC code")
    calls = c.pivot(index="patientId", columns="symbol", values="alteration")
    check_keys(calls.index, "GISTIC panel", samples["cna"].str[:12])
    require(set(calls) == set(GENES) and not calls.isna().any().any(), "incomplete GISTIC panel")
    calls = calls.reindex(eligible)
    fields = ["sampleId", "entrezGeneId", "chr", "startPosition", "endPosition", "referenceAllele",
              "variantAllele"]
    require(not m.duplicated(fields).any() and m[fields].notna().all().all(), "incomplete or duplicated variant")
    require(m.ncbiBuild.eq("GRCh37").all() and m.startPosition.gt(0).all() and
            m.startPosition.le(m.endPosition).all(), "inconsistent variant coordinates")
    require(m.chr.eq(m.symbol.map({"NFE2L2": "2", "KEAP1": "19", "CUL3": "2"})).all(),
            "inconsistent gene/chromosome assignment")
    require(all(info["hugoGeneSymbol"] == symbol and info["entrezGeneId"] == GENES[symbol]
                for info, symbol in zip(m.gene, m.symbol)), "MC3 gene identity mismatch")
    m = m.loc[m.patientId.isin(eligible)].copy()
    m["qualifies"] = [qualifies(g, t) for g, t in zip(m.symbol, m.mutationType)]
    types = m.groupby(["symbol", "mutationType", "qualifies"]).agg(
        records=("sampleId", "size"), patients=("patientId", "nunique"))
    save(types.reset_index(), out, "mutation_types")
    q = m[m.qualifies]
    mutated, changed = pd.DataFrame(index=eligible), pd.DataFrame(index=eligible)
    for gene in GENES:
        same(calls[gene], patients["cna_" + gene], gene + " GISTIC values")
        by_patient = q[q.symbol.eq(gene)].groupby("patientId")
        variant = by_patient.mutationType.agg(lambda x: ";".join(sorted(set(x)))).reindex(eligible)
        protein = by_patient.proteinChange.agg(lambda x: ";".join(sorted(x))).reindex(eligible)
        same(variant, labels[gene + "_mut"], gene + " variant classes")
        same(protein, labels[gene + "_prot"], gene + " protein changes")
        mutated[gene] = variant.notna()
        code, event = (2, "AMP") if gene == "NFE2L2" else (-2, "DEL")
        changed[gene] = calls[gene].eq(code)
        same(pd.Series(event, index=eligible).where(changed[gene]), labels[gene + "_cna"], gene + " CNA")
    same(mutated.any(axis=1).astype(float).where(e.mc3), patients.mutation, "legacy mutation score")
    same(changed.any(axis=1).astype(float).where(e.cna), patients.cnv_alt, "legacy copy-number score")
    by_gene, altered = composite(mutated, changed, e.dna)
    for gene in GENES:
        same(by_gene[gene], labels[gene + "_alt"], gene + " composite")
    same(altered, labels.nrf2_altered, "NRF2 composite")
    same(altered, labels.old_altered, "previous project composite")
    e["altered"] = altered
    e["prediction"] = e.three_view & e.dna
    rows, combinations, domains = [], [], []
    for cohort in ("dna", "prediction"):
        mask = e[cohort]
        panel = by_gene.loc[mask].astype(int)
        for gene in GENES:
            mut, cna = mutated.loc[mask, gene], changed.loc[mask, gene]
            rows.append(dict(cohort=cohort, n=len(panel), altered=int(altered[mask].sum()), gene=gene,
                             qualifying_mutations=int(mut.sum()), qualifying_cna=int(cna.sum()),
                             both=int((mut & cna).sum()), gene_positive=int(panel[gene].sum())))
        for bits in product([0, 1], repeat=3):
            combinations.append(dict(cohort=cohort, **dict(zip(GENES, bits)), n=int(panel.eq(bits).all(axis=1).sum())))
        nf = q[q.patientId.isin(panel.index) & q.symbol.eq("NFE2L2")]
        pos = pd.to_numeric(nf.proteinPosStart)
        for region, selected in (("all", pos.notna()), ("1-97", pos.between(1, 97)),
                                 ("24-34 or 75-82", pos.between(24, 34) | pos.between(75, 82)),
                                 ("DLG or ETGE", pos.between(29, 31) | pos.between(79, 82))):
            domains.append(dict(cohort=cohort, protein_start=region, records=int(selected.sum()),
                                patients=nf.loc[selected, "patientId"].nunique()))
    save(pd.DataFrame(rows), out, "dna_genes")
    save(pd.DataFrame(combinations), out, "dna_patterns")
    save(pd.DataFrame(domains), out, "nfe2l2_positions")
    save(pd.DataFrame([dict(profile=k, source_n=len(ids), eligible_n=int(e[k].sum()),
                            absent=int((~e[k]).sum())) for k, ids in samples.items()]), out, "dna_sources")


def overlaps(raw, e, h):
    rows = []
    for pattern in product([0, 1], repeat=3):
        original = raw[list(SOURCES)].eq(pattern).all(axis=1)
        keep = original[e.index]
        os_valid = keep & h.os_valid
        rows.append(dict(zip(SOURCES, pattern)) | dict(
            raw=int(original.sum()), eligible=int(keep.sum()), dna=int(e.dna[keep].sum()),
            altered=int(e.altered[keep].sum()), os=int(os_valid.sum()), events=int(h.os_event[os_valid].sum()),
            mc3=int(e.mc3[keep].sum()), cna=int(e.cna[keep].sum()),
            dna_os=int(e.dna[os_valid].sum()), dna_events=int(h.os_event[os_valid & e.dna].sum())))
    counts = pd.DataFrame(rows)
    require(counts.raw.sum() == len(raw) and counts.eligible.sum() == len(e) and
            counts.dna.sum() == e.dna.sum(), "incomplete assay overlap table")
    return counts


def flow(raw, e, h, clinical_mask, out):
    counts = []
    def add(key, description, mask=None, n=None, outcome=False):
        if mask is not None:
            n = int(mask.sum())
        events = int(h.os_event[mask].sum()) if key.startswith("os") else None
        altered = int(e.altered[mask].sum()) if outcome else None
        counts.append(dict(key=key, n=n, events=events, altered=altered, description=description))

    add("union", "At least one primary molecular view", n=len(raw))
    add("neoadjuvant", "Prior therapy flag before resection", n=len(raw) - len(e))
    add("eligible", "Eligible patients", n=len(e))
    for view in SOURCES:
        add(view, "Primary " + view, e[view])
    add("three_view", "Three primary views", e.three_view)
    add("mc3", "Mutation profile", e.mc3)
    add("cna", "Thresholded copy number", e.cna)
    add("dna", "Both DNA assays", e.dna, outcome=True)
    add("dna_missing", "One or both DNA assays absent", ~e.dna)
    add("mc3_only", "Only mutation profile", e.mc3 & ~e.cna)
    add("cna_only", "Only copy-number profile", ~e.mc3 & e.cna)
    add("both_missing", "Neither DNA assay", ~e.mc3 & ~e.cna)
    add("prediction", "Three views and both DNA assays", e.prediction, outcome=True)
    add("three_view_unlabelled", "Three views but incomplete DNA", e.three_view & ~e.dna)
    add("labelled_incomplete", "Both DNA assays but incomplete molecular views", e.dna & ~e.three_view,
        outcome=True)
    add("os", "Positive follow-up and known OS status", h.os_valid)
    add("os_three_view", "Valid OS and three views", h.os_valid & e.three_view)
    add("os_factors", "Valid OS, age, sex, stage and ESTIMATE", h.os_valid & clinical_mask)
    add("os_clinical", "Valid OS, age, sex, stage and pack-years", h.os_valid & clinical_mask & h.pack_years.notna())
    add("os_dna", "Valid OS and both DNA assays", h.os_valid & e.dna, outcome=True)
    add("os_dna_adjusted", "Valid OS, both DNA assays, age, sex and stage", h.os_valid & clinical_mask & e.dna,
        outcome=True)
    for view in SOURCES:
        add("paired_" + view, "Same-patient tumour and solid tissue normal for " + view, e["paired_" + view])
    frame = pd.DataFrame(counts).astype({"events": "Int64", "altered": "Int64"})
    save(frame, out, "flow")
    save(overlaps(raw, e, h), out, "overlap")
    return frame


def clinical_summary(h, e, purity, scores, out):
    rows = []
    groups = {"eligible": e.rna, "three_view": e.three_view, "incomplete": ~e.three_view, "dna": e.dna,
              "prediction": e.prediction, "os": h.os_valid, "os_three_view": h.os_valid & e.three_view,
              "absolute": purity.ABSOLUTE.notna(), "missing_absolute": purity.ABSOLUTE.isna()}
    require(e.rna.all(), "unexpected RNA missingness")
    for group, mask in groups.items():
        z = h[mask]
        row = dict(group=group, n=len(z), valid_os=int(z.os_valid.sum()), deaths=int(z.os_event[z.os_valid].sum()),
                   male=int(z.sex.eq("Male").sum()), stage_missing=int(z.stage.isna().sum()),
                   smoking_missing=int(z.smoking_code.isna().sum()), never=int(z.smoking_code.eq(1).sum()),
                   current=int(z.smoking_code.eq(2).sum()), former=int(z.smoking_code.isin([3, 4, 5]).sum()),
                   dna=int(e.dna[mask].sum()), altered=int(e.altered[mask].sum()),
                   sites=z.tss.nunique(), absolute=purity.ABSOLUTE[mask].notna().sum())
        for stage in ("I", "II", "III", "IV"):
            row["stage_" + stage] = int(z.stage.eq(stage).sum())
        for subtype in CLASSES:
            row[subtype] = int(scores.subtype[mask].eq(subtype).sum())
        for col in ("age", "year_dx", "pack_years"):
            row[col + "_missing"] = int(z[col].isna().sum())
            for q, desc in ((0, "min"), (.25, "q1"), (.5, "median"), (.75, "q3"), (1, "max")):
                row[col + "_" + desc] = z[col].quantile(q)
        rows.append(row)
    save(pd.DataFrame(rows), out, "characteristics")


def package_labels(raw, e, labels, scores, package, out):
    ids = raw.index[raw.three_view]
    old = aligned(package / "labels.tsv", "patient", ids)
    y = old.reindex(e.index)
    same(y.taskB_nrf2.notna(), e.prediction, "historical package label coverage")
    same(y.taskA_subtype.dropna(), scores.subtype[y.taskA_subtype.notna()], "historical package subtypes")
    changed = (y.taskB_nrf2 != e.altered) & e.prediction
    qc = dict(rows=len(old), eligible=int(e.three_view.sum()), available_subtypes=int(y.taskA_subtype.notna().sum()),
              available_dna=int(e.prediction.sum()), legacy_positive=int(y.taskB_nrf2.sum()),
              current_positive=int(e.altered[e.prediction].sum()), changed=int(changed.sum()),
              positive_to_negative=int(y.taskB_nrf2[changed].eq(1).sum()),
              negative_to_positive=int(y.taskB_nrf2[changed].eq(0).sum()))
    save(pd.DataFrame([qc]), out, "package_labels")
    diff = labels[changed].filter(regex=r"_(mut|cna)$").melt().dropna()
    save(diff.value_counts().rename("count").reset_index(), out, "package_label_changes")


PACKAGE_FILES = {"rna": "rna_log2rsem.tsv.gz", "methylation": "methylation_mvalues.tsv.gz",
                 "mirna": "mirna_log2.tsv.gz"}


def logged_pairs(rna, ids):
    """Align columns explicitly. Tumour minus adjacent tissue, in log2(x + 1) units."""
    require(ids.is_unique and len(ids) > 1, "two or more distinct pairs needed")
    tumour = np.log2(rna.loc[:, ids + "-01"] + 1)
    normal = np.log2(rna.loc[:, ids + "-11"] + 1)
    tumour.columns = normal.columns = ids
    return tumour, normal, tumour - normal


def markers(rna, e, purity, out):
    subset = rna.loc[list(MARKERS)]
    ids = e.index[e.paired_rna]
    t, n, d = logged_pairs(subset, ids)
    count = len(ids)
    half = d.std(axis=1) * (stats.t.ppf(.975, count - 1) / np.sqrt(count))
    loo = (d.sum(axis=1).to_numpy()[:, None] - d.to_numpy()) / (count - 1)
    result = pd.DataFrame(dict(n=count, n_positive=d.gt(0).sum(axis=1), n_negative=d.lt(0).sum(axis=1),
                               n_equal=d.eq(0).sum(axis=1), mean_delta=d.mean(axis=1),
                               ci_low=d.mean(axis=1) - half, ci_high=d.mean(axis=1) + half,
                               median_delta=d.median(axis=1), tumour_median=t.median(axis=1),
                               normal_median=n.median(axis=1), min_delta=d.min(axis=1), max_delta=d.max(axis=1),
                               loo_mean_min=loo.min(axis=1), loo_mean_max=loo.max(axis=1)))
    all_t = subset.loc[:, e.index + "-01"].T
    all_t.index = e.index
    for name in ("ESTIMATE", "ABSOLUTE"):
        available = purity[name].dropna()
        result[name + "_n"] = len(available)
        result[name + "_tumour_rho"] = all_t.loc[available.index].apply(
            lambda gene: gene.corr(available, method="spearman"))
    save(result.rename_axis("gene").reset_index(), out, "markers")
    pairs = pd.DataFrame(dict(gene=np.repeat(subset.index, count), pair=np.tile(range(1, count + 1), len(d)),
                              tumour=t.to_numpy().ravel(), normal=n.to_numpy().ravel(), delta=d.to_numpy().ravel()))
    save(pairs, out, "markers_paired", private=True)


def named_rna(raw):
    """The first raw SLC35E2 row happens also to have the larger mean in this release."""
    symbols = raw.index.str.split("|", regex=False).str[0]
    take = (symbols != "?") & ~symbols.duplicated()
    x = raw.loc[take].copy()
    x.index = symbols[take]
    return x


def rna_checks(rna, e, v, purity, options, facts):
    raw_ids = rna.index.str.split("|", regex=False)
    require((raw_ids.str.len() == 2).all(),
            "invalid raw RNA identifier")
    symbols = raw_ids.str[0]
    primary = rna.loc[:, rna.columns.str.endswith("-01")]
    primary.columns = primary.columns.str[:12]
    uq = primary.apply(lambda x: x[x.gt(0)].quantile(0.75))
    facts.update(nonzero_q75_min=uq.min(), nonzero_q75_max=uq.max(),
                 unnamed=int((symbols == "?").sum()), named_unique=symbols[symbols != "?"].nunique(),
                 duplicate_named=int(symbols[symbols != "?"].duplicated().sum()))
    duplicates = symbols.duplicated(keep=False) & (symbols != "?")
    means = primary.loc[duplicates].mean(axis=1)
    duplicate_table = pd.DataFrame(dict(raw_id=means.index, mean_primary_linear=means.to_numpy(),
                                        kept_first=~symbols[duplicates].duplicated()))
    save(duplicate_table, options.out, "duplicate_symbols")
    if options.study_data and options.orgdb:
        subtype_sensitivity(primary[e.index], v.subtype, e.index[e.prediction],
                            options.study_data / "resources/tcga2012_lusc_subtypes.tsv",
                            options.orgdb, options.out)
    named = named_rna(rna)
    markers(named, e, purity, options.out)
    expr = np.log2(named_rna(primary).T + 1)
    expr = expr.loc[:, expr.gt(0).mean().ge(0.5) & expr.std().gt(1e-8)]
    facts["s01_features"] = expr.shape[1]
    if options.rna_parquet:
        prep = pd.read_parquet(options.rna_parquet)
        check_keys(prep.index, "s01", expr.index)
        require(set(expr) == set(prep) and prep.columns.is_unique, "s01 RNA features")
        delta = np.max(np.abs(prep.to_numpy() - expr.loc[prep.index, prep.columns].to_numpy()))
        require(delta < 1e-10, "s01 RNA transformation")
        facts["s01_max_abs_error"] = delta
        del prep
    expr.index = normalise(expr.index)
    z = expr.loc[e.index]
    z = z.loc[:, z.mean().gt(1) & z.std().gt(0)]
    facts["s25b_features"] = z.shape[1]
    for gene in ("GCLC", "GCLM", "TXNRD1"):
        same(z[gene], v[gene], gene + " transformation and row mapping")
    if options.replay:
        correlations = table(options.replay / "factor_gene_correlations.tsv", index_col=0)
        factors = v[[f"Factor{k}" for k in range(1, 14)]]
        require(set(correlations.index) == set(z) and correlations.index.is_unique and
                list(correlations) == list(factors), "factor correlation feature space")
        computed = unit_rows(z.to_numpy().T) @ unit_rows(factors.to_numpy().T).T
        delta = np.max(np.abs(correlations.loc[z.columns].to_numpy() - computed))
        require(delta < 1e-10, "factor correlations")
        facts["s25b_max_abs_error"] = delta
    return named


def near_constant(values):
    counts = values.round(6).value_counts()
    return len(counts) < 2 or len(counts) < .1 * len(values) or counts.iloc[0] > 19 * counts.iloc[1]


def transformed_package(primary, ids, view):
    subset = primary[ids].T
    if view == "methylation":
        subset = subset.loc[:, subset.columns.str.startswith("cg")]
    keep = subset.std().gt(1e-8)
    subset = subset.loc[:, keep]
    if view == "methylation":
        require(subset.min().min() > 0 and subset.max().max() < 1, "beta values outside (0, 1)")
        return np.log2(subset / (1 - subset))
    return np.log2(subset + 1)


def check_matrices(primary, raw, e, view, options, facts):
    ids = raw.index[raw.three_view]
    original = transformed_package(primary, ids, view)
    facts["package_features"] = original.shape[1]
    fname = PACKAGE_FILES[view]
    if options.package:
        pkg = aligned(options.package / fname, 0, ids)
        require(set(pkg) == set(original), "feature set differs from raw data for " + view)
        error = np.max(np.abs(pkg.to_numpy() - original[pkg.columns].to_numpy()))
        require(error <= .00005001, "packaged matrix differs by more than four-place rounding for " + view)
        facts["package_max_abs_error"] = error
    source = pkg if options.package else original
    selected = source.loc[e.index[e.prediction]]
    if view == "rna":
        require(OMIT <= set(selected), "target or label gene absent from RNA package")
        selected = selected.drop(columns=list(GENES))
    facts["prediction_features"] = selected.shape[1]
    facts["constant_prediction_features"] = selected.nunique().eq(1).sum()
    if options.replay:
        inputs = aligned(options.replay / "bench_data" / fname, 0, selected.index)
        require(set(inputs) == set(selected), "unexpected prediction features in " + view)
        error = np.max(np.abs(inputs.to_numpy() - selected[inputs.columns].to_numpy()))
        require(error <= (1e-10 if options.package else .00005001), "prediction input mismatch for " + view)
        facts["prediction_max_abs_error"] = error


def audit_view(view, headers, raw, e, v, purity, node, options):
    matrix = view_values(options.lung / SOURCES[view], headers[view])
    values = matrix.to_numpy()
    facts = dict(view=view, features=len(matrix), samples=matrix.shape[1], minimum=values.min(),
                 maximum=values.max(), proportion_zero=np.mean(values == 0),
                 proportion_integer=np.mean(np.abs(values - np.rint(values)) < 1e-9))
    if view != "methylation":
        all_primary = matrix.loc[:, matrix.columns.str.endswith("-01")]
        eligible = matrix[e.index[e[view]] + "-01"]
        named = ~matrix.index.str.startswith("?|")
        initial = all_primary.ge(1).mean(axis=1).ge(.2) & named
        later = eligible.ge(1).mean(axis=1).ge(.2) & named
        facts.update(paired_filter_all=int(initial.sum()), paired_filter_eligible=int(later.sum()),
                     gained_if_eligible=int((later & ~initial).sum()), lost_if_eligible=int((initial & ~later).sum()))
        if view == "mirna":
            sums = matrix.sum()
            facts.update(column_total_min=sums.min(), column_total_max=sums.max())
            require(np.allclose(sums, 1e6, atol=1e-3, rtol=0), "unexpected miRNA column sums")
            selected = eligible.loc[later].apply(near_constant, axis=1)
            w = table(node / "node03/mofa_W_union_miRNA.tsv.gz", index_col=0)
            require(set(selected.index[~selected]) == set(w.index) and w.index.is_unique, "miRNA loading features")
            facts["mirna_after_nzv"] = len(w)
        del all_primary, eligible
    else:
        require(values.min() > 0 and values.max() < 1, "invalid beta values")
        cpg = matrix.index.str.startswith("cg")
        require(matrix.index[~cpg].str.startswith("rs").all(), "unexpected non-CpG identifier")
        facts.update(cpg=int(cpg.sum()), other_controls=int((~cpg).sum()))
    if view == "rna":
        matrix = rna_checks(matrix, e, v, purity, options, facts)
    primary = matrix.loc[:, matrix.columns.str.endswith("-01")]
    primary.columns = primary.columns.str[:12]
    check_matrices(primary, raw, e, view, options, facts)
    return facts



def archived_tables(rscript, resources, out):
    """Check the TSV extracts against the corresponding TCGAbiolinks R objects."""
    script = r"""
    path <- commandArgs(trailingOnly = TRUE)[1]
    ref <- new.env()
    load(file.path(path, "TCGAbiolinks_sysdata.rda"), envir = ref)
    load(file.path(path, "TCGAbiolinks_Tumor.purity.rda"), envir = ref)
    a <- ref$lusc.subtype
    b <- read.delim(file.path(path, "tcga2012_lusc_subtypes.tsv"))
    stopifnot(!anyDuplicated(a$patient), !anyDuplicated(b$patient), setequal(a$patient, b$patient))
    stopifnot(all(a$Expression.Subtype[match(b$patient, a$patient)] == b$Expression.Subtype))
    x <- subset(ref$Tumor.purity, Cancer.type == "LUSC")
    y <- read.delim(file.path(path, "aran2015_purity_lusc.tsv"))
    stopifnot(!anyDuplicated(x$Sample.ID), !anyDuplicated(y$Sample.ID), setequal(x$Sample.ID, y$Sample.ID))
    x <- x[match(y$Sample.ID, x$Sample.ID), ]
    stopifnot(all(x$Cancer.type == y$Cancer.type))
    fields <- c("ESTIMATE", "ABSOLUTE", "LUMP", "IHC", "CPE")
    for (field in fields) {
        # The archive has factors with decimal commas and 'NaN' for unavailable estimates.
        values <- as.numeric(sub(",", ".", as.character(x[[field]]), fixed = TRUE))
        keep <- !is.na(values)
        stopifnot(all(is.na(values) == is.na(y[[field]])), all(values[keep] == y[[field]][keep]))
    }
    cat(nrow(a), nrow(x), length(fields))
    """
    result = subprocess.run([str(rscript), "--vanilla", "-", str(resources)], input=script, text=True,
                            capture_output=True, check=True)
    labels, samples, columns = map(int, result.stdout.split())
    save(pd.DataFrame([dict(subtype_rows=labels, purity_samples=samples, purity_columns=columns)]),
         out, "archived_tables")


def alternate_references(directory, study_data, purity, out):
    """A later set of ABSOLUTE calls is a separate measurement, not a source of replacements."""
    if study_data:
        updated = table(directory / "TCGASubtype.20170308.tsv.gz", dtype=str)
        ref = aligned(study_data / "resources/tcga2012_lusc_subtypes.tsv", "patient")
        select = updated.sampleID.str[:12].isin(ref.index)
        subset = updated[select].copy()
        subset.index = sample_ids(subset.sampleID).str[:12]
        check_keys(subset.index, "2017 subtype table", ref.index)
        require(subset.sampleID.str.endswith("-01").all(), "non-primary sample in subtype extract")
        same(ref["Expression.Subtype"], subset.Subtype_mRNA.reindex(ref.index), "2017 subtype mRNA labels")
        save(pd.DataFrame([dict(available=len(ref), matched=len(subset), eligible=int(ref.index.isin(purity.index).sum()))]),
             out, "published_subtypes")
    alt = table(directory / "TCGA_mastercalls.abs_tables_JSedit.fixed.txt", dtype=str)
    alt = alt.loc[alt.array.str[:12].isin(purity.index)].copy()
    alt.index = sample_ids(alt.array).str[:12]
    check_keys(alt.index, "alternative ABSOLUTE")
    require(alt.array.str.endswith("-01").all(), "non-primary sample in alternative ABSOLUTE")
    numeric = pd.to_numeric(alt.purity, errors="raise")
    require(numeric.between(0, 1).all(), "unexpected ABSOLUTE range")
    summary = []
    for label, values in (("all", numeric), ("called", numeric[alt["call status"].eq("called")])):
        original = purity.ABSOLUTE.reindex(values.index)
        d = (values - original).abs()
        summary.append(dict(method=label, numeric=len(values), shared=d.notna().sum(), identical=d.eq(0).sum(),
                            max_absolute_difference=d.max(), median_absolute_difference=d.median(),
                            rho_with_historical=values.corr(original, method="spearman"),
                            rho_with_estimate=values.corr(purity.ESTIMATE, method="spearman")))
    save(pd.DataFrame(summary), out, "alternative_absolute")
    save(alt["call status"].value_counts().rename_axis("status").reset_index(name="n"), out, "absolute_status")


def reference_transport(out, published_path, e, h, purity):
    ref = aligned(published_path, "patient")["Expression.Subtype"]
    calls = aligned(out / "centroids.tsv", "patient", e.index)
    common = e.prediction & e.index.isin(ref.index)
    outside = ~e.prediction & e.index.isin(ref.index)
    groups = {"reference_in_prediction": common, "reference_outside_prediction": outside,
              "prediction": e.prediction}
    rows = []
    for label, take in groups.items():
        subset = h[take]
        row = dict(group=label, n=len(subset), n_year=subset.year_dx.notna().sum(),
                   median_year=subset.year_dx.median(), min_year=subset.year_dx.min(),
                   max_year=subset.year_dx.max(), sites=subset.tss.nunique(),
                   sites_in_prediction=len(set(subset.tss) & set(h.tss[e.prediction])),
                   dna=int(e.dna[take].sum()), altered=int(e.altered[take].sum()),
                   estimate_median=purity.ESTIMATE[take].median())
        for n in (1, 2, 3):
            row[f"views_{n}"] = int(subset.n_views.eq(n).sum())
        rows.append(row)
    save(pd.DataFrame(rows), out, "reference_transport")
    genes = pd.DataFrame(dict(gene=[*GENES, *TARGETS], role=["DNA label"] * len(GENES) + ["target"] * len(TARGETS)))
    panels = table(out / "centroid_genes.tsv")
    compare = []
    for model in calls:
        panel = panels[panels.model.eq(model)]
        genes[model + "_rank"] = genes.gene.map(panel.set_index("gene")["rank"]).astype("Int64")
        compare.append(dict(model=model, shared=int(common.sum()),
                            shared_used_for_training=not model.startswith("disjoint"),
                            shared_agreement=int(calls.loc[common, model].eq(ref.reindex(e.index[common])).sum())))
    save(genes, out, "centroid_membership")
    save(pd.DataFrame(compare), out, "centroid_shared")



NODE = Path("msc_thesis_a2ca82ca/outputs")
PANEL = Path("msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal")
GDC = Path("gdc/gdc_aliquots.tsv")


def evidence(options):
    """Use logical input names in the digest table. Do not expose local paths."""
    manifest = options.frozen / "MANIFEST.tsv"
    expected = table(manifest, index_col="file").sha256
    require(expected.index.is_unique, "repeated paths in frozen manifest")
    rows = []

    def record(label, path, frozen=False):
        with path.open("rb") as stream:
            digest = hashlib.file_digest(stream, "sha256").hexdigest()
        if frozen:
            require(label in expected and digest == expected.at[label], "manifest mismatch for " + label)
        rows.append(dict(input=label, bytes=path.stat().st_size, sha256=digest, checked_manifest=frozen))

    record("workflow/v116/cohort.py", Path(__file__))
    record("data/frozen/MANIFEST.tsv", manifest)
    for name in (*SOURCES.values(), "lung", "survival"):
        record("benchmark/" + name, options.lung / name)
    for name in ("node00/clinical_harmonised.tsv", "node02/tumour_scores.tsv", "node02/purity_estimates.tsv",
                 "node03/mofa_Z_union.tsv", "node03/mofa_W_union_miRNA.tsv.gz", "node03/factor_orientation.tsv"):
        record("data/frozen/" + (NODE / name).as_posix(), options.frozen / NODE / name, True)
    for name in ("genes_and_lists.json", "mutations_panel.json", "gistic_panel.json"):
        record("data/frozen/" + (PANEL / name).as_posix(), options.frozen / PANEL / name, True)
    record("data/frozen/" + GDC.as_posix(), options.frozen / GDC)
    record("data/frozen/project/tcga_nrf2_scores_cnv.tsv", options.patients, True)
    record("verification/tcga.tsv", options.verification / "tcga.tsv")
    record("labels/nrf2_labels.tsv", options.labels)
    if options.package:
        for name in ("labels.tsv", *PACKAGE_FILES.values()):
            record("package/" + name, options.package / name)
    if options.replay:
        for name in ("labels.tsv", *PACKAGE_FILES.values()):
            record("replay/bench_data/" + name, options.replay / "bench_data" / name)
        record("replay/factor_gene_correlations.tsv", options.replay / "factor_gene_correlations.tsv")
    if options.rna_parquet:
        record("replay/prep_tcga_rna.parquet", options.rna_parquet)
    if options.cdr:
        record("TCGA-CDR/TableS1.xlsx", options.cdr)
    if options.study_data:
        for name in ("cbioportal/clinical_patient.json", "resources/aran2015_purity_lusc.tsv"):
            record("upstream/" + name, options.study_data / name)
    if options.orgdb:
        record("annotation/org.Hs.eg.sqlite", options.orgdb)
    if options.study_data and (options.orgdb or options.rscript or options.reference):
        name = "resources/tcga2012_lusc_subtypes.tsv"
        record("upstream/" + name, options.study_data / name)
    if options.rscript:
        for name in ("TCGAbiolinks_sysdata.rda", "TCGAbiolinks_Tumor.purity.rda"):
            record("upstream/resources/" + name, options.study_data / "resources" / name)
    if options.reference:
        name = "TCGA_mastercalls.abs_tables_JSedit.fixed.txt"
        record("references/" + name, options.reference / name)
        if options.study_data:
            name = "TCGASubtype.20170308.tsv.gz"
            record("references/" + name, options.reference / name)
    return pd.DataFrame(rows)


def run(options):
    require(not (options.orgdb or options.rscript) or options.study_data,
            "--orgdb and --rscript each require --study-data")
    hashes = evidence(options)
    out = options.out
    out.mkdir(parents=True, mode=0o700, exist_ok=True)
    require(options.orgdb or not (out / "centroids.tsv").exists(),
            "a previous subtype audit exists, use a separate output directory for the reduced run")
    node = options.frozen / NODE
    headers = view_headers(options.lung)
    raw = inventory(headers)
    e, h, x = clinical(raw, options.lung, node, options.study_data, out)
    audit_tissues(headers, raw, e, out)
    aliquots(options.frozen / GDC, headers, e, x, out)
    patients = aligned(options.patients, "patient", e.index)
    labels = aligned(options.labels, "patient", e.index)
    scores = aligned(node / "node02/tumour_scores.tsv", "participant", e.index)
    purity = aligned(node / "node02/purity_estimates.tsv", "participant", e.index)
    purity_check(purity, scores, options.study_data, out)
    if options.rscript:
        archived_tables(options.rscript, options.study_data / "resources", out)
    if options.reference:
        alternate_references(options.reference, options.study_data, purity, out)
    v = verification_join(options.verification, node, h, scores, purity, patients)
    complete = endpoints(h, purity, options.cdr, out)
    molecular_coverage(options.frozen / PANEL, e, patients, labels, out)
    summary = flow(raw, e, h, complete, out)
    clinical_summary(h, e, purity, scores, out)
    if options.package:
        package_labels(raw, e, labels, scores, options.package, out)
    if options.replay:
        targets = aligned(options.replay / "bench_data/labels.tsv", 0, e.index[e.prediction])
        same(targets.nrf2, e.altered[e.prediction], "prediction labels")
    assay = [audit_view(view, headers, raw, e, v, purity, node, options) for view in SOURCES]
    save(pd.DataFrame(assay), out, "assays")
    if options.orgdb:
        reference_transport(out, options.study_data / "resources/tcga2012_lusc_subtypes.tsv", e, h, purity)
    save(hashes, out, "inputs")
    checks = dict(package_matrices=bool(options.package), cdr_endpoints=bool(options.cdr),
                  r_archives=bool(options.rscript), alternate_absolute=bool(options.reference),
                  reference_2017=bool(options.reference and options.study_data),
                  upstream_clinical_and_purity=bool(options.study_data), subtype_refit=bool(options.orgdb),
                  rna_parquet=bool(options.rna_parquet), replay_matrices_and_factors=bool(options.replay))
    save(pd.DataFrame([checks]), out, "optional_checks")
    return summary


def arguments(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--lung", type=Path, required=True, help="Local five-file benchmark directory")
    parser.add_argument("--verification", type=Path, required=True, help="Directory holding the ordinal tcga.tsv")
    parser.add_argument("--patients", type=Path, required=True, help="Frozen tcga_nrf2_scores_cnv.tsv")
    parser.add_argument("--labels", type=Path, required=True, help="Labels from stage 23 for independent validation")
    parser.add_argument("--out", type=Path, required=True, help="Private output directory")
    parser.add_argument("--frozen", type=Path, default=ROOT / "data/frozen")
    parser.add_argument("--package", type=Path, help="Optional original three-view data directory")
    parser.add_argument("--cdr", type=Path, help="Optional TCGA-CDR Table S1 workbook")
    parser.add_argument("--study-data", type=Path, help="Upstream data root with cbioportal/ and resources/")
    parser.add_argument("--orgdb", type=Path, help="Local org.Hs.eg.sqlite for subtype refits with --study-data")
    parser.add_argument("--rna-parquet", type=Path, help="Optional stage 01 prepared matrix")
    parser.add_argument("--replay", type=Path, help="Historical results root with bench_data/ and factor correlations")
    parser.add_argument("--rscript", type=Path, help="Local Rscript for checking archived TCGAbiolinks objects")
    parser.add_argument("--reference", type=Path, help="Optional ABSOLUTE master calls and 2017 subtype directory")
    return parser.parse_args(argv)


if __name__ == "__main__":
    print(run(arguments()).to_string(index=False))
