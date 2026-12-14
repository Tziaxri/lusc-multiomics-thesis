"""Shared loaders for the code-v7 robustness and sensitivity stages (s40-s47).

All stages use the same 494 eligible tumours in the thesis row order (sorted participant barcodes) and the same
covariate definitions as the thesis survival models (age per 10 years, male sex, stage I / II / III-IV, ESTIMATE purity).
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd

NA = ["[Not Available]", "[Unknown]", "[Not Evaluated]", "[Discrepancy]", "[Not Applicable]", "", "NA"]
FACTORS = [f"Factor{i}" for i in range(1, 14)]


def thesis_table(verification_dir, patients_tsv, labels_tsv=None, target_score_tsv=None):
    """tcga.tsv (494 rows) indexed by participant barcode, with NRF2 label and target score if given."""
    T = pd.read_csv(os.path.join(verification_dir, "tcga.tsv"), sep="\t", index_col=0)
    pts = pd.read_csv(patients_tsv, sep="\t")["patient"]
    if len(pts) != len(T) or not pts.is_monotonic_increasing or not pts.is_unique:
        raise ValueError("patient order file does not match tcga.tsv (494 sorted unique barcodes expected)")
    T.index = pts.values; T.index.name = "patient"
    if labels_tsv:
        T["nrf2"] = pd.read_csv(labels_tsv, sep="\t", index_col=0)["nrf2_altered"].reindex(T.index)
    if target_score_tsv:
        T["nrf2_score"] = pd.read_csv(target_score_tsv, sep="\t", index_col=0)["score"].reindex(T.index)
    return T


def cox_covariates(T):
    """Thesis covariates: age10, male, stage dummies (ref I), stage3 (I / II / III), purity z-score, pack20."""
    B = pd.DataFrame(index=T.index)
    B["age10"] = T.age / 10
    B["male"] = (T.sex == "Male").astype(int)
    B["st2"] = (T.stage == "II").astype(int).where(T.stage.notna())
    B["st34"] = T.stage.isin(["III", "IV"]).astype(int).where(T.stage.notna())
    B["stage3"] = T.stage.replace({"IV": "III"})
    B["pur"] = (T.ESTIMATE - T.ESTIMATE.mean()) / T.ESTIMATE.std()
    B["pack20"] = T.pack_years / 20
    return B


def zscore(s):
    return (s - s.mean()) / s.std()


def cdr_endpoints(xlsx, patients):
    """TCGA Pan-Cancer Clinical Data Resource (Liu et al. 2018): OS, DSS, DFI, PFI (events; times in months)."""
    cdr = pd.read_excel(xlsx, sheet_name=0)
    cdr = cdr[cdr.type == "LUSC"].drop_duplicates("bcr_patient_barcode").set_index("bcr_patient_barcode").reindex(patients)
    E = pd.DataFrame(index=patients)
    for e in ["OS", "DSS", "DFI", "PFI"]:
        E[e] = pd.to_numeric(cdr[e], errors="coerce")
        E[e + "_m"] = pd.to_numeric(cdr[e + ".time"], errors="coerce") / 30.4375
    E["cause"] = np.where(E.OS == 1, E.DSS.map({1.0: "cancer", 0.0: "other"}).fillna("unknown"), "alive")
    E["race"] = cdr["race"].replace(NA, np.nan)
    return E


def clinical_matrix(path, patients):
    """UCSC Xena / benchmark clinical matrix (one row per sample) reduced to one row per participant."""
    C = pd.read_csv(path, sep="\t", low_memory=False)
    C["patient"] = C.sampleID.str[:12]
    C = C.sort_values("sampleID").drop_duplicates("patient").set_index("patient").reindex(patients)
    return C.replace(NA, np.nan)


def curated_clinical(C, T):
    """Curated clinical variables (same definitions as the 11-12 Dec 2026 clinical EDA)."""
    g = lambda c: C[c] if c in C else pd.Series(np.nan, index=C.index)
    K = pd.DataFrame(index=T.index)
    sh = pd.to_numeric(g("tobacco_smoking_history"), errors="coerce")
    K["Smoking status"] = sh.map({1: "Never", 2: "Current", 3: "Former >15 y", 4: "Former \u226415 y", 5: "Former"})
    K["Current smoker"] = (sh == 2).astype(float).where(sh.notna())
    K["Pack-years"] = T.pack_years
    dx = pd.to_numeric(g("year_of_initial_pathologic_diagnosis"), errors="coerce")
    stop = pd.to_numeric(g("stopped_smoking_year"), errors="coerce")
    K["Years since quitting"] = (dx - stop).where((sh >= 3) & (dx - stop >= 0))
    K["Location"] = g("location_in_lung_parenchyma").map({"Central Lung": "Central", "Peripheral Lung": "Peripheral"})
    lob = g("anatomic_neoplasm_subdivision")
    K["Upper lobe"] = lob.isin(["L-Upper", "R-Upper"]).astype(float).where(lob.isin(["L-Upper", "R-Upper", "L-Lower", "R-Lower", "R-Middle"]))
    ht = g("histological_type").astype(str)
    K["Histology"] = np.select([ht.str.contains("Basaloid"), ht.str.contains("Papillary"), ht.str.contains("NOS"), ht.str.contains("Small")],
                               ["Basaloid", "Papillary", "NOS", "Small cell variant"], default=None)
    K["Basaloid"] = (K.Histology == "Basaloid").astype(float)
    K["Residual R1/R2"] = g("residual_tumor").map({"R0": 0, "R1": 1, "R2": 1}).astype(float)
    K["Radiotherapy"] = g("radiation_therapy").map({"NO": 0, "YES": 1}).astype(float)
    K["Targeted/molecular therapy"] = g("targeted_molecular_therapy").map({"NO": 0, "YES": 1}).astype(float)
    K["Prospective collection"] = g("tissue_prospective_collection_indicator").map({"NO": 0, "YES": 1}).astype(float)
    K["Diagnosis year"] = dx
    sv = g("system_version")
    K["AJCC edition 7"] = (sv == "7th").astype(float).where(sv.notna())
    pT = g("pathologic_T").astype(str).str[:2]; pN = g("pathologic_N")
    K["pT3\u2013T4"] = pT.isin(["T3", "T4"]).astype(float).where(pT.isin(["T1", "T2", "T3", "T4"]))
    K["pN1\u2013N3"] = pN.isin(["N1", "N2", "N3"]).astype(float).where(pN.isin(["N0", "N1", "N2", "N3"]))
    ec = pd.to_numeric(g("eastern_cancer_oncology_group"), errors="coerce")
    K["ECOG \u22651"] = (ec >= 1).astype(float).where(ec.notna())
    od = g("other_dx")
    K["Prior/other malignancy"] = od.map(lambda s: np.nan if pd.isna(s) else float(str(s).startswith("Yes")))
    K["Male"] = (T.sex == "Male").astype(float); K["Age"] = T.age
    K["Stage III\u2013IV"] = T.stage.isin(["III", "IV"]).astype(float).where(T.stage.notna())
    return K
