"""Shared loaders and constants for the state-of-the-art TCGA-LUSC multi-omics analysis.

Data source: Rappoport & Shamir (2018) multi-omics cancer benchmark, LUSC cohort
(files: exp, methy, mirna, survival, lung_clinical under data/raw).
"""
from __future__ import annotations
import os
import numpy as np
import pandas as pd

# Paths resolve from the location of this file, so the same code runs in the
# development tree (<project>/sota/code) and in the released repository (<repo>/src).
# LUSC_PROJECT_ROOT overrides where inputs are read from, LUSC_OUTPUT_ROOT where
# results, figures and interim state are written.
_HERE = os.path.dirname(os.path.abspath(__file__))
_PARENT = os.path.dirname(_HERE)
if os.path.basename(_HERE).lower() == "src":          # released repository
    PROJ = SOTA = _PARENT
else:                                                  # development tree
    SOTA, PROJ = _PARENT, os.path.dirname(_PARENT)
PROJ = os.environ.get("LUSC_PROJECT_ROOT", PROJ)
SOTA = os.environ.get("LUSC_OUTPUT_ROOT", SOTA)

RAW = os.path.join(PROJ, "data", "raw")
EXT = os.path.join(PROJ, "data", "external")
RES = os.path.join(SOTA, "results")
FIG = os.path.join(SOTA, "figures")
INT = os.path.join(SOTA, "interim")

SEED = 20260920


def ensure(*subdirs: str) -> list[str]:
    out = []
    for s in subdirs:
        p = os.path.join(SOTA, s)
        os.makedirs(p, exist_ok=True)
        out.append(p)
    return out


def barcode_parts(cols) -> tuple[np.ndarray, np.ndarray]:
    """TCGA.18.3406.01 -> ('TCGA-18-3406', '01')."""
    s = pd.Series(list(cols), dtype=object)
    patient = s.str.split(".").str[:3].str.join("-").str.upper().values
    stype = s.str.split(".").str[-1].values
    return patient, stype


def load_raw() -> dict:
    exp = pd.read_csv(os.path.join(RAW, "exp"), sep=r"\s+", index_col=0)
    methy = pd.read_csv(os.path.join(RAW, "methy"), sep=r"\s+", index_col=0)
    mirna = pd.read_csv(os.path.join(RAW, "mirna"), sep=r"\s+", index_col=0)
    surv = pd.read_csv(os.path.join(RAW, "survival"), sep="\t")
    clin = pd.read_csv(os.path.join(RAW, "lung_clinical"), sep="\t", low_memory=False)
    return dict(exp=exp, methy=methy, mirna=mirna, surv=surv, clin=clin)


def gene_map(exp_index) -> pd.DataFrame:
    """Split 'SYMBOL|ENTREZ' row names; '?' means no HUGO symbol supplied."""
    s = pd.Series(list(exp_index), dtype=object)
    return pd.DataFrame(
        {"raw_id": s.values,
         "symbol": s.str.split("|").str[0].values,
         "entrez": s.str.split("|").str[1].values}
    )


def collapse_to_symbol(mat: pd.DataFrame) -> pd.DataFrame:
    """Drop '?' rows, collapse duplicate symbols by maximum mean expression."""
    gm = gene_map(mat.index)
    keep = gm.symbol.values != "?"
    m = mat.loc[keep].copy()
    sym = gm.symbol.values[keep]
    m.index = sym
    if pd.Series(sym).duplicated().any():
        order = m.mean(axis=1).groupby(level=0).rank(ascending=False, method="first")
        m = m.loc[order.values == 1]
    return m


def read_gmt(path, min_size=5, max_size=5000):
    out = {}
    with open(path, encoding="utf8") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            g = [x for x in f[2:] if x]
            if min_size <= len(g) <= max_size:
                out[f[0]] = g
    return out


def bh_fdr(p):
    """Benjamini-Hochberg, NaN-safe."""
    from statsmodels.stats.multitest import multipletests
    p = np.asarray(p, float)
    out = np.ones_like(p)
    ok = np.isfinite(p)
    if ok.sum():
        out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out


def ssgsea(expr_df, gene_sets, alpha=0.25, min_size=10):
    """Single-sample GSEA (Barbie et al. 2009), rank-weighted, vectorised over samples.

    Returns a gene-set x sample DataFrame of normalised enrichment scores.
    """
    genes = expr_df.index.to_numpy()
    X = expr_df.to_numpy(np.float64)
    n_genes = X.shape[0]
    gidx = {g: i for i, g in enumerate(genes)}
    order = np.argsort(-X, axis=0)                      # genes ranked high -> low per sample
    W = (np.arange(n_genes, 0, -1, dtype=float) ** alpha)[:, None]
    res = {}
    for name, gs in gene_sets.items():
        idx = np.fromiter((gidx[g] for g in gs if g in gidx), dtype=int)
        if idx.size < min_size:
            continue
        inset = np.zeros(n_genes, bool)
        inset[idx] = True
        hit = inset[order]
        hcs = np.cumsum(np.where(hit, W, 0.0), axis=0)
        hcs /= np.clip(hcs[-1], 1e-12, None)
        mcs = np.cumsum(~hit, axis=0).astype(float)
        mcs /= np.clip(mcs[-1], 1e-12, None)
        res[name] = (hcs - mcs).sum(axis=0) / n_genes
    return pd.DataFrame(res, index=expr_df.columns).T


STAGE_MAP = {
    "Stage IA": "I", "Stage IB": "I", "Stage I": "I",
    "Stage IIA": "II", "Stage IIB": "II", "Stage II": "II",
    "Stage IIIA": "III", "Stage IIIB": "III", "Stage III": "III",
    "Stage IV": "IV",
}
SMOKE_MAP = {
    "1": "Never", "2": "Former", "3": "Former", "4": "Current", "5": "Former",
}

# Sex-chromosome markers used for the identity/sex-concordance check.
SEX_MARKERS = {"female": ["XIST"], "male": ["RPS4Y1", "DDX3Y", "KDM5D", "UTY", "USP9Y", "EIF1AY"]}


def harmonise_clinical(clin: pd.DataFrame, surv: pd.DataFrame) -> pd.DataFrame:
    """One row per patient; survival taken from the dedicated survival file."""
    c = clin.copy()
    c["patient"] = c["_PATIENT"].astype(str).str.upper()
    tum = c[c.sampleID.astype(str).str.endswith("-01")].drop_duplicates("patient").set_index("patient")

    s = surv.copy()
    s["patient"] = s.PatientID.str.replace(".", "-", regex=False).str.upper()
    s = s.drop_duplicates("patient").set_index("patient")

    out = pd.DataFrame(index=tum.index)
    out["age"] = pd.to_numeric(tum["age_at_initial_pathologic_diagnosis"], errors="coerce")
    out["sex"] = tum["gender"].replace({"MALE": "Male", "FEMALE": "Female"}).where(
        tum["gender"].isin(["MALE", "FEMALE"]))
    out["stage_detail"] = tum["pathologic_stage"].where(
        tum["pathologic_stage"].astype(str).str.startswith("Stage"))
    out["stage"] = out["stage_detail"].map(STAGE_MAP)
    out["T"] = tum["pathologic_T"].astype(str).str.extract(r"^(T\d)")[0]
    out["N"] = tum["pathologic_N"].astype(str).str.extract(r"^(N\d)")[0]
    out["M"] = tum["pathologic_M"].astype(str).str.extract(r"^(M\d)")[0]
    out["smoking"] = tum["tobacco_smoking_history"].astype(str).map(SMOKE_MAP)
    out["pack_years"] = pd.to_numeric(tum["number_pack_years_smoked"], errors="coerce")
    out["histology"] = tum["histological_type"]
    out["tss"] = tum["tissue_source_site"].astype(str)
    out["radiation"] = tum["radiation_therapy"].where(tum["radiation_therapy"].isin(["YES", "NO"]))
    out["residual_tumour"] = tum["residual_tumor"].where(
        tum["residual_tumor"].astype(str).str.match(r"^R\d"))
    # published reference labels shipped with the Xena clinical matrix
    out["pancan_rnaseq_k16"] = tum["_PANCAN_UNC_RNAseq_PANCAN_K16"]
    out["pancan_methyl_lusc"] = tum["_PANCAN_DNAMethyl_LUSC"]
    out["pancan_mirna_lusc"] = tum["_PANCAN_mirna_LUSC"]
    out["pancan_cna_k8"] = tum["_PANCAN_CNA_PANCAN_K8"]

    out["os_time"] = s.reindex(out.index)["Survival"]
    out["os_event"] = s.reindex(out.index)["Death"]
    return out
