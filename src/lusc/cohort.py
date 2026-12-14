"""Canonical TCGA-LUSC analysis cohort (single source of truth).

Rules (frozen 22 Nov 2026; see docs/RECONCILIATION.md):
  1. Union      : primary tumours (sample type 01) with >=1 of RNA, methylation, miRNA
                  in the Rappoport & Shamir benchmark release.
  2. Eligible   : union minus patients with neoadjuvant treatment before resection.
  3. Complete   : eligible with all three molecular views.
  4. AnalysisOS : complete with an overall-survival time > 0 days.
Administrative censoring is NOT applied in the primary analysis (5-year censoring is
available as a sensitivity option).
"""
from __future__ import annotations
import pandas as pd

NEOADJUVANT = (
    "TCGA-22-1017", "TCGA-33-4538", "TCGA-60-2696", "TCGA-60-2697",
    "TCGA-60-2710", "TCGA-60-2714", "TCGA-96-A4JK",
)
VIEWS = ("has_rna", "has_methylation", "has_mirna")


def build_cohort(manifest: pd.DataFrame, neoadjuvant=NEOADJUVANT,
                 admin_censor_days: float | None = None) -> pd.DataFrame:
    """Return one row per union patient with boolean membership columns.

    `manifest` needs: patient, has_rna, has_methylation, has_mirna, os_time, os_event.
    """
    m = manifest.copy()
    m["patient"] = m["patient"].str[:12]
    if m["patient"].duplicated().any():
        raise ValueError("duplicate patients in manifest")
    v = m[list(VIEWS)].astype(bool)
    m["union"] = v.any(axis=1)
    m = m[m["union"]].copy()
    v = m[list(VIEWS)].astype(bool)
    m["neoadjuvant"] = m["patient"].isin(neoadjuvant)
    m["eligible"] = ~m["neoadjuvant"]
    m["complete"] = m["eligible"] & v.all(axis=1)
    m["os_valid"] = m["os_time"].notna() & (m["os_time"] > 0) & m["os_event"].notna()
    m["analysis_os"] = m["complete"] & m["os_valid"]
    if admin_censor_days is not None:
        late = m["os_time"] > admin_censor_days
        m.loc[late, "os_event"] = 0
        m.loc[late, "os_time"] = admin_censor_days
    return m.sort_values("patient").reset_index(drop=True)


def denominators(c: pd.DataFrame) -> dict:
    return {
        "nUnionTumours": int(c["union"].sum()),
        "nNeoadjuvantExcluded": int(c["neoadjuvant"].sum()),
        "nEligible": int(c["eligible"].sum()),
        "nCompleteMolecular": int(c["complete"].sum()),
        "nAnalysisOS": int(c["analysis_os"].sum()),
        "nDeathsAnalysis": int(c.loc[c["analysis_os"], "os_event"].sum()),
    }
