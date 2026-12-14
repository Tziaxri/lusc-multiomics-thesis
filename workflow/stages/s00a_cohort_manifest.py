"""Stage 00a (code v7) - cohort manifest from the raw benchmark release (input of s00_cohort.py).

One row per TCGA participant with a primary tumour (sample code 01) in at least one view of the Rappoport & Shamir
release: view availability (exp / methy / mirna column headers) and overall survival from the release `survival` file
(days; `Death` = event). Replaces the manifest that v6.3 shipped only as a test fixture.
Usage: python s00a_cohort_manifest.py <benchmark_dir> <out_tsv>
"""
import sys, os
import pandas as pd

B, OUT = sys.argv[1:3]
def primary(fname):
    with open(os.path.join(B, fname)) as f:
        cols = [c.strip().strip('"') for c in f.readline().split()]
    return {c.replace(".", "-")[:12] for c in cols if c.replace("-", ".").split(".")[3][:2] == "01"}
views = {"has_rna": primary("exp"), "has_methylation": primary("methy"), "has_mirna": primary("mirna")}
pts = sorted(set().union(*views.values()))
M = pd.DataFrame({"patient": pts})
for k, s in views.items():
    M[k] = M.patient.isin(s).astype(int)
S = pd.read_csv(os.path.join(B, "survival"), sep="\t")
S["patient"] = S.PatientID.str.upper().str.replace(".", "-").str[:12]
S = S.drop_duplicates("patient").set_index("patient")
M["os_time"] = M.patient.map(S.Survival); M["os_event"] = M.patient.map(S.Death)
M.to_csv(OUT, sep="\t", index=False)
print("patients", len(M), {k: int(M[k].sum()) for k in views}, "with OS", int(M.os_time.notna().sum()))
