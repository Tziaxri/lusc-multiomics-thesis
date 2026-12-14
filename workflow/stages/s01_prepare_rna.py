"""Stage 01 (code v7) - tumour RNA matrix for gene-factor correlations (s25b) and the NRF2-target figure.

Rebuilds `prep_tcga_rna.parquet` from the raw benchmark matrix `exp` (RSEM, 20,531 'SYMBOL|ENTREZ' rows) exactly as
LUSC_MultiOmics_2026/src/python/02_audit.py + 04_preprocess.py did (July 2026), so the thesis no longer depends on that
pipeline's processed file:
  1. primary tumours only (sample code 01); one aliquot per patient (most non-missing values, ties by barcode);
  2. 'SYMBOL|ENTREZ' -> SYMBOL; unmapped '?' dropped; duplicate symbols resolved to the copy with the highest mean;
  3. log2(x + 1) with negatives clipped at 0;
  4. genes detected (non-zero) in < 50% of tumours, or constant, removed.
Usage: python s01_prepare_rna.py <benchmark_dir> <out_parquet>
"""
import sys
import numpy as np, pandas as pd

B, OUT = sys.argv[1:3]
df = pd.read_csv(f"{B}/exp", sep=r"\s+", index_col=0, engine="c")
df.columns = [c.replace('"', "").strip() for c in df.columns]
df.index = [str(i).replace('"', "").strip() for i in df.index]
df = df.T                                                       # samples x features
meta = pd.DataFrame({"barcode": df.index,
                     "patient_id": [b.replace(".", "-")[:12] for b in df.index],
                     "code": [b.replace("-", ".").split(".")[-1][:2] for b in df.index]})
tum = meta[meta.code == "01"].copy()
tum["signal"] = df.loc[tum.barcode].notna().sum(axis=1).values
tum = tum.sort_values(["patient_id", "signal", "barcode"], ascending=[True, False, True]).drop_duplicates("patient_id")
X = df.loc[tum.barcode].copy(); X.index = tum.patient_id.values; X.index.name = "patient_id"; X = X.sort_index()
sym = pd.Index([str(c).split("|")[0] for c in X.columns]); keep = sym != "?"
X = X.loc[:, keep.tolist()]; X.columns = sym[keep]
if X.columns.has_duplicates:
    X = X[X.mean(axis=0).sort_values(ascending=False).index]; X = X.loc[:, ~X.columns.duplicated()]
X = X.sort_index(axis=1)
X = np.log2(X.clip(lower=0) + 1.0)
det = (X.notna() & (X != 0)).mean(axis=0); X = X.loc[:, det >= 0.5]
X = X.loc[:, X.std(axis=0, ddof=1) > 1e-8]
X.to_parquet(OUT)
print("tumours", X.shape[0], "genes", X.shape[1])
