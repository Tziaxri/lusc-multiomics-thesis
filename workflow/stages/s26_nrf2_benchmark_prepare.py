"""Inputs for the NRF2-status classification benchmark (thesis v11, Chapter 5).

Patients: eligible three-view tumours profiled for both MC3 mutations and GISTIC copy number (labels from s23).
Views: benchmark RNA (log2 RSEM), methylation (M-values; 65 SNP control probes removed) and miRNA (log2 RPM), as in the
MOGONET package. The label genes NFE2L2, KEAP1 and CUL3 are removed from the RNA view (no CpG in the panel is annotated to them).
Folds: 5 repeats x 5 outer folds, stratified by label (seeded); inside each outer training set, 3 stratified inner folds.
All models (MOGONET, single-omic GCNs, elastic net) use these folds. Usage: python s26_... <pkg_data_dir> <v11_dir> <out_dir>
"""
import sys, os
import numpy as np, pandas as pd
from sklearn.model_selection import StratifiedKFold

PKG, V, O = sys.argv[1:4]; os.makedirs(O, exist_ok=True)
L = pd.read_csv(os.path.join(V, "nrf2_labels.tsv"), sep="\t", index_col=0)
lab = L[(L.three_view) & (L.profiled == True)].nrf2_altered.astype(int)
files = {"rna": "rna_log2rsem.tsv.gz", "meth": "methylation_mvalues.tsv.gz", "mirna": "mirna_log2.tsv.gz"}
for v, f in files.items():
    X = pd.read_csv(os.path.join(PKG, f), sep="\t", index_col=0); X.index = X.index.str.strip(); X.columns = X.columns.str.strip()
    X = X.loc[lab.index]
    if v == "rna": X = X.drop(columns=[g for g in ("NFE2L2", "KEAP1", "CUL3") if g in X.columns])
    assert X.notna().all().all()
    X.to_csv(os.path.join(O, f), sep="\t", compression={"method": "gzip", "mtime": 0}); print(v, X.shape)
lab.rename("nrf2").to_frame().to_csv(os.path.join(O, "labels.tsv"), sep="\t")
rows = []
for rep in range(1, 6):
    outer = StratifiedKFold(5, shuffle=True, random_state=20261203 + rep)
    for f, (tr, te) in enumerate(outer.split(lab.index, lab.values), 1):
        inner = StratifiedKFold(3, shuffle=True, random_state=1000 * rep + f)
        ifold = np.zeros(len(tr), int)
        for g, (_, iv) in enumerate(inner.split(tr, lab.values[tr]), 1): ifold[iv] = g
        rows += [dict(repeat=rep, outer_fold=f, patient=lab.index[i], set="train", inner_fold=int(g)) for i, g in zip(tr, ifold)]
        rows += [dict(repeat=rep, outer_fold=f, patient=lab.index[i], set="test", inner_fold=0) for i in te]
F = pd.DataFrame(rows); F.to_csv(os.path.join(O, "folds.tsv"), sep="\t", index=False)
print("patients", len(lab), "altered", int(lab.sum()), f"({lab.mean():.3f})", "| fold rows", len(F),
      "| test sizes", sorted(F[F.set == "test"].groupby(["repeat", "outer_fold"]).size().unique().tolist()))
