"""Gene-factor correlations for MOFA2 factor annotation (thesis v11, Chapter 4).
The fitted MOFA2 model file of the thesis was not available, so factors are annotated by the Pearson correlation of each expressed
gene (mean log2 expression > 1, non-zero variance) with each factor score across the 494 eligible tumours.
Output: factor_gene_correlations.tsv (genes x Factor1..Factor13), the ranking used by s24 (fgsea) and fig_factor_genes.py.
Usage: python s25b_factor_gene_correlations.py <ws> <rna_parquet> <out_dir>"""
import sys, os
import numpy as np, pandas as pd
W, RNA, O = sys.argv[1:4]; os.makedirs(O, exist_ok=True)
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
X = pd.read_parquet(RNA); X.index = X.index.str.replace(".", "-").str[:12]
X = X.loc[sc.index]; X = X.loc[:, (X.std() > 0) & (X.mean() > 1)]
F = ov[[f"Factor{i}" for i in range(1, 14)]]
Xz = (X - X.mean()) / X.std(); Fz = (F - F.mean()) / F.std()
R = pd.DataFrame(Xz.T.values @ Fz.values / (len(X) - 1), index=X.columns, columns=F.columns)
R.index = [g.split("|")[0] for g in R.index]; R = R[~R.index.isin(["?"])]; R = R[~R.index.duplicated()]
R.to_csv(os.path.join(O, "factor_gene_correlations.tsv"), sep="\t"); print("genes", R.shape)
