# Historical v7 replay only. For new analyses use workflow/v116/landscape.py for control-free summaries.
"""Per-sample methylome summaries (thesis v11.3) for all methylation-profiled eligible tumours and normals.
island_hyper: mean beta of CpG-island CpGs that gained methylation in tumours (paired DMPs, FDR < 0.05, delta beta >= 0.2);
opensea_hypo: mean beta of open-sea CpGs that lost methylation (FDR < 0.05, delta beta <= -0.2). Both sets come from the 40-pair
contrast; scores are descriptive summaries of how strongly each tumour carries the tumour-normal pattern.
Also writes beta-value densities (tumours, normals) for the density panel.
Usage: python s38_methylome_scores.py <benchmark_dir> <dmp_csv> <cpg_annotation.tsv> <tumour_annotation.tsv> <out_dir>"""
import sys, os
import numpy as np, pandas as pd
from scipy.stats import gaussian_kde
B, DMP, ANN, TA, O = sys.argv[1:6]
M = pd.read_csv(os.path.join(B, "methy"), sep=r"\s+", index_col=0); M.index = M.index.str.replace('"', "")
st = M.columns.str.split(".").str[3].str[:2]; pt = M.columns.str.replace(".", "-").str[:12]
A = pd.read_csv(TA, sep="\t", index_col=0)
keep = ((st == "01") & pt.isin(A.index)) | (st == "11"); M = M.loc[:, keep]; st, pt = st[keep], pt[keep]
d = pd.read_csv(DMP, index_col=0); ann = pd.read_csv(ANN, sep="\t").set_index("cpg")
isl = ann.Relation_to_Island.fillna("OpenSea").replace({"N_Shore": "Shore", "S_Shore": "Shore", "N_Shelf": "Shelf", "S_Shelf": "Shelf", "": "OpenSea"})
gain = d.index[(d["adj.P.Val"] < 0.05) & (d.delta_beta >= 0.2)]; lost = d.index[(d["adj.P.Val"] < 0.05) & (d.delta_beta <= -0.2)]
gi = [c for c in gain if isl.get(c) == "Island" and c in M.index]; lo = [c for c in lost if isl.get(c) == "OpenSea" and c in M.index]
S = pd.DataFrame({"patient": pt, "tissue": np.where(st == "01", "Tumour", "Normal"),
                  "island_hyper": M.loc[gi].mean().values, "opensea_hypo": M.loc[lo].mean().values, "mean_beta_all": M.mean().values})
S.to_csv(os.path.join(O, "methylome_scores.tsv"), sep="\t", index=False)
xs = np.linspace(0, 1, 201); rows = []
for t in ("Tumour", "Normal"):
    v = M.loc[:, (S.tissue == t).values].values.ravel(); v = v[np.isfinite(v)]
    rows.append(pd.DataFrame({"tissue": t, "beta": xs, "density": gaussian_kde(v[np.random.default_rng(1).choice(len(v), 200000, replace=False)])(xs)}))
pd.concat(rows).to_csv(os.path.join(O, "beta_density.tsv"), sep="\t", index=False)
print("CpGs", M.shape[0], "| tumours", int((S.tissue == "Tumour").sum()), "normals", int((S.tissue == "Normal").sum()),
      "| island gained CpGs", len(gi), "open-sea lost CpGs", len(lo))
print(S.groupby("tissue")[["island_hyper", "opensea_hypo", "mean_beta_all"]].median().round(3).to_string())
