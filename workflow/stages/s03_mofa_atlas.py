"""Stage 03 (code v7) - MOFA2 factor atlas (variance explained per view and seed stability) from the frozen fit.

Replaces the cached `mofa_factor_atlas.tsv` input of v6.3 with a table derived directly from the outputs of the
thesis MOFA2 fit (Tziaxri/msc_thesis@a2ca82ca, pipeline/node03a_mofa_fit.py; mofapy2, 10 seeds, best ELBO = seed 4):
  mofa_r2_union.tsv       per-factor R2 (%) per view            -> mrna, methylation, mirna (1 decimal, as printed)
  mofa_stability_union.tsv seeds matched with |r| >= 0.9 (n_above, of 9 alternative seeds) -> stable_seeds
                           minimum matched |r|                     -> minimum_seed_r
  node03a_summary.json    r2_total per view, iterations, active factors -> mofa_fit_summary.tsv
Usage: python s03_mofa_atlas.py <frozen_node03_dir> <out_dir>
"""
import sys, os, json
import pandas as pd

N3, O = sys.argv[1:3]; os.makedirs(O, exist_ok=True)
r2 = pd.read_csv(os.path.join(N3, "mofa_r2_union.tsv"), sep="\t", index_col=0)
st = pd.read_csv(os.path.join(N3, "mofa_stability_union.tsv"), sep="\t").set_index("factor")
A = pd.DataFrame({"factor": range(1, r2.shape[1] + 1)})
for view, col in (("mRNA", "mrna"), ("methylation", "methylation"), ("miRNA", "mirna")):
    A[col] = r2.loc[view].values.round(1)
A["minimum_seed_r"] = st.loc[A.factor, "min_abs_r"].values.round(2)
A["stable_seeds"] = st.loc[A.factor, "n_above"].values.astype(int)
A.to_csv(os.path.join(O, "mofa_factor_atlas.tsv"), sep="\t", index=False)
S = json.load(open(os.path.join(N3, "node03a_summary.json")))
u = S["designs"]["union"]
runs = pd.read_csv(os.path.join(N3, "mofa_runs_union.tsv"), sep="\t")
summ = pd.DataFrame([
    ("initial_factors", S["num_factors"]), ("drop_factor_threshold", S["drop_factor_threshold"]),
    ("convergence_mode", S["convergence_mode"]), ("maxiter", S["maxiter"]), ("scale_views", S["scale_views"]),
    ("seeds", len(S["seeds"])), ("best_seed", u["best_seed"]), ("active_factors_best", u["factors"]),
    ("active_factors_min", int(runs.factors.min())), ("active_factors_max", int(runs.factors.max())),
    ("iterations_min", int(runs.iterations.min())), ("iterations_max", int(runs.iterations.max())),
    ("all_converged", bool(runs.converged.all())),
    ("r2_total_mRNA", round(u["r2_total"]["mRNA"], 4)), ("r2_total_methylation", round(u["r2_total"]["methylation"], 4)),
    ("r2_total_miRNA", round(u["r2_total"]["miRNA"], 4)),
    ("n_samples", u["n_samples"]), ("n_mRNA", u["n_samples_per_view"]["mRNA"]),
    ("n_methylation", u["n_samples_per_view"]["methylation"]), ("n_miRNA", u["n_samples_per_view"]["miRNA"]),
    ("features_mRNA", u["n_features"]["mRNA"]), ("features_methylation", u["n_features"]["methylation"]),
    ("features_miRNA", u["n_features"]["miRNA"]), ("factors_9of9", int((A.stable_seeds == 9).sum()))],
    columns=["quantity", "value"])
summ.to_csv(os.path.join(O, "mofa_fit_summary.tsv"), sep="\t", index=False)
print(summ.to_string(index=False))
