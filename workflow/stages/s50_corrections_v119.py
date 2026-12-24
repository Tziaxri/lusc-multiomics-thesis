"""Further corrections and checks for thesis v11.9 (Sections 2.1, 3.4, 3.5, 4.2, 5.3 and 6.4). The v7 tables are left as they were.

1. MicroRNA target control. Stage s33 inflated every rank correlation by sqrt(n / (n - 1)), n = 329 (see s49). Unlike the pair list,
   the control test counts genes on both sides of rho = -0.3, so all correlations are recomputed here with matching standard
   deviations and the Fisher tests and BH adjustment are repeated.
2. Methylome summaries without the 65 SNP control probes: the beta-value densities of the 4,935 CpGs, the Spearman correlation of each
   MOFA2 factor with the three methylome summaries (mean beta over the 4,935 CpGs), and the island context of the 100 CpGs most
   correlated with each pole of factors 1-3.
3. Factor 2 by altered gene: mean difference from wild type in SD of the factor, with the Welch 95% CI.
4. Pack-years with and without the never-smokers, whom the cohort table counts as 0 pack-years.

Usage: python s50_corrections_v119.py <code_repo> <bench_data> <benchmark_dir> <clinical_file>"""
import os, re, sys
import numpy as np, pandas as pd
from scipy.stats import fisher_exact, gaussian_kde, rankdata, spearmanr, ttest_ind
from statsmodels.stats.multitest import multipletests

R, BD, LUNG, CLIN = sys.argv[1].rstrip("/") + "/", *sys.argv[2:5]
V = R + "results/v12/"; O = V + "robustness/corrections/"; os.makedirs(O, exist_ok=True)
rd = lambda p, **k: pd.read_csv(p, sep="\t", **k)
FACTORS = [f"Factor{i}" for i in range(1, 14)]

# 1 | microRNA target control -------------------------------------------------------------------------------------------------
def tokens(name):
    """Precursor family, number and copy named in an MSigDB miRDB set (same parsing as s33)."""
    m = [re.match(r"^(MIR|LET_)([0-9]+[A-Z]?)(?:_(\d+))?(?:_(3P|5P))?$", t) for t in re.split(r"_(?=MIR|LET_)", name)]
    return [("let" if k.group(1) == "LET_" else "mir", k.group(2).lower(), k.group(3)) for k in m if k]

G = rd(V + "mirdb_targets.tsv.gz"); SETS = G.groupby("gs_name").gene_symbol.apply(set); TOK = {s: tokens(s) for s in SETS.index}
def targets(p):
    fam, num, copy = re.match(r"^hsa-(mir|let)-([0-9]+[a-z]?)(?:-(\d+))?$", p).groups()
    return set().union(*[SETS[s] for s, tl in TOK.items() if any(t[0] == fam and t[1] == num and t[2] in (None, copy) for t in tl)])

X = rd(os.path.join(BD, "rna_log2rsem.tsv.gz"), index_col=0); Mi = rd(os.path.join(BD, "mirna_log2.tsv.gz"), index_col=0).loc[X.index]
X = X.loc[:, (X.mean() > 1) & (X.std() > 0)]; N = len(X); old = rd(V + "omics/mirna_target_control.tsv").set_index("mirna")
unit = lambda a: (a - a.mean(0)) / a.std(0)                       # population SD on both sides, so the mean product is Spearman's rho
RHO = unit(rankdata(X.values, axis=0)).T @ unit(rankdata(Mi[old.index].values, axis=0)) / N

def control(rho):
    rows = []
    for j, p in enumerate(old.index):
        r = rho[:, j]; t = X.columns.isin(targets(p)); hit = r <= -0.3
        a, b, c, d = (hit & t).sum(), (~hit & t).sum(), (hit & ~t).sum(), (~hit & ~t).sum(); o, pv = fisher_exact([[a, b], [c, d]])
        rows.append((p, old.mirna_logFC[p], t.sum(), a / (a + b), c / (c + d), o, pv, np.median(r[t]), np.median(r[~t])))
    K = pd.DataFrame(rows, columns=["mirna", *old.columns.drop("q")]).set_index("mirna"); K["q"] = multipletests(K.p, method="fdr_bh")[1]; return K

v7 = control(RHO * np.sqrt(N / (N - 1)))
tested = ["n_targets_expressed", "frac_target_rho_le_m03", "frac_nontarget_rho_le_m03", "OR", "p", "q"]; med = ["median_rho_targets", "median_rho_nontargets"]
# the odds ratio is undefined (NaN) in both tables for microRNAs without any gene at rho <= -0.3
assert np.allclose(v7[tested].astype(float), old[tested], rtol=0, atol=1e-9, equal_nan=True) and np.allclose(v7[med], old[med], rtol=0, atol=1e-5), "this code must reproduce the v7 table before it corrects it"
K = control(RHO); K.insert(5, "OR_v7", old.OR); K.insert(6, "q_v7", old.q); K.to_csv(O + "mirna_target_control.tsv", sep="\t", lineterminator="\n")

# 2 | methylome summaries without SNP control probes --------------------------------------------------------------------------
S = rd(V + "v113/methylome_scores.tsv"); T = rd(V + "v113/tumour_annotation.tsv", index_col=0)
M = pd.read_csv(os.path.join(LUNG, "methy"), sep=r"\s+", index_col=0); M.index = M.index.str.replace('"', ""); M.columns = M.columns.str.replace('"', "")
st, pt = M.columns.str.split(".").str[3].str[:2], M.columns.str.replace(".", "-").str[:12]
keep = ((st == "01") & pt.isin(T.index)) | (st == "11"); M = M.loc[:, keep]; tissue = np.where(st[keep] == "01", "Tumour", "Normal")
assert list(pt[keep]) == list(S.patient) and np.allclose(M.mean(), S.mean_beta_all), "same samples and values as s38"
snp = M.index.str.match(r"rs\d+$"); C = M[~snp]; grid = np.linspace(0, 1, 201); dens = []
for t in ("Tumour", "Normal"):
    v = C.loc[:, tissue == t].values.ravel(); v = v[np.isfinite(v)]
    dens.append(pd.DataFrame({"tissue": t, "beta": grid, "density": gaussian_kde(v[np.random.default_rng(1).choice(len(v), 200000, replace=False)])(grid)}))
pd.concat(dens).to_csv(O + "beta_density.tsv", sep="\t", lineterminator="\n", index=False, float_format="%.5f")
S["mean_beta_cpgs"] = C.mean().values; Tu = S[S.tissue == "Tumour"].set_index("patient"); F = T.loc[Tu.index, FACTORS]
rho = pd.DataFrame({f: {c: spearmanr(F[f], Tu[c])[0] for c in ("island_hyper", "opensea_hypo", "mean_beta_cpgs", "mean_beta_all")} for f in FACTORS})
rho.insert(0, "n_tumours", len(Tu)); rho.rename_axis("summary").to_csv(O + "mofa_methylation_rho.tsv", sep="\t", lineterminator="\n", float_format="%.4f")
W = rd(V + "v113/mofa_cpg_correlations.tsv.gz", index_col=0); W = W[~W.index.str.match(r"rs\d+$")]
sets = {"All CpGs": W.index} | {f"F{k} {s}": (W[f"Factor{k}"].nlargest(100) if s == "positive" else W[f"Factor{k}"].nsmallest(100)).index for k in (1, 2, 3) for s in ("positive", "negative")}
ctx = pd.DataFrame({s: W.context[i].value_counts() for s, i in sets.items()}).T[["Island", "Shore", "Shelf", "OpenSea"]].fillna(0).astype(int)
ctx.rename_axis("cpg_set").to_csv(O + "mofa_cpg_context.tsv", sep="\t", lineterminator="\n")

# 3 | factor 2 by altered gene ------------------------------------------------------------------------------------------------
L = rd(V + "nrf2_labels.tsv", index_col=0); L = L[L.nrf2_altered.notna()]; f2 = T.Factor2 / T.Factor2.std(); wt = f2[L.index[L.nrf2_altered.astype(float) == 0]]; rows = []
for g in ("NFE2L2", "KEAP1", "CUL3"):
    a = f2[L.index[L[f"{g}_alt"].astype(float) == 1]]; t = ttest_ind(a, wt, equal_var=False); ci = t.confidence_interval()
    rows.append((g, len(a), len(wt), a.mean() - wt.mean(), ci.low, ci.high, t.pvalue))
E = pd.DataFrame(rows, columns=["gene", "n_altered", "n_wild_type", "difference_sd", "lo", "hi", "p"]); E.to_csv(O + "factor2_by_gene.tsv", sep="\t", lineterminator="\n", index=False, float_format="%.6g")

# 4 | pack-years --------------------------------------------------------------------------------------------------------------
H = rd(V + "00_cohort/canonical_cohort.tsv").set_index("patient"); H = H[H.eligible.astype(bool) & H.os_valid.astype(bool)]
D = rd(CLIN, low_memory=False); D = D[D.sampleID.str[-2:] == "01"]; D.index = D.sampleID.str.replace(".", "-").str[:12]; D = D[~D.index.duplicated()]; rows = []
for name, idx in (("eligible, valid OS", H.index), ("three views, valid OS", H.index[H.complete.astype(bool)])):
    y = pd.to_numeric(D.number_pack_years_smoked.reindex(idx), errors="coerce"); never = pd.to_numeric(D.tobacco_smoking_history.reindex(idx), errors="coerce") == 1
    for rule, v in (("never-smokers as 0", y.mask(never & y.isna(), 0)), ("smokers with a recorded value", y[~never])):
        rows.append((name, rule, len(idx), int(never.sum()), v.median(), v.quantile(0.25), v.quantile(0.75), int(v.notna().sum())))
Y = pd.DataFrame(rows, columns=["cohort", "rule", "patients", "never_smokers", "median", "q1", "q3", "n_used"]); Y.to_csv(O + "pack_years.tsv", sep="\t", lineterminator="\n", index=False)

fam = [f"hsa-mir-{m}" for m in ("429", "200b", "200c", "141", "200a", "205")]
print(K.loc[fam, ["frac_target_rho_le_m03", "frac_nontarget_rho_le_m03", "OR_v7", "OR", "p", "q"]].round(4).to_string())
print("significant excess", int(((K.q < 0.05) & (K.OR > 1)).sum()), "of", len(K)); print(rho.round(2).to_string()); print(ctx.to_string()); print(E.round(3).to_string()); print(Y.to_string())
