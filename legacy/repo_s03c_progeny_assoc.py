# LEGACY (code v7): Ported from Tziaxri/tcga-lusc-multiomics; imports lusc_common, which is not part of this repository, so it cannot run here. The thesis PROGENy activities come from msc_thesis node02 (tcga.tsv PROGENy_* columns) and fig_progeny.py. Not run by run_v12.sh.
"""Step 3c - PROGENy pathway activity: what the footprints say.

PROGENy (Schubert et al., Nat Commun 2018) scores the activity of 14 signalling
pathways from the *downstream* transcriptional consequences of perturbing them,
rather than from the expression of the pathway members themselves. The activity
matrix is computed by ``code/R/s03c_progeny.R`` with the authors' own model
weights and their own linear model, validated against the fixture that ships
with the package; this step only relates the resulting activities to phenotype.

Five questions, each with BH correction across the 14 pathways:
  1. which pathways are rewired in tumour relative to matched normal lung;
  2. which separate the two multi-omics subtypes S1 / S2 - an orthogonal test of
     the "S1 is tumour-intrinsic, S2 is stroma- and immune-rich" reading, because
     PROGENy never sees the composition scores;
  3. which distinguish the four canonical expression classes;
  4. how activity tracks the co-expression module eigengenes and the composition
     confounders (purity, stroma, immune);
  5. whether any activity carries prognostic information on its own.
"""
from __future__ import annotations
import os
os.environ["JOBLIB_MULTIPROCESSING"] = "0"
import sys, pickle, warnings
import numpy as np
import pandas as pd
from scipy import stats
from lifelines import CoxPHFitter

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lusc_common import RES, INT, ensure, bh_fdr

warnings.filterwarnings("ignore")
OUT, = ensure("results/03_rna_functional")

ACT = os.path.join(OUT, "progeny_pathway_activity.tsv")
if not os.path.exists(ACT):
    sys.exit("run code/R/s03c_progeny.R first (it writes progeny_pathway_activity.tsv)")
act = pd.read_csv(ACT, sep="\t", index_col=0)
PW = list(act.columns)

I1 = pickle.load(open(os.path.join(INT, "01_cohort.pkl"), "rb"))
I3 = pickle.load(open(os.path.join(INT, "03_functional.pkl"), "rb"))
I8 = pickle.load(open(os.path.join(INT, "08_subtypes.pkl"), "rb"))
man = I1["manifest"]
man = man[man.layer == "RNA"].set_index("sample_id")
act = act.reindex(man.index.intersection(act.index))
tissue = man.reindex(act.index).tissue
patient = man.reindex(act.index).patient
print(f"activity: {act.shape[0]} samples x {act.shape[1]} pathways "
      f"({(tissue == 'Tumour').sum()} tumour / {(tissue == 'Normal').sum()} normal)")


def cliffs_delta(a, b):
    """Rank-biserial / Cliff's delta from the Mann-Whitney U (ties handled)."""
    a, b = np.asarray(a, float), np.asarray(b, float)
    u = stats.mannwhitneyu(a, b, alternative="two-sided").statistic
    return 2.0 * u / (len(a) * len(b)) - 1.0


# ------------------------------------------------- 1. tumour vs normal ----
pairs = (pd.DataFrame({"patient": patient, "tissue": tissue})
         .pivot_table(index="patient", columns="tissue", aggfunc="size")
         .fillna(0))
paired_pts = pairs.index[(pairs.get("Tumour", 0) > 0) & (pairs.get("Normal", 0) > 0)]
tmap = {p: act.index[(patient == p) & (tissue == "Tumour")][0] for p in paired_pts}
nmap = {p: act.index[(patient == p) & (tissue == "Normal")][0] for p in paired_pts}
rows = []
for pw in PW:
    t = act.loc[[tmap[p] for p in paired_pts], pw].to_numpy()
    n = act.loc[[nmap[p] for p in paired_pts], pw].to_numpy()
    w = stats.wilcoxon(t, n, alternative="two-sided")
    allt = act.loc[tissue == "Tumour", pw]
    alln = act.loc[tissue == "Normal", pw]
    rows.append(dict(pathway=pw, n_pairs=len(paired_pts),
                     mean_tumour=allt.mean(), mean_normal=alln.mean(),
                     delta_paired=float(np.mean(t - n)), wilcoxon_p=w.pvalue,
                     cliffs_delta=cliffs_delta(allt, alln)))
tn = pd.DataFrame(rows)
tn["fdr"] = bh_fdr(tn.wilcoxon_p.to_numpy())
tn = tn.sort_values("delta_paired", ascending=False).reset_index(drop=True)
print(f"tumour vs normal ({len(paired_pts)} pairs): "
      f"{(tn.fdr < 0.05).sum()}/{len(PW)} pathways shifted at FDR 5%")

# ----------------------------------------------------- 2. S1 vs S2 ----
grp = I8["grp"]                                   # patient barcode -> S1 / S2
tum = act.loc[tissue == "Tumour"].copy()
tum.index = [p.replace(".", "-")[:12] for p in tum.index]
tum = tum[~tum.index.duplicated()]
g = grp.reindex(tum.index).dropna()
rows = []
for pw in PW:
    a = tum.loc[g.index[g == "S1"], pw].dropna()
    b = tum.loc[g.index[g == "S2"], pw].dropna()
    rows.append(dict(pathway=pw, n_S1=len(a), n_S2=len(b),
                     mean_S1=a.mean(), mean_S2=b.mean(), diff=a.mean() - b.mean(),
                     mwu_p=stats.mannwhitneyu(a, b, alternative="two-sided").pvalue,
                     cliffs_delta=cliffs_delta(a, b)))
sub = pd.DataFrame(rows)
sub["fdr"] = bh_fdr(sub.mwu_p.to_numpy())
sub = sub.sort_values("diff").reset_index(drop=True)
print(f"S1 vs S2: {(sub.fdr < 0.05).sum()}/{len(PW)} pathways differ at FDR 5%")

# -------------------------------------------- 3. four expression classes ----
es = I8["expr_sub"]
cls = es.lusc_class.reindex(tum.index).dropna()
rows = []
for pw in PW:
    groups = [tum.loc[cls.index[cls == c], pw].dropna().to_numpy()
              for c in sorted(cls.unique())]
    h = stats.kruskal(*groups)
    r = dict(pathway=pw, kruskal_H=h.statistic, kruskal_p=h.pvalue)
    for c in sorted(cls.unique()):
        r[f"mean_{c}"] = tum.loc[cls.index[cls == c], pw].mean()
    rows.append(r)
four = pd.DataFrame(rows)
four["fdr"] = bh_fdr(four.kruskal_p.to_numpy())
four = four.sort_values("kruskal_p").reset_index(drop=True)
print(f"four-class: {(four.fdr < 0.05).sum()}/{len(PW)} pathways differ at FDR 5%")

# ---------------------------------- 4. modules and composition covariates ----
ME = I3["ME"].copy()
ME.index = [p.replace(".", "-")[:12] for p in ME.index]
ME = ME[~ME.index.duplicated()]
lab = dict(zip(pd.read_csv(os.path.join(OUT, "wgcna_module_summary.tsv"), sep="\t").module,
               pd.read_csv(os.path.join(OUT, "wgcna_module_summary.tsv"), sep="\t").label))
SHORT = {1: "M1 immune", 2: "M2 matrix/EMT", 3: "M3 alveolar", 4: "M4 ciliated",
         5: "M5 squamous", 6: "M6 cornified", 7: "M7 NFE2L2"}
ph = I8["pheno"]
cov = pd.DataFrame({"Tumour purity (proxy)": ph.purity_proxy,
                    "Stromal score": ph.stromal_score,
                    "Immune score": ph.immune_score})
X = ME.rename(columns={f"ME{i}": SHORT[i] for i in SHORT}).join(cov, how="inner")
common = tum.index.intersection(X.index)
rows = []
for pw in PW:
    for tr in X.columns:
        a, b = tum.loc[common, pw], X.loc[common, tr]
        ok = a.notna() & b.notna()
        rho, p = stats.spearmanr(a[ok], b[ok])
        rows.append(dict(pathway=pw, trait=tr, n=int(ok.sum()), rho=rho, p=p))
mt = pd.DataFrame(rows)
mt["fdr"] = bh_fdr(mt.p.to_numpy())
print(f"activity vs modules/composition: {(mt.fdr < 0.05).sum()}/{len(mt)} "
      f"correlations at FDR 5% (|rho| max {mt.rho.abs().max():.2f})")

# --------------------------------- 4b. subtype contrast, purity-adjusted ----
# Several footprints are strongly anti-correlated with tumour purity, and the two
# subtypes differ in purity, so the raw S1/S2 contrast is partly a composition
# contrast. An OLS of activity on subtype with purity as a covariate asks which
# differences remain at matched purity.
import statsmodels.api as sm
rows = []
for pw in PW:
    df = pd.DataFrame({"y": tum[pw], "S2": (grp == "S2").astype(float),
                       "purity": ph.purity_proxy}).dropna()
    m = sm.OLS(df.y, sm.add_constant(df[["S2", "purity"]])).fit()
    m0 = sm.OLS(df.y, sm.add_constant(df[["S2"]])).fit()
    rows.append(dict(pathway=pw, n=len(df),
                     beta_S2_unadjusted=float(m0.params["S2"]),
                     p_unadjusted=float(m0.pvalues["S2"]),
                     beta_S2_adjusted=float(m.params["S2"]),
                     p_adjusted=float(m.pvalues["S2"]),
                     beta_purity=float(m.params["purity"])))
adj = pd.DataFrame(rows)
adj["fdr_unadjusted"] = bh_fdr(adj.p_unadjusted.to_numpy())
adj["fdr_adjusted"] = bh_fdr(adj.p_adjusted.to_numpy())
adj["attenuation"] = 1 - (adj.beta_S2_adjusted / adj.beta_S2_unadjusted)
adj = adj.sort_values("beta_S2_adjusted", ascending=False).reset_index(drop=True)
n_raw, n_adj = int((adj.fdr_unadjusted < 0.05).sum()), int((adj.fdr_adjusted < 0.05).sum())
print(f"S1/S2 contrast at matched purity: {n_adj}/{len(PW)} survive "
      f"(vs {n_raw}/{len(PW)} unadjusted)")

# ------------------------------------------------------- 5. survival ----
surv = ph[["os_time", "os_event"]].dropna()
rows = []
for pw in PW:
    df = pd.DataFrame({"t": surv.os_time, "e": surv.os_event,
                       "x": tum[pw].reindex(surv.index)}).dropna()
    df["x"] = (df.x - df.x.mean()) / df.x.std(ddof=1)
    cph = CoxPHFitter().fit(df, "t", "e")
    rows.append(dict(pathway=pw, n=len(df), n_events=int(df.e.sum()),
                     hr_per_sd=float(np.exp(cph.params_["x"])),
                     ci_low=float(np.exp(cph.confidence_intervals_.iloc[0, 0])),
                     ci_high=float(np.exp(cph.confidence_intervals_.iloc[0, 1])),
                     p=float(cph.summary.loc["x", "p"])))
cox = pd.DataFrame(rows)
cox["fdr"] = bh_fdr(cox.p.to_numpy())
cox = cox.sort_values("p").reset_index(drop=True)
print(f"survival: {(cox.fdr < 0.05).sum()}/{len(PW)} pathways prognostic at FDR 5% "
      f"(best raw p {cox.p.min():.3g})")

# ----------------------------------------------------------- outputs ----
for name, df in [("progeny_tumour_normal", tn), ("progeny_subtype", sub),
                 ("progeny_four_class", four), ("progeny_trait_correlation", mt),
                 ("progeny_subtype_purity_adjusted", adj), ("progeny_survival", cox)]:
    df.to_csv(os.path.join(OUT, f"{name}.tsv"), sep="\t", index=False,
              float_format="%.6g")
pickle.dump(dict(act=act, tum=tum, tissue=tissue, patient=patient, grp=g, cls=cls,
                 tn=tn, sub=sub, four=four, mt=mt, adj=adj, cox=cox, X=X.loc[common],
                 paired=(tmap, nmap),
                 fixture=pd.read_csv(os.path.join(OUT, "progeny_fixture_check.tsv"),
                                     sep="\t")),
            open(os.path.join(INT, "03c_progeny.pkl"), "wb"))
print("wrote 6 tables and interim/03c_progeny.pkl")
