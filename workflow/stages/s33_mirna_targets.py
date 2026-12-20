# Historical v7 replay only. For new analyses use workflow/v116/mirna.py for matched Spearman denominators.
"""MicroRNA-target analysis (thesis v11, Chapter 3).
Targets: miRDB predictions (MSigDB C3 MIR:MIRDB; stage s33a), mapped from mature-microRNA set names to precursors by family and,
where given, precursor number; both arms are pooled. For every differentially abundant precursor (paired limma, FDR < 0.05,
|log2FC| >= 1) with targets:
1. Target shift: tumour-normal log2FC of predicted targets versus all other tested genes (Mann-Whitney).
2. Tumour-level anticorrelation (control: all other expressed genes; Fisher test of rho <= -0.3, targets vs non-targets): Spearman correlation of the precursor with each expressed target across the 329 three-view
   tumours; regulatory pairs = rho <= -0.3, BH FDR < 0.05 over all tested pairs, and opposite tumour-normal change (reciprocal DE).
Usage: python s33_mirna_targets.py <bench_data> <de_s18_dir> <mirdb_targets.tsv.gz> <out_dir>"""
import sys, os, re
import numpy as np, pandas as pd
from scipy.stats import mannwhitneyu, rankdata
from statsmodels.stats.multitest import multipletests
D, DE, T, O = sys.argv[1:5]; os.makedirs(O, exist_ok=True)
dr = pd.read_csv(os.path.join(DE, "paired_limma_trend_RNA.tsv"), sep="\t", index_col=0); dr.index = [i.split("|")[0] for i in dr.index]
dr = dr[~dr.index.duplicated()]
dm = pd.read_csv(os.path.join(DE, "paired_limma_trend_miRNA.tsv"), sep="\t", index_col=0)
sig = dm[(dm["adj.P.Val"] < 0.05) & (dm.logFC.abs() >= 1)]
G = pd.read_csv(T, sep="\t")
def tokens(name):
    out = []
    for t in re.split(r"_(?=MIR|LET_)", name):
        m = re.match(r"^(MIR|LET_)([0-9]+[A-Z]?)(?:_(\d+))?(?:_(3P|5P))?$", t)
        if m: out.append(("let" if m.group(1) == "LET_" else "mir", m.group(2).lower(), m.group(3)))
    return out
TOK = {n: tokens(n) for n in G.gs_name.unique()}
def precursor(p):
    m = re.match(r"^hsa-(mir|let)-([0-9]+[a-z]?)(?:-(\d+))?$", p)
    return (m.group(1), m.group(2), m.group(3)) if m else None
def targets(p):
    pp = precursor(p)
    if pp is None: return set()
    sets = [n for n, tl in TOK.items() if any(t[0] == pp[0] and t[1] == pp[1] and (t[2] is None or t[2] == pp[2]) for t in tl)]
    return set(G.gene_symbol[G.gs_name.isin(sets)])
R = pd.read_csv(os.path.join(D, "rna_log2rsem.tsv.gz"), sep="\t", index_col=0)
Mi = pd.read_csv(os.path.join(D, "mirna_log2.tsv.gz"), sep="\t", index_col=0)
pts = R.index.intersection(Mi.index); R, Mi = R.loc[pts], Mi.loc[pts]
R = R.loc[:, (R.mean() > 1) & (R.std() > 0)]
Rr = R.apply(rankdata); Rz = (Rr - Rr.mean()) / Rr.std()
shift, pairs, ctrl = [], [], []
for p, r in sig.iterrows():
    tg = targets(p)
    tde = dr.index.intersection(tg); ntde = dr.index.difference(tg)
    if len(tde) < 20 or p not in Mi.columns or Mi[p].std() == 0: continue
    u = mannwhitneyu(dr.loc[tde, "logFC"], dr.loc[ntde, "logFC"])
    shift.append((p, r.logFC, len(tde), dr.loc[tde, "logFC"].median() - dr.loc[ntde, "logFC"].median(), u.pvalue))
    mz = rankdata(Mi[p]); mz = (mz - mz.mean()) / mz.std()
    rho_all = pd.Series((Rz.values * mz[:, None]).sum(0) / (len(pts) - 1), index=R.columns)
    is_t = rho_all.index.isin(list(tg))
    a, b = int(((rho_all <= -0.3) & is_t).sum()), int(((rho_all > -0.3) & is_t).sum())
    c, d_ = int(((rho_all <= -0.3) & ~is_t).sum()), int(((rho_all > -0.3) & ~is_t).sum())
    from scipy.stats import fisher_exact
    orr, pf = fisher_exact([[a, b], [c, d_]])
    ctrl.append((p, r.logFC, is_t.sum(), a / max(a + b, 1), c / max(c + d_, 1), orr, pf, rho_all[is_t].median(), rho_all[~is_t].median()))
    for g, rh in rho_all[is_t].items(): pairs.append((p, g, rh, r.logFC, dr.logFC.get(g, np.nan), dr["adj.P.Val"].get(g, np.nan)))
S = pd.DataFrame(shift, columns=["mirna", "mirna_logFC", "n_targets", "median_shift", "p"]); S["q"] = multipletests(S.p, method="fdr_bh")[1]
S.to_csv(os.path.join(O, "mirna_target_shift.tsv"), sep="\t", index=False)
P = pd.DataFrame(pairs, columns=["mirna", "gene", "rho", "mirna_logFC", "gene_logFC", "gene_fdr"])
n = len(pts); t = P.rho * np.sqrt((n - 2) / (1 - P.rho ** 2)); from scipy.stats import t as tdist
P["p"] = 2 * tdist.sf(np.abs(t), n - 2); P["q"] = multipletests(P.p, method="fdr_bh")[1]
P["reciprocal"] = (np.sign(P.mirna_logFC) != np.sign(P.gene_logFC)) & (P.gene_logFC.abs() >= 1) & (P.gene_fdr < 0.05)
P["regulatory"] = (P.rho <= -0.3) & (P.q < 0.05) & P.reciprocal
P[P.regulatory].sort_values("rho").to_csv(os.path.join(O, "mirna_target_pairs.tsv"), sep="\t", index=False)
K = pd.DataFrame(ctrl, columns=["mirna", "mirna_logFC", "n_targets_expressed", "frac_target_rho_le_m03", "frac_nontarget_rho_le_m03", "OR", "p", "median_rho_targets", "median_rho_nontargets"])
K["q"] = multipletests(K.p, method="fdr_bh")[1]; K.to_csv(os.path.join(O, "mirna_target_control.tsv"), sep="\t", index=False)
print("control: miRNAs with OR>1", (K.OR > 1).sum(), "of", len(K), "| q<0.05 & OR>1", ((K.q < 0.05) & (K.OR > 1)).sum(), "| q<0.05 & OR<1", ((K.q < 0.05) & (K.OR < 1)).sum(),
      "| median target-minus-nontarget rho", round((K.median_rho_targets - K.median_rho_nontargets).median(), 4))
print(K.sort_values("p").head(8)[["mirna", "mirna_logFC", "n_targets_expressed", "frac_target_rho_le_m03", "frac_nontarget_rho_le_m03", "OR", "q"]].round(4).to_string())
up, dn = S[S.mirna_logFC > 0], S[S.mirna_logFC < 0]
print("DE precursors", len(sig), "with targets", len(S), "| up", len(up), "down", len(dn))
print("up: median shift", round(up.median_shift.median(), 3), "negative", (up.median_shift < 0).sum(), "sig q<0.05 negative", ((up.median_shift < 0) & (up.q < 0.05)).sum())
print("down: median shift", round(dn.median_shift.median(), 3), "positive", (dn.median_shift > 0).sum(), "sig q<0.05 positive", ((dn.median_shift > 0) & (dn.q < 0.05)).sum())
print("pairs tested", len(P), "frac rho<0", round((P.rho < 0).mean(), 3), "regulatory", P.regulatory.sum(), "miRNAs", P[P.regulatory].mirna.nunique(), "genes", P[P.regulatory].gene.nunique())
print(P[P.regulatory].sort_values("rho").head(12)[["mirna", "gene", "rho", "mirna_logFC", "gene_logFC"]].round(2).to_string())
print(S.sort_values("p").head(10).round(4).to_string())
