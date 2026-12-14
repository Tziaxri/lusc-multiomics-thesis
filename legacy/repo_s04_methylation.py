# LEGACY (code v7): Ported from Tziaxri/tcga-lusc-multiomics; imports lusc_common, which is not part of this repository, so it cannot run here. The thesis paired methylation table is data/frozen/analysis_mofa/DMP_tumour_vs_normal_paired_limma.csv (legacy/upstream_analysis_mofa_04_methylation.py). Not run by run_v12.sh.
"""Step 4 - methylome layer.

The matrix is the 5,000 most-variable-CpG subset distributed with the Rappoport-Shamir
benchmark, not the full 450k array. Two consequences are enforced throughout:
  * no DMR-level inference is attempted (probes are not contiguous);
  * genomic-context enrichment is tested against the 5,000-probe subset as background,
    with the full-array frequencies reported alongside so the selection bias is visible.
"""
from __future__ import annotations
import os, sys, pickle, warnings
import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from lusc_common import RES, INT, SEED, ensure, barcode_parts, load_raw, collapse_to_symbol

warnings.filterwarnings("ignore")
OUT, = ensure("results/04_methylation")
FDR_CUT, DB_CUT = 0.05, 0.20

def bh(p):
    p = np.asarray(p, float); out = np.ones_like(p); ok = np.isfinite(p)
    if ok.sum(): out[ok] = multipletests(p[ok], method="fdr_bh")[1]
    return out

D = load_raw()
beta = D["methy"]
pat, typ = barcode_parts(beta.columns)
tis = np.where(typ == "01", "Tumour", "Normal")
bc = beta.clip(0.001, 0.999)
M = np.log2(bc / (1 - bc))
print(f"probes {beta.shape[0]} | tumour {(tis=='Tumour').sum()} normal {(tis=='Normal').sum()}")

ann = pd.read_csv(os.path.join(OUT, "probe_annotation_450k.tsv"), sep="\t", low_memory=False)
ann = ann.set_index("probe").reindex(beta.index)
bg_array = pd.read_csv(os.path.join(OUT, "array_background_island_context.tsv"), sep="\t")

# ------------------------------------------------------------ paired DMP -----
paired = sorted(set(pat[tis == "Tumour"]) & set(pat[tis == "Normal"]))
tc = [beta.columns[(pat == p) & (tis == "Tumour")][0] for p in paired]
nc = [beta.columns[(pat == p) & (tis == "Normal")][0] for p in paired]
print(f"matched pairs: {len(paired)}")
Mt, Mn = M[tc].to_numpy(), M[nc].to_numpy()
Bt, Bn = beta[tc].to_numpy(), beta[nc].to_numpy()
dM, dB = Mt - Mn, Bt - Bn

t_stat, t_p = stats.ttest_rel(Mt, Mn, axis=1)
w_p = np.array([stats.wilcoxon(d)[1] if not np.allclose(d, 0) else 1.0 for d in dM])
uT, uN = M.loc[:, tis == "Tumour"].to_numpy(), M.loc[:, tis == "Normal"].to_numpy()
u_stat, u_p = stats.mannwhitneyu(uT, uN, axis=1, alternative="two-sided")

dmp = pd.DataFrame({
    "probe": beta.index,
    "delta_beta": dB.mean(axis=1), "delta_M": dM.mean(axis=1),
    "t_stat": t_stat, "p_paired_t": t_p, "fdr_paired_t": bh(t_p),
    "p_paired_wilcoxon": w_p, "fdr_paired_wilcoxon": bh(w_p),
    "p_unpaired": u_p, "fdr_unpaired": bh(u_p),
    "mean_beta_tumour": beta.loc[:, tis == "Tumour"].mean(axis=1).to_numpy(),
    "mean_beta_normal": beta.loc[:, tis == "Normal"].mean(axis=1).to_numpy(),
    "pct_pairs_hyper": (dB > 0).mean(axis=1),
})
for c in ["chr", "pos", "Relation_to_Island", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "Type"]:
    dmp[c] = ann[c].to_numpy() if c in ann.columns else np.nan
dmp["significant"] = ((dmp.fdr_paired_t < FDR_CUT) & (dmp.fdr_paired_wilcoxon < FDR_CUT)
                      & (dmp.delta_beta.abs() > DB_CUT))
dmp["direction"] = np.where(dmp.delta_beta > 0, "Hyper", "Hypo")
dmp = dmp.sort_values("p_paired_t")
dmp.to_csv(os.path.join(OUT, "dmp_tumour_vs_normal_paired.tsv.gz"), sep="\t", index=False)
sig = dmp[dmp.significant]
print(f"significant DMPs: {len(sig)} (hyper {(sig.direction=='Hyper').sum()} / hypo {(sig.direction=='Hypo').sum()})")

# ------------------------------------------------- genomic context enrichment -
def enrich(labels, universe_labels, tested, name):
    rows = []
    for lev in sorted(set(universe_labels.dropna())):
        a = int((labels == lev).sum()); b = int(len(labels) - a)
        c = int((universe_labels == lev).sum() - a); d = int(len(universe_labels) - a - b - c)
        orr, p = stats.fisher_exact([[a, b], [c, d]])
        rows.append({"axis": name, "level": lev, "n_in_set": a, "n_in_background": int((universe_labels == lev).sum()),
                     "pct_in_set": 100 * a / max(1, len(labels)),
                     "pct_in_background": 100 * (universe_labels == lev).sum() / len(universe_labels),
                     "odds_ratio": orr, "p_value": p, "comparison": tested})
    return pd.DataFrame(rows)

parts = []
for direction in ["Hyper", "Hypo"]:
    s = sig[sig.direction == direction]
    parts.append(enrich(s.Relation_to_Island, dmp.Relation_to_Island, f"{direction} vs 5k subset", "CpG island context"))
    parts[-1]["direction"] = direction
    reg_set = s.UCSC_RefGene_Group.fillna("").str.split(";").str[0].replace("", np.nan)
    reg_bg = dmp.UCSC_RefGene_Group.fillna("").str.split(";").str[0].replace("", np.nan)
    e = enrich(reg_set, reg_bg, f"{direction} vs 5k subset", "Gene region")
    e["direction"] = direction
    parts.append(e)
ctx = pd.concat(parts, ignore_index=True)
ctx["fdr"] = bh(ctx.p_value)
# the selection bias of the 5,000-probe subset relative to the full array
bg_array["pct_full_array"] = 100 * bg_array.n_full_array / bg_array.n_full_array.sum()
sub_ctx = (dmp.Relation_to_Island.value_counts(normalize=True) * 100).rename("pct_5k_subset")
bias = bg_array.set_index("context").join(sub_ctx).reset_index()
bias.to_csv(os.path.join(OUT, "probe_subset_selection_bias.tsv"), sep="\t", index=False)
ctx.to_csv(os.path.join(OUT, "dmp_context_enrichment.tsv"), sep="\t", index=False)
print("\nsubset vs array island content:\n", bias.to_string(index=False))

# --------------------------------------------------- per-tumour methylation indices
isl = ann.Relation_to_Island.to_numpy()
hyper_island = dmp.probe[(dmp.direction == "Hyper") & dmp.significant & (dmp.Relation_to_Island == "Island")]
opensea = beta.index[isl == "OpenSea"]
idx = pd.DataFrame({
    "sample_id": beta.columns, "patient": pat, "tissue": tis,
    "cimp_index": beta.loc[hyper_island].mean(axis=0).to_numpy(),
    "opensea_index": beta.loc[opensea].mean(axis=0).to_numpy(),
    "island_index": beta.loc[isl == "Island"].mean(axis=0).to_numpy(),
    "global_mean_beta": beta.mean(axis=0).to_numpy(),
})
idx.to_csv(os.path.join(OUT, "methylation_indices.tsv"), sep="\t", index=False)
tt = idx[idx.tissue == "Tumour"]; nn = idx[idx.tissue == "Normal"]
print(f"\nCIMP index tumour {tt.cimp_index.mean():.3f} vs normal {nn.cimp_index.mean():.3f} "
      f"(MWU p={stats.mannwhitneyu(tt.cimp_index, nn.cimp_index)[1]:.2e})")
print(f"open-sea index tumour {tt.opensea_index.mean():.3f} vs normal {nn.opensea_index.mean():.3f} "
      f"(MWU p={stats.mannwhitneyu(tt.opensea_index, nn.opensea_index)[1]:.2e})")
print(f"CIMP vs open-sea across tumours: Spearman rho={stats.spearmanr(tt.cimp_index, tt.opensea_index).statistic:.3f}")

# ------------------------------------------- cis methylation-expression coupling
expr = collapse_to_symbol(D["exp"])
epat, etyp = barcode_parts(expr.columns)
etum = {p: c for p, c, t in zip(epat, expr.columns, etyp) if t == "01"}
mtum = {p: c for p, c, t in zip(pat, beta.columns, typ) if t == "01"}
shared = sorted(set(etum) & set(mtum))
print(f"\ntumours with both RNA and methylation: {len(shared)}")
E = np.log2(expr[[etum[p] for p in shared]] + 1.0)
B = beta[[mtum[p] for p in shared]]

pg = (ann.UCSC_RefGene_Name.fillna("").str.split(";")
        .explode().rename("gene").reset_index().rename(columns={"index": "probe"}))
pg["region"] = (ann.UCSC_RefGene_Group.fillna("").str.split(";").explode().values)
pg = pg[(pg.gene != "") & pg.gene.isin(E.index)].drop_duplicates(["probe", "gene", "region"])
pg.to_csv(os.path.join(OUT, "probe_gene_region_map.tsv.gz"), sep="\t", index=False)
PROMOTER = {"TSS1500", "TSS200", "5'UTR", "1stExon"}
print(f"probe-gene links: {len(pg)} | genes testable: {pg.gene.nunique()} | "
      f"promoter links: {pg.region.isin(PROMOTER).sum()}")

uniq = pg.drop_duplicates(["probe", "gene"])
Bv = B.loc[uniq.probe].to_numpy()
Ev = E.loc[uniq.gene].to_numpy()
rho = np.array([stats.spearmanr(Bv[i], Ev[i]).statistic for i in range(len(uniq))])
n = Bv.shape[1]
tstat = rho * np.sqrt((n - 2) / np.clip(1 - rho ** 2, 1e-12, None))
pv = 2 * stats.t.sf(np.abs(tstat), n - 2)
cis = uniq.assign(rho=rho, p_value=pv, fdr=bh(pv))
cis = cis.merge(dmp[["probe", "delta_beta", "significant", "direction"]], on="probe", how="left")
cis["is_promoter"] = cis.region.isin(PROMOTER)
cis.to_csv(os.path.join(OUT, "cis_methylation_expression.tsv.gz"), sep="\t", index=False)
print(f"cis pairs tested: {len(cis)} | FDR<0.05: {(cis.fdr<0.05).sum()} | "
      f"negative & FDR<0.05: {((cis.fdr<0.05)&(cis.rho<0)).sum()}")

# ------------------------------------------- epigenetic silencing / activation
de_path = os.path.join(RES, "02_rna_de", "de_tumour_vs_normal.tsv.gz")
if os.path.exists(de_path):
    de = pd.read_csv(de_path, sep="\t")
    dn = set(de.gene[de.robust & (de.direction == "Down")])
    up = set(de.gene[de.robust & (de.direction == "Up")])
    sil = cis[(cis.is_promoter) & (cis.direction == "Hyper") & (cis.significant)
              & (cis.fdr < FDR_CUT) & (cis.rho < -0.3) & (cis.gene.isin(dn))]
    act = cis[(cis.is_promoter) & (cis.direction == "Hypo") & (cis.significant)
              & (cis.fdr < FDR_CUT) & (cis.rho < -0.3) & (cis.gene.isin(up))]
    sil = sil.merge(de[["gene", "mean_lfc", "fdr_deseq2"]], on="gene", how="left").sort_values("rho")
    act = act.merge(de[["gene", "mean_lfc", "fdr_deseq2"]], on="gene", how="left").sort_values("rho")
    sil.to_csv(os.path.join(OUT, "epigenetic_silencing_candidates.tsv"), sep="\t", index=False)
    act.to_csv(os.path.join(OUT, "epigenetic_activation_candidates.tsv"), sep="\t", index=False)
    print(f"\nepigenetically silenced candidate genes: {sil.gene.nunique()} "
          f"(from {len(sil)} promoter probes)")
    print("top silenced:", ", ".join(sil.drop_duplicates('gene').head(12).gene))
    print(f"epigenetically activated candidate genes: {act.gene.nunique()}")
else:
    print("\n[skip] DE results not present yet - rerun after step 2 for silencing candidates")

with open(os.path.join(INT, "04_methylation.pkl"), "wb") as fh:
    pickle.dump({"dmp": dmp, "ctx": ctx, "idx": idx, "cis": cis, "ann": ann,
                 "paired": paired, "shared_tumours": shared}, fh, protocol=4)
M.to_pickle(os.path.join(INT, "methy_M.pkl"))
