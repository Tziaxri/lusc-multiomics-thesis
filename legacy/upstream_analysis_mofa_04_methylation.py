# %% [markdown]
# ## 4. DNA methylation layer
#
# > **Background: DNA methylation in cancer.** In human somatic cells, methyl groups are added to cytosines in **CpG
# > dinucleotides**. Most CpGs in the genome are methylated, except those clustered in **CpG islands (CGIs)**: ~1 kb,
# > CpG-rich regions at ~60% of gene promoters, normally unmethylated, which keeps the gene available for transcription.
# > Methylation of a promoter CGI is a stable mechanism of **gene silencing**. Cancer genomes show two coupled changes
# > (Baylin & Jones 2011):
# > 1. **focal hypermethylation** of promoter CGIs, often at Polycomb-target developmental genes and tumour suppressors;
# > 2. **global hypomethylation** of CpG-poor "open-sea" regions, partially methylated domains and gene bodies, which
# >    promotes genomic instability.
# >
# > CGI **shores** (≤ 2 kb from an island) and **shelves** (2–4 kb) are where much tissue- and cancer-specific variation
# > occurs. In gene **bodies**, methylation tends to correlate *positively* with expression.
# >
# > The Illumina 450K array reports, for each CpG, **β = M/(M + U + α)**, the fraction of methylated signal (0–1),
# > which is intuitive but heteroscedastic (variance compressed near 0 and 1). For statistics we use the logit
# > transform **M-value = log2(β/(1−β))**, which is approximately homoscedastic (Du et al., *BMC Bioinformatics* 2010).
# > β is reported for effect sizes (Δβ).
# >
# > **Probe annotation and masking** follow Zhou, Laird & Shen (*NAR* 2017; github.com/zhou-lab/InfiniumAnnotationV1):
# > hg38 coordinates, GENCODE v36 genes, CGI context, and the `MASK_general` recommendation, which flags probes affected by
# > SNPs, cross-hybridisation or poor mapping. Sex-chromosome probes are removed to avoid X-inactivation and sex effects.

# %%
man36 = pd.read_csv(REF / "HM450.hg38.manifest.gencode.v36.tsv.gz", sep="\t", usecols=["CpG_chrm", "CpG_beg", "probeID", "geneNames",
                    "transcriptTypes", "distToTSS", "CGI", "CGIposition"], low_memory=False)
mask = pd.read_csv(REF / "HM450.hg38.mask.tsv.gz", sep="\t", usecols=["Probe_ID", "M_general"])
man36 = man36.merge(mask.rename(columns={"Probe_ID": "probeID"}), on="probeID", how="left")
man36["context"] = man36.CGIposition.fillna("OpenSea").str.replace(r"^[NS]_", "", regex=True)

def nearest_gene(names, dists):
    if not isinstance(names, str) or not isinstance(dists, str):
        return pd.Series([np.nan, np.nan])
    n, d = names.split(";"), [float(x) for x in dists.split(";")]
    i = int(np.argmin(np.abs(d)))
    return pd.Series([n[i], d[i]])

cpg = man36.set_index("probeID").reindex(met_raw.index)
cpg[["gene", "dist_tss"]] = cpg.apply(lambda r: nearest_gene(r.geneNames, r.distToTSS), axis=1)
cpg["region"] = np.where(cpg.gene.isna(), "Intergenic", np.where(cpg.dist_tss.between(-1500, 500), "Promoter", "Gene body"))
cpg["masked"] = cpg.M_general.astype(str).str.upper().eq("TRUE")
cpg["sexchr"] = cpg.CpG_chrm.isin(["chrX", "chrY"])
cpg["keep"] = ~cpg.masked & ~cpg.sexchr & cpg.CpG_chrm.notna()
print(f"probes: {len(cpg)} | MASK_general: {cpg.masked.sum()} | chrX/Y: {cpg.sexchr.sum()} | unmapped: {cpg.CpG_chrm.isna().sum()} "
      f"| retained: {cpg.keep.sum()}")

# How representative are the benchmark's 5,000 probes? Compare their genomic context with the whole (masked, autosomal) array.
arr = man36[~man36.M_general.astype(str).str.upper().eq("TRUE") & ~man36.CpG_chrm.isin(["chrX", "chrY"]) & man36.CpG_chrm.notna()]
comp = pd.DataFrame({"450K array (%)": arr.context.value_counts(normalize=True) * 100,
                     "benchmark 5,000 (%)": cpg[cpg.keep].context.value_counts(normalize=True) * 100}).round(1)
display(comp)
del man36; gc.collect()

del arr, mask; gc.collect()
met = met_raw.loc[cpg.index[cpg.keep]]
met_samples = samples.query("layer=='Methylation'").set_index("sample")
M_all = np.log2(met.clip(1e-3, 1 - 1e-3) / (1 - met.clip(1e-3, 1 - 1e-3)))
T_met = met_samples.index[met_samples.tissue == "Tumour"]; N_met = met_samples.index[met_samples.tissue == "Normal"]
beta_T = met[T_met]; beta_T.columns = beta_T.columns.str.slice(0, 12)
M_T = M_all[T_met]; M_T.columns = M_T.columns.str.slice(0, 12)
print(f"tumour SD of β: median {beta_T.std(axis=1).median():.3f} (IQR {beta_T.std(axis=1).quantile(.25):.3f}–{beta_T.std(axis=1).quantile(.75):.3f})")

# %% [markdown]
# **Interpretation (probe set).** After masking (92 probes) and removing sex chromosomes (296), 4,621 autosomal CpGs
# remain. Relative to the whole array they are **enriched for CpG islands** (46% vs 31%) and depleted of open-sea (26%
# vs 36%) and shelf probes. They are also exceptionally variable: the median tumour SD of β is 0.24, whereas most 450K
# probes vary by only a few percent. This fits a **variance-based pre-selection** that favours CpGs with frequent,
# tumour-specific changes, above all CGIs hypermethylated in subsets of tumours. Two consequences follow. The layer is
# well suited to *inter-tumour* heterogeneity, which is the goal of MOFA. But proportions computed on it (e.g. the
# fraction of CpGs that are differentially methylated) are inflated by design and do not describe the whole genome.

# %% [markdown]
# ### 4.1 QC: β distributions and global structure

# %%
pca_m = PCA(n_components=10, random_state=SEED).fit((M_all - M_all.mean(axis=1).values[:, None]).T)
pcs_m = pd.DataFrame(pca_m.transform((M_all - M_all.mean(axis=1).values[:, None]).T), index=M_all.columns,
                     columns=[f"PC{i+1}" for i in range(10)])
pcaMT = PCA(n_components=10, random_state=SEED).fit((M_T - M_T.mean(axis=1).values[:, None]).T)
pcsMT = pd.DataFrame(pcaMT.transform((M_T - M_T.mean(axis=1).values[:, None]).T), index=M_T.columns, columns=[f"PC{i+1}" for i in range(10)])
covM = clin.reindex(pcsMT.index)[["TSS", "purity_ABSOLUTE", "stage", "sex", "smoking", "age", "subtype"]].copy()
r2_met, p_met = pc_covariate_r2(pcsMT, covM)
print("methylation tumour PCs, variance (%):", (pcaMT.explained_variance_ratio_[:5] * 100).round(1).tolist())
display((r2_met.iloc[:5] * 100).round(1))
zkM = zk_connectivity(M_T)
mdM = pd.Series(MinCovDet(random_state=SEED).fit(pcsMT.values).mahalanobis(pcsMT.values), index=pcsMT.index)
outl_met = sorted(set(zkM.index[zkM < -3]) & set(mdM.index[mdM > md_cut]))
print("methylation outliers (both criteria):", outl_met)

# %% [markdown]
# ### 4.2 Differentially methylated positions (DMPs): tumour vs matched normal
# limma on M-values with the paired design (40 pairs). A DMP requires FDR < 0.05 **and** |Δβ| > 0.2, the effect-size
# threshold commonly used to call biologically meaningful methylation changes, since statistical significance alone is
# easy to reach for tiny shifts.

# %%
pp = pairs["Methylation"]
cT, cN = [f"{p}-01" for p in pp], [f"{p}-11" for p in pp]
Mp = M_all[cN + cT]
Dp = paired_design(Mp.columns, [c[:12] for c in Mp.columns], ["Normal"] * len(cN) + ["Tumour"] * len(cT))
dmp = limma_fit(Mp, Dp, "tumour", trend=False, robust=True)
dmp["delta_beta"] = (met[cT].values - met[cN].values).mean(axis=1)
dmp["direction"] = np.where((dmp["adj.P.Val"] < 0.05) & (dmp.delta_beta > 0.2), "up",
                   np.where((dmp["adj.P.Val"] < 0.05) & (dmp.delta_beta < -0.2), "down", "ns"))
dmp = dmp.join(cpg[["CpG_chrm", "CpG_beg", "gene", "dist_tss", "region", "context"]])
dmp.sort_values("P.Value").to_csv(TAB / "DMP_tumour_vs_normal_paired_limma.csv")
print({"hyper": int((dmp.direction == "up").sum()), "hypo": int((dmp.direction == "down").sum()), "tested": len(dmp)})

def context_enrichment(df, flag_col, cats_col):
    rows = []
    for d in ["up", "down"]:
        sel = df[flag_col] == d
        for cat in df[cats_col].dropna().unique():
            inc = df[cats_col] == cat
            tab = [[(sel & inc).sum(), (sel & ~inc).sum()], [(~sel & inc).sum(), (~sel & ~inc).sum()]]
            orr, p = ss.fisher_exact(tab)
            a, b, c_, d_ = [x + 0.5 for x in (tab[0][0], tab[0][1], tab[1][0], tab[1][1])]
            se = np.sqrt(1 / a + 1 / b + 1 / c_ + 1 / d_); lor = np.log(a * d_ / (b * c_))
            rows.append(dict(direction=d, category=cat, n=int((sel & inc).sum()), OR=np.exp(lor), lo=np.exp(lor - 1.96 * se),
                             hi=np.exp(lor + 1.96 * se), p=p))
    out = pd.DataFrame(rows); out["FDR"] = bh(out.p)
    return out

enr_ctx = pd.concat([context_enrichment(dmp, "direction", "context").assign(axis="CGI context"),
                     context_enrichment(dmp, "direction", "region").assign(axis="Gene region")])
enr_ctx.to_csv(TAB / "DMP_context_enrichment.csv", index=False)
display(enr_ctx.round(3))

# %% [markdown]
# ### 4.3 Methylation–expression coupling and functional (MethylMix-type) events
# A methylation change matters biologically only if it affects transcription. Following the MethylMix logic (Gevaert,
# *Bioinformatics* 2015), a CpG is called a **functional hypermethylation event** if it is (i) a DMP hypermethylated in
# tumour (FDR < 0.05, Δβ > 0.2), (ii) located in the promoter (−1,500 to +500 bp from the TSS), and (iii) negatively
# correlated with expression of its gene across tumours (Spearman ρ < −0.3, FDR < 0.05). These are candidate
# epigenetically silenced genes. The mirror image, hypomethylated and anti-correlated, nominates epigenetically
# *activated* genes. The distribution of ρ by genomic context also tests a textbook expectation: negative coupling at
# promoters, positive coupling in gene bodies.

# %%
common_me = sorted(set(beta_T.columns) & set(exp_T.columns))
pg = cpg.loc[met.index].dropna(subset=["gene"])
pg = pg[pg.gene.isin(exp_T.index)]
B_ = beta_T.loc[pg.index, common_me].T.rank(); E_ = exp_T.loc[pg.gene.values, common_me].T.rank()
E_.columns = pg.index
Bz = (B_ - B_.mean()) / B_.std(ddof=0); Ez = (E_ - E_.mean()) / E_.std(ddof=0)
rho = (Bz * Ez).mean()                                    # Spearman = Pearson on ranks
n_me = len(common_me)
tt_ = rho * np.sqrt((n_me - 2) / (1 - rho ** 2)); p_rho = 2 * ss.t.sf(np.abs(tt_), n_me - 2)
coup = pd.DataFrame({"gene": pg.gene, "rho": rho, "p": p_rho, "region": pg.region, "context": pg.context, "dist_tss": pg.dist_tss})
coup["FDR"] = bh(coup.p)
coup = coup.join(dmp[["delta_beta", "adj.P.Val", "direction"]])
coup["functional"] = np.select(
    [(coup.direction == "up") & (coup.region == "Promoter") & (coup.rho < -0.3) & (coup.FDR < 0.05),
     (coup.direction == "down") & (coup.rho < -0.3) & (coup.FDR < 0.05)],
    ["silenced (hyper)", "activated (hypo)"], default="")
coup.sort_values("rho").to_csv(TAB / "methylation_expression_coupling.csv")
del B_, E_, Bz, Ez; gc.collect()
func_genes = (coup[coup.functional != ""].sort_values("rho").groupby(["gene", "functional"], as_index=False)
              .agg(probes=("rho", "size"), best_rho=("rho", "min"), delta_beta=("delta_beta", "mean"), context=("context", "first")))
func_genes.sort_values("best_rho").to_csv(TAB / "functional_methylation_genes.csv", index=False)
med_rho = coup.groupby("region").rho.median().round(3).to_dict()
print(f"CpG-gene pairs: {len(coup)} (n={n_me} tumours) | median rho by region: {med_rho}")
print("functional events:", func_genes.functional.value_counts().to_dict())
print("top silenced:", func_genes.query("functional=='silenced (hyper)'").sort_values("best_rho").head(12)[["gene", "best_rho", "delta_beta"]].round(2).values.tolist())
print("top activated:", func_genes.query("functional=='activated (hypo)'").sort_values("best_rho").head(10)[["gene", "best_rho", "delta_beta"]].round(2).values.tolist())

# %% [markdown]
# ### 4.4 Inter-tumour methylation heterogeneity and prognosis

# %%
top_var_cpg = beta_T.var(axis=1).sort_values(ascending=False).index[:1000]
Zm = beta_T.loc[top_var_cpg]
link_c = sch.linkage(Zm.T.values, method="ward"); clus_m = pd.Series(sch.fcluster(link_c, 3, "maxclust"), index=Zm.columns)
print("Ward clusters on top-1,000 variable CpGs:", clus_m.value_counts().to_dict())
print("cluster x subtype chi2 P =", fmt_p(ss.chi2_contingency(pd.crosstab(clus_m, clin.reindex(clus_m.index).subtype))[1]),
      "| cluster purity (median):", clin.reindex(clus_m.index).groupby(clus_m).purity_ABSOLUTE.median().round(2).to_dict())
okm = clin.loc[M_T.columns].query("OS_years > 0").dropna(subset=["OS_years", "OS_event"]).index
cox_met = cox_uni_fast(M_T[okm].T, clin.loc[okm, "OS_years"], clin.loc[okm, "OS_event"])
n_cox_met, ev_cox_met = cox_met.attrs["n"], cox_met.attrs["events"]
cox_met = cox_met.join(cpg[["gene", "region", "context"]])
cox_met.sort_values("p").to_csv(TAB / "Cox_univariate_methylation.csv")
print(f"Cox: n={n_cox_met}, events={ev_cox_met}, CpGs FDR<0.05: {(cox_met.FDR < 0.05).sum()}, FDR<0.25: {(cox_met.FDR < 0.25).sum()}, "
      f"nominal P<0.001: {(cox_met.p < 0.001).sum()}")
print("top:", cox_met.sort_values("p").head(6)[["gene", "HR", "p", "FDR", "context"]].round(4).values.tolist())
