"""Single source of truth for every number quoted in thesis v11.5 (code v7).

collect(out_dir, ...) recomputes each metric from the pipeline outputs and returns one row per metric:
    macro      LaTeX-safe name (letters only), used by config/canonical_numbers.tsv and, in thesis v11.5, by \newcommand macros
    value      recomputed value (float or int; str only for the two name lists)
    spec       comparison precision: 'int', 'dN' (N decimals) or 'sN' (N significant figures)
    claim_id   C00-C57 = row of the Phase-1 traceability matrix (58 headline claims); R* = robustness additions; M* = MOFA2 fit
    thesis     value printed in thesis v11.4 (headline claims only)
    source     file the value is read from (relative to out_dir unless absolute)
Tests (tests/test_headline_numbers.py) compare collect() against config/canonical_numbers.tsv and against the printed thesis values.
"""
import json, math, os, re, pathlib
import numpy as np, pandas as pd
from scipy.stats import spearmanr

def fmt(v, spec):
    """Round a value to its comparison precision (returns float/int/str)."""
    if isinstance(v, str) or spec == "str": return str(v)
    if v is None or (isinstance(v, float) and math.isnan(v)): return float("nan")
    if spec == "int": return int(round(float(v)))
    if spec.startswith("d"): return round(float(v), int(spec[1:]))
    if spec.startswith("s"):
        v = float(v)
        if v == 0: return 0.0
        return float(f"{v:.{int(spec[1:])}g}")
    raise ValueError(spec)

def _rd(p, **k): return pd.read_csv(p, sep="\t", **k)

def headline(out, verification=None, patients=None, lung=None):
    """The 58 Phase-1 headline claims, split into atomic metrics."""
    O = pathlib.Path(out); V113 = O / "v113"; rows = []
    def add(cid, macro, value, spec, thesis, source, label):
        rows.append(dict(claim_id=cid, macro=macro, value=value, spec=spec, thesis=thesis, source=source, label=label, category="headline"))
    man = _rd(V113 / "inputs_manifest.tsv").set_index("quantity")["value"]
    lab = _rd(O / "nrf2_label_summary.tsv", index_col=0)
    ann = _rd(V113 / "tumour_annotation.tsv", index_col=0)
    ms = _rd(V113 / "methylome_scores.tsv"); ms = ms[ms.tissue == "Tumour"].set_index("patient")
    de = _rd(O / "de_s18/paired_limma_trend_RNA.tsv", index_col=0); dm = _rd(O / "de_s18/paired_limma_trend_miRNA.tsv", index_col=0)
    bm = _rd(O / "bench_eval/benchmark_metrics.tsv", index_col=0)
    cov = _rd(O / "mofa_covariates.tsv"); ass = _rd(O / "mofa_associations.tsv", index_col=0)
    ctx = _rd(O / "omics/methylation_context.tsv"); cis = _rd(O / "omics/methylation_cis_summary.tsv", index_col=0)
    tcn = _rd(O / "omics/mirna_target_control.tsv", index_col=0); tp = _rd(O / "omics/mirna_target_pairs.tsv")
    fr = _rd(O / "survival/factor_refits.tsv"); os_ = fr[(fr.endpoint == "OS") & (fr.cohort == "all")]
    cc = _rd(O / "survival/clinical_cox.tsv"); cc = cc[cc.endpoint == "OS"].set_index("term")
    nsv = _rd(O / "nrf2_survival.tsv"); trk = _rd(V113 / "subtype_tracks.tsv", index_col=0)
    mo = _rd(O / "bench_biomarkers/biomarkers_mogonet.tsv"); fgc = _rd(O / "factor_gene_correlations.tsv", index_col=0)
    en = _rd(O / "enrichment_de.tsv"); atl = _rd(O / "mofa_factor_atlas.tsv").set_index("factor")
    mf = _rd(O / "mofa_fit_summary.tsv").set_index("quantity")["value"]
    S = "v113/inputs_manifest.tsv"
    add("C00", "nEligible", int(man["eligible tumours"]), "int", 494, S, "Eligible tumours")
    for s, t in [("classical", 199), ("basal", 123), ("secretory", 120), ("primitive", 52)]:
        add("C01", "nSubtype" + s.capitalize(), int(man[f"subtype {s}"]), "int", t, S, f"Subtype {s}")
    L = "nrf2_label_summary.tsv"
    add("C02", "nBenchmark", int(lab.loc["three-view", "n"]), "int", 329, L, "Three-view tumours with DNA labels")
    add("C03", "nNRFtwoAltered", int(lab.loc["sequenced eligible", "altered"]), "int", 145, L, "NRF2 altered")
    add("C03", "nNRFtwoProfiled", int(lab.loc["sequenced eligible", "n"]), "int", 476, L, "NRF2 profiled")
    add("C04", "pctNRFtwoAltered", 100 * float(lab.loc["sequenced eligible", "prevalence"]), "d1", 30.5, L, "NRF2 prevalence (%)")
    add("C05", "nBenchmarkAltered", int(lab.loc["three-view", "altered"]), "int", 95, L, "Benchmark altered")
    A = "v113/tumour_annotation.tsv"
    add("C06", "nAlteredClassical", int(((ann.nrf2_altered == 1) & (ann.subtype == "Classical")).sum()), "int", 119, A, "Altered classical tumours")
    add("C07", "nWildtypeClassical", int(((ann.nrf2_altered == 0) & (ann.subtype == "Classical")).sum()), "int", 74, A, "Wild-type classical")
    add("C07", "nWildtype", int((ann.nrf2_altered == 0).sum()), "int", 331, A, "Wild-type total")
    D = "de_s18/paired_limma_trend_RNA.tsv"
    add("C08", "nGenesTested", len(de), "int", 18064, D, "RNA genes tested")
    add("C09", "nGenesUp", int(((de["adj.P.Val"] < 0.05) & (de.logFC >= 1)).sum()), "int", 2564, D, "RNA up (FDR<0.05, log2FC>=1)")
    add("C09", "nGenesDown", int(((de["adj.P.Val"] < 0.05) & (de.logFC <= -1)).sum()), "int", 3536, D, "RNA down")
    add("C10", "nMirTested", len(dm), "int", 416, "de_s18/paired_limma_trend_miRNA.tsv", "microRNA precursors tested")
    add("C10", "nMirChanged", int(((dm["adj.P.Val"] < 0.05) & (dm.logFC.abs() >= 1)).sum()), "int", 133, "de_s18/paired_limma_trend_miRNA.tsv", "microRNA precursors changed")
    g = ctx[(ctx.axis == "CpG-island context") & (ctx.direction == "gained")]
    add("C11", "nCpGsTested", int(g.n_tested.sum()), "int", 4621, "omics/methylation_context.tsv", "CpGs tested (paired)")
    add("C12", "nIslandGained", int(g[g.category == "Island"].n_dmp.iloc[0]), "int", 1624, "omics/methylation_context.tsv", "Island CpGs gained")
    add("C13", "orIslandGained", float(ctx[(ctx.direction == "gained") & (ctx.category == "Island")].OR.iloc[0]), "d2", 4.13, "omics/methylation_context.tsv", "Island OR (gained)")
    add("C14", "pctPromoterNegRho", 100 * float(cis.loc["promoter", "frac_negative"]), "d0", 70, "omics/methylation_cis_summary.tsv", "Promoter CpGs with negative rho (%)")
    add("C15", "nMirTargetAnalysis", len(tcn), "int", 117, "omics/mirna_target_control.tsv", "miRNA precursors in target analysis")
    sig = [m.replace("hsa-", "") for m in tcn[tcn.q < 0.05].index if re.search("200|141|429", m)]
    add("C16", "nMirTwoHundredExcess", len(sig), "int", 2, "omics/mirna_target_control.tsv", "miR-200 members with target excess")
    add("C16", "namesMirTwoHundredExcess", ", ".join(sorted(sig)), "str", "mir-200b, mir-429", "omics/mirna_target_control.tsv", "miR-200 members with target excess (names)")
    z = tp[tp.gene.isin(["ZEB1", "ZEB2"]) & tp.mirna.str.contains("200|141|429")]
    nz = int(z.groupby("mirna").apply(lambda x: set(x.gene) >= {"ZEB1", "ZEB2"} and (x.rho < 0).all(), include_groups=False).sum())
    add("C17", "nMirTwoHundredZEB", nz, "int", 5, "omics/mirna_target_pairs.tsv", "miR-200 members negatively correlated with ZEB1 and ZEB2")
    eta = lambda f: float(cov[(cov.factor == f) & (cov.covariate == "Subtype")].effect.iloc[0])
    add("C18", "etaFOneSubtype", eta("Factor1"), "d2", 0.61, "mofa_covariates.tsv", "Factor 1 eta2 subtype")
    add("C19", "etaFFiveSubtype", eta("Factor5"), "d2", 0.50, "mofa_covariates.tsv", "Factor 5 eta2 subtype")
    j = ann.join(ms[["island_hyper"]], how="inner")
    add("C20", "rhoFThreeIsland", float(spearmanr(j.Factor3, j.island_hyper).correlation), "d2", -0.91, "v113/tumour_annotation.tsv + v113/methylome_scores.tsv", "F3 vs island score rho")
    add("C21", "rhoFFourPurity", float(spearmanr(ann.Factor4, ann.ESTIMATE, nan_policy="omit").correlation), "d2", -0.75, A, "F4 vs ESTIMATE purity rho")
    add("C22", "rhoIslandPurity", float(spearmanr(j.island_hyper, j.ESTIMATE, nan_policy="omit").correlation), "d2", 0.42, "v113/tumour_annotation.tsv + v113/methylome_scores.tsv", "Island score vs purity rho")
    W = {"Factor1": "One", "Factor2": "Two", "Factor5": "Five", "Factor6": "Six"}
    for cid, f_, t in [("C23", "Factor1", 0.95), ("C24", "Factor2", -0.72), ("C25", "Factor6", -0.70)]:
        add(cid, f"diffF{W[f_]}", float(ass.loc[f_, "diff_SD"]), "d2", t, "mofa_associations.tsv", f"{f_} unadjusted difference (SD)")
    for cid, f_, t in [("C26", "Factor1", 0.01), ("C27", "Factor2", -0.58), ("C28", "Factor6", -0.56), ("C29", "Factor5", -0.25)]:
        add(cid, f"adjF{W[f_]}", float(ass.loc[f_, "adj_SD"]), "d2", t, "mofa_associations.tsv", f"{f_} adjusted difference (SD)")
    add("C30", "qAdjFFive", float(ass.loc["Factor5", "adj_q"]), "d3", 0.017, "mofa_associations.tsv", "Factor 5 adjusted FDR")
    R = "survival/factor_refits.tsv"
    add("C31", "nCoxFactorOS", int(os_.n_adj.iloc[0]), "int", 478, R, "Factor Cox OS n")
    add("C31", "nCoxFactorOSEvents", int(os_.events_adj.iloc[0]), "int", 206, R, "Factor Cox OS events")
    add("C32", "minFdrCoxFactorOS", float(os_.fdr_adj.min()), "d2", 0.20, R, "Factor Cox OS min FDR (adjusted)")
    h = os_[os_.factor.isin(["Factor3", "Factor4", "Factor9"])].hr_adj
    add("C33", "hrCoxFactorNominalMin", float(h.min()), "d2", 1.17, R, "Nominal factor HR range F3/F4/F9, lower")
    add("C33", "hrCoxFactorNominalMax", float(h.max()), "d2", 1.25, R, "Nominal factor HR range F3/F4/F9, upper")
    add("C34", "nNRFtwoOS", int(nsv.n.iloc[0]), "int", 469, "nrf2_survival.tsv", "NRF2 OS n")
    add("C34", "nNRFtwoOSDeaths", int(nsv.events.iloc[0]), "int", 198, "nrf2_survival.tsv", "NRF2 OS deaths")
    B = "bench_eval/benchmark_metrics.tsv"
    for cid, m, mac, t in [("C35", "Elastic net (3 views)", "aurocENthree", 0.922), ("C36", "Elastic net (RNA)", "aurocENrna", 0.913),
                           ("C37", "Target score (19 genes)", "aurocTargetScore", 0.914), ("C38", "MOGONET (3 views)", "aurocMOGONET", 0.842),
                           ("C39", "Subtype only", "aurocSubtype", 0.825)]:
        add(cid, mac, float(bm.loc[m, "AUROC_mean"]), "d3", t, B, f"AUROC {m}")
    for cid, m, mac, t in [("C40", "Elastic net (3 views)", "dAurocENthree", (0.009, -0.016, 0.034)), ("C41", "MOGONET (3 views)", "dAurocMOGONET", (-0.071, -0.116, -0.027))]:
        for col, suf, tv in zip(["dAUROC_vs_ENrna", "dAUROC_lo", "dAUROC_hi"], ["", "Lo", "Hi"], t):
            add(cid, mac + suf, float(bm.loc[m, col]), "d3", tv, B, f"Delta AUROC {m} vs elastic net (RNA) {suf or 'estimate'}")
    add("C42", "aurocMOGONETpooled", float(bm.loc["MOGONET (3 views)", "AUROC_pooled"]), "d3", 0.880, B, "MOGONET pooled AUROC")
    add("C43", "pctSOXtwoAmpClassical", 100 * float(trk.loc["SOX2 amplification", "Classical"]), "d0", 66, "v113/subtype_tracks.tsv", "SOX2 amplification in classical (%) [v11.4 Fig 3.5 note prints 66; 127/194 = 65.5%]")
    add("C44", "nGenesFactorCorr", len(fgc), "int", 17452, "factor_gene_correlations.tsv", "Genes ranked for factor correlations")
    add("C45", "nMogonetRnaPositive", int(((mo.view == "rna") & (mo.importance > 0)).sum()), "int", 403, "bench_biomarkers/biomarkers_mogonet.tsv", "RNA features with positive MOGONET importance")
    add("C45", "nMogonetRna", int((mo.view == "rna").sum()), "int", 2281, "bench_biomarkers/biomarkers_mogonet.tsv", "RNA features in MOGONET")
    osv = ann[ann.os_valid == True]
    add("C46", "nValidOS", len(osv), "int", 487, A, "Valid-OS patients")
    add("C47", "nStageOneTwo", int(osv.stage.isin(["I", "II"]).sum()), "int", 394, A, "Stage I-II among valid-OS")
    add("C57", "nStageOne", int((osv.stage == "I").sum()), "int", 241, A, "Stage I among valid-OS")
    add("C57", "nStageTwo", int((osv.stage == "II").sum()), "int", 153, A, "Stage II among valid-OS")
    add("C57", "pctStageOneTwo", 100 * osv.stage.isin(["I", "II"]).mean(), "d0", 81, A, "Stage I-II among valid-OS (%)")
    C = "survival/clinical_cox.tsv"
    add("C48", "nClinCoxOS", int(cc.n.iloc[0]), "int", 424, C, "Clinical Cox OS n")
    add("C48", "nClinCoxOSDeaths", int(cc.events.iloc[0]), "int", 186, C, "Clinical Cox OS deaths")
    for term, mac, t in [("age10", "hrAgeTen", (1.24, 1.04, 1.49)), ("stage3III-IV", "hrStageThreeFour", (1.55, 1.07, 2.25))]:
        cid = "C49" if term == "age10" else "C50"
        for col, suf, tv in zip(["hr", "lo", "hi"], ["", "Lo", "Hi"], t):
            add(cid, mac + suf, float(cc.loc[term, col]), "d2", tv, C, f"Clinical Cox OS {term} {col}")
    E = "enrichment_de.tsv"
    for col, mac, t in [("GOBP", "nGOBPTested", 3885), ("KEGG", "nKEGGTested", 174)]:
        add("C51", mac, int((en.collection == col).sum()), "int", t, E, f"{col} sets tested")
    for col, mac, t in [("GOBP", "nGOBPSig", 1391), ("KEGG", "nKEGGSig", 61)]:
        add("C51", mac, int(((en.collection == col) & (en.padj < 0.05)).sum()), "int", t, E, f"{col} sets FDR<0.05")
    add("C53", "rTwoFTwoMethylation", float(atl.loc[2, "methylation"]), "d1", 11.1, "mofa_factor_atlas.tsv", "Factor 2 methylation R2 (%)")
    for f_, t in [(1, 9), (2, 9), (5, 9), (13, 9), (6, 5), (11, 1)]:
        add("C53", f"stableSeedsF{['','One','Two','Three','Four','Five','Six','Seven','Eight','Nine','Ten','Eleven','Twelve','Thirteen'][f_]}", int(atl.loc[f_, "stable_seeds"]), "int", t, "mofa_factor_atlas.tsv", f"Factor {f_} stable seeds (of 9)")
    MF = "mofa_fit_summary.tsv"
    for q, mac, t in [("r2_total_mRNA", "rTwoTotalRNA", 44.1), ("r2_total_methylation", "rTwoTotalMethylation", 44.9), ("r2_total_miRNA", "rTwoTotalMiRNA", 31.5)]:
        add("C54", mac, float(mf[q]), "d1", t, MF, f"MOFA2 total R2 {q.split('_')[-1]} (%)")
    for q, mac, t in [("iterations_min", "nIterMin", 427), ("iterations_max", "nIterMax", 651), ("active_factors_min", "nActiveFactorsMin", 12), ("active_factors_max", "nActiveFactorsMax", 13)]:
        add("C55", mac, int(float(mf[q])), "int", t, MF, f"MOFA2 {q} across 10 seeds")
    if lung and verification and patients:
        from .robustness import thesis_table
        T = thesis_table(verification, patients); o = T[T.os_valid == True]
        cl = pd.read_csv(os.path.join(lung, "lung"), sep="\t", index_col=0); cl.index = [i[:12] for i in cl.index]; cl = cl[~cl.index.duplicated()]
        sm = cl.reindex(o.index)["tobacco_smoking_history"].astype(str)
        ever = int(sm.isin(["2", "3", "4", "5"]).sum())
        add("C56", "nSmokersCurrent", int((sm == "2").sum()), "int", 131, "LUNG/lung tobacco_smoking_history", "Current smokers among valid-OS")
        add("C56", "nSmokersFormer", int(sm.isin(["3", "4", "5"]).sum()), "int", 327, "LUNG/lung tobacco_smoking_history", "Reformed smokers among valid-OS")
        add("C56", "nSmokersEver", ever, "int", 458, "LUNG/lung tobacco_smoking_history", "Current + former smokers among valid-OS")
        add("C56", "pctSmokersEver", 100 * ever / len(o), "d0", 94, "LUNG/lung tobacco_smoking_history", "Current + former smokers (%)")
        nrow = lambda f: sum(1 for _ in open(os.path.join(lung, f))) - 1
        for f, mac, t in [("exp", "nRawGenes", 20531), ("mirna", "nRawMirnas", 1046), ("methy", "nRawCpGs", 5000)]:
            add("C52", mac, nrow(f), "int", t, f"LUNG/{f}", f"Raw benchmark rows: {f}")
    return rows

GROUPS = {"endpoints": "RE", "batch": "RB", "ph": "RP", "clinical_eda": "RC"}

def _mac(group, key):
    w = re.split(r"[^A-Za-z0-9]+", f"{group}_{key}")
    num = {"0": "Zero", "1": "One", "2": "Two", "3": "Three", "4": "Four", "5": "Five", "6": "Six", "7": "Seven", "8": "Eight", "9": "Nine"}
    s = "".join(x[:1].upper() + x[1:] for x in w if x)
    return "rob" + "".join(num.get(c, c) for c in s)

def robustness(out):
    """Every key number exported by the robustness stages (s40-s47) plus the MOFA2 fit summary."""
    O = pathlib.Path(out); rows = []
    for grp, cid in GROUPS.items():
        p = O / "robustness" / grp / "key_numbers.json"
        for k, v in json.load(open(p)).items():
            if isinstance(v, (list, dict)) or v is None: continue
            spec = "str" if isinstance(v, (str, bool)) else ("int" if isinstance(v, (int, np.integer)) else "s4")
            if spec == "str": v = str(v)
            rows.append(dict(claim_id=cid, macro=_mac(grp, k), value=v, spec=spec, thesis=None, source=f"robustness/{grp}/key_numbers.json:{k}", label=f"{grp}: {k}", category="robustness"))
    G = O / "robustness/go_themes"
    de, dr, fa = _rd(G / "go_themes_de.tsv"), _rd(G / "go_themes_de_directional.tsv"), _rd(G / "go_themes_factors.tsv")
    fu = fa.drop_duplicates("cluster")   # one row per theme x factor; n_terms is the theme size
    for mac, v, lab in [("robGoTermsDE", int(de.n_terms.sum()), "GO:BP terms clustered (DE, FDR<0.05)"),
                        ("robGoClustersDE", len(de), "DE GO clusters"), ("robGoClustersDEfive", int((de.n_terms >= 5).sum()), "DE GO clusters with >=5 terms"),
                        ("robGoClustersUp", int((dr.direction == "up").sum()), "Up-regulated clusters"), ("robGoClustersUpFive", int(((dr.direction == "up") & (dr.n_terms >= 5)).sum()), "Up clusters >=5 terms"),
                        ("robGoClustersDown", int((dr.direction == "down").sum()), "Down-regulated clusters"), ("robGoClustersDownFive", int(((dr.direction == "down") & (dr.n_terms >= 5)).sum()), "Down clusters >=5 terms"),
                        ("robGoTermsFactors", int(fu.n_terms.sum()), "Factor GO:BP terms clustered (simona drops terms without annotation)"), ("robGoThemesFactors", len(fu), "Factor themes"), ("robGoThemesFactorsFive", int((fu.n_terms >= 5).sum()), "Factor themes >=5 terms")]:
        rows.append(dict(claim_id="RG", macro=mac, value=v, spec="int", thesis=None, source="robustness/go_themes/*.tsv", label=lab, category="robustness"))
    mf = _rd(O / "mofa_fit_summary.tsv").set_index("quantity")["value"]
    for q, v in mf.items():
        if q in ("convergence_mode", "scale_views", "all_converged"): spec, v = "str", str(v)
        else:
            v = float(v); spec = "int" if v.is_integer() else "s6"
        rows.append(dict(claim_id="MF", macro=_mac("mofa", q).replace("rob", "fit"), value=v, spec=spec, thesis=None, source=f"mofa_fit_summary.tsv:{q}", label=f"MOFA2 fit: {q}", category="mofa_fit"))
    cc = _rd(O / "survival/clinical_cox.tsv")
    for _, r in cc.iterrows():
        for col in ["hr", "lo", "hi", "p", "zph_term_p"]:
            rows.append(dict(claim_id="RS", macro=_mac(f"clin_{r.endpoint}_{r.term}", col).replace("rob", "clin"), value=float(r[col]), spec="s4", thesis=None,
                             source=f"survival/clinical_cox.tsv:{r.endpoint}/{r.term}/{col}", label=f"Clinical Cox {r.endpoint} {r.term} {col}", category="survival"))
    return rows

def collect(out, verification=None, patients=None, lung=None):
    rows = headline(out, verification, patients, lung) + robustness(out)
    df = pd.DataFrame(rows)
    dup = df.macro[df.macro.duplicated()].tolist()
    if dup: raise ValueError(f"duplicate macro names: {dup[:5]}")
    bad = [m for m in df.macro if not re.fullmatch(r"[A-Za-z]+", m)]
    if bad: raise ValueError(f"non-LaTeX-safe macro names: {bad[:5]}")
    return df
