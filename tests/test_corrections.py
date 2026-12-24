"""Corrected quantities of thesis v11.8 (stage s49) and v11.9 (stage s50)."""
import pathlib
import pandas as pd

O = pathlib.Path(__file__).resolve().parents[1] / "results/v12/robustness/corrections"


def test_only_cpgs_are_tested():
    s = pd.read_csv(O / "summary.tsv", sep="\t").set_index("quantity").value
    assert s.probes_tested_v7 - s.snp_probes_removed == s.cpgs_tested == 4564 and (s.cpgs_gained, s.cpgs_lost) == (2658, 1061)


def test_island_odds_ratio():
    c = pd.read_csv(O / "methylation_context.tsv", sep="\t").set_index(["direction", "category"]).loc[("gained", "Island")]
    assert (round(c.OR, 2), round(c.lo, 2), round(c.hi, 2)) == (3.96, 3.49, 4.50)


def test_mirna_pairs():
    p = pd.read_csv(O / "mirna_target_pairs.tsv", sep="\t")
    assert len(p) == 642 and p.mirna.nunique() == 58 and p.gene.nunique() == 358 and (p.rho <= -0.3).all()


def test_mirna_target_control():
    k = pd.read_csv(O / "mirna_target_control.tsv", sep="\t").set_index("mirna")
    assert len(k) == 117 and set(k.index[(k.q < 0.05) & (k.OR > 1)]) == {"hsa-mir-429", "hsa-mir-200b"} and not ((k.q < 0.05) & (k.OR < 1)).any()
    a = k.loc["hsa-mir-429"]
    assert (round(a.OR, 2), round(100 * a.frac_target_rho_le_m03, 1), round(100 * a.frac_nontarget_rho_le_m03, 1)) == (2.10, 14.4, 7.4) and a.q < 0.001
    b = k.loc["hsa-mir-200b"]
    assert (round(b.OR, 2), round(b.q, 2)) == (1.70, 0.03)
    assert [round(k.OR[f"hsa-mir-{m}"], 2) for m in ("200c", "141", "200a", "205")] == [1.61, 1.45, 1.45, 1.47] and round(k.p["hsa-mir-200a"], 3) == 0.033


def test_methylation_summaries_use_cpgs_only():
    r = pd.read_csv(O / "mofa_methylation_rho.tsv", sep="\t", index_col=0); c = pd.read_csv(O / "mofa_cpg_context.tsv", sep="\t", index_col=0)
    assert (r.n_tumours == 368).all() and [round(r.loc["mean_beta_cpgs", f], 2) for f in ("Factor2", "Factor3")] == [-0.68, -0.78]
    assert [round(r.loc["opensea_hypo", f], 2) for f in ("Factor2", "Factor3")] == [-0.61, 0.11] and round(r.loc["island_hyper", "Factor3"], 2) == -0.91
    assert c.loc["All CpGs"].sum() == 4935 and round(100 * c.loc["All CpGs", "Island"] / 4935) == 49
    assert (c.loc["F3 negative", "Island"], c.loc["F3 positive", "OpenSea"], c.loc["F2 positive", "Island"]) == (80, 76, 74)


def test_factor2_by_gene():
    f = pd.read_csv(O / "factor2_by_gene.tsv", sep="\t").set_index("gene")
    assert f.n_altered.to_dict() == {"NFE2L2": 87, "KEAP1": 47, "CUL3": 28} and [round(v, 2) for v in f.loc["CUL3", ["difference_sd", "lo", "hi"]]] == [-0.07, -0.53, 0.40]


def test_pack_years():
    y = pd.read_csv(O / "pack_years.tsv", sep="\t").set_index(["cohort", "rule"])
    assert y.loc[("eligible, valid OS", "never-smokers as 0"), ["median", "q1", "q3"]].tolist() == [45, 30, 63]
    assert y.loc[("eligible, valid OS", "smokers with a recorded value"), "median"] == 50 and (y.never_smokers.unique() == [18, 12]).all()


TS = O.parent / "target_score"


def test_target_gene_sources():
    g = pd.read_csv(TS / "target_gene_sources.tsv", sep="\t")
    assert len(g) == 19 and g.gene.is_unique and g.doi.str.startswith("10.").all() and g.named_in_reviews_cited_to_v11_8.sum() == 12
    assert set(g.gene[~g.named_in_reviews_cited_to_v11_8]) == {"SRXN1", "AKR1C2", "AKR1C3", "AKR1B10", "ABCC1", "ABCC2", "ABCC3"}


def test_target_score_lists():
    s = pd.read_csv(TS / "target_score_lists.tsv", sep="\t").set_index("gene_list")
    assert s.AUROC_mean.round(3).to_dict() == {"thesis_19": 0.914, "named_in_reviews_12": 0.913, "without_ABCC1_18": 0.915, "earlier_draft_14": 0.923, "earlier_draft_10": 0.921, "wikipathways_nrf2": 0.836}
    assert [round(v, 3) for v in s.loc["thesis_19", ["dAUROC_vs_ENrna", "dENrna_lo", "dENrna_hi", "AUROC_within_classical"]]] == [0.001, -0.020, 0.022, 0.784]
    assert [round(v, 3) + 0.0 for v in s.loc["named_in_reviews_12", ["dAUROC_vs_ENrna", "dENrna_lo", "dENrna_hi"]]] == [0.0, -0.024, 0.024]
    assert [round(v, 3) for v in s.loc["wikipathways_nrf2", ["dAUROC_vs_ENrna", "dENrna_lo", "dENrna_hi"]]] == [-0.077, -0.125, -0.029] and s.n_used["wikipathways_nrf2"] == 136


def test_target_score_leave_one_out():
    x = pd.read_csv(TS / "target_score_leave_one_out.tsv", sep="\t")
    assert len(x) == 19 and (round(x.AUROC_mean.min(), 3), round(x.AUROC_mean.max(), 3)) == (0.911, 0.917)


def test_target_gene_expression():
    e = pd.read_csv(TS / "target_gene_expression.tsv", sep="\t").set_index("gene")
    assert len(e) == 19 and (e.n_altered == 145).all() and (e.n_wild_type == 331).all()
    assert (e.diff_log2 > 0).all() and (e.subtype_lo > 0).all() and (e.subtype_purity_lo > 0).all() and (e[["q", "q_subtype", "q_subtype_purity"]] < 0.05).all().all()
    c = ["diff_subtype_purity", "subtype_purity_lo", "subtype_purity_hi"]
    assert e.diff_subtype_purity.idxmin() == "ABCC1" and e.loc["ABCC1", c].round(2).tolist() == [0.32, 0.05, 0.58] and round(e.q_subtype_purity.max(), 3) == 0.021
    assert e.diff_subtype_purity.idxmax() == "ABCC2" and e.loc["ABCC2", c].round(2).tolist() == [2.39, 1.72, 3.07]
