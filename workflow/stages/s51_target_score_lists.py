"""Does the NRF2 target score depend on its gene list? (thesis v11.9, Sections 2.6 and 5.5)

The thesis scores each tumour by the mean z-score of 19 NRF2 target genes. No dated protocol shows when that list was fixed, and earlier
drafts of the project used other lists. This stage records a published source for every gene and repeats the evaluation of stage s27
(training-fold z-scores, one-variable logistic regression, same 25 test sets) with other lists. It changes no v7 table.

It stops unless the 19-gene score reproduces the 25 saved test-set AUROCs of benchmark_fold_metrics.tsv.

Usage: python s51_target_score_lists.py <code_repo> <bench_data>      (<bench_data> holds rna_log2rsem.tsv.gz of stage s26)
Output: results/v12/robustness/target_score/{target_gene_sources,target_score_lists,target_score_leave_one_out}.tsv"""
import os, sys
import numpy as np, pandas as pd
from scipy import stats
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import average_precision_score, roc_auc_score

R, BD = sys.argv[1].rstrip("/") + "/", sys.argv[2]
V = R + "results/v12/"; O = V + "robustness/target_score/"; os.makedirs(O, exist_ok=True)
rd = lambda p, **k: pd.read_csv(p, sep="\t", **k)

# gene -> (named in the two reviews cited up to v11.8, source used in v11.9, doi, what the source shows)
ROJO = ("Rojo de la Vega et al. 2018", "10.1016/j.ccell.2018.03.022", "review, names the gene as an NRF2 target or as part of an NRF2-regulated pathway")
TONELLI = ("Tonelli et al. 2018", "10.1089/ars.2017.7342", "review, names the gene as regulated by NRF2")
MACLEOD = ("MacLeod et al. 2009", "10.1093/carcin/bgp176", "human keratinocytes: mRNA up 12- to 16-fold after KEAP1 knockdown")
SOURCES = {**{g: (True, *ROJO) for g in "GCLC GCLM SLC7A11 TXN G6PD PGD TKT TALDO1 ME1 NQO1 AKR1C1".split()},
           "TXNRD1": (True, *TONELLI), "SRXN1": (False, *TONELLI),   # the reviews name TXNRD1 by its protein symbol, TRXR1
           **{g: (False, *MACLEOD) for g in "AKR1C2 AKR1C3 AKR1B10".split()},
           "ABCC1": (False, "Ji et al. 2013", "10.1371/journal.pone.0063404", "small cell lung cancer cells: NRF2 binds two promoter AREs, knockdown lowers MRP1; "
                     "Adachi et al. 2007 (PMID 18038766) found little effect of NRF2 knockdown on ABCC1 induction in HepG2 cells"),
           "ABCC2": (False, "Vollrath et al. 2006", "10.1042/BJ20051518", "NRF2 complexes bind an ARE of the mouse promoter; co-induced with GCLC in human HepG2 cells"),
           "ABCC3": (False, "Mahaffey et al. 2009", "10.1016/j.freeradbiomed.2009.03.023", "human bronchial epithelial cells: NRF2 knockdown blocks induction; higher in KEAP1-mutant NSCLC lines")}
T19 = "GCLC GCLM SLC7A11 TXN TXNRD1 SRXN1 G6PD PGD TKT TALDO1 ME1 NQO1 AKR1C1 AKR1C2 AKR1C3 AKR1B10 ABCC1 ABCC2 ABCC3".split()
assert set(SOURCES) == set(T19) and len(T19) == 19
pd.DataFrame([(g, *SOURCES[g]) for g in T19], columns=["gene", "named_in_reviews_cited_to_v11_8", "source", "doi", "evidence"]).to_csv(O + "target_gene_sources.tsv", sep="\t", index=False)

gs = rd(V + "genesets_gobp_kegg_wpnrf2.tsv.gz"); WP = sorted(set(gs.gene_symbol[gs.gs_name == "WP_NRF2_PATHWAY"]) - {"NFE2L2", "KEAP1", "CUL3"})
LISTS = {"thesis_19": T19, "named_in_reviews_12": [g for g in T19 if SOURCES[g][0]], "without_ABCC1_18": [g for g in T19 if g != "ABCC1"],
         "earlier_draft_14": "NQO1 GCLM GCLC TXNRD1 SLC7A11 ABCC2 AKR1C1 AKR1B10 GPX2 SRXN1 OSGIN1 CES1 FTL ALDH3A1".split(),
         "earlier_draft_10": "NQO1 TXNRD1 GCLM GCLC AKR1C1 AKR1B10 SLC7A11 G6PD ME1 SRXN1".split(),
         "wikipathways_nrf2": WP}

lab = rd(V + "bench_data/labels.tsv", index_col=0).nrf2; folds = rd(V + "bench_data/folds.tsv")
X0 = rd(os.path.join(BD, "rna_log2rsem.tsv.gz"), index_col=0).loc[lab.index]
F = rd(V + "bench_eval/benchmark_fold_metrics.tsv").set_index(["model", "repeat", "outer_fold"])
P = rd(V + "bench_eval/benchmark_predictions.tsv")
T = rd(R + "data/frozen/overleaf_verification/data/tcga.tsv", index_col=0); T.index = rd(R + "data/frozen/project/tcga_nrf2_scores_cnv.tsv").patient.values   # as in s48
classical = lab.index[T.subtype.reindex(lab.index) == "classical"]; assert len(classical) == 137
SETS = {k: (f.patient[f.set == "train"], f.patient[f.set == "test"]) for k, f in folds.groupby(["repeat", "outer_fold"])}
ratio = (folds.set == "test").sum() / (folds.set == "train").sum()

def evaluate(genes):
    """Per-test-set AUROC and AUPRC, and AUROC of the mean held-out probability among classical tumours."""
    X = X0[[g for g in genes if g in X0.columns]]; X = X.loc[:, X.std() > 0]; rows, oof = [], []
    for k, (tr, te) in SETS.items():
        mu, sd = X.loc[tr].mean(), X.loc[tr].std(); s = lambda i: ((X.loc[i] - mu) / sd).mean(axis=1).values[:, None]
        p = LogisticRegression(class_weight="balanced").fit(s(tr), lab[tr].values).predict_proba(s(te))[:, 1]
        rows.append((*k, roc_auc_score(lab[te], p), average_precision_score(lab[te], p))); oof.append(pd.Series(p, index=te.values))
    m = pd.concat(oof).groupby(level=0).mean()[classical]
    return pd.DataFrame(rows, columns=["repeat", "outer_fold", "AUROC", "AUPRC"]).set_index(["repeat", "outer_fold"]), roc_auc_score(lab[classical], m), X.shape[1]

def paired(x, ref):
    """Mean difference with the corrected resampled-t 95% CI and p (Nadeau and Bengio), as in s27."""
    d = (x - ref.reindex(x.index)); J = len(d); se = np.sqrt((1 / J + ratio) * d.var(ddof=1)); h = stats.t.ppf(.975, J - 1) * se
    return (d.mean(), d.mean() - h, d.mean() + h, 2 * stats.t.sf(abs(d.mean() / se), J - 1)) if se > 0 else (d.mean(), np.nan, np.nan, np.nan)

base, _, _ = evaluate(T19); saved = F.loc["Target score (19 genes)", "AUROC"].reindex(base.index)
gap = (base.AUROC - saved).abs().max(); print(f"largest difference from the 25 saved AUROCs of the 19-gene score: {gap:.2e}")
if not gap < 1e-9: sys.exit("The 19-gene score does not reproduce the saved result; nothing written.")
en = F.loc["Elastic net (RNA)", "AUROC"]; out = []
for n, g in LISTS.items():
    m, cl, used = evaluate(g)
    out.append((n, len(g), used, m.AUROC.mean(), m.AUROC.std(), m.AUPRC.mean(), m.AUPRC.std(), cl, *paired(m.AUROC, en), *paired(m.AUROC, base.AUROC), " ".join(g)))
cols = ["gene_list", "n_genes", "n_used", "AUROC_mean", "AUROC_sd", "AUPRC_mean", "AUPRC_sd", "AUROC_within_classical", "dAUROC_vs_ENrna", "dENrna_lo", "dENrna_hi",
        "dENrna_p", "dAUROC_vs_thesis19", "d19_lo", "d19_hi", "d19_p", "genes"]
S = pd.DataFrame(out, columns=cols); S.to_csv(O + "target_score_lists.tsv", sep="\t", index=False)
L = pd.DataFrame([(g, *(lambda m, c, u: (m.AUROC.mean(), c))(*evaluate([x for x in T19 if x != g]))) for g in T19], columns=["gene_left_out", "AUROC_mean", "AUROC_within_classical"])
L.to_csv(O + "target_score_leave_one_out.tsv", sep="\t", index=False)
pd.set_option("display.width", 260, "display.max_columns", 30); print(S.drop(columns="genes").round(3).to_string()); print(L.round(4).describe().loc[["min", "max"]].to_string())
