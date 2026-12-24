# Code v7.1 (22 December 2026): review checks, corrections and figures for thesis v11.7 to v11.9

This branch starts from code v7 (`8eda7fb`). It adds checks requested by a review of the thesis and redraws figures. It does not refit MOFA2, MOGONET or the elastic nets, and it does not overwrite the v7 result tables.

## Added

- `workflow/stages/s48_review_checks.py`: NRF2-factor differences under five purity measures, a global test of expression subtype for OS, DSS and PFI, paired model differences, bootstrap intervals within classical tumours, and Brier scores. Tables: `results/v12/robustness/review_checks/`.
- `workflow/figures/figs_v116.py`: 14 redrawn figures and one new figure (`figA_purity_f7`).
- `workflow/figures/extract_cif_from_v115_pdf.py`: recovers the curves of Figure 4.5a from the v11.5 vector figure, because the TCGA-CDR workbook was not available when the figure was redrawn.
- `run_v12.sh` step 4b runs the new stage and figures. `src/lusc/figstyle.py` adds Liberation Sans as a fallback font.

## Corrected in thesis v11.8

Stage `workflow/stages/s49_corrections.py` corrects two v7 results from the saved tables and writes `results/v12/robustness/corrections/`. The v7 tables and `config/canonical_numbers.tsv` stay as they were, so the v7 tests still describe v7.

- The 4,621 methylation probes tested in v7 include 57 SNP control probes (`rs` identifiers). Without them, 4,564 CpGs were tested. The counts of gained (2,658) and lost (1,061) CpGs do not change. The odds ratio of gained CpGs for islands is 3.96 (95% CI 3.49 to 4.50) instead of 4.13. The limma fit was not repeated.
- `s33_mirna_targets.py` mixed two standard-deviation conventions, which made every rank correlation too large by sqrt(329/328), or 0.15%. After correction 642 candidate pairs remain instead of 647.

For v11.8, `fig_methylation_mirna_corrected.py` redrew panels a and b of Figure 3.7 and kept the v7 artwork of panels c to f. Since v11.9 it draws all six panels from tables.

The branch `codex/lusc-v11-6-thesis` (pull request 1) is a separate analysis that refits the models concerned. It gives the same corrected values. Its file names also use `v116`, but its outputs are independent of this branch.

## Added and corrected for thesis v11.9 (branch `final-v11.9`, 24 December 2026)

Stage `workflow/stages/s50_corrections_v119.py` writes six more tables to `results/v12/robustness/corrections/`:

- `mirna_target_control.tsv`: the microRNA target-enrichment tests with the corrected correlations. mir-429 (odds ratio 2.10) and mir-200b remain the only two with q < 0.05.
- `beta_density.tsv`, `mofa_methylation_rho.tsv`, `mofa_cpg_context.tsv`: methylation summaries over the 4,935 CpGs, without the 65 SNP control probes.
- `factor2_by_gene.tsv`: the adjusted factor 2 difference for *NFE2L2*, *KEAP1* and *CUL3* separately, with intervals.
- `pack_years.tsv`: medians among smokers, because the v7 table counts lifelong non-smokers as 0.

Stage `workflow/stages/s51_target_score_lists.py` checks the 19-gene NRF2 target score and writes `results/v12/robustness/target_score/`. It first reproduces the 25 saved test-set AUROCs of the score, then:

- lists a published source for each gene (`target_gene_sources.tsv`). Up to v11.8 the thesis cited two reviews for all 19, but seven genes are not named in their text;
- repeats the evaluation with other lists (`target_score_lists.tsv`): AUROC 0.914 for the 19 genes, 0.913 for the 12 named in the reviews, 0.921 and 0.923 for two lists of earlier drafts, 0.836 for the WikiPathways NRF2 set;
- leaves out one gene at a time (`target_score_leave_one_out.tsv`): 0.911 to 0.917.

Stage `workflow/stages/s52_target_gene_expression.py` tests each of the 19 genes in the 476 sequenced tumours (`target_gene_expression.tsv`, same folder). It first reproduces the saved target score of every tumour. All 19 genes are higher in NRF2-altered tumours, also after adjustment for subtype and ESTIMATE purity (all q <= 0.021). This is an association; NRF2 binding was not measured.

Figures 3.2, 3.5, 3.6, 3.7, 4.4 and 5.5 were redrawn. `run_v12.sh` step 4b runs the new stages before the figures.

## Check

`LUSC_RESULTS=results/v12 pytest tests`: 489 passed, 14 skipped (v7.1: 481 passed, 14 skipped). The skipped tests need the raw benchmark files. The full `run_v12.sh` was not rerun from the raw benchmark matrices for v7.1 or v11.9.
