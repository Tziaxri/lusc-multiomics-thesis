# Code v7.1 (22 December 2026): review checks and figures for thesis v11.7

This branch starts from code v7 (`8eda7fb`). It adds checks requested by a review of the thesis and redraws figures. It does not refit MOFA2, MOGONET or the elastic nets, and it does not change the v7 result tables.

## Added

- `workflow/stages/s48_review_checks.py`: NRF2-factor differences under five purity measures, a global test of expression subtype for OS, DSS and PFI, paired model differences, bootstrap intervals within classical tumours, and Brier scores. Tables: `results/v12/robustness/review_checks/`.
- `workflow/figures/figs_v116.py`: 14 redrawn figures and one new figure (`figA_purity_f7`).
- `workflow/figures/extract_cif_from_v115_pdf.py`: recovers the curves of Figure 4.5a from the v11.5 vector figure, because the TCGA-CDR workbook was not available when the figure was redrawn.
- `run_v12.sh` step 4b runs the new stage and figures. `src/lusc/figstyle.py` adds Liberation Sans as a fallback font.

## Known issues inherited from v7, not corrected here

- The 4,621 methylation probes tested include 57 SNP control probes (`rs` identifiers), so 4,564 CpGs were tested. None of the 57 was called differential. Enrichment odds ratios that use the tested probes as background are affected.
- `s33_mirna_targets.py` mixes two standard-deviation conventions, which inflates the rank correlations by 0.15% (factor sqrt(329/328)). This affects candidate pairs that lie at the threshold of -0.3.

The branch `codex/lusc-v11-6-thesis` (pull request 1) is a separate analysis that addresses both. Its file names also use `v116`, but its outputs are independent of this branch.

## Check

`LUSC_RESULTS=results/v12 pytest tests`: 478 passed, 14 skipped. The full `run_v12.sh` was not rerun from the raw benchmark matrices for v7.1.
