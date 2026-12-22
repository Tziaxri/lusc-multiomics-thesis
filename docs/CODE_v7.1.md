# Code v7.1 (22 December 2026): review checks, corrections and figures for thesis v11.7 and v11.8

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

`fig_methylation_mirna_corrected.py` redraws panels a and b of Figure 3.7 and keeps the v7 artwork of panels c to f, which need the raw benchmark matrices.

The branch `codex/lusc-v11-6-thesis` (pull request 1) is a separate analysis that refits the models concerned. It gives the same corrected values. Its file names also use `v116`, but its outputs are independent of this branch.

## Check

`LUSC_RESULTS=results/v12 pytest tests`: 481 passed, 14 skipped. The full `run_v12.sh` was not rerun from the raw benchmark matrices for v7.1.
