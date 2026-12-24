# Multi-omic integration of LUSC — analysis code v7.1 (thesis v11.9)

Code for the MSc thesis *Multi-Omic Integration of Lung Squamous Cell Carcinoma* (C. Tziastas, MSc in Applied Bioinformatics,
Aristotle University of Thessaloniki, 2026).

One cohort (TCGA-LUSC, Rappoport & Shamir benchmark release: RNA, 5,000 methylation probes of which 4,935 are CpGs, microRNA) is analysed in three parts: single-omic
analyses of each layer, MOFA2 integration, and a KEAP1–NRF2–CUL3 case study (MC3 mutations and GISTIC2 copy number of *NFE2L2*,
*KEAP1*, *CUL3*) that compares elastic net, MOGONET and a 19-gene target score. Version 7 makes the thesis rebuildable from the raw
release plus a small set of frozen upstream outputs, adds robustness analyses, and checks the quoted numbers with tests. Version 7.1 adds review checks and corrects some v7 values without
overwriting the v7 tables; branch `final-v11.9` adds the last corrections (see `docs/CODE_v7.1.md`).

## Quick start

```bash
cp config/local_paths.example.env config/local_paths.env   # set LUNG, PKG, REF and the interpreters
bash run_v12.sh                                             # ~10 min of CPU stages, then ~10 min of robustness analyses
```

`run_v12.sh` writes everything to `results/v12/` (figures in `results/v12/figures/`, 600 dpi PNG + PDF), rebuilds
`results/metrics_manifest.json` and runs the tests. Options: `RUN_BENCHMARK=1` retrains elastic net and MOGONET (GPU, about 2 h);
`REFRESH_GDC=1` re-downloads GDC aliquot barcodes. By default the MOGONET and elastic-net predictions of the thesis are taken from
`results/v11/` after checking that the cross-validation folds are identical.

## What is regenerated and what is frozen

| Regenerated from the raw release on every run | Frozen (`data/frozen/`, SHA-256 in `MANIFEST.tsv`, see `PROVENANCE.md`) |
|---|---|
| cohort, paired limma-trend (RNA, microRNA), enrichment, methylation context, microRNA targets, factor annotation and associations, NRF2 labels, benchmark folds and evaluation, survival refits, all figures, all robustness analyses | MOFA2 fit (`msc_thesis@a2ca82ca`, Node 3A; 10 seeds), clinical harmonisation, tumour scores and purity, cBioPortal snapshot (MC3, GISTIC2), paired methylation table, GDC aliquot barcodes; cached MOGONET/elastic-net predictions in `results/v11/` |

The rebuilt `tcga.tsv`, `nrf2_labels.tsv`, `cpgs.txt`, CV folds and biomarker tables are checked byte-for-byte against the thesis
versions. Upstream commits: `Tziaxri/msc_thesis` `a2ca82ca442653adea17dafdebc3ba612cf061f6` (historical) and
`4066a3f0c6b353ed9129e8c8505a2e72b70b3f32` (repository); `Tziaxri/tcga-lusc-multiomics` `22f829163fca360de1d04f9b02b177a2ccc8f977`
(QC cross-checks only).

## Layout

```
run_v12.sh             complete run order (raw + data/frozen -> results/v12 -> tests)
config/                local_paths.example.env, config.yaml (parameters, documentation), canonical_numbers.tsv (expected values),
                       progeny_human_top500.csv, r_s46_go_themes_packages.tsv
src/lusc/              cohort.py (cohort rules), metrics.py (every quoted number), robustness.py (shared loaders), figstyle.py
workflow/stages/       Python stages s00-s52, s99
workflow/R/            R stages (limma, fgsea, annotation, survival, PH tests, GO themes)
workflow/benchmark/    elastic-net and MOGONET runners
workflow/figures/      figure scripts (counts read from pipeline tables); figs_v116.py redraws most of them
workflow/robustness/   MOFA2 reconstruction (sensitivity check only)
data/frozen/           frozen upstream outputs with PROVENANCE.md;  data/verification/  blob IDs and reference tables
results/v11/           cached benchmark predictions and v11 tables;  results/v12/  output of run_v12.sh
results/metrics_manifest.json   observed value, precision, source file and SHA-256 of every number
tests/                 test_headline_numbers.py, test_cohort.py, test_corrections.py, test_progeny.R
legacy/                scripts kept for provenance only (not run), each with a header saying why
```

## Stages

| Thesis | Stage | Output |
|---|---|---|
| 2 | `s00a_cohort_manifest.py`, `s00_cohort.py` | cohort manifest and denominators (501 union, 7 neoadjuvant excluded, 494 eligible, 339 three-view) |
| 2 | `thesis_prepare_inputs.py` | `tcga.tsv` and the factor survival table from frozen upstream outputs (blob-checked) |
| 2 | `s01_prepare_rna.py`, `s03_mofa_atlas.py`, `s22_cbio_from_frozen.py` | tumour RNA matrix; MOFA2 atlas and fit summary; offline cBioPortal inputs |
| 5 | `s23_nrf2_label.py` | NRF2 labels (145/476 altered), mutual exclusivity |
| 3 | `R/s18_paired_limma_trend.R` | paired tumour–normal limma-trend (RNA 18,064 genes; microRNA 416) |
| 3–4 | `s25b_factor_gene_correlations.py`, `R/s33a_mirdb_targets.R`, `R/s24_enrichment.R` | gene–factor correlations; miRDB targets; fgsea GO:BP/KEGG |
| 4–5 | `s34_mofa_covariates.py`, `s25_mofa_associations.py` | factor covariates; factor–NRF2 associations, NRF2 survival |
| 5 | `s26_nrf2_benchmark_prepare.py` | 329 tumours, three views, 5×5 outer + 3 inner folds |
| 3 | `R/s32a_cpg_annotation.R`, `s32_methylation_context.py`, `s33_mirna_targets.py` | CpG context and cis coupling; microRNA-target analysis |
| 5 | `benchmark/enet_nrf2.py`, `benchmark/mogonet_nrf2.py` (`RUN_BENCHMARK=1`) | predictions and MOGONET importance |
| 5 | `s27_nrf2_benchmark_eval.py`, `R/s28a_genesets.R`, `s28_nrf2_biomarkers.py` | metrics and tests; gene sets; feature rankings, overlaps, ORA |
| 5–App. | `s29_bench_macros.py`, `s30_biomarker_tables.py`, `s31_appendix_tables.py` | LaTeX macros and appendix tables |
| 3 | `s35_landscape_inputs.py`, `R/s36_limma_diagnostics.R`, `R/s37_fgsea_curves.R`, `s38_methylome_scores.py` | landscape annotation, limma diagnostics, fgsea curves, methylome scores |
| 4 | `R/thesis_survival.R` | factor Cox refits, clinical Cox model (`clinical_cox.tsv`), clinical CV |
| Robustness | `s41_survival_endpoints.py` | OS/DSS/DFI/PFI (TCGA-CDR), causes of death, cause-specific hazards, subtype and factor models per endpoint |
| Robustness | `s42_ph_diagnostics.py` + `R/s42_ph_tests.R` | Schoenfeld tests, stage-stratified and time-split models, functional form, influence |
| Robustness | `s39_fetch_gdc_aliquots.py` (optional), `robustness/prep_mofa.py`, `s40_batch_audit.py` | plate/TSS/year linkage, factor η² after biology adjustment, gPCA and DSC, plate-centred sensitivity |
| Review checks | `s48_review_checks.py` | five purity measures, global subtype tests, paired model differences, classical-only intervals, Brier scores |
| Corrections | `s49_corrections.py`, `s50_corrections_v119.py` | corrected CpG background, microRNA pairs and enrichment, CpG-only methylation summaries, factor 2 by gene, pack-years (`results/v12/robustness/corrections/`) |
| Target genes | `s51_target_score_lists.py`, `s52_target_gene_expression.py` | source of each of the 19 NRF2 target genes; target score with other gene lists; expression of each gene by NRF2 status (`results/v12/robustness/target_score/`) |
| Backup | `R/s46_go_themes.R`, `s47_clinical_eda.py` | redundancy-reduced GO themes; clinical exploratory analysis (hypothesis-generating) |
| All | `s99_metrics_manifest.py` | `results/metrics_manifest.json` |

## Tests

`tests/test_headline_numbers.py` recomputes every number from `results/v12/` with `src/lusc/metrics.py` and checks it against
`config/canonical_numbers.tsv` at the precision printed in the thesis. This covers all 58 headline claims of the Phase-1 audit
(split into atomic values), the MOFA2 fit facts, the clinical Cox table and every robustness key number. For the headline claims it
also checks the value printed in thesis v11.4. One claim is a known correction: the Figure 3.5 note prints SOX2 amplification in 66%
of classical tumours, but the data give 127/194 = 65.5% (65%). `canonical_numbers.tsv` is written once from a reviewed run
(`s99_metrics_manifest.py ... --init-canonical`); later runs only compare against it, so any numeric drift fails the tests.
`test_corrections.py` checks the values corrected after v7; `test_cohort.py` checks the cohort rules; `test_progeny.R` checks the PROGENy implementation against fixtures.

## Environments

* Python 3.11.18 (`environment.yml`): pandas 2.3.3, scipy 1.17.1, statsmodels 0.15.0, lifelines 0.30.3, scikit-learn 1.9.1,
  mofapy2 0.7.5, matplotlib 3.11.2, pytest 9.2.0.
* R 4.5.3, Bioconductor 3.22 (`renv.lock`): limma 3.66.0, fgsea 1.36.2, msigdbr 26.1.0, survival 3.8-12, progeny 1.32.0,
  IlluminaHumanMethylation450kanno.ilmn12.hg19 0.6.1. The thesis v11.x tables were produced with limma 3.64.3 and fgsea 1.34.2;
  differences are listed in `CHANGELOG_METRICS.md`.
* Stage s46 only: simplifyEnrichment 2.4.1 with GO.db and org.Hs.eg.db 3.22.0 (`config/r_s46_go_themes_packages.tsv`).
* MOGONET retraining: PyTorch 2.6.0 (CUDA 12.4); the cached run used an NVIDIA RTX 4060 Ti (8 GB).

## Reproducibility notes

* All data-adaptive steps of the prediction benchmark (feature selection, scaling, tuning, graph construction) are fitted inside
  training folds; every model uses the same folds.
* Seeds: folds 20261203 + repeat (outer) and 1000 × repeat + fold (inner); fgsea 20261203; elastic-net saga 20261203 (v7; the
  cached predictions predate it); MOGONET three seeds per fold; s40 permutations 2026; s41 Aalen–Johansen 20261214; s46 2026.
* MOFA2 factors come from the frozen fit. Its total R² (44.1 / 44.9 / 31.5%), iterations (427–651) and active factors (12–13) are
  verified against `node03a_summary.json` and `mofa_runs_union.tsv` (see `data/frozen/PROVENANCE.md`). Features were centred, with
  view-level scaling (`scale_views = True`).
* `s18` strips quote characters from identifiers before filtering (fixes a no-op filter of unannotated genes in v5).
* The robustness analyses are sensitivity checks. They do not change the thesis results; their numbers are covered by the same tests.

## Licence and citation

MIT (`LICENSE`); cite with `CITATION.cff`. Data keep their own terms (`docs/DATASETS_GUIDE.md`); reproduced literature figures are
credited in `docs/FIGURE_CREDITS.txt`.
