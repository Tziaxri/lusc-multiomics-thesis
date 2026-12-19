# CHANGELOG_METRICS — code v7 (thesis v11.5)

> This document records the historical code-v7 comparison. Its 383 fields check agreement with archived expectations, including seven text or logical fields. See [v11.6 methods and corrections](docs/REPRODUCTION_v116.md) for the current evaluation, populations and verification scope.

Numeric changes between the thesis v11.x tables (code v6.3, `results/v11/`, `results/v113_tables/`) and the code-v7 run
(`run_v12.sh`, 14 Dec 2026, wall time 12m5.665s; outputs in `results/v12/`). Every value below is read from
`results/metrics_manifest.json` (383 metrics) or from `build/cmp_v11_v12.tsv` (written by `tools/compare_results.py`).

## 1. Headline numbers: no change

* All 58 headline claims of the Phase-1 audit are recomputed from `results/v12/` (58/58 covered, split into
  100 atomic values). All match the value printed in thesis v11.4 except one known correction (Section 3).
* `tests/test_headline_numbers.py` + `tests/test_cohort.py`: 492 tests pass (383 canonical values, 100 printed-thesis checks, coverage, manifest sync,
  macro names, cohort rules). A mutation check (NRF2 altered 145 → 146 in a copy of the results) fails exactly the two expected tests.
* The two claims that Phase 1 could not verify are now verified from the frozen MOFA2 outputs of `msc_thesis@a2ca82ca`:
  total R² 44.0857 / 44.8866 / 31.5381% (thesis 44.1 / 44.9 / 31.5%), iterations
  427–651 and 12–13 active factors over 10 seeds (thesis 427–651; 12 or 13).
* Phase-1 claims marked "recomputed; no saved output" now have saved outputs: clinical Cox OS (`survival/clinical_cox.tsv`:
  n 424, 186 deaths; age per 10 y HR 1.2428 (1.0389–1.4866);
  stage III–IV HR 1.5514 (1.0682–2.2533)), smoking (131 current +
  327 reformed = 458 of 487) and the raw dimensions (20531 / 1046 / 5000).

## 2. Table-level comparison, v11 → v12

397 files exist in both trees: 385 byte-identical, 12 different. The largest numeric difference in any
file is 3.06e-13; no difference reaches a printed digit.

| File | Largest absolute difference | Column | Cause |
|---|---|---|---|
| `cpg_annotation.tsv` | 0.00e+00 | pos | data.table 1.18 writes empty fields as `""` (content identical) |
| `de_s18/paired_limma_trend_RNA.tsv` | 3.06e-13 | B | floating-point summation (limma 3.66.0 / fgsea 1.36.2 vs 3.64.3 / 1.34.2) |
| `de_s18/paired_limma_trend_miRNA.tsv` | 1.03e-13 | B | floating-point summation (limma 3.66.0 / fgsea 1.36.2 vs 3.64.3 / 1.34.2) |
| `enrichment_de.tsv` | 1.02e-14 | NES | floating-point summation (limma 3.66.0 / fgsea 1.36.2 vs 3.64.3 / 1.34.2) |
| `omics/mirna_target_control.tsv` | 1.07e-14 | mirna_logFC | floating-point summation (limma 3.66.0 / fgsea 1.36.2 vs 3.64.3 / 1.34.2) |
| `omics/mirna_target_pairs.tsv` | 0.00e+00 | — | last-bit difference in one p-value (2.2e-15) |
| `omics/mirna_target_shift.tsv` | 1.07e-14 | mirna_logFC | floating-point summation (limma 3.66.0 / fgsea 1.36.2 vs 3.64.3 / 1.34.2) |
| `fgsea_curves.tsv` | 9.99e-16 | ES | floating-point summation (limma 3.66.0 / fgsea 1.36.2 vs 3.64.3 / 1.34.2) |
| `fgsea_ranked_stat.tsv` | 1.03e-13 | t | floating-point summation (limma 3.66.0 / fgsea 1.36.2 vs 3.64.3 / 1.34.2) |
| `mofa_cpg_correlations.tsv.gz` | 0.00e+00 | Factor1 | formatting only (numeric difference 0) |
| `rna_limma_diagnostics.tsv` | 1.03e-13 | t | floating-point summation (limma 3.66.0 / fgsea 1.36.2 vs 3.64.3 / 1.34.2) |
| `rna_top_de.tsv` | 9.95e-14 | t | floating-point summation (limma 3.66.0 / fgsea 1.36.2 vs 3.64.3 / 1.34.2) |

The survival refits reproduce the thesis verification tables exactly (`factor_refits`, `factor_agreement`, `clinical_cv`: maximum
difference 0.0; formatting only). `tcga.tsv`, `nrf2_labels.tsv`, `cpgs.txt`, the benchmark CV folds and all five biomarker tables
(`bench_biomarkers/`) are byte-identical.

## 3. Corrections to the thesis text (to apply in Phase 3)

| Item | v11.4 | Data | Source |
|---|---|---|---|
| Figure 3.5 note, SOX2 amplification in classical tumours | 66% | 65.5% (127/194) → 65% | `v113/subtype_tracks.tsv` |
| Methods, MOFA2 preprocessing | "centred and scaled per feature" | features centred; view-level scaling (`scale_views = True`) | `node03a_mofa_fit.py` |
| Methods, RNA feature selection | "top 4,000 genes" | top 4,000 by MAD of log2(RSEM + 1) | `node03a_mofa_fit.py` |

## 4. Software versions

| Package | Thesis v11.x | Code v7 run | Effect |
|---|---|---|---|
| limma | 3.64.3 | 3.66.0 | ≤ 3.1e-13 in moderated statistics |
| fgsea | 1.34.2 | 1.36.2 | ≤ 1.0e-14 in NES |
| survival | 3.8.9 | 3.8-12 | none (survival tables identical) |
| msigdbr | 26.1.0 | 26.1.0 | none |
| progeny (R; test only) | — | 1.32.0 | native parity passes at top = 10 and 100 |

Bioconductor 3.21 builds of limma 3.64.3 and fgsea 1.34.2 are not on bioconda, so the v7 run uses Bioconductor 3.22 (`renv.lock`).

## 5. Code changes that could affect numbers

* `s28a_genesets.R` (new): v6.3 `s28` read `genesets_gobp_kegg_wpnrf2.tsv.gz`, which no stage wrote. Rebuilt from msigdbr 26.1.0
  (GO:BP, KEGG_LEGACY, `WP_NRF2_PATHWAY`); `s28` then reproduces all five v11 biomarker tables byte for byte.
* `s23_nrf2_label.py`: protein changes are sorted before joining, so the label table no longer depends on API order (byte-identical).
* `enet_nrf2.py`: saga `random_state = 20261203`. The cached v11 predictions were made without it, so the thesis AUROCs are
  unchanged. The effect on a retraining run (`RUN_BENCHMARK=1`) has not been measured [not run — REQUIRES RE-RUN to quantify].
* `thesis_survival.R`: also writes the clinical Cox table with per-term Schoenfeld p-values (`zph_term_p`).
* `tests/test_progeny.R`: source path fixed; reference outputs frozen from `tcga-lusc-multiomics@22f8291`.
* Figure scripts: the 24 strings flagged in the Phase-1 audit are resolved. Counts are read from pipeline tables (study design,
  methylation, methylome, MOFA2 views and overview, NRF2 targets and benchmark, PROGENy, MA plot, volcano, subtypes); the remaining
  literals are rotation angles and the 0.05 threshold. Re-rendered figures are pixel-identical. `savefig` resolution 300 → 600 dpi.

## 6. New numbers (robustness and sensitivity analyses; all covered by the tests)

**Survival endpoints (s41; TCGA-CDR).** OS n 487 (208 events), DSS 437 (85),
PFI 488 (144). Deaths: cancer 87, other 75, unknown 50;
other causes = 0.463 of known causes. 5-year survival OS 0.478, DSS 0.694, PFI 0.544. Stage III–IV
cause-specific HR: cancer 2.887 vs other causes 0.539. Subtype vs basal (DSS): primitive
3.681 (p 0.001), secretory 2.956 (p 0.003). Factors with FDR < 0.05: OS
none; DSS F5, F7; PFI F7. NRF2 alteration HR: OS 1.032 (p 0.840),
DSS 0.739, PFI 0.774.

**Batch audit (s40).** Plate linkage across assays: Cramér's V RNA–methylation 0.996,
RNA–miRNA 0.995; plate vs TSS 0.491. gPCA p ≥ 0.076;
DSC 0.250–0.331. 34/65 adjusted factor–batch tests have FDR < 0.05;
excess η² after biology adjustment: F8 0.138 (largest factor), F1 0.026, F5 0.009.
Plate-centred: F1 subtype η² 0.615 → 0.572; F4 purity ρ
-0.747 → -0.660; F2 NRF2 OR 0.529 → 0.545.

**Proportional hazards (s42).** OS factor models: smallest term p 0.0624, smallest global p
0.3356, max |dfbetas| 0.397. PFI: stage violates PH (p 0.0293–0.0453); after
stratifying by stage the smallest global p is 0.174 and F7 HR 0.758 (FDR 0.029).
Clinical OS model: pack-years term p 0.0095.

**GO themes (s46).** 1391 DE GO:BP terms → 24 clusters (14 with ≥ 5 terms); 1387 factor terms
(simona drops 1 term without annotation) → 18 themes (15 with ≥ 5).

**Clinical EDA (s47; hypothesis-generating).** 38/437 tests with FDR < 0.05. Pre-specified: NRF2 vs current
smoking p 0.574; basaloid histology vs subtype p 0.026 (FDR 0.157); diagnosis year vs
PROGENy Androgen ρ -0.267; central location vs island score FDR 0.0133.
