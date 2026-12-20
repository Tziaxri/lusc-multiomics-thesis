# Inputs for the v11.6 latent and pathway checks

These three small tables contain identifier changes and aggregate correlations. They contain no measurements, scores or identifiers for individual participants. The original source snapshots referenced below are private. The supplied tables and existing archived weights make the calculations usable without access to those snapshots.

## Reproduce from a checkout

Run from the analysis repository root with the Python environment specified in `environment.yml`. Use a fresh directory per run. Both stages can share that directory.

```bash
python workflow/v116/progeny.py --out build/check-latent
python workflow/v116/latent.py --out build/check-latent
```

This checks the frozen scores, masks, run summaries, recovery counts, complete-case correspondence, signed weights and association results. The default DNA input is the archived `results/v12/nrf2_labels.tsv`. To use regenerated labels, add `--results DIRECTORY` or `--v7 DIRECTORY`. That directory must contain `nrf2_labels.tsv`.

For observed-entry R² and paired activity analysis, set `LUNG` to the unmodified benchmark directory. The scripts validate input hashes and align samples and features by key.

```bash
python workflow/v116/progeny.py --lung "$LUNG" --out build/rebuilt-latent
python workflow/v116/latent.py --lung "$LUNG" --out build/rebuilt-latent
python -m pytest -q tests/test_v116_latent.py tests/test_v116_progeny.py
```

Export `LUNG` before invoking pytest to include the raw-assay tests. Use `--private-dir build/latent-private` only for local diagnostics. The pathway command then saves individual tumour scores and paired differences. The latent command writes `mofa_scaled.npz` with string arrays for samples and features plus three sample-by-feature matrices with NaN for absent views. Keep these files local, separate from the aggregate output. The archive loads with `allow_pickle=False`.

The optional `--fit-hdf5 FILE` checks the original winning binary and its transformed data. The optional `--complete-scores FILE` independently recomputes the complete-case assignment. Both files are read only after validating their recorded digests. The public workflow requires neither file.

## How the identifiers were derived

The history reference is `msc_thesis` commit `a2ca82ca442653adea17dafdebc3ba612cf061f6`. The identifiers reflect that release. A new annotation release can lead to different mappings.

* **rna_symbol_changes.tsv** contains exceptions to the raw symbol before the vertical bar in each RNA feature identifier. The source is `outputs/node01/mrna_gene_annotation.tsv`, SHA-256 `13d8a270baa0cfdc75b8507228abb4fdc34f459bcc5e8cd523a142d50763f728`. The 18,088 rows with RSEM ≥ 1 in at least 20% of 494 eligible tumours were compared by raw identifier with the 17,972 retained rows. The 116 retired Entrez identifiers were excluded. The 2,679 new or changed symbols were recorded. No constant or repeated current symbol remained. The code checks the full filter sequence and the named 4,000-gene MAD set before reconstructing MOFA inputs.
* **progeny_aliases.tsv** maps 197 otherwise unmatched targets of `config/progeny_human_top500.csv` to retained expression symbols. Direct matches take priority. For 196 targets, AnnotationDbi 1.72.0 with org.Hs.eg.db 3.22.0 returned a single ALIAS-to-SYMBOL mapping present in the expression panel. One remaining JAK–STAT target, C5orf56, was linked to IRF1-AS1 using the above RNA annotation at Entrez 441108. This additional link restored historical coverage and was verified against archived tumour and paired scores. Repeated source–target edges are averaged. The original design has 5,197 distinct matched targets and 6,391 edges. The pathway fit includes all 17,972 expression rows with zeros for unmatched weights, an intercept and the 14 signed pathways.
* **complete_matches.tsv** contains 13 aggregate factor assignments. They were recalculated from `outputs/node03/mofa_Z_union.tsv` and `outputs/node03/mofa_Z_complete.tsv` by maximising total absolute Pearson correlation on 339 shared participants. The latter file has SHA-256 `1bf98fdf91a7d5072e4d2caeec829560accc754021440812b4504ae69881b698`. Assignments and signs agreed with the historical `outputs/node03/mofa_union_vs_complete.tsv`. The public stage also checks the assignment and absolute correlations against the existing `factor_summary.tsv`. `archive_sign` refers to unflipped union scores. Multiply it by the union orientation to align the complete score to the displayed union direction.

## Interpretation

The original Node 1 export rounded transformed assay matrices to five decimals before MOFA and pathway inference. The stage reconstructs the RNA and precursor filters. It reuses the 3,371 fitted CpG identifiers as the exact methylation feature list. Its R² calculation therefore conditions on the fitted probe set. The methylation differential analysis uses its own probe universe.

The Gaussian MOFA2 solution initially had 15 factors, ARD and spike-and-slab weights, and neither of those priors on the factors. Each feature was centred over its observed rows. One pooled population SD rescales each view. Absent views stay missing. A feature-specific residual precision is compatible with this preprocessing. The scores and weights have arbitrary joint sign. Factors 7, 8 and 13 are flipped in both matrices. The fixed-fit percentage compares observed-entry squared residuals against observed sums of squares. A single factor's reconstruction and the change on deleting it answer different questions and need not be additive. The optional HDF5 check verifies the archived input matrices and training trace. The public seed analysis recounts existing assignments without generating new fits. Recovery requires absolute Pearson correlation strictly above 0.85 in all nine alternatives. The complete-case check refits on an overlapping subset and provides internal sensitivity evidence. The archived approximate reconstruction varies feature selection, scaling and optimisation.

The primary DNA model compares altered and unaltered tumours, adjusting for subtype and a linear ESTIMATE purity term, with a common exposure coefficient. Outcomes use the sample SD in all 476 dual-profiled cases throughout. HC3 intervals are pointwise normal approximations conditional on the fitted scores. BH correction covers 13 factors separately in each analysis. Subgroup and alternative exposure analyses are exploratory. RNA-derived covariates can absorb part of a shared biological signal. Exposure associations do not measure biochemical activation.

The PROGENy score is a pathway slope divided by its standard error in a simultaneous gene-level regression. Genes are standardised separately in the 494-tumour and 102-paired-sample cohorts. Within-patient changes use a two-sided Wilcoxon signed-rank test with continuity correction. Four-subtype comparisons use a Kruskal–Wallis test. Each set of 14 tests receives its own BH correction. Median intervals use binomial order statistics and treat the score transformation as fixed. For 51 paired differences, the 19th and 33rd order statistics give 95.11% nominal coverage. The rank test and median interval are distinct summaries.
