# Provenance of frozen inputs (code v7)

Every input the pipeline does not regenerate from the raw benchmark release is kept in `data/frozen/` and listed in
`data/frozen/MANIFEST.tsv` with its upstream location, git blob ID and SHA-256. `thesis_prepare_inputs.py` checks
the git blob IDs in `data/verification/sources.json` before it builds the thesis tables, and `run_v12.sh` stops if the
rebuilt `tcga.tsv` is not byte-identical to the table used in the thesis.

## Upstream repositories (private; cloned 14 Dec 2026)

| Repository | Commit | Used for |
|---|---|---|
| Tziaxri/msc_thesis | `a2ca82ca442653adea17dafdebc3ba612cf061f6` (historical) | MOFA2 fit (Node 3A), clinical harmonisation (Node 0), tumour scores and purity (Node 2), archetypes (Node 4), consensus labels and CV folds (Node 6) |
| Tziaxri/msc_thesis | `4066a3f0c6b353ed9129e8c8505a2e72b70b3f32` (repository) | raw `exp` blob check; cBioPortal snapshot (`lusc_tcga_pan_can_atlas_2018`: MC3 mutations, GISTIC2 calls) |
| Tziaxri/tcga-lusc-multiomics | `22f829163fca360de1d04f9b02b177a2ccc8f977` | separate analysis line; QC cross-checks only (sex concordance, CDR vs Xena survival) and repository templates |

## MOFA2 verification (thesis Section 2.4 and Chapter 4)

The thesis MOFA2 numbers were checked against the frozen outputs of `msc_thesis@a2ca82ca`
(`outputs/node03/`; fit code copied to `legacy/upstream_msc_thesis_a2ca82ca/pipeline/node03a_mofa_fit.py`).

| Quantity | Thesis | Frozen output | File |
|---|---|---|---|
| Total R², mRNA / methylation / miRNA (union design) | 44.1 / 44.9 / 31.5% | 44.0857 / 44.8866 / 31.5381 | `node03a_summary.json` |
| Iterations across 10 seeds | 427–651 | 427–651 (all converged: True) | `mofa_runs_union.tsv` |
| Active factors across seeds | 12 or 13 | 12–13; best seed 4 (ELBO -3702699.39, 13 factors) | `mofa_runs_union.tsv` |
| Factors matched in 9/9 seed comparisons (abs r > 0.85) | F1, F2, F5, F13 | F1, F2, F5, F13 | `mofa_stability_union.tsv` |
| Factor scores | — | git blob `f37adbf5` | `mofa_Z_union.tsv` |

Fit settings (mofapy2; `node03a_mofa_fit.py`): 15 initial factors, spike-and-slab + ARD weights, `dropR2 = 0.01`,
convergence `slow`, `maxiter = 5000`, `startELBO = freqELBO = 1`, `scale_views = True`, seeds 1–10. Inputs: the top
4,000 genes by MAD of log2(RSEM + 1) among symbol-annotated genes; all 3,371 gene-, enhancer- or promoter-associated
CpGs (the 4,000-CpG cap was not reached); 324 expressed microRNA precursors. Features are centred, not scaled; view
scaling comes from `scale_views`. The thesis Methods text says "centred and scaled per feature"; this is corrected in
thesis v11.5. The weight matrices (`mofa_W_union_*.tsv.gz`) are also frozen, so factor annotation by weights is
possible.

**Reconstruction (sensitivity check, not the thesis fit).** The Node-1 export that fed Node 3A is not public.
`workflow/robustness/prep_mofa.py` + `fit_mofa.py` rebuild approximate views from the raw release (5 seeds). Known
deviations: RNA top 4,000 by variance (not MAD); features z-scored with `scale_views = False`; miRNAs by variance;
convergence `medium`, `freqELBO = 5`. The CpG set (3,371) is the same. Concordance with the thesis factors is in
`results/robustness_cached/mofa_baseline_match.csv`.

## Leverage and batch gate of the original fit

Node 3A refits all seeds if any factor has a sample leverage above 0.90, or if batch η² exceeds 0.90 for tissue
source site, plate or missing-view pattern (at most three rounds). The frozen runs table records round 1 only, so no
refit was triggered.

## Other frozen inputs

* `msc_thesis_4066a3f/.../cbioportal/*.json`: the offline cBioPortal snapshot read by `s22_cbio_from_frozen.py` (no
  network access at run time). `nrf2_labels.tsv` is rebuilt byte-identical from it.
* `gdc/gdc_aliquots.tsv`: GDC aliquot barcodes (plate = characters 22–25), retrieved 14 Dec 2026 by
  `s39_fetch_gdc_aliquots.py`; refreshed only with `REFRESH_GDC=1`.
* `analysis_mofa/DMP_tumour_vs_normal_paired_limma.csv`: paired tumour–normal methylation table (4,621 CpGs); code in
  `legacy/upstream_analysis_mofa_04_methylation.py`.
* `project/`: `tcga_nrf2_scores_cnv.tsv` (patient order and NRF2 score table) and `mofa_factor_atlas.tsv` (per-factor
  R² and seed stability; regenerated identically by `s03_mofa_atlas.py`).
* `overleaf_verification/`: the verification tables shipped with the thesis source; `run_v12.sh` compares the
  rebuilt tables against them.

Raw inputs that are not redistributed (paths in `config/local_paths.env`): the Rappoport & Shamir benchmark release
(`exp` git blob `1782045a` checked), the MOGONET package data (`MANIFEST.md5`), TCGA-CDR Table S1 (Liu et al., 2018)
and the Zhou et al. HM450 hg38 probe mask.

## File list (`MANIFEST.tsv`; paths relative to `data/frozen/` unless they start with `legacy/`)

| File | Source | Git blob | SHA-256 | Bytes |
|---|---|---|---|---|
| `msc_thesis_a2ca82ca/outputs/node00/clinical_harmonised.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node00/clinical_harmonised.tsv | `2136005ea0b0` | `2558098fed8f1d33c0d5bbe3a66105f061c9a04513844d1bd95cb4996b3c6389` | 208,773 |
| `msc_thesis_a2ca82ca/outputs/node02/tumour_scores.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node02/tumour_scores.tsv | `66327577aa05` | `f51724f05cc6a39a85fe62d3c35dd3027d8944d0a3d2b00d16cf1df6d3f30656` | 553,330 |
| `msc_thesis_a2ca82ca/outputs/node02/purity_estimates.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node02/purity_estimates.tsv | `dae45d303853` | `49ce9e0634e6c819b9c27373490a6c50b8234f1a11864b65009091138350a563` | 57,135 |
| `msc_thesis_a2ca82ca/outputs/node03/mofa_Z_union.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/mofa_Z_union.tsv | `f37adbf53ad0` | `cc777e80617812cc510e75a2159907594bbfa0f8e99c3e76be6953675c8c8508` | 132,545 |
| `msc_thesis_a2ca82ca/outputs/node03/factor_orientation.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/factor_orientation.tsv | `166846b438ff` | `ba78b3249d3881a94acecfde7f8d01367cd6240f209cd28ef54b4c4249220826` | 179 |
| `msc_thesis_a2ca82ca/outputs/node03/factor_survival_cox.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/factor_survival_cox.tsv | `17066bb1fed5` | `99a0de5675346e2842bb98fb7181ec8203a3b94f0b2491ba967898f8e065a587` | 6,385 |
| `msc_thesis_a2ca82ca/outputs/node03/mofa_r2_union.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/mofa_r2_union.tsv | `1ca7539d2500` | `bc48c969e8551797860e1595fa4712d515e4444637e7a8e59db54d2d9b56beda` | 857 |
| `msc_thesis_a2ca82ca/outputs/node03/mofa_runs_union.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/mofa_runs_union.tsv | `7fbccf9c6603` | `f49ba90a9b580103becb51bca30a750942c8c9ec97c023e953b1ce8451ebe3fb` | 1,133 |
| `msc_thesis_a2ca82ca/outputs/node03/mofa_stability_union.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/mofa_stability_union.tsv | `c1f72e981d86` | `5c5c58b897b4628b947da4150a3b770429f28ebd228dd70ed1528155df4b1e45` | 934 |
| `msc_thesis_a2ca82ca/outputs/node03/mofa_stability_pairs_union.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/mofa_stability_pairs_union.tsv | `aa2004a5963d` | `3b471546f14cc5c43cbaa6026d9bbfce44882a4bcfdc68f90137be412af8f401` | 3,714 |
| `msc_thesis_a2ca82ca/outputs/node03/mofa_seed_similarity_union.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/mofa_seed_similarity_union.tsv | `29a468db0434` | `c365598652435ac845302697c5ab862cc20f8c3313fa78ed5be0269454a972f0` | 1,811 |
| `msc_thesis_a2ca82ca/outputs/node03/mofa_leverage_union.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/mofa_leverage_union.tsv | `a494c27573d5` | `f2795c9adedf09668fb2047cba0cefd5d7cdbfe61f7a6c007aa33626d0f5bbbd` | 2,023 |
| `msc_thesis_a2ca82ca/outputs/node03/node03a_summary.json` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/node03a_summary.json | `5e9ad2fc79b2` | `2b1304bf52b58738b30be53e54776b455e20d05a01d3316a889bbd3d8e38a94d` | 3,287 |
| `msc_thesis_a2ca82ca/outputs/node03/factor_summary.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/factor_summary.tsv | `523a8aed0f58` | `ba6c65ac1ae2bdc327a765cc6fc555d6260e69352d96071209d8bf963fedaa6c` | 3,628 |
| `msc_thesis_a2ca82ca/outputs/node03/mofa_W_union_mRNA.tsv.gz` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/mofa_W_union_mRNA.tsv.gz | `00e64549b62a` | `a34e9208c768143057ab20507f9a6f805b0bd50f9a3d7ee5e8710f335405d850` | 507,407 |
| `msc_thesis_a2ca82ca/outputs/node03/mofa_W_union_methylation.tsv.gz` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/mofa_W_union_methylation.tsv.gz | `081244083bf1` | `67b6093e4ba806d805f315ecbffb1b5c51bd8078ae0f459134ec64b9f00e2423` | 431,346 |
| `msc_thesis_a2ca82ca/outputs/node03/mofa_W_union_miRNA.tsv.gz` | Tziaxri/msc_thesis@a2ca82ca:outputs/node03/mofa_W_union_miRNA.tsv.gz | `f8b05a16cb66` | `56cd203f47533364c0462fe1969efeddc682bb63207dca5a78078afae2f2cce3` | 41,688 |
| `msc_thesis_a2ca82ca/outputs/node04/barycentric_total_k3.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node04/barycentric_total_k3.tsv | `6eec11634abd` | `46916e74c2c8862b13833dba00fc45840635e9a0904f89ad663cec3a872aefe8` | 23,548 |
| `msc_thesis_a2ca82ca/outputs/node04/archetype_selection.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node04/archetype_selection.tsv | `2a6e0294ced6` | `c50088562a5217373bad858c07f5bd40abff1567fe479c6c3843bc40513ee996` | 2,760 |
| `msc_thesis_a2ca82ca/outputs/node06/consensus_labels.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node06/consensus_labels.tsv | `17834e81ea9f` | `a5cbfd738b9e8238a841d881fd5f159f9b93e93e32ffdf46212e7a31e07a5934` | 41,515 |
| `msc_thesis_a2ca82ca/outputs/node06/mprs_cv_folds.tsv` | Tziaxri/msc_thesis@a2ca82ca:outputs/node06/mprs_cv_folds.tsv | `1ae3578c42fa` | `977d95e8544558cf0d623949b868d18f436385f719e76ab374313b07004c8ff6` | 20,951 |
| `msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal/genes_and_lists.json` | Tziaxri/msc_thesis@4066a3f0:thesis_v3_analysis/data/cbioportal/genes_and_lists.json | `1daecc615bd4` | `5657fa901bee154558468053f10747111b4d1276d7f02cf4371b9fbb7ccb66b2` | 28,471 |
| `msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal/mutations_panel.json` | Tziaxri/msc_thesis@4066a3f0:thesis_v3_analysis/data/cbioportal/mutations_panel.json | `795d1d3c2395` | `61d21336a3dd1e834c57faac2e181ac5699b7a601822a2429624f4406e2fff2b` | 1,953,349 |
| `msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal/gistic_panel.json` | Tziaxri/msc_thesis@4066a3f0:thesis_v3_analysis/data/cbioportal/gistic_panel.json | `425dc477afc7` | `22ba9719b41c9c605a50b914c4fb8af6dcaf61fce84b58a044be4a68826880c9` | 8,029,508 |
| `msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal/sample_lists.json` | Tziaxri/msc_thesis@4066a3f0:thesis_v3_analysis/data/cbioportal/sample_lists.json | `9dd6b3f6068d` | `4b6a93a7a81cf666b7e8b8a631360f355eed28405d17781307dd5d2c8191f787` | 2,711 |
| `legacy/upstream_msc_thesis_a2ca82ca/pipeline/node03a_mofa_fit.py` | Tziaxri/msc_thesis@a2ca82ca:pipeline/node03a_mofa_fit.py | `0095b88982c9` | `d67ed7aea55da48bec1f2234babd97fa2b40055e8c345857ad207588ce6c2f35` | 16,861 |
| `legacy/upstream_msc_thesis_a2ca82ca/pipeline/node03b_associations.R` | Tziaxri/msc_thesis@a2ca82ca:pipeline/node03b_associations.R | `f0f11f4ad929` | `a4783fbbd06d5dfbbbb2ee1b271f2152a1a4c745d1e75011554e76bbb8ab7c25` | 16,839 |
| `data/verification/pathway_subtype_contrasts.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/pathway_subtype_contrasts.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `3d0abd183d276001b7174e98fd3836d643b960969f07b4e6627f82a1249602d4` | 8,927 |
| `data/verification/cptac_freeze_cases.txt` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/cptac_freeze_cases.txt (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `2a7c1d3c403324e85e1e15ec97df14fa0e3481a7f5ee85280b49cc024a5b2702` | 1,080 |
| `data/verification/nrf2_regulon.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/nrf2_regulon.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `af228c44ae6e4b3c420d544985bda014f5f7c1c913ec23c1170900d080f4e7dd` | 209 |
| `overleaf_verification/data/cptac.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/cptac.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `3d2ad17cde8f5b5c218e008b9ab241b54d584bef023ac19aa62a267fc2a00bf0` | 6,966 |
| `overleaf_verification/data/archetype_selection.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/archetype_selection.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `c50088562a5217373bad858c07f5bd40abff1567fe479c6c3843bc40513ee996` | 2,760 |
| `overleaf_verification/data/mprs_cv_folds.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/mprs_cv_folds.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `977d95e8544558cf0d623949b868d18f436385f719e76ab374313b07004c8ff6` | 20,951 |
| `data/verification/pathway_mirna_target_enrichment.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/pathway_mirna_target_enrichment.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `84c459293fd086640087e5d83404c374b3909dea3b5bc859a9b46b6e5e1e2963` | 61,262 |
| `overleaf_verification/data/tcga.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/tcga.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `0296bb6464819df1b9a4fe3de926017e90688da19e5330f2007a17f5ef7f7305` | 375,458 |
| `data/verification/pathway_survival_cox.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/pathway_survival_cox.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `693c25151deac27854b98225fc608dc175134e4b697f5c447e5505daad1cbfed` | 2,657 |
| `data/verification/nrf2_expression.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/nrf2_expression.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `5bd321698c24668071a3e70fa8be277c16d7f46391d06433ad0392a234af29a3` | 139,808 |
| `data/verification/pathway_receptor_check.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/pathway_receptor_check.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `3c538017f2414d3a1f46d2f1d5d08166738fe06afabfdd3652d4ee6474804259` | 2,278 |
| `data/verification/sources.json` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/sources.json (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `ed09de96b6d626d1d94f9c58bae95a26572d1b248d63ebc184ea5368b0a6b79b` | 2,187 |
| `overleaf_verification/data/factor_survival_cox.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:data/verification/factor_survival_cox.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `99a0de5675346e2842bb98fb7181ec8203a3b94f0b2491ba967898f8e065a587` | 6,385 |
| `overleaf_verification/tables/clinical_cv.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/clinical_cv.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `65affef86f60122655d58906c0451bc948e5a6d4dea10e2be484ceac27934721` | 4,373 |
| `overleaf_verification/tables/nrf2_footprint_sensitivity.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/nrf2_footprint_sensitivity.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `9bee1764ee29852cc11e6520ac6d283d0b0b3297d87e1b30c5fa7065d660da01` | 501 |
| `overleaf_verification/tables/biology_checks.json` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/biology_checks.json (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `c761969031abba58a1a2a35bc6b6b01ff166995cfe0ab3bef23c2cba874da2c8` | 395 |
| `overleaf_verification/tables/genotype_adjustment.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/genotype_adjustment.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `1eb451e5f7c04236f08df2bd3072c5b27d2e9ed318f8c3deae87d1f33e74b150` | 615 |
| `overleaf_verification/tables/regulator_mutation_by_subtype.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/regulator_mutation_by_subtype.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `bd690c586ab0e67cc85d00ddf62534d4b814a92f77a5029123c8b32c969e8b7e` | 81 |
| `overleaf_verification/tables/factor_footprint_genotype.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/factor_footprint_genotype.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `c723b7a4cbc6e02f446943ec0ed3eaf21d88ef011ffc55bf657254ea1352a41d` | 1,363 |
| `overleaf_verification/tables/factor_agreement.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/factor_agreement.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `5362d6e832f221d6cb04b7068d5abd3e1022edf1a549c9a8aa9fddda4890c287` | 315 |
| `overleaf_verification/tables/genotype_comparisons.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/genotype_comparisons.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `773b29b636a249cf05e0ac1521591d2158bf42542bcc9d680d2ded88176733d8` | 699 |
| `overleaf_verification/tables/matched_purity_table.tex` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/matched_purity_table.tex (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `6dab0eb03bfe5c210737f1f4f7c8cb23c078507bad44606dd5b733e67bf54bcc` | 1,005 |
| `overleaf_verification/tables/matched_purity_pathways.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/matched_purity_pathways.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `19c4e265f49cb16cb60161ab4dcd4ad53c0ed158e269ea7368ba5e2c8b7f2fb0` | 29,191 |
| `overleaf_verification/tables/pathway_refits.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/pathway_refits.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `871ec9a26f9e38912c064a826fa717c03fa206993f3184a3bf379dafa14c2337` | 9,738 |
| `overleaf_verification/tables/factor_refits.tsv` | LUSC_Thesis_Overleaf_final_v4.zip:tables/verification/factor_refits.tsv (identical in LUSC_Thesis_Overleaf_NRF2_2026-11-19.zip) | — | `9994f71bc80229b8c0e70cce826b71cebf3ff6d82db0cb06cb82b7733168ac78` | 11,441 |
| `project/tcga_nrf2_scores_cnv.tsv` | project artifact d0293dc2 (22 Nov 2026; 494 eligible tumours in thesis row order; NRF2 scores and legacy CNV/mutation flags) | — | `c59f467b76be580b683606483f2ce98e15ee4b93c1c83ce6c04f375e5f4c6ec5` | 54,737 |
| `project/mofa_factor_atlas.tsv` | project artifact 2fdf4cc3 (22 Nov 2026); columns mrna/methylation/mirna/stable_seeds re-derived by s03 from msc_thesis node03 files | — | `0e39358cc0f65946b09aeff09dc0d9b544809e420d5a4507073b024db855117e` | 2,004 |
| `analysis_mofa/DMP_tumour_vs_normal_paired_limma.csv` | Multi_Omics-for-Lung-Cancer-Thesis/analysis_mofa/results/tables/ (written by notebook_parts/04_methylation.py, 7 Oct 2026; paired limma on M-values, 40 pairs, Zhou-masked autosomal CpGs) | — | `8c275099df4f86902a225e213fc219b19f90a814f0c55f8fc69ae63ba5f51d4f` | 920,167 |
