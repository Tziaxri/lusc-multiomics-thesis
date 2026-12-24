# Guide to the datasets in the LUSC multi-omics thesis (v11.1, December 2026)

Version 11 uses **one cohort** (TCGA-LUSC), analysed layer by layer and integrated with MOFA2, and **one DNA-level label** (NRF2-pathway alteration) as a test case. Everything else that earlier
editions used (CPTAC-LSCC, the LuCA single-cell atlas, GDC STAR re-quantification, GSE81089, ABSOLUTE) has been removed; see the
last section.

## 1. Core dataset: TCGA-LUSC, Rappoport & Shamir multi-omics benchmark release

| Block | Assay (TCGA) | Features in release | Used in v11 | Tumours (01) | Normals (11) |
|---|---|---|---|---|---|
| RNA | RNA-seq, RSEM (upper-quartile normalised), log2(x+1) | 20,531 genes | DE: 18,064 genes; MOFA2: 4,000 most variable; prediction: 20,207 (label genes removed) | 501 | 51 |
| DNA methylation | Illumina 450K, beta values -> M-values | **5,000 preselected CpGs** | DE: 4,621 (autosomal, unmasked); MOFA2: 3,371 annotated; prediction: 4,935 | 370 | 42 |
| microRNA | miRNA-seq, log2(RPM+1) | 1,046 precursors | DE: 416; MOFA2: 324; prediction: 878 | 342 | 45 |
| Clinical / survival | TCGA clinical, benchmark survival file | age, sex, stage, OS | covariates and survival | patient level | - |

- **Alignment:** TCGA barcodes. The first 12 characters identify the patient; characters 14-15 give the sample type (01 primary
  tumour, 11 solid tissue normal).
- **Cohort:** 501 tumours -> 494 eligible (7 neoadjuvant excluded) -> 339 with all three views; 476 profiled for both mutations and
  copy number; 329 three-view tumours with a label (prediction cohort, 95 altered).
- **Normals** are used only for the paired tumour-normal contrasts of Chapter 3 (51 RNA, 40 methylation and 45 microRNA pairs).

## 2. NRF2-pathway label: MC3 mutations and GISTIC2 copy number (three genes only)

- **What:** TCGA PanCancer Atlas MC3 somatic mutations and GISTIC2 thresholded gene-level copy number for *NFE2L2*, *KEAP1* and
  *CUL3* (cBioPortal study `lusc_tcga_pan_can_atlas_2018`). Primary tumours only.
- **Rules (direction-aware, after Sanchez-Vega et al. 2018):** *NFE2L2* missense or in-frame indel, or high-level amplification
  (+2); *KEAP1* and *CUL3* any non-silent coding or splice-site variant, or deep deletion (-2). Tumours not profiled for both
  assays are NA, never wild type.
- **Result:** 145 of 476 profiled tumours altered (30.5%): *NFE2L2* 87, *KEAP1* 47, *CUL3* 28; 82% of altered tumours are classical.
- **Use:** label for association tests (MOFA2 factors) and target for supervised prediction. The label genes' transcripts are
  removed from the prediction features.

## 3. Derived covariates (computed from the core RNA, no new data)

- **Expression subtype** (classical, basal, secretory, primitive; Wilkerson et al. 2010): nearest-centroid assignment on the
  benchmark RNA. Used as a covariate and to stratify results.
- **ESTIMATE purity** (Yoshihara et al. 2013): RNA-based tumour purity, used only as a covariate.
- **PROGENy** (Schubert et al. 2018): activity of 14 signalling pathways from the benchmark RNA.

## 4. Gene-set resources (annotation only)

- MSigDB via msigdbr 26.1.0: GO Biological Process (7,538 sets), KEGG legacy (186 sets) and WikiPathways NRF2 pathway
  (WP_NRF2_PATHWAY), used for fgsea, over-representation and biomarker annotation.
- 19 NRF2 targets (glutathione, thioredoxin, NADPH, xenobiotic and efflux genes) for the target score. Twelve are named in Rojo de la
  Vega et al. 2018 or Taguchi and Yamamoto 2017; the source of each gene is in `results/v12/robustness/target_score/target_gene_sources.tsv`.
  An earlier version of this guide said the list was chosen in advance; no dated protocol shows this, so stage s51 tests other lists.
- Illumina 450K annotation (IlluminaHumanMethylation450kanno.ilmn12.hg19) for CpG island context, gene region and CpG-to-gene mapping.
- miRDB predicted microRNA targets (MSigDB C3 MIR:MIRDB via msigdbr 26.1.0; 2,377 sets, 372,038 pairs) for the microRNA-target analysis; precursors mapped to mature-microRNA sets by family.

## 5. Removed in v11

| Dataset | Earlier use | Reason for removal |
|---|---|---|
| CPTAC-LSCC (RNA + proteome) | external replication of the NRF2 footprint | second cohort and modality outside the focused scope |
| LuCA single-cell atlas | cell-of-origin of factors; BayesPrism reference | single-cell analysis out of scope for a bulk MSc thesis |
| GDC STAR counts/TPM | official deconvolution, BayesPrism mixture | deconvolution removed; ESTIMATE kept as covariate |
| GSE81089 | survival replication | underpowered (29 deaths); survival is no longer a main aim |
| ABSOLUTE purity | RNA-independent purity check | ESTIMATE is available for all tumours; one purity covariate suffices |
| DoRothEA / CollecTRI regulons | NRF2 footprint and TF ranking | the DNA-level label replaces the footprint as the NRF2 anchor |

## Subtype correlates: GISTIC2 and MC3 calls for six further genes (v11.3)

- **What:** GISTIC2 calls for *SOX2*, *TP63*, *PIK3CA*, *CDKN2A*, *PTEN* (and *TP53*), and MC3 mutations for *TP53*, *CDKN2A* and *PTEN*,
  from the same cBioPortal study (`lusc_tcga_pan_can_atlas_2018`), fetched by `s35a_fetch_cbio_landscape.py` into `ext/cbio_landscape.json`.
- **Rules:** amplification = GISTIC2 value 2; loss = non-synonymous mutation or deep deletion (-2); not profiled = NA.
- **Result (494 eligible tumours):** *SOX2* amplified 190/479, *TP63* 151/479, *PIK3CA* 180/479; *CDKN2A* deep deletion 127/479,
  *PTEN* 47/479; *TP53* mutated 389/476, *CDKN2A* 71/476, *PTEN* 50/476 (`inputs_manifest.tsv`).
- **Use:** descriptive tracks of the subtype figure (Fig. 3.5) only; not used in any model.
- **PROGENy footprints:** `config/progeny_human_top500.csv` (14 pathways x 500 genes, 7,000 rows) is the human PROGENy model used for all
  pathway activities.
