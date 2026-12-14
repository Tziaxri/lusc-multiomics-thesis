# Code v7 (14 December 2026): rebuildable pipeline, robustness analyses, number tests

- **One run order.** `run_v12.sh` rebuilds every table and figure of thesis v11.5 from the raw benchmark release plus
  `data/frozen/` (SHA-256 manifest, `PROVENANCE.md`) in about 12 minutes of CPU. MOGONET and elastic-net predictions are reused from
  `results/v11/` after a fold-identity check (`RUN_BENCHMARK=1` retrains them).
- **Frozen fit verified.** MOFA2 total R², iterations, active factors and seed stability match the frozen outputs of
  `msc_thesis@a2ca82ca` (see `data/frozen/PROVENANCE.md`).
- **New stages.** s00a, s01, s03, s22 (offline cBioPortal), s28a (gene sets missing from v6.3), s39–s42, s46, s47, s99.
- **Single source of truth.** `src/lusc/metrics.py`, `config/canonical_numbers.tsv` (383 values),
  `results/metrics_manifest.json`, `tests/test_headline_numbers.py`.
- **Fixes.** Figure counts read from data; 600 dpi figures; seeded elastic net; sorted protein changes in s23; `test_progeny.R` paths.
- **Archived.** Scripts not used by the thesis moved to `legacy/` with headers.
- **Numeric changes.** None at printed precision; see `CHANGELOG_METRICS.md`.

# Thesis v11.3 (4 December 2026): single-omic and MOFA2 figures

**Length:** 74 pages: front matter 8, main text 56, appendices 6, bibliography 4. 27 figures (7 reproduced, 20 original), 15 tables. 0 undefined references, 0 overfull boxes.

## Six new figures, each with results text that interprets it
- **Fig. 3.2, the paired RNA contrast in detail** (after limma plotSA/plotMA and ComplexHeatmap).
  - The limma-trend prior follows the mean–variance dependence (d0 = 4.07).
  - The most consistent changes are a gain of mitotic and DNA-repair genes and a loss of endothelial genes.
  - *KRT5*/*SOX2* rise in 47/51 pairs and *TP63* in 45/51; *SFTPC*, *AGER* and *CLDN18* fall in 51/51.
- **Fig. 3.4, PROGENy pathway activity** (decoupler MLM).
  - Paired: 10/14 pathways differ. MAPK and PI3K rise in 47 and 46 of 51 pairs; p53 and TRAIL fall in 49 and JAK–STAT in 42.
  - By subtype, all 14 differ: secretory tumours have the highest JAK–STAT, TGF-β and NF-κB; basal the highest p53 and EGFR; primitive the lowest p53.
- **Fig. 3.5, subtypes with genomic tracks** (after TCGA 2012 Fig. 3).
  - Proportions are 40/25/24/11%, against 36/25/24/15% in TCGA.
  - Concentrated in classical tumours: NRF2-pathway alteration 62%, SOX2/TP63/PIK3CA amplification 66/48/62%, island hypermethylation (median 0.48).
  - Not as in TCGA: CDKN2A loss is subtype-dependent (classical 50%, primitive 18%), and PTEN loss is highest in basal tumours.
- **Fig. 3.6, methylome landscape** (minfi-style β densities, DMP heatmap).
  - The island hypermethylation score in tumours ranges 0.08–0.79 (normal ≤ 0.13; 366/368 tumours above the highest normal).
  - It is highest in classical tumours (p = 5e-15), and the excess persists after adjustment for purity (+0.10, 95% CI 0.08–0.13) and age.
- **Fig. 3.8, microRNA landscape.**
  - Paired heatmap and a bipartite network of the 50 strongest candidate pairs: hubs are mir-205 (12), mir-141 (10) and mir-96 (9), with 4 ZEB edges.
  - Subtype differences of the miR-200 family mostly follow purity (ρ 0.46–0.60); after adjustment they remain for mir-205 (p = 5e-9) but not for mir-200c (p = 0.51).
- **Fig. 4.4, MOFA2 in the methylation and microRNA views** (after MOFA2 plot_data_overview).
  - Factor 3 is the island hypermethylation score (ρ = −0.91): 80% of its top negative CpGs are island CpGs.
  - Factor 2 tracks overall methylation (ρ −0.68).
  - Factor 1 is linked to mir-944, which is intronic to *TP63* (Kim et al. 2015, new reference).

## Extended figure
- Fig. 3.3 gains four fgsea running-score panels (fgsea::plotEnrichmentData): DNA replication, chromatid segregation, complement, antigen presentation.

## New code
- s35a/s35 (cBioPortal calls, annotation table), s36 (limma diagnostics), s37 (fgsea curves), s38 (methylome scores); six figure scripts.
- `config/progeny_human_top500.csv`.

## Text
- Methods paragraphs for each new analysis; Appendix A rows; Abstract and Discussion sentences on the subtype correlates, factor 3 and the purity dependence of the miR-200 family.

---

# Thesis v11.2 (4 December 2026): figure audit and tool-repository figures

**Length:** 65 pages: front matter 8, main text 47, appendices 6, bibliography 4. 21 figures (7 reproduced, 14 original), 15 tables. 0 undefined references, 0 overfull boxes.

## Reproduced figures (sources, licences and sha256 in FIGURE_CREDITS.txt)
- Taken from the GitHub repositories of the tools used, at pinned commits: MOFA2 overview (bioFAM/MOFA2 website, Fig. 2.4; replaces the 2018 paper figure), MOGONET architecture (txWang/MOGONET README, Fig. 2.5; replaces the paper version) and the decoupler multivariate-linear-model schematic for the PROGENy scores (saezlab/decoupler-py, Fig. 2.2; new).
- New figures from high-impact cancer-bioinformatics papers: TCGA 2012 *Nature* Fig. 2, altered pathways in LUSC (Fig. 1.1; oxidative-stress pathway 34% altered and 62% in classical tumours, against 30.5% and 62% (119/193) here); Cantini et al. 2021 *Nat Commun* Fig. 1, the jDR benchmark on TCGA that includes MOFA (Fig. 1.3); Yoshihara et al. 2013 *Nat Commun* Fig. 1, the ESTIMATE algorithm behind the purity covariate (Fig. 2.3).
- Checked and not used: GCN README figure (graph-level batching, not what MOGONET does), fgsea README plot, PROGENy Fig. 1 (contains CC BY-SA components), Leng 2022 Fig. 1, CC BY-NC-ND figures.
- New script `workflow/figures/fetch_literature_figures.py` downloads and crops all of them and verifies their sha256 (all six reproduced byte-identically).

## Original figures
- Fig. 3.1 volcano: now reads the s18 tables used in the text (18,064 genes; 2,564 up / 3,536 down). The v11.1 figure was drawn from an older rerun (18,080 genes; 2,566 / 3,538). Counts are printed in each panel, and the up/down colours match the rest of the thesis. New dedicated script `fig_tumour_normal_volcano.py`.
- Fig. 3.3: two new panels give the two cross-layer claims a figure: e, the strongest promoter pair (cg06797068 in the first exon of *DDX43*, ρ = −0.88, 329 tumours); f, the miR-200 family and miR-205 against *ZEB1*/*ZEB2* (ρ −0.35 to −0.58; miR-205 −0.44 and −0.52). The panel c legend no longer overlaps the curves.
- Fig. 4.2b: factor 1 against factor 5 scatter added (the two subtype factors); tick labels no longer collide.
- Fig. 3.2: GO terms wrapped instead of truncated. Fig. 3.4c: tumours without mutation calls drawn as open markers. Fig. 4.3: explanatory title. Fig. 5.3c: at-risk table labels spaced.

## Accuracy fixes in the text
- Ch 1: the sentence claiming that benchmarks show complex models "seldom outperform regularised linear baselines" (cited to Cantini 2021 and Leng 2022) was not supported; neither benchmark included a linear baseline. Rewritten to state what each found. Ch 6 corrected in the same way.
- The MOGONET paper appeared twice in the bibliography (two keys); merged (66 entries).
- Methods: PROGENy scoring now cites decoupleR for the multivariate linear model. Stored activities were confirmed to be MLM t-statistics on the top-500 footprints (r = 0.970–0.997 against recomputation, against 0.65–0.98 for a weighted sum).

---

# Thesis v11.1 (3 December 2026): integration-centred framing

**Title:** *Multi-Omic Integration of Lung Squamous Cell Carcinoma* (no subtitle).

**Length:** 63 pages: front matter 8, main text 45, appendices 5, bibliography 4. 17 figures, 15 tables. 0 undefined references, 0 overfull boxes.

## Reframing
Single-omic analyses and MOFA2 are the centrepiece; the KEAP1–NRF2–CUL3 axis becomes a DNA-defined test case of the integration.
- Ch 1: research questions reordered (RQ1 single-omic layers and their coupling, RQ2 MOFA2 structure, RQ3 NRF2 test case); NRF2 section moved after the integration and assay sections.
- Ch 2: methods reordered; new paragraphs for methylation context, cis coupling and microRNA–target analysis; factor–covariate associations; NRF2 label and association methods moved to the case-study sections.
- Ch 3 *Single-omic landscape*: organised by layer (transcriptome, methylome, microRNA, structure of variation); NRF2 sections moved to Ch 5.
- Ch 4 *MOFA2*: new section on subtype, composition and clinical variables (Fig. 4.1 overview); factor-level survival; NRF2 association moved to Ch 5.
- Ch 5 *Case study: the KEAP1–NRF2–CUL3 axis*: alteration landscape, target expression, NRF2 in the MOFA2 factors (with survival), supervised prediction and biomarkers.
- Ch 6: new sections on coupling between layers and on what the factors capture; conclusions rewritten.

## New analyses (stages s32a, s32, s33a, s33, s34)
- Methylation context: gained DMPs enriched in CpG islands (OR 4.13), TSS200 (2.19) and first exons (2.59); lost DMPs in open sea (6.76) and gene bodies (1.72).
- Cis coupling (329 tumours): promoter CpGs median ρ −0.13 (70% negative; 52% negative at FDR < 0.05); gene-body CpGs median +0.08 (40% negative).
- MicroRNA targets (miRDB): targets of up- and down-regulated microRNAs both shifted down (no direction-specific effect); excess anticorrelation over non-targets only for mir-429 (OR 2.08) and mir-200b (1.70); all five miR-200 family members anticorrelated with ZEB1 and ZEB2 (ρ −0.35 to −0.58); 647 candidate regulatory pairs.
- Factor covariates: subtype η² 0.61 (F1), 0.50 (F5); purity associated with 10 of 13 factors (F4 ρ −0.75); stage and age |ρ| ≤ 0.15; pack-years and survival none.

## Figures
New: Fig. 3.3 (methylation context, cis coupling, microRNA targets), Fig. 4.1 (MOFA2 overview with covariate map). Rebuilt: Fig. 2.1 (study design), Fig. 5.3 (NRF2 factors and survival). Removed: separate survival figure (factor hazard ratios now in Fig. 4.1).

---

# Thesis v11 (3 December 2026): focused MSc edition

**Title:** *Multi-Omic Integration of Lung Squamous Cell Carcinoma and the KEAP1–NRF2–CUL3 Axis* — subtitle *An integrative bulk multi-omic study with MOFA2 and MOGONET*.

**Length:** 53 pages (v10: 119): front matter 7, main text 38 (pp. 1–38 arabic), appendices 5, bibliography 3. 16 figures, 15 tables. 0 undefined references, 0 overfull boxes.

## Structure
1 Introduction (LUSC, heterogeneity, KEAP1–NRF2–CUL3 axis with new schematic Fig. 1.1, integration rationale, assays, research questions) ·
2 Data and methods · 3 Single-omic landscape (DE, PCA, enrichment, NRF2 alteration landscape, NRF2 target expression) ·
4 MOFA2 (variance, stability, annotation, NRF2 association, stage/subtype/survival) · 5 Supervised prediction (MOGONET vs elastic net, references, graph-model properties, biomarkers) ·
6 Discussion · App. A parameters and software · App. B feature tables.

## New analyses
- Direction-aware NRF2-pathway label (MC3 + GISTIC2; Sanchez-Vega rules): 145/476 altered (30.5%); NFE2L2 87, KEAP1 47, CUL3 28; mutual exclusivity not significant; 82% of altered tumours classical.
- GO:BP/KEGG fgsea of the tumour–normal ranking and of the 13 MOFA2 factors (gene–factor correlations; MOFA2 model file unavailable).
- MOFA2–NRF2 associations adjusted for subtype and ESTIMATE purity: factor 1 association disappears; factors 2 and 6 remain (−0.58 and −0.56 SD).
- NRF2 prediction benchmark, 329 tumours, 5×5 nested CV: elastic net 3 views AUROC 0.922, RNA 0.913; MOGONET 3 views 0.842 (p = 0.003 vs RNA elastic net); single-view GCNs 0.754–0.857; subtype only 0.825; **predefined 19-gene NRF2 target score 0.914 (p = 0.91 vs RNA elastic net)**. GCN outputs saturated (64–88% of probabilities <0.01 or >0.99).
- Biomarkers: canonical NRF2 targets (SLC7A11, NQO1, AKR1C1–3, SRXN1, TRIM16L, NR0B1); 9 of top 20 RNA genes shared by elastic net and MOGONET; TXNRD1/EID3 CpGs; top-100 RNA features overlap NRF2-associated factors (elastic net 23/18 genes with factors 2/6).

## Corrections
- Paired DE counts now come from the repository stage s18 (RNA 18,064 genes, 2,564 up / 3,536 down; microRNA 416, 92 / 41); v10 quoted 17,972 genes (2,560 / 3,518) and 324 microRNAs (82 / 38) from an undocumented filtering step. Fold changes are identical. Methylation 4,621 CpGs (v10: 4,622, a line-count error).
- s18 bug fixed: quote characters prevented removal of 16 unannotated genes.
- Enrichment rerun on the corrected table: NES identical; significant sets GO 1,391 (was 1,400), KEGG 61 (was 60).
- HMOX1 log2FC −1.28 (was −1.29).

## Removed (scope)
CPTAC-LSCC, LuCA single-cell atlas and pseudobulk, BayesPrism, GDC STAR TPM and official deconvolution (EPIC, quanTIseq, MCP-counter, ABSOLUTE, CPE), DoRothEA/CollecTRI, 8-model survival benchmark (RSF, Uno C, IPCW, RMST, time-ROC, Brier, DCA, nomogram, TRIPOD), old subtype/stage/OS graph benchmark, consensus clustering/SNF/NEMO, cross-pipeline reconciliation, PVCA, MCAR, methylation promoter index, archetypes, GSE81089, mathematical appendix.

---

# Changes from the 19-Nov-2026 edition (140 pp) to the final edition (129 pp)

**Title:** *Molecular Programmes, Tumour Composition and Prognostic Limits in Lung Squamous Cell Carcinoma: an integrative multi-omic and single-cell study*

## Structure
| Old (11 chapters + 2 appendices) | New (9 chapters + 2 appendices) |
|---|---|
| 1 Background · 2 Cohort · 3 Statistics | 1 Introduction (new research questions RQ1–5 and contributions) · 2 Data and methods (one chapter; derivations moved to App. A) |
| 4 Single omics | 3 Cohort and single-omic landscapes (new Fig. 2) |
| 5 Activity/composition | 4 Composition, pathway activity and NRF2 (**new**: copy number, CPTAC RNA+protein, GSE81089; Fig. 4) |
| 6 MOFA2 · 6b Archetypes | 5 MOFA2 programmes and robustness (**new** factor atlas, Fig. 5) · 6 Continuous structure (**new** gated clustering + cross-pipeline ARI, Fig. 6) |
| — | 7 **New** Single-cell localisation (LuCA, 118,402 cells, 44 donors; Fig. 7) |
| 7 Candidates · 8 Benchmark · 9 Survival | 8 Candidates, prediction and survival limits (Fig. 8) |
| 10 Discussion | 9 Discussion and conclusions (rewritten; literature comparison, limitations, future work) |
| App. B clustering, C provenance | App. A Mathematical details · App. B Reproducibility, reconciliation, TRIPOD+AI checklist, code/data availability |

## New analyses (all numbers generated into `tex/new_numbers.tex`)
- Reconciliation of three analysis streams. Canonical cohort 501 → 494 → 339 → 334 (136 deaths). Cross-pipeline factor matching and partition ARI.
- Copy-number-aware NRF2 alteration classes (cBioPortal GISTIC). Reactome sensitivity footprint.
- External replication in CPTAC-LSCC (RNA and proteome) and survival test in GSE81089. Factor-1 projection.
- MOFA composition audit with DNA/RNA estimators and single-cell signatures.
- Donor-level pseudobulk localisation in LuCA. Single-cell signatures used as bulk covariates.

## Removed or moved
- Notation chapter. Mechanisms of malignant transformation. Survey of bioinformatics applications of archetypes. Tutorial walkthrough. Clustering-paradigm survey. Scale-diagnosis subsection. "Which calculations can be repeated?" (superseded by the code-availability section).
- Six single-panel figures superseded by composites (cohort flow, MOFA variance, MOFA stability, survival performance, validation discrepancy, archetype diagnostics). The reproduced published ParTIpy framework figure was removed, so no third-party figure permission is needed for it.
- Layout: line spacing 1.35 → 1.2, margins 26 → 25 mm, bibliography in footnotesize.

## Corrections
- Seed-stable factors (1, 2, 5, 13) and pipeline-reproducible factors (1, 2, 3, 13) are now reported separately; only factors 1, 2 and 13 meet both criteria.
- A duplicate figure label (`fig:cohort`) and ten double-included sections/labels were removed.
- Every figure is now cited in the text.

## v2 (23 Nov 2026): simplified core toolset
- **Core tools:** MOFA2 (= MOFA+), PROGENy, DoRothEA (primary NRF2 regulon) + CollecTRI (TF resource and confirmation), MOGONET (supervised benchmark vs elastic net).
- **ParTIpy / archetypal analysis removed** (methods section, results, Appendix A geometry, Fig. 6c, design figure). Pareto test was null at every k.
- **CollecTRI added** (Zenodo 8192729, md5 verified; 204 NFE2L2 targets). TCGA mutation +1.14 SD, +0.65 SD after purity + subtype. CPTAC protein AUC 0.77, RNA AUC 0.66. Not prognostic (HR 1.09 TCGA, 1.31 GSE81089).
- **Structure and single-cell chapters folded into the MOFA chapter** (now: *MOFA2 programmes: robustness, structure and cellular origin*). Consensus clustering moved to Appendix B.
- Original line spacing 1.35 restored. **127 pages.**

## v3 (23 Nov 2026): published reference figures
- Seven published CC BY 4.0 figures added with full attribution (FIGURE_CREDITS.txt): Finotello 2018, Ballard 2024, PROGENy, MOFA, Cantini 2021 benchmark, MOGONET, LuCA.
- Graph-convolution derivation removed from App. A (the MOGONET figure covers it). Abbreviations set in small type. Line spacing 1.3. **129 pages.**

## v4 (23 Nov 2026): dataset scope and bibliography
- GSE81089 removed from Methods, Figure 2.1 (study design), Figure 4.3d, Discussion, aims and abstract; kept as a one-sentence underpowered check in the NRF2 results.
- GISTIC copy number promoted to a core dataset.
- Figure 4.3d is now TCGA-only, with five NRF2 readouts including the CollecTRI footprint, and HR (95% CI) printed beside each estimate.
- Both figures are now produced by scripts in the repository: `workflow/figures/fig_nrf2_alteration_external.py` and `workflow/figures/fig_study_design.py`.
- Bibliography: numbered citations in order of first use, with ranges compressed ([14–17]). Author lists longer than three are cut to three names plus "et al.", with initials (custom `lusc-numeric.bst`, derived from unsrtnat). Month fields fixed: 0 BibTeX warnings.
- Corrected the Cantini 2021 description: nine methods, no overall winner (intNMF best at clustering, MCIA most consistent). MOFA2 is now justified by its modelling properties, not by benchmark rank.
- Each literature figure has a specific lead sentence inside its section text, replacing the generic one; spacing around floats normalised.
- 122 pages; 0 undefined references, 0 overfull boxes.

## v5 (23 Nov 2026): single-cell wording
- Subtitle changed from "An integrative multi-omic and single-cell study" to "An integrative bulk multi-omic study".
- LuCA is now described everywhere as a published reference atlas, used with its own annotations and stored embedding for two things only: cell-type localisation of bulk programmes (donor pseudobulk) and atlas-derived composition covariates. Changed in the abstract, aims, Methods §, Results § title, Figure 5.x caption, Discussion and study-design caption.
- Fixed stale text that called atlas mapping and external replication "future work" or "outside scope" (Ch. 1 Fig. 1.2 caption and §1.6, Ch. 4 "proposed single-cell validation").
- 122 pages; 0 undefined references, 0 overfull boxes.

## v6 (1 Dec 2026): review of tcga-lusc-multiomics v5.1; genome-wide CollecTRI ranking
- Compared with thesis v5.1 (branch `new`, daf7c9c). Verdict: a separate analysis line, not an improvement; our thesis stays the base (see THESIS_v51_vs_v5_comparison.md).
- Ported the one element chosen: genome-wide CollecTRI TF ranking, recomputed on our cohort (new stage `workflow/stages/s16_collectri_tf_ranking.py`, figure script `workflow/figures/fig_collectri_tf_ranking.py`, table `collectri_tf_ranking.tsv`). In TCGA, NFE2L2 ranks 1st of 743 regulators (AUC 0.81). After purity and subtype adjustment it is still 1st, with 9 of 743 regulators at q < 0.05 and MAFG 4th. In the CPTAC proteome it ranks 3rd of 589; in CPTAC RNA, 344th of 756. New Figure 4.4; one Methods sentence; one Results paragraph; two verified references (Clements 2006, Itoh 1997).
- GPU runs (MOGONET full configuration, DIABLO v4.1, R count-DE) are still not run: no `gpu_results/` on origin/new.
- 123 pages; 0 undefined references, 0 overfull boxes, 0 BibTeX warnings.

## v7 (1 Dec 2026): review pass 1, front matter and Chapter 1
- Abstract: removed "in either cohort" (GSE81089 dropped); added the genome-wide CollecTRI result; "C" changed to "Harrell's C"; plainer wording of the partition result.
- Abbreviations: sorted alphabetically; 16 terms used in the text were added (CI, CIMP, CUL3, GEO, HC3, KEAP1, MOGONET, OLS, PROGENy, RSEM, SD, TGF-β, TPM, UMAP, ...).
- Chapter 1: LUAD subsection condensed to one paragraph (the table remains); e-cigarette/cannabis, never-smoker and germline paragraphs reduced to two sentences, now with cohort smoking numbers (327 former, 131 current, 18 never-smokers of 487); clonal-evolution text merged into one paragraph.
- New §1.5 "The KEAP1–NRF2–CUL3 axis in LUSC" (mechanism, alterations, consequences, why it suits bulk multi-omics), with six verified references (Tong 2006, Taguchi 2017, Rojo de la Vega 2018, Sánchez-Ortega 2021, Itoh 1997, Clements 2006).
- Figure 1.2 redrawn as a script (`workflow/figures/fig_multilevel_heterogeneity.py`): the old box "Future work (placeholder): single-cell atlas mapping" was wrong, because the mapping is done in Chapter 5. CPTAC and LuCA are now shown as external data.
- Corrected two descriptions of what the thesis does: purity is DNA-based where available; cellular origin is checked against an atlas, and the "regulatory circuit" claim was removed.
- New §1.11 "Thesis organisation".
- DATASETS_GUIDE: NFE2L2 is on 2q31, not 3q (the thesis text was already correct).
- 123 pages; 0 warnings.

## v8 (1 Dec 2026): review pass 2, Chapter 2 (Data and methods)
Decisions (all as recommended): author voice; DIABLO removed; restructure; immune ecosystems removed.
- Author voice: removed every "archived / reported / supplied / monograph / frozen / analysis record" construction and the repository names and commit hashes in the text; provenance stays in Appendix B. A re-scan found no remaining instances.
- New §2.1 "Study design and data sources" with Table 2.1 (all seven data sources: samples, role, linkage); a two-stage description of how the work was done; cohort, clinical, missing-view, preprocessing and technical-structure subsections rewritten.
- RSEM: §2.1 now states the scale and its consequences, and cites the raw-count check (DESeq2 vs limma-trend log-FC ρ = 0.990; 93.3% of calls recovered; 0 opposite calls). New Appendix B section "Count-based check" with Table B.x (from tcga-lusc-multiomics `thesis_v51/results/de_method_concordance.tsv`).
- Moved: barcode harmonisation to Appendix B; missing-data taxonomy and Little's test to Appendix A.
- Reordered to follow the results: NRF2 classes and CPTAC (2.5–2.6) now precede MOFA2; robustness and LuCA (2.8–2.9) follow it.
- Corrected the TF paragraph: it said CollecTRI "does not underlie the numerical results", which became false after CollecTRI was added. It now states the DoRothEA (primary) and CollecTRI (confirmation, genome-wide) roles.
- DIABLO removed: §2.6.5 replaced by "Comparator models" (one sentence on why DIABLO is absent); Chapter 6 sentences and the table rows deleted. The general macro-F1 vs accuracy point is kept.
- ParTIpy rows removed from the hyperparameter table (ParTIpy was dropped earlier); "node" renamed "step".
- Immune ecosystems removed (§2.4.4 and the Chapter 4 section); the general "52 scores, none survive correction" result is kept.
- Three clinical comparators are now explained as one per experiment.
- Graph-model results table moved from Methods to Chapter 6, and is now cited in the text (it was never referenced).
- Chapter 2 is 32 pages (was 36); thesis 123 pages; 0 warnings.

## v9 (2 Dec 2026): decisions on composition and DIABLO; review pass 3, Chapter 3
Decisions: download GDC STAR (counts + TPM) and rerun deconvolution with official packages; focused BayesPrism with LuCA; DIABLO as future work.
- DIABLO: new Methods wording (an earlier re-implementation could not be validated against mixOmics, so results are not reported) and a concrete future-work item (§7.4: block.splsda on identical folds, nested tuning).
- GDC download of 494 STAR files started (stage `s17_gdc_star_download.py`, MD5-checked, resumable). R packages installed: EPIC 1.1.7, MCPcounter 1.2.0, quantiseqr 1.16.0 (estimate 1.0.13 and BayesPrism 2.2.3 already present).
- Chapter 3:
  - Section titles no longer say "audit".
  - Audit voice removed throughout.
  - The site-screening promises were false (Chapters 4–5 never analyse site); replaced with an accurate limitation.
  - The methylation-index paragraph reported "not associated with OS" next to HR 0.83, p = 0.02. Recomputing the index from its definition (720 probes; median 0.559) reproduced HR 0.83 per SD (0.71–0.96; age- and stage-adjusted 0.85, 0.72–0.99; n = 361, 154 deaths). It is now reported as an exploratory nominal association.
  - miRNA-target paragraph rewritten.
- Figures 3.2–3.4 redrawn from code (`workflow/figures/fig_ch3_single_omics.py`). The old figures carried panel letters F–H, A–C and G–I from an older composite and used small text. Cox model reproduced exactly (n = 424, 186 deaths, HR 1.24 and 1.55); PCA 12.6/6.0%.
- Paired limma-trend rerun (`workflow/R/s18_paired_limma_trend.R`) is identical to the original analysis (r = 1.000 over 17,417 genes; 100% call agreement). Noted in Appendix B.
- 123 pages; 0 warnings.

## v10 (2 Dec 2026): review passes 4–7 (Chapters 4–6, Discussion, appendices) and BayesPrism
Decisions: CS1–CS4 pathway section moved to Appendix B with a short summary in Ch 4; Fig 4.2 (redox genotype) removed; Ch 5 reordered by question; factor-1 genotype figure (now Fig 5.3) redrawn in house style.
- **Ch 2:**
  - Deconvolution implementation paragraph rewritten (official packages on GDC STAR TPM; ESTIMATE purity formula note).
  - New BayesPrism methods subsection (§2.4.2, Equation 2.24).
  - Adjusted-estimand paragraph moved here from Ch 4.
  - Out-of-fold/bootstrap-optimism theory moved here from Ch 6.
  - DoRothEA sentence now points to the 11-target regulon definition.
- **Ch 4:** restructured as §4.1 Composition → §4.2 Pathway/TF activity → §4.3 NRF2 genotype → §4.4 Copy number, CPTAC, CollecTRI.
  - §4.1 adds official TPM estimates, subtype composition (secretory purity 0.39 vs primitive 0.70) and BayesPrism. New Fig 4.1: malignant fraction vs ABSOLUTE ρ = 0.60; fibroblasts vs EPIC 0.96; macrophages 0.93.
  - New subsection on NRF2 in the deconvolved malignant compartment:
    - AUC 0.89 vs 0.88 bulk on the same genes; +0.54 SD after ABSOLUTE + subtype; +0.64 SD after malignant fraction + subtype.
    - 88% of NRF2-target reads are malignant, vs 72% of all reads.
    - Stated explicitly that this is not independent of the bulk data (ρ = 0.96).
  - Audit voice removed; "archived scores" changed to "first-stage scores".
- **Ch 5:** reordered: fitted model → reproducibility & technical sensitivity → composition & LuCA localisation → biology by stability → partitions.
  - The factor-1 genotype result is stated once.
  - Tissue-source-site η² recomputed (0.07–0.20; chance ≈ 0.07).
  - Missing-view SDs verified (1.61 vs 0.76; 1.73 vs 0.61).
  - Factor 11 matched in one seed (previously omitted).
  - BayesPrism attributes factor 13 to ciliated content (ρ = 0.78, R² 0.52 vs 0.02 for RNA proxies).
  - Factor atlas (now Fig 5.1) rebuilt as `workflow/figures/fig_mofa_factor_atlas.py`; it was not reproducible from the repository before. Factor-1 genotype figure (now Fig 5.3) redrawn (`fig_factor1_genotype.py`) with a within-site row.
- **Ch 6:** rewritten in author voice. Theory moved to Ch 2. "External test …" renamed to "Overall assessment of prediction". The nomogram is not presented as a tool. GPU rerun stated as not done. Table captions fixed.
- **Discussion and abstract:** BayesPrism results added; limitation added (fractions are transcript proportions; the compartment is inferred from bulk); future work updated.
- **Appendix B:** voice rewritten; sources section describes stages s16–s22; "Node"/"Step" columns replaced by named experiments; "Archived model specifications" renamed "Model specifications".
- **Code:**
  - `s21_bayesprism_run.R` now runs in 4 sample batches (the single run was killed by the out-of-memory killer at 31 GB RAM) and keeps the genes common to all batches (6,442).
  - New `s22_bayesprism_downstream.py`, `fig_bayesprism.py`, `fig_factor1_genotype.py` and `fig_mofa_factor_atlas.py`.
  - Results in `results/22_bayesprism/`; README documents stages s16–s22.
- The Overleaf package now contains only files reachable from main.tex (80 files).
- 119 pages; 0 undefined references; 0 overfull boxes.
