# Reproducing the v11.6 analysis

## Scope and versions

Use a fresh checkout of this revision. The base for the changes is `8eda7fbd26f7469976f5e3e68017a3294d437bf7`. A manuscript revision, a code revision, a frozen upstream commit and an output path are separate identifiers. This guide concerns `run_v116.sh`. A full run starts with processed research inputs, reproduces the reported analysis and makes plots, tables and tests. It does not derive TCGA data from sequence reads. Follow the terms for each data source. Keep all locally generated records and trained objects private.

## Software

The reference run used Linux, Bash, Python 3.11.18, R 4.5.3 and Bioconductor 3.22. The Python package versions in the historical [environment specification](../environment.yml) still apply. The name of that environment can be overridden. [Python inventory](../config/v116_python.tsv) records the working interpreter and all installed distributions. Several are transitive dependencies.

```bash
conda env create --name lusc-v116 --file environment.yml
conda activate lusc-v116
python workflow/v116/inputs.py --project-only
python -m pytest -q tests
```

The standalone test run can skip results-dependent integration checks. For the full checks use the release runner below. Python 3.11 provides the standard-library digest API. Linux also provides file locking for the fold checkpoints. Run on a machine with local storage for the expanded matrices and intermediate files. Reduce worker counts for limited memory.

Use separate R libraries for the analysis and the final semantic grouping of Gene Ontology terms. [renv.lock](../renv.lock) specifies the main library. For example, in a dedicated R installation with `renv` and `BiocManager` available, run the following at the project root. Point `RS` at this Rscript and ensure that its default or configured library path includes the restored packages.

```r
options(repos = BiocManager::repositories(version = "3.22"))
renv::restore(lockfile = "renv.lock", library = .libPaths()[1], prompt = FALSE)
```

The paired analysis needs limma 3.66.0 and statmod 1.5.2. The remaining main dependencies include data.table 1.18.6.1, fgsea 1.36.2, BiocParallel 1.44.0, msigdbr 26.1.0, survival 3.8-12, progeny 1.32.0 and IlluminaHumanMethylation450kanno.ilmn12.hg19 0.6.1. Use a second installation for `RS_GO`. With R 4.5.3 and Bioconductor 3.22, install `simplifyEnrichment`, `org.Hs.eg.db`, `GO.db`, `simona`, `msigdbr` and `data.table`. Match [the GO environment inventory](../config/r_s46_go_themes_packages.tsv), particularly simplifyEnrichment 2.4.1, simona 1.8.1, msigdbr 26.1.1 and the 3.22.0 annotation databases. The two R installations use the same MSigDB 2026.1.Hs release. The first call to msigdbr may need network access for public gene sets. A prepopulated local cache for C2, C3 and C5 permits offline use. The original MSigDB files are not included here.

The specifications and input checks describe the tested environments. Package availability can change. Inspect differences before attributing a discrepancy to the scientific analysis. The GPU stack is only needed for a separate experiment that retrains the graph models.

## Inputs

Copy `config/local_paths.example.env` to `config/local_paths.env`. Only source a file that you have reviewed. The file names and SHA-256 values for this analysis are in [v116_sources.tsv](../config/v116_sources.tsv). An entry with path `.` names an individual file. For a directory the digest covers all files in sorted relative path order, with each relative name in UTF-8, a zero byte and the binary file digest. Counts refer to entries, so a directory can represent many prediction files.

| Local setting | Source and contents |
|---|---|
| `LUNG` | The [Rappoport and Shamir LUSC benchmark](https://acgt.cs.tau.ac.il/multi_omic_benchmark/download.html). Place `exp`, `methy`, `mirna`, `lung` and `survival` together. Keep the original headers, delimiters and line endings. These are processed profiles with a selected methylation panel. |
| `UPSTREAM` | An authorised checkout of [the upstream study](https://github.com/Tziaxri/msc_thesis/tree/4066a3f0c6b353ed9129e8c8505a2e72b70b3f32) at `4066a3f0c6b353ed9129e8c8505a2e72b70b3f32`. The sample configuration derives `PKG` and `STUDY_DATA` from this path. Equivalent local snapshots are sufficient. Availability depends on access to the exact release. |
| `PKG` | `thesis_v41_analysis/gpu_package_v41/MOGONET_GPU_PACKAGE_v41/data`. The three stored matrices and patient list determine the original input representation. The old outcome column is audited separately. Current outcomes come from the DNA calls. |
| `STUDY_DATA` | `thesis_v3_analysis/data`. The clinical snapshot, Purity and Subtype resources and TCGAbiolinks objects are checked on the same identifiers. |
| `REF` | Copy `HM450.hg38.mask.tsv.gz` and `HM450.hg38.manifest.gencode.v36.tsv.gz` from `STUDY_DATA/resources`. Add `TCGA-CDR-SupplementalTableS1.xlsx` and `TCGA_mastercalls.abs_tables_JSedit.fixed.txt` from [PanCancer Atlas](https://gdc.cancer.gov/about-data/publications/pancanatlas) and the original `TCGASubtype.20170308.tsv.gz` release from the [PanImmune resources](https://gdc.cancer.gov/about-data/publications/panimmune). Verify compressed bytes against the inventory. |
| `ORGDB` | The org.Hs.eg.db 3.22.0 SQLite file. The configuration obtains the path from the GO installation. Used to check identifier mappings for the subtype analysis. |
| `FIT_HDF5` and `COMPLETE_SCORES` | Optional read-only comparisons against the original winning binary and the independent complete-case score matrix. See [derivation notes](../workflow/v116/latent_keys/README.md). Their absence changes the extent of the fit checks. Aggregate results can be regenerated without them. |

The historical fit originates from `msc_thesis` at `a2ca82ca442653adea17dafdebc3ba612cf061f6`. [Frozen provenance](../data/frozen/PROVENANCE.md) and its [inventory](../data/frozen/MANIFEST.tsv) identify the copies used here. The inventory includes 55 files, including historical source and verification files outside `data/frozen`. The new input check also covers the GDC snapshot, prediction archives and other inputs named in the current inventory.

```bash
set -a
source config/local_paths.env
set +a
"$PY" workflow/v116/inputs.py
```

This checks 83 entries for a standard full run, 85 with both optional comparisons. An inventory failure should be investigated at the data source. Downloading current portal tables, editing identifiers or recompressing files can break historical agreement. The checks intentionally never rewrite expected values.

## Execution and checks

```bash
bash run_v116.sh
# Rebuild the report and execute all tests against the same computed tables.
bash run_v116.sh report
```

The default is equivalent to running `bash run_v116.sh analysis` followed by `bash run_v116.sh report` with all inputs configured. `OUT` defaults to `results/v116`, `BUILD` to `build/v116` and `ENET_CACHE` to `$BUILD/seeded_enet`. Use fresh output and build directories. To repeat a complete analysis, for example, use the following command.

```bash
OUT=results/v116-repeat BUILD=build/v116-repeat JOBS=3 GSEA_JOBS=2 bash run_v116.sh
```

A partial analysis without elastic-net refitting uses `RUN_SEEDED=0 bash run_v116.sh analysis`. With no `STUDY_DATA` and no `ORGDB`, analysis mode also omits the independent subtype refit. Both the seeded and centroid analyses are required for the release report. A previous interrupted optimiser can supply an `ENET_CACHE` for another run. Its lock and checksums cover inputs, code, software, seed and the four files per task. If any disagree, investigate and choose a new directory. Matrix digests use decompressed bytes.

| Step | Evidence | Important boundaries |
|---|---|---|
| 1. Cohort and outcomes | `cohort/`, `bench_data/`, `nrf2_labels.tsv` | Rebuild primary and adjacent groups from sample codes, remove recorded prior treatment, check subtype reference overlap and independently derive coverage. The legacy package has six different binary labels. The actual cached predictors use the current 95 positives among 329 people. |
| 2. Molecular contrasts | `de_s18/`, `omics/`, `enrichment_de.tsv`, `enrichment_factors.tsv` | Fit patient-blocked models. Reconstruct the historical methylation output, then refit after excluding non-CpG controls. Use the filtered panel for the primary cis analysis. Rank tests for miRNA use consistent normalisation. Retain the full eligible multiple-testing denominator. |
| 3. Latent and clinical analyses | `latent/`, `batch/`, `endpoints/` | Reconstruct the three scaled views, check 13 factors, assess plate and assay availability, rederive scores, compare proportional-hazards models and inspect sensitivity to a single omission. Preserve unknown tumour status at death. |
| 4. Prediction and sensitivity | `benchmark/`, `bench_biomarkers/` | Re-evaluate the frozen estimates, repeat the seeded fits, score the 19-gene reference within folds, compare simultaneous and individual graph scoring and partition test-pair discrimination by subtype. Recompute the over-representation families including terms with zero or one hit. |
| 5. Release | `manifest.json`, `figures/`, `tables/` | Verify the input hashes, named selections, numerical values, displayed precision, table digests, aggregate plot checks and rendered assets. Only the local release manifest belongs to this run. |

The expected warning for certain factor rankings is that one tail has too little support for fgsea. Initial and retry sizes are 10,000 and 100,000 simple permutations. Only unavailable estimates are retried. Of 52,130 factor–set comparisons, 84 remain unestimated. The results preserve missing values, count those tests in the relevant BH family and check the number of unavailable estimates. No discovery is inferred from missingness. The log may also report an unused CPTAC cache. This is a one-cohort study.

For separate verification after a completed run with the default directories, source the local configuration as shown above and use the exact commands below.

```bash
export PYTHONPATH="$PWD/src" MPLBACKEND=Agg
export LUSC_V116=results/v116 LUSC_VERIFICATION=build/v116/verification
export LUSC_V116_ENDPOINTS="$LUSC_V116/endpoints" LUSC_V116_LABELS="$LUSC_V116/nrf2_labels.tsv"
export LUSC_V116_CDR="$REF/TCGA-CDR-SupplementalTableS1.xlsx"
"$PY" workflow/v116/verify_release.py "$LUSC_V116"
"$PY" -m pytest -ra -q tests
"$RS" tests/test_progeny.R --package
"$RS" tests/test_v116_covariates.R "$LUSC_VERIFICATION" "$LUSC_V116"
"$RS" tests/test_v116_survival.R
"$RS" tests/test_v116_strata.R "$LUSC_V116"
"$RS" tests/test_v116_cis.R "$LUNG" "$LUSC_V116"
```

The historical tests still compare code-v7 outputs to the historical canonical file. They provide a regression baseline. For example, the old PROGENy fixture checks top-10 and top-100 models, including four documented legacy discrepancies under a different model. The release separately reconstructs the study's simultaneous 14-pathway regression using the archived top-500 weights and checks the tumour and paired scores.

## Training and inference

Start with the folds and labels in `results/v116/bench_data`. Every model uses the same five repeats and five outer folds. Hyperparameter selection uses three inner folds. The RNA, CpG and miRNA variance screens and scaling are fitted on training subsets. The processed benchmark, initial feature panel and rounded package matrices precede these splits. The auxiliary subtype assignment uses the original study population. The disjoint-centroid sensitivity excludes the 329 prediction patients and the 22 specified genes from centroid training.

The elastic-net repeat fits four configurations, each with 25 outer fits and 25 × 3 × 27 inner fits. For a separate seeded run use `"$PY" workflow/benchmark/seeded_enet.py results/v116/bench_data build/repeat-enet --jobs 3`. The original prediction archive predates setting a fixed SAGA seed. The aggregate comparison therefore includes both estimates. The approximate corrected standard error for paired differences uses the sample variance times 1/25 + 1/4 under the square root. Predictions generated in different folds are never treated as 1,645 independent patients.

Graph scores come from the archived run with PyTorch 2.6.0 and CUDA 12.4. The evaluation graph can link test patients indirectly through training nodes. The single-patient predictions are an inference sensitivity. A separate experiment with compatible hardware can train the original graph models as follows, with `TORCH_PY` pointing to a Python interpreter with PyTorch, NumPy, pandas, scikit-learn and PyYAML. Use a new output directory and keep it separate from the release.

```bash
for view in rna meth mirna; do
  "$TORCH_PY" workflow/benchmark/mogonet_nrf2.py --config workflow/benchmark/mogonet_full.yaml \
    --data results/v116/bench_data --views "$view" --out build/new-graphs --no-importance
done
"$TORCH_PY" workflow/benchmark/mogonet_nrf2.py --config workflow/benchmark/mogonet_full.yaml \
  --data results/v116/bench_data --views rna,meth,mirna --out build/new-graphs
```

The saved predictions, upstream MOFA2 fit and alternative seed summaries are never overwritten by the release. New training would require its own equivalence checks and reviewed expectations. The archived training script is in `legacy/upstream_msc_thesis_a2ca82ca/pipeline`. The original preprocessing environment and all per-seed fitted objects are outside the current analysis package.

## Figures and numerical provenance

The table and figure stages consume checked results. Rebuild the default profile with `bash run_v116.sh report`. Render selected figures or alternative sizes to a different directory. For example, after loading the local configuration, use the following commands.

```bash
export PYTHONPATH="$PWD/src" MPLBACKEND=Agg
"$PY" workflow/figures/render_v116.py results/v116 --only study --draft --out build/check-study
"$PY" workflow/figures/render_v116.py results/v116 --only comparisons --profile nature --out build/wide
"$PY" workflow/figures/render_v116.py results/v116 --only cohort --profile science --out build/large
"$PY" workflow/figures/render_v116.py results/v116 --only expression --profile bioinformatics --out build/line
```

Install Liberation Sans and DejaVu Sans for the tested typography. The thesis profile uses a 155 mm artboard, TrueType PDF, editable SVG and 600 dpi PNG. Alternative profiles are starting widths for double-column artwork, with 1,200 dpi raster output for the Bioinformatics preset. A profile alone does not certify compliance for a journal. Review typography, final height, panel labels, file type and captions against the intended article type. The older six-panel classifier script is retained for historical reproduction. Current outputs split curves, paired comparisons and graph sensitivity.

`manifest.json` records 279 values with input paths, fields, selectors, transformations, precision and hashes. `tables/table_index.json` identifies sources for 30 generated tables. `figures/figure_index.json` identifies the drawing function, inputs, layout, alt text and files for 30 figures. The verification stage rebuilds the numerical catalogue and compares the values and the actual selectors to [independent expectations](../config/v116_expectations.tsv). Table digests are reviewed separately. These checks complement independent calculations and visual inspection. They cannot establish correctness of every assumption.

## Changes relative to the historical pipeline

* Detection filtering after exclusions changes the RNA family from 18,064 to 18,072. The miRNA family is unchanged. The 4,621 historical methylation rows contained 57 surviving rs controls. The refitted family contains 4,564 cg sites. The primary cis screen now uses all 368 eligible measured tumours, with a matched complete-case sensitivity.
* A variance-normalisation mismatch shifted rank correlations across the miRNA interaction threshold. The corrected screen yields 642 candidate pairs. Patient permutations preserve dependence among transcripts and include a subtype-restricted analysis.
* Factor interpretation uses the actual view scaling, oriented loadings, observed entries, seed matching and missing-view pattern. Proportional-hazards checks motivate stage-specific baselines for the secondary survival endpoints. The residual factor–batch screen adjusts all 65 comparisons together.
* Model scoring handles ties and the distinction between mean test-fold AP and interpolated curve area. Subtype overlap and within-subtype rankings are explicit. Over-representation uses the complete hypothesis family and both an eligible and a wider background. The graph ranking also reports all 330 top-list choices allowed by its cutoff tie.
* Plate analyses, alternative centroids, feature importance, alternative endpoint definitions and extra performance contrasts are sensitivity analyses. Shared subjects, inferred subtype, bulk-tissue composition and preselection of the panel constrain inference. No external cohort enters training or validation.

For historical comparison only, make a **separate disposable copy** of the base revision, configure its original data paths and run `RUN_BENCHMARK=0 REFRESH_GDC=0 bash run_v12.sh`. The historical script also writes to shared build and metrics paths. It is unsafe to isolate it by changing `OUT` alone. Its 383 fields include seven text or logical fields. Matching a historical value is not independent scientific validation.

## Optional research protocols

The computation does not need an agent or any external language model. To install the reviewed research protocols locally with Python and PyYAML use `python tools/install_research_skills.py` and then `python tools/install_research_skills.py --check`. For an offline install supply `--archives DIRECTORY` containing `biomedical.zip` and `kdense.zip` for the revisions in [the file lock](../tools/research_skills.lock.json). The installer validates files without executing downloaded scripts. Third-party instructions retain their own licences. Runtime discovery depends on the client.
