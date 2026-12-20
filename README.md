# Multi-omic integration of lung squamous cell carcinoma

This repository contains the analysis for thesis v11.6 and the v11.7 figure workflow. It studies bulk TCGA-LUSC specimens at three levels.

* How do the RNA, DNA methylation and microRNA profiles change between tumours and adjacent tissue from the same person?
* Which sources of variation recur across fitted MOFA2 models? What do the scores tell us about tissue composition, clinical characteristics and follow-up?
* Do the profiles distinguish tumours with selected alterations in *NFE2L2*, *KEAP1* or *CUL3*? How do graph, linear and pathway-based models compare, and how much do the extra assays add to RNA?

The composite label requires both mutation and copy-number coverage. It measures DNA status. An unlabelled tumour is never a negative control. The 494 eligible tumours, 476 with a DNA label, 339 with all three views and 329 with both are overlapping populations.

## Reproduce the analysis

Use a fresh Linux checkout. Read [the input and environment guide](docs/REPRODUCTION_v116.md) before running the full workflow. The analysis needs external processed data, two R environments and a Python environment. No GPU is required to evaluate the stored predictions or refit the seeded elastic nets.

```bash
python3 workflow/v116/inputs.py --project-only
cp config/local_paths.example.env config/local_paths.env
# Supply the external paths and interpreter commands in the local file.
bash run_v116.sh
```

The first command checks the archived inputs with the Python standard library. The full command checks additional input digests before analysis, writes to `build/v116/` and `results/v116/`, and runs Python and R checks. A second analysis needs a fresh output directory. `bash run_v116.sh report` regenerates the outputs from completed analysis tables. Both directories can contain individual-level information and should stay local.

| Where to look | What it provides |
|---|---|
| [Source inventory](config/v116_sources.tsv), [frozen inventory](data/frozen/MANIFEST.tsv) | Named data releases, file and directory digests |
| [Run order](run_v116.sh), [reused stages](workflow/stages), [R helpers](workflow/R) | Processing sequence, clinical joins, annotation and enrichment |
| [Analysis modules](workflow/v116) | Sample checks, refits, rank analyses, factor reconstruction, clinical endpoints and paired comparisons |
| [Latent analysis notes](workflow/v116/latent_keys) | Transformation and identifier choices, archived fit and optional verification |
| [Classifier implementations](workflow/benchmark) | Original training code and reproducible seeded sensitivity analysis |
| [Figures](workflow/figures/render_v116.py), [style](src/lusc/figstyle.py), [tables](workflow/v116/tables.py) | Vector, raster and tabular outputs with data provenance |
| [Publication figures](workflow/figures/publication), [R panels](workflow/R/publication_panels.R), [methods](docs/FIGURE_METHODS.md) | 34 study figures and an optional standalone overview, linked to the papers’ source code |
| [Release tests](tests), [reviewed quantities](config/v116_expectations.tsv) | Tests of numerical values, source selection, statistical behaviour and rendering |

## Reproduce the publication figures

After the analysis, follow the [print and environment guide](docs/FIGURE_REPRODUCTION.md). The full set uses Matplotlib, ggplot2 and ComplexHeatmap. The optional overview can be drawn from the completed analysis tables with Python alone.

```bash
bash run_v117_figures.sh thesis
bash run_v117_figures.sh all
bash run_v117_figures.sh overview
```

These commands create separate local directories. The full set provides thesis and journal layouts for Nature, Nature Communications, Science and Bioinformatics. It preserves the analysis estimates and checks identical data across sizes. The [methods guide](docs/FIGURE_METHODS.md) distinguishes native package calls, reimplemented visual methods and original drawings. Each export records the input digests, code path, panel titles, descriptions and graphic checksums. The [source checker](tools/check_figure_sources.py) identifies previously obtained public code and artwork locally. The repository excludes the manuscript, third-party illustrations and private plot inputs.

## Reading the results

The paired analysis retains 18,072 RNA features, 4,564 filtered CpGs and 416 precursor miRNAs. The methylation panel was selected before this analysis. The genomic background matters. The RNA and miRNA results describe processed measurements, and target enrichment cannot establish direct regulation.

The fitted molecular score most strongly associated with classical expression subtype has little residual association with the DNA label after conditioning on subtype and purity. Factors 2 and 6 retain the larger negative differences. A smaller difference for Factor 5 emerges after adjustment and depends more strongly on the analysis population. The adjusted overall-survival screen does not yield a discovery at 5% FDR. Biological annotation, survival association and ability to classify a DNA alteration answer separate questions.

The three-view elastic net achieved a mean test-fold AUROC of 0.922 versus 0.913 for RNA alone. The paired increment was 0.009 with an approximate corrected 95% interval of −0.016 to 0.034. The original graph model achieved 0.842 and the short expression model 0.914. These are internal comparisons on shared splits. They do not establish clinical utility or equivalence.

## What is frozen

The upstream MOFA2 solution, its multi-start summaries, the clinical harmonisation, cBioPortal snapshot, GDC metadata and original cross-validation predictions are archived. The release recomputes view matrices, fixed-fit reconstructions and associations, refits the paired and survival models, verifies the prediction inputs and outcomes, and repeats all 8,200 elastic-net fits with fixed seeds. No new MOFA2 or neural network optimisation is implied.

`results/v11/` includes the prediction archive. `run_v12.sh`, `results/v12/`, `config/config.yaml`, `config/canonical_numbers.tsv` and `results/metrics_manifest.json` describe the historical code-v7 analysis. Their names are independent of manuscript version numbers. The [historical changes](CHANGELOG_METRICS.md) retain their original scope. Use `results/v116/manifest.json` for the corrected release. [Reproduction notes](docs/REPRODUCTION_v116.md) explain the changes and remaining limits.

## Licence and attribution

The [MIT licence](LICENSE) applies to the project code. Source data, annotation packages, archived software and third-party materials retain their own terms. See [CITATION.cff](CITATION.cff) for attribution and include the exact Git revision when reporting a result. Both figure workflows generate the study plots and original schematics. [Artwork provenance](config/v117_reference_art.json) identifies separately sourced literature figures and their individual terms. [Earlier figure credits](docs/FIGURE_CREDITS.txt) concern the historical pipeline.
