# Reproducing the publication figures

Run from the root of a clean checkout on Linux. For the scientific choices and links to the papers’ source code, see [Figure methods](FIGURE_METHODS.md). The figure workflow is separate from the [v11.6 analysis](REPRODUCTION_v116.md). It requires a completed result tree and, for the full book, its corresponding build tree. No tumour data, manuscript pages, publisher images or finished plots are distributed by this workflow.

## Fast path after running the analysis

```bash
# Follow REPRODUCTION_v116.md first. Keep config/local_paths.env private.
bash run_v117_figures.sh draft
bash run_v117_figures.sh all
bash run_v117_figures.sh overview
```

The default locations are `results/v116`, `build/v116` and a new `results/v117-MODE` directory per invocation. Use `OUT`, `BUILD` and `FIGURE_DIR` to point to a different completed run and a fresh destination. The runner refuses to mix results and figure outputs. Its file creation mask is 077. Each run checks inputs and validates the export before reporting success. On interruption, use a fresh destination and retain the incomplete folder separately until the run is checked.

| Argument | Scope | Export |
|---|---|---|
| `thesis` (default) | 155 mm | 34 PDF, SVG and 600 dpi PNG sets |
| `nature` | 183 mm | 34 PDF and SVG sets, plus three native R previews |
| `communications` | 180 mm | 34 PDF and SVG sets, plus three native R previews |
| `science` | 184 mm | 34 PDF and SVG sets, plus three native R previews |
| `bioinformatics` | 178 mm | 34 PDF, SVG and losslessly compressed 1,200 dpi TIFF sets |
| `all` | All five sizes | 170 PDF, 170 SVG, 43 PNG and 34 TIFF files |
| `draft` | Thesis size | 34 quick PNGs at 174 dpi |
| `overview` | Five versions of one optional NRF2 figure | Five PDFs, five SVGs, one PNG, one TIFF and one EPS |

The large figures target full publication width. The print profiles adapt line weights, type, capitalisation and artwork geometry. They do not imitate a publisher’s masthead or imply acceptance. Vector lettering remains selectable in PDFs and editable in SVGs. A dense matrix can be a high-resolution raster inside a vector drawing. Use the SVG in an editor with the same fonts installed. Recheck panel alignment after any font or size change.

## Environments and inputs

* Use the [Python environment](../environment.yml) from the analysis. The verification environment used Python 3.11.18, Matplotlib 3.11.2, NumPy 2.4.6, SciPy 1.17.1, scikit-learn 1.9.1, pandas 2.3.3 and Pillow 13.0.0. See the [complete package inventory](../config/v116_python.tsv). Install Liberation Sans and DejaVu Sans. Check fontconfig, for example with `fc-match "Liberation Sans"`.
* The [local settings template](../config/local_paths.example.env) distinguishes `RS` for numerical work, `RS_GO` for the existing GO grouping and `RS_ART` for drawing. Use Rscript executables that can find their packages with `--vanilla`. The numerical fit checks used R 4.5.3 with survival 3.8-12, limma 3.66.0 and fgsea 1.36.2. The R graphics library can be separate.
* The tested graphics environment was R 4.5.3 with Bioconductor 3.21, Cairo support, grid 4.5.3, ggplot2 4.0.2, ComplexHeatmap 2.24.1, circlize 0.4.17, digest 0.6.39, jsonlite 2.0.0, systemfonts 1.3.1, svglite 2.2.2 and ragg 1.5.0. MOFA2 1.18.0 is optional for the independent binary check. Check the installed versions before comparing output. Do not replace the analysis library to install plotting packages.

```bash
source config/local_paths.env
RS_ART="${RS_ART:-Rscript}"
"$RS_ART" --vanilla workflow/R/check_publication_env.R
"$PY" workflow/v116/inputs.py --project-only
```

The full run needs `LUNG`, `ORGDB` and `REF` from the verified release. It uses [the preparation script](../workflow/figures/prepare_publication.py) to reconstruct 200-gene expression values, a cis example, observed assay means, paired and tumour PROGENy profiles and the native Cox smooths. The printed `build/v117-private.XXXXXX` folder holds six tables and a manifest. It contains individual records. Keep it local, like the input data. To reuse these tables, set `FIGURE_DETAILS` to that exact folder. The overview reads nine checked analysis files directly and needs no R graphics environment or private preparation step.

[The input lock](../config/v117_art_sources.json) records the verified payload digests of 129 analysis files, six archived files and six prepared tables. For gzip inputs the digest refers to the decompressed bytes, so compression timestamps are irrelevant. A mismatch stops the workflow. Investigate it against the numerical release before considering a new reviewed lock. File identity is a provenance check and cannot by itself establish a scientific claim.

## One figure or a subset

Each main profile contains 31 Python figures at its root and three native R figures under `R/`. Both directories contain `figure_index.json` with the title, descriptive text, panel names, input digests, code path, rendering function, dimensions, checks and output hashes. For a smaller subset, supply the preparation folder printed above and replace `DETAILS` in this example with that path.

```bash
source config/local_paths.env
export PYTHONPATH="$PWD/src" MPLBACKEND=Agg
"$PY" workflow/figures/render_publication.py results/v116 \
  --details "$DETAILS" --out results/v117-selected \
  --profile nature --only oncoprint adjusted comparisons --formats pdf svg

"$PY" workflow/figures/render_publication.py results/v116 \
  --out results/v117-paper --profile bioinformatics --only nrf2-summary \
  --formats pdf svg eps tif

"${RS_ART:-Rscript}" --vanilla workflow/R/publication_panels.R \
  results/v116 results/v117-native thesis "$DETAILS"
```

See [the renderer](../workflow/figures/render_publication.py) for section names and [the visual methods](FIGURE_METHODS.md) for all 35 keys. Individual subsets have their own manifests. A full-release check expects a complete profile. The EPS option is reserved for the opaque overview because PostScript would otherwise lose transparency.

## Verification

Run the following on the standard outputs. A complete run also executes the first two checks internally. Tests using private data require the same files as the matching analysis.

```bash
source config/local_paths.env
export PYTHONPATH="$PWD/src" MPLBACKEND=Agg
RS_ART="${RS_ART:-Rscript}"
"$PY" workflow/figures/verify_publication.py results/v117-all --mode all
"$PY" workflow/figures/verify_publication.py results/v117-overview --mode overview
"$PY" -m pytest -q tests/test_publication_graphics.py tests/test_publication_sources.py
"$RS" --vanilla tests/test_publication_molecular.R "$LUNG" results/v116
"$RS" --vanilla tests/test_publication_examples.R "$LUNG" results/v116
"$RS_ART" --vanilla tests/test_publication_overview.R results/v116 results/v117-overview/thesis
```

Additional independent checks use separate optional environments. `TORCH_PY` needs the packages imported by the benchmark module and PyTorch. The test only constructs the illustrated graphs on the CPU. `PDF_PY` needs Python 3.11 or later and PyMuPDF (tested with PyMuPDF 2.2 and MuPDF 1.28.6). The binary check needs the original winning model, the prepared folder and the thesis export.

```bash
"$RS_ART" --vanilla workflow/R/check_publication_env.R --mofa-check
"$RS_ART" --vanilla tests/test_publication_mofa.R \
  "$FIT_HDF5" results/v116 "$DETAILS" results/v117-all/thesis
"$TORCH_PY" workflow/figures/check_publication_graph.py results/v116
"$PDF_PY" tools/measure_print.py results/v117-all > build/v117-print.csv
"$PDF_PY" tools/measure_print.py results/v117-overview > build/v117-overview.csv
```

The [verifier](../workflow/figures/verify_publication.py) checks file contents, input identities, output sets, physical raster sizes and agreement of the plotted summaries across profiles. An [independent print check](../tools/measure_print.py) reads the actual PDFs for dimensions, embedded TrueType fonts, lettering, panel tags, possible collisions, resolution of internal images and the one-point minimum stroke in the communications profile. Cairo can round the PDF media box to an integer point. Compare scores and rendered pages when a PDF creation timestamp changes its bytes. Inspect each panel at final size and compare captions, cohorts, scales and uncertainty definitions with the tables.

The optional [source checker](../tools/check_figure_sources.py) uses only the Python standard library. It makes no network requests and never extracts an archive. Place the inspected public files at `SNAPSHOTS/key` or `SNAPSHOTS/owner/repository/path`. The list prints the pinned URLs and expected Git object IDs. For artwork, supply an authorised local ZIP or folder. The command reports registered matches without printing archive paths. A missing required key returns a non-zero status.

```bash
python3 tools/check_figure_sources.py list
python3 tools/check_figure_sources.py code "$SNAPSHOTS"
python3 tools/check_figure_sources.py artwork "$SOURCE_ARCHIVE" --require historical
```

## Print decisions

The profiles use the following editorial guidance reviewed in December 2026. Recheck the journal and article type at submission, including limits on figure count, captions, source data, accessible descriptions and third-party material.

* [Nature’s figure guide](https://research-figure-guide.nature.com/figures/building-and-exporting-figure-panels/) gives 89 and 183 mm widths, a 170 mm height limit and 5–7 point lettering. The two-column profile uses black text, white text on dark cells and embedded fonts.
* [Nature Communications](https://www.nature.com/ncomms/submit/how-to-submit) gives 88 and 180 mm widths, a white background and a one-point minimum line. The double-column PDF is the primary export.
* [Science’s revised manuscript instructions](https://www.science.org/content/page/instructions-preparing-revised-manuscript) describe 57, 121 and 184 mm widths. The wide version uses capital panel letters and text close to seven points.
* [Bioinformatics](https://academic.oup.com/bioinformatics/pages/submission_online) describes 350 dpi for images and 1,200 dpi for line art. We chose 178 mm as a working width and supply RGB TIFFs at 1,200 dpi, alongside editable masters.
* The single overview also has an EPS for adaptation to [Cancer Informatics](https://journals.sagepub.com/author-instructions/CIX). [Sage’s artwork guidance](https://www.sagepub.com/journals/information-for-authors/preparing-your-manuscript) favours vector line artwork and describes an 800 dpi minimum for raster line drawings. The TIFF alternative exceeds that threshold. The 178 mm setting is an editorial choice.

No display replaces its caption. In particular, state the patient and assay counts, which observations are paired, the interpretation of each error bar, the outcome definition and the internal nature of repeated validation.
