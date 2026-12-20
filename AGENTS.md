# LUSC multi-omics research project

## Scope and evidence

This project studies TCGA lung squamous cell carcinoma in bulk tissue. It describes tumour–adjacent differences, joint molecular variation, associations with DNA alterations in the NRF2 pathway, prediction of that label and survival associations. Keep these questions separate. Do not equate altered DNA with functional activation, anticorrelation with direct regulation, or internal discrimination with clinical utility.

Treat original assays, dated reference data and recorded identifiers as primary evidence. Preserve upstream frozen fits, prediction caches and reviewed expectations. For claims prefer independently checked outputs over summaries, macros and prose. Check denominators and units first. Log uncertainties and conflicts. The manuscript version, analysis revision, pipeline stage number and output directory are independent identifiers. Keep historical versions intact. Use a new private directory per manuscript revision and an isolated checkout per rerun.

## Layout and protocols

The analysis repository has `src/lusc` for shared code, `workflow/stages` and `workflow/R` for analyses, `workflow/benchmark` for classifiers, `workflow/figures` for rendering and `workflow/robustness` for sensitivity analyses. Check `config`, `data/frozen/PROVENANCE.md`, `data/verification`, `results` and `tests` before execution. Read `docs/REPRODUCTION_v116.md` and `run_v116.sh` for current analyses in `workflow/v116`. Check the source inventory first and keep `OUT` and `BUILD` separate for each new run. Use `run_v116.sh report` to regenerate the manifest, numerical macros, tables and figures and rerun all checks. For historical replay read `run_v12.sh` first. Changing OUT alone leaves build and the historical metrics manifest shared. Use a disposable copy with RUN_BENCHMARK=0 and REFRESH_GDC=0. Distinguish frozen inference, recomputation and retraining in reports.

Use `tools/install_research_skills.py` with PyYAML to install the pinned local protocols in `.agents/skills`. Read applicable SKILL.md files directly when the runtime does not list them. Use cancer-multiomics for cohort and assay checks, multiomics-integration for view alignment and factor interpretation, survival-analysis for endpoints and Cox diagnostics, scientific-critical-thinking for appraisal, citation-management for reference verification, scientific-writing for prose and scientific-visualization for figures. Adapt examples to the actual normalised data and model. Inspect scripts before execution. Keep unpublished research and individual-level information local. Never send these to external APIs. Public literature lookups should use public bibliographic identifiers.

## Publication figures

For the additional v11.7 graphics use `docs/FIGURE_REPRODUCTION.md`, `docs/FIGURE_METHODS.md` and `run_v117_figures.sh` after the analysis. Keep the 141 input digests and plot provenance under review. Prepared records, local paths and assets stay outside version control. Check the five print sizes and the optional overview independently. Treat differences in data, statistical summaries and rendering as separate issues. Keep credit for publisher images distinct from the methods adapted from the papers’ software.

## Scientific checks

* Resolve primary tumours and adjacent tissue separately. Distinguish aliquots, samples and patients. Report the union, treatment exclusions, assay overlap, label availability and endpoint-specific complete cases. Rebuild joins and check uniqueness. Each analysis states its own inclusion criteria and missingness.
* Verify transformations, filter order and measurement units. The CpG panel is selected. Use appropriate backgrounds, keep genome builds distinct and report the multiplicity family. Give effect sizes, uncertainty and assumptions. Bulk data can reflect cell composition.
* MOFA2 needs matched identifiers, missing-view masks, feature filters, likelihoods, priors, scaling, seeds, convergence, orientation and stability checks. Keep the historical fit distinct from sensitivity fits. Inspect subtype, purity, batch and leverage before interpreting factors.
* Document each gene and event in the NRF2 label and check DNA coverage. Keep the three-gene composite separate from expression scores. Explain conditional estimates and the limitations of adjusting for RNA-derived covariates.
* Preserve patient separation, identical outer splits and training-only transformations, selection, graph construction and tuning. Validate every stored prediction against folds and outcomes. Report fold means separately from pooled predictions. Account for repeated splits and compare like with like. Failure to detect a difference does not establish equivalence.
* Specify survival origin, endpoint, censoring, events, missingness, covariates, scaling and tie handling. Check proportional hazards, functional form, influence, multiplicity and discrimination. Keep exploratory endpoints separate.
* Run Python tests with the configured interpreter and R PROGENy checks with `Rscript tests/test_progeny.R --package`. Record skips, failures and software versions. Add regression tests before changing results. Preserve `config/canonical_numbers.tsv` and explain justified revisions in separate checks.

## Writing and delivery

Use British English, define symbols and dimensions, connect biological motivation to the actual analysis and interpretation, and verify sources against primary literature. Preserve negative results and distinguish hypotheses from observations. Keep exact values and input hashes in auditable tables. Derive repeated numbers and figures from verified results. Use legible vector figures with embedded fonts, explicit units, sample sizes, accessible colour plus shape, uncertainty definitions, credits and descriptive captions. Inspect every rendered page and panel.

Keep the portable LaTeX source self-contained, free of private paths, raw data and training dependencies. Use its documented build command and verify a clean extraction of its archive, bibliography, links, contents, glyphs, page breaks and numerical parity. Never invent approvals, signatures or dates. The author controls submission.

Use a dedicated branch and stage individual reviewed code, tests, configuration and public documentation only. Exclude patient records, credentials, local paths, skill trees, manuscript files and feedback. Inspect staged diffs and all outgoing commits. Publish only to the intended repository via a draft pull request when authorised. Avoid force pushes, direct default-branch edits and automatic merges.
