#!/usr/bin/env bash
# Execute from a disposable checkout. All new data stay under ignored directories.
# bash run_v116.sh               Compute and render the complete release.
# bash run_v116.sh analysis      Compute just the analysis tables.
# bash run_v116.sh report        Rebuild the manifest, figures, tables and tests.
set -euo pipefail
cd "$(dirname "$0")"
if [ -f config/local_paths.env ]; then source config/local_paths.env; fi
mode=${1:-all}
case "$mode" in all|analysis|report) ;; *) echo "Use all, analysis or report" >&2; exit 2 ;; esac
: "${LUNG:?set LUNG to the benchmark release}"
: "${PKG:?set PKG to the upstream three-view package data directory}"
: "${REF:?set REF to the reference-data directory}"
PY=${PY:-python}
RS=${RS:-Rscript}
RS_GO=${RS_GO:-$RS}
OUT=${OUT:-results/v116}
B=${BUILD:-build/v116}
ENET_CACHE=${ENET_CACHE:-$B/seeded_enet}
JOBS=${JOBS:-3}
GSEA_JOBS=${GSEA_JOBS:-2}
RUN_SEEDED=${RUN_SEEDED:-1}
export OPENBLAS_NUM_THREADS=1 OMP_NUM_THREADS=1 MKL_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$PWD/src" MPLBACKEND=Agg
export R_PARALLEL_PORT=${R_PARALLEL_PORT:-11234}
A=workflow/v116
S=workflow/stages
F=data/frozen
W="$B/ws"
V="$B/verification"
CBIO="$F/msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal"
P="$F/project/tcga_nrf2_scores_cnv.tsv"
CDR="$REF/TCGA-CDR-SupplementalTableS1.xlsx"
RAW="$B/prep_tcga_rna.parquet"
L="$OUT/nrf2_labels.tsv"
BD="$OUT/bench_data"
M="$OUT/omics"
T="$OUT/v113"
log() { printf '[%s] %s\n' "$(date -u '+%F %T UTC')" "$*"; }

if [ "$mode" = all ]; then
  : "${STUDY_DATA:?full report requires the study data used in the centroid refit}"
  : "${ORGDB:?full report requires org.Hs.eg.sqlite}"
  [ "$RUN_SEEDED" = 1 ] || { echo "Use analysis mode to omit the seeded fits" >&2; exit 2; }
fi

if [ "$mode" != report ]; then
  if [ -e "$OUT" ]; then
    echo "Choose a fresh OUT. Use report to render existing analysis tables." >&2
    exit 2
  fi
  export LUNG PKG REF STUDY_DATA ORGDB FIT_HDF5 COMPLETE_SCORES
  audit_options=()
  if [ "$mode" = analysis ]; then audit_options+=(--analysis); fi
  "$PY" "$A/inputs.py" "${audit_options[@]}"
  mkdir -p "$OUT" "$T" "$M" "$W/ov/data/verification"
  log "1. Source identifiers and frozen archive agreement"
  "$PY" "$S/s00a_cohort_manifest.py" "$LUNG" "$B/cohort_manifest.tsv"
  "$PY" "$S/s00_cohort.py" "$B/cohort_manifest.tsv" "$OUT/00_cohort"
  "$PY" "$S/thesis_prepare_inputs.py" --history "$F/msc_thesis_a2ca82ca" --exp "$LUNG/exp" \
    --cbio "$CBIO" --out "$V"
  cmp "$V/tcga.tsv" "$F/overleaf_verification/data/tcga.tsv"
  "$PY" "$S/s01_prepare_rna.py" "$LUNG" "$RAW"
  "$PY" "$S/s03_mofa_atlas.py" "$F/msc_thesis_a2ca82ca/outputs/node03" "$W"
  "$PY" "$S/s22_cbio_from_frozen.py" "$CBIO" "$W"
  cp "$P" "$W/"
  cp "$V/tcga.tsv" "$V/factor_survival_cox.tsv" "$W/ov/data/verification/"
  cp "$W/mofa_fit_summary.tsv" "$W/mofa_factor_atlas.tsv" "$OUT/"
  "$PY" "$S/s23_nrf2_label.py" "$W" "$PKG" "$OUT"
  "$PY" "$S/s26_nrf2_benchmark_prepare.py" "$PKG" "$OUT" "$BD"
  for name in folds.tsv labels.tsv; do cmp "$BD/$name" "results/v11/bench_data/$name"; done
  "$PY" "$S/s25b_factor_gene_correlations.py" "$W" "$RAW" "$OUT"
  "$PY" "$S/s35_landscape_inputs.py" "$W" "$LUNG" "$OUT" "$T"
  options=()
  if [ -n "${STUDY_DATA:-}" ]; then options+=(--study-data "$STUDY_DATA" --reference "$REF" --rscript "$RS"); fi
  if [ -n "${ORGDB:-}" ]; then options+=(--orgdb "$ORGDB"); fi
  "$PY" "$A/cohort.py" --lung "$LUNG" --verification "$V" --patients "$P" --labels "$L" \
    --out "$OUT/cohort" --package "$PKG" --cdr "$CDR" --rna-parquet "$RAW" --replay "$OUT" "${options[@]}"

  log "2. Paired models and joint rank analysis"
  "$RS" "$A/paired_expression.R" "$LUNG" "$OUT"
  "$PY" "$A/probes.py" "$LUNG" "$REF" "$M"
  "$RS" "$A/paired_methylation.R" "$LUNG" "$M" "$F/analysis_mofa/DMP_tumour_vs_normal_paired_limma.csv"
  "$PY" -c 'import sys,pandas as pd; print("\n".join(sorted(pd.read_table(sys.argv[1], index_col=0, nrows=0).columns)))' \
    "$BD/methylation_mvalues.tsv.gz" > "$OUT/cpgs.txt"
  cmp "$OUT/cpgs.txt" results/v11/cpgs.txt
  "$RS" workflow/R/s32a_cpg_annotation.R "$OUT/cpgs.txt" "$OUT/cpg_annotation.tsv"
  "$PY" "$S/s32_methylation_context.py" "$M/dmp.csv" "$OUT/cpg_annotation.tsv" "$BD" "$M" --require-annotation
  "$RS" workflow/R/s33a_mirdb_targets.R "$OUT/mirdb_targets.tsv.gz"
  "$PY" "$A/mirna.py" "$OUT"
  "$PY" "$A/landscape.py" "$LUNG" "$OUT"
  "$PY" "$A/cis.py" "$LUNG" "$OUT"
  "$RS" workflow/R/s28a_genesets.R "$OUT/genesets_gobp_kegg_wpnrf2.tsv.gz"
  "$RS" "$A/enrichment.R" "$OUT" "$GSEA_JOBS"
  "$RS" workflow/R/s37_fgsea_curves.R "$OUT/de_s18/paired_limma_trend_RNA.tsv" "$T"
  "$RS_GO" workflow/R/s46_go_themes.R "$OUT/enrichment_de.tsv" "$OUT/enrichment_factors.tsv" "$OUT/go_themes"

  log "3. Fitted factors, footprints, technical structure and survival"
  "$PY" "$S/s34_mofa_covariates.py" "$W" "$OUT" --without-survival
  "$PY" "$A/progeny.py" --lung "$LUNG" --out "$OUT/latent" --private-dir "$B/latent-private"
  extra=()
  if [ -n "${FIT_HDF5:-}" ]; then extra+=(--fit-hdf5 "$FIT_HDF5"); fi
  if [ -n "${COMPLETE_SCORES:-}" ]; then extra+=(--complete-scores "$COMPLETE_SCORES"); fi
  "$PY" "$A/latent.py" --results "$OUT" --lung "$LUNG" --out "$OUT/latent" \
    --private-dir "$B/latent-private" "${extra[@]}"
  "$PY" "$A/batch.py" "$OUT" "$B/latent-private/mofa_scaled.npz" "$F/gdc/gdc_aliquots.tsv" "$CDR"
  "$PY" "$A/plate_adjust.py" "$OUT" "$F/gdc/gdc_aliquots.tsv"
  "$PY" "$A/targets.py" "$OUT" "$RAW"
  "$PY" "$A/survival.py" --verification "$V" --patients "$P" --labels "$L" --cdr "$CDR" \
    --rscript "$RS" --clinical "$LUNG/lung" --targets "$OUT/nrf2_target_score.tsv" --out "$OUT/endpoints"

  log "4. Re-evaluation of held-out predictions, independent checks and sensitivity fits"
  cp -r results/v11/bench_enet results/v11/bench_mogonet "$OUT/"
  "$PY" "$S/s27_nrf2_benchmark_eval.py" "$W" "$BD" "$OUT/bench_mogonet" "$OUT/bench_enet" "$OUT/bench_eval"
  checks=()
  if [ "$RUN_SEEDED" = 1 ]; then
    "$PY" workflow/benchmark/seeded_enet.py "$BD" "$ENET_CACHE" --jobs "$JOBS"
    checks+=(--seeded "$ENET_CACHE")
  fi
  if [ -f "$OUT/cohort/centroids.tsv" ]; then checks+=(--centroids "$OUT/cohort/centroids.tsv"); fi
  "$PY" "$A/validation.py" "$OUT" "${checks[@]}"
  if [ -f "$OUT/cohort/centroids.tsv" ]; then "$PY" "$A/strata.py" "$OUT"; fi
  "$PY" "$A/feature_sets.py" "$OUT"
  log "Analysis tables complete"
fi

if [ "$mode" != analysis ]; then
  if [ ! -s "$OUT/benchmark/assignment_sensitivity.tsv" ] || [ ! -s "$OUT/benchmark/convergence.tsv" ]; then
    echo "Full report requires the centroid refit and seeded elastic nets" >&2
    exit 2
  fi
  log "5. Verify expectations and produce the publication assets"
  "$PY" "$A/manifest.py" "$OUT"
  "$PY" workflow/figures/render_v116.py "$OUT"
  "$PY" "$A/tables.py" "$OUT"
  "$PY" "$A/verify_release.py" "$OUT"
  export LUNG LUSC_VERIFICATION="$V" LUSC_V116="$OUT"
  export LUSC_V116_ENDPOINTS="$OUT/endpoints" LUSC_V116_CDR="$CDR" LUSC_V116_LABELS="$L"
  "$PY" -m pytest -ra -q tests
  "$RS" tests/test_progeny.R --package
  "$RS" tests/test_v116_covariates.R "$V" "$OUT"
  "$RS" tests/test_v116_survival.R
  "$RS" tests/test_v116_strata.R "$OUT"
  "$RS" tests/test_v116_cis.R "$LUNG" "$OUT"
  log "Release checks complete"
fi
