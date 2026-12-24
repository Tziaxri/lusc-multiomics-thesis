#!/usr/bin/env bash
# Code v7 - complete run order for thesis v11.5: raw benchmark release + data/frozen/ -> every table and figure.
#
#   bash run_v12.sh                    # default: cached MOGONET / elastic-net predictions (results/v11), CPU only (~30 min)
#   RUN_BENCHMARK=1 bash run_v12.sh    # also retrain elastic net (CPU) and MOGONET (GPU, ~2 h on an RTX 4060 Ti)
#   REFRESH_GDC=1 bash run_v12.sh      # re-download GDC aliquot barcodes (network) instead of data/frozen/gdc
#
# Local paths (never committed) come from config/local_paths.env; see config/local_paths.example.env.
set -euo pipefail
cd "$(dirname "$0")"
[ -f config/local_paths.env ] && source config/local_paths.env
: "${LUNG:?set LUNG to the benchmark release directory (exp, methy, mirna, survival, lung)}"
: "${PKG:?set PKG to the MOGONET package data directory}"
: "${REF:?set REF to the reference-data directory (TCGA-CDR xlsx, HM450 mask)}"
PY=${PY:-python}; RS=${RS:-Rscript}; RS_GO=${RS_GO:-$RS}
RUN_BENCHMARK=${RUN_BENCHMARK:-0}; REFRESH_GDC=${REFRESH_GDC:-0}; BENCH_CACHE=${BENCH_CACHE:-results/v11}
export PYTHONPATH=$PWD/src
OUT=${OUT:-results/v12}; B=build; WS=$B/ws; FIG=$OUT/figures; ROB=$OUT/robustness
CDR=$REF/TCGA-CDR-SupplementalTableS1.xlsx; MASK=$REF/HM450.hg38.mask.tsv.gz; CLIN=$LUNG/lung
mkdir -p "$OUT" "$FIG" "$ROB" "$WS/ov/data/verification" "$OUT/v113"
log() { echo "[$(date +%H:%M:%S)] $*"; }

log "0 | cohort, frozen inputs and their checks"
$PY workflow/stages/s00a_cohort_manifest.py "$LUNG" $B/cohort_manifest.tsv
$PY workflow/stages/s00_cohort.py $B/cohort_manifest.tsv "$OUT/00_cohort"
$PY workflow/stages/thesis_prepare_inputs.py --history data/frozen/msc_thesis_a2ca82ca --exp "$LUNG/exp" \
    --cbio data/frozen/msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal --out $B/verification
cmp $B/verification/tcga.tsv data/frozen/overleaf_verification/data/tcga.tsv && log "tcga.tsv byte-identical to the thesis table"
$PY workflow/stages/s01_prepare_rna.py "$LUNG" $B/prep_tcga_rna.parquet
$PY workflow/stages/s03_mofa_atlas.py data/frozen/msc_thesis_a2ca82ca/outputs/node03 $WS
$PY workflow/stages/s22_cbio_from_frozen.py data/frozen/msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal $WS
cp data/frozen/project/tcga_nrf2_scores_cnv.tsv $WS/
cp $B/verification/tcga.tsv $B/verification/factor_survival_cox.tsv $WS/ov/data/verification/
cp $WS/mofa_fit_summary.tsv $WS/mofa_factor_atlas.tsv "$OUT/"
if [ "$REFRESH_GDC" = 1 ]; then $PY workflow/stages/s39_fetch_gdc_aliquots.py data/frozen/gdc/gdc_aliquots.tsv; fi
RNA=$B/prep_tcga_rna.parquet; DMP=data/frozen/analysis_mofa/DMP_tumour_vs_normal_paired_limma.csv

log "1 | Chapters 3-5 stages"
$PY workflow/stages/s23_nrf2_label.py $WS "$PKG" "$OUT"
$RS workflow/R/s18_paired_limma_trend.R "$LUNG" "$OUT/de_s18"
$PY workflow/stages/s25b_factor_gene_correlations.py $WS $RNA "$OUT"
$RS workflow/R/s33a_mirdb_targets.R "$OUT/mirdb_targets.tsv.gz"
$RS workflow/R/s24_enrichment.R "$OUT/de_s18/paired_limma_trend_RNA.tsv" "$OUT/factor_gene_correlations.tsv" "$OUT"
$PY workflow/stages/s34_mofa_covariates.py $WS "$OUT"
$PY workflow/stages/s25_mofa_associations.py $WS "$OUT"
$PY workflow/stages/s26_nrf2_benchmark_prepare.py "$PKG" "$OUT" "$OUT/bench_data"
$PY -c "import pandas as pd,sys; c=pd.read_csv(sys.argv[1],sep='\t',index_col=0,nrows=1).columns; open(sys.argv[2],'w').write('\n'.join(sorted(c))+'\n')" \
    "$OUT/bench_data/methylation_mvalues.tsv.gz" "$OUT/cpgs.txt"
cmp -s "$OUT/cpgs.txt" results/v11/cpgs.txt && log "cpgs.txt identical to v11" || log "WARNING cpgs.txt differs from results/v11"
$RS workflow/R/s32a_cpg_annotation.R "$OUT/cpgs.txt" "$OUT/cpg_annotation.tsv"
$PY workflow/stages/s32_methylation_context.py $DMP "$OUT/cpg_annotation.tsv" "$OUT/bench_data" "$OUT/omics"
$PY workflow/stages/s33_mirna_targets.py "$OUT/bench_data" "$OUT/de_s18" "$OUT/mirdb_targets.tsv.gz" "$OUT/omics"
if [ "$RUN_BENCHMARK" = 1 ]; then
  log "1b | retraining elastic net and MOGONET"
  $PY workflow/benchmark/enet_nrf2.py "$OUT/bench_data" "$OUT/bench_enet" 8
  for v in rna meth mirna; do $PY workflow/benchmark/mogonet_nrf2.py --config workflow/benchmark/mogonet_full.yaml --data "$OUT/bench_data" --views $v --out "$OUT/bench_mogonet" --no-importance; done
  $PY workflow/benchmark/mogonet_nrf2.py --config workflow/benchmark/mogonet_full.yaml --data "$OUT/bench_data" --views rna,meth,mirna --out "$OUT/bench_mogonet"
else
  log "1b | using cached benchmark predictions from $BENCH_CACHE (folds checked below)"
  cmp "$OUT/bench_data/folds.tsv" "$BENCH_CACHE/bench_data/folds.tsv" && log "CV folds identical to the cached run"
  rm -rf "$OUT/bench_enet" "$OUT/bench_mogonet"; cp -r "$BENCH_CACHE/bench_enet" "$BENCH_CACHE/bench_mogonet" "$OUT/"
fi
$PY workflow/stages/s27_nrf2_benchmark_eval.py $WS "$OUT/bench_data" "$OUT/bench_mogonet" "$OUT/bench_enet" "$OUT/bench_eval"
$RS workflow/R/s28a_genesets.R "$OUT/genesets_gobp_kegg_wpnrf2.tsv.gz"
$PY workflow/stages/s28_nrf2_biomarkers.py "$OUT/bench_data" "$OUT"/bench_mogonet/rna+meth+mirna_* "$OUT/bench_enet" "$OUT" "$OUT/bench_biomarkers"
$PY workflow/stages/s29_bench_macros.py "$OUT/bench_eval" "$OUT/bench_mogonet" "$OUT/bench_biomarkers" "$OUT/bench_macros.tex"
$PY workflow/stages/s30_biomarker_tables.py "$OUT/bench_data" "$OUT/bench_biomarkers" "$OUT/biomarkers_top.tex"
$PY workflow/stages/s31_appendix_tables.py "$OUT/de_s18" $DMP "$OUT/factor_gene_correlations.tsv" "$OUT"
$PY workflow/stages/s35_landscape_inputs.py $WS "$LUNG" "$OUT" "$OUT/v113"
$RS workflow/R/s36_limma_diagnostics.R "$LUNG" "$OUT/v113"
$RS workflow/R/s37_fgsea_curves.R "$OUT/de_s18/paired_limma_trend_RNA.tsv" "$OUT/v113"
$PY workflow/stages/s38_methylome_scores.py "$LUNG" $DMP "$OUT/cpg_annotation.tsv" "$OUT/v113/tumour_annotation.tsv" "$OUT/v113"

log "2 | thesis figures (600 dpi)"
F=workflow/figures
$PY $F/fig_study_design_v11.py "$FIG" "$OUT/00_cohort/denominators.tsv" "$OUT/v113/inputs_manifest.tsv" "$OUT/nrf2_label_summary.tsv" \
    "$OUT/mofa_fit_summary.tsv" "$OUT/survival/factor_refits.tsv" 2>/dev/null || true   # re-run after the survival step below
$PY $F/fig_nrf2_schematic.py "$OUT" "$FIG"
$PY $F/fig_pca_v11.py $WS "$LUNG" "$OUT" "$FIG"; $PY $F/fig_enrichment.py "$OUT" "$FIG" "$OUT/v113"
$PY $F/fig_nrf2_oncoprint.py $WS "$OUT" "$FIG"; $PY $F/fig_nrf2_targets.py $WS $RNA "$OUT" "$FIG"
$PY $F/fig_factor_genes.py $WS "$OUT" "$FIG"; $PY $F/fig_mofa_overview.py $WS "$OUT" "$FIG"; $PY $F/fig_mofa_nrf2.py $WS "$OUT" "$FIG"
$PY $F/fig_methylation_mirna.py "$OUT/omics" "$OUT/bench_data" "$FIG"
$PY $F/fig_tumour_normal_volcano.py "$OUT/de_s18" $DMP "$FIG" "$OUT/v113/inputs_manifest.tsv"
$PY $F/fig_rna_de_detail.py "$OUT/v113" "$LUNG" "$FIG"
$PY $F/fig_progeny.py $WS "$LUNG" config "$OUT/v113" "$FIG"
$PY $F/fig_subtypes.py "$OUT/v113" "$LUNG" "$FIG"
$PY $F/fig_mirna_landscape.py "$LUNG" "$OUT/de_s18" "$OUT/omics" "$OUT/v113" "$FIG"
$PY $F/fig_mofa_views.py $WS "$LUNG" "$OUT" "$OUT/v113" "$FIG"
$PY $F/fig_nrf2_benchmark.py "$OUT/bench_eval" "$FIG"
$PY $F/fig_biomarkers.py "$OUT/bench_data" "$OUT/bench_biomarkers" "$FIG"
if [ -n "${ARTICLES:-}" ]; then $PY $F/fetch_literature_figures.py "$ARTICLES" "$OUT/literature_figures"; fi

log "3 | survival refits (thesis Section 4.4) and clinical Cox table"
$RS workflow/R/thesis_survival.R $B/verification "$OUT/survival"
$PY $F/fig_study_design_v11.py "$FIG" "$OUT/00_cohort/denominators.tsv" "$OUT/v113/inputs_manifest.tsv" "$OUT/nrf2_label_summary.tsv" \
    "$OUT/mofa_fit_summary.tsv" "$OUT/survival/factor_refits.tsv"

log "4 | robustness and sensitivity analyses (thesis v11.5 additions; defence backup)"
P=data/frozen/project/tcga_nrf2_scores_cnv.tsv; V=$B/verification
$PY workflow/stages/s41_survival_endpoints.py $V $P "$OUT/nrf2_labels.tsv" "$OUT/nrf2_target_score.tsv" "$CDR" "$CLIN" "$ROB/endpoints" "$FIG"
$PY workflow/stages/s42_ph_diagnostics.py $V $P "$OUT/nrf2_labels.tsv" "$OUT/nrf2_target_score.tsv" "$ROB/ph" "$FIG" "$RS"
$RS workflow/robustness/r01_cpg_anno450k.R "$OUT/cpgs.txt" $B/robustness_views/cpg_anno450k.tsv
$PY -c "import pandas as pd,sys; pd.read_csv(sys.argv[1],sep='\t').patient.to_csv(sys.argv[2],index=False,header=False)" $P $B/eligible.txt
$PY workflow/robustness/prep_mofa.py "$LUNG" "$MASK" $B/robustness_views/cpg_anno450k.tsv $B/eligible.txt $B/robustness_views
$PY workflow/stages/s40_batch_audit.py $V $P "$OUT/nrf2_labels.tsv" data/frozen/gdc/gdc_aliquots.tsv "$CLIN" $B/robustness_views/views_base3.npz "$ROB/batch" "$FIG"
$RS_GO workflow/R/s46_go_themes.R "$OUT/enrichment_de.tsv" "$OUT/enrichment_factors.tsv" "$ROB/go_themes"
$PY workflow/stages/s47_clinical_eda.py $V $P "$OUT/nrf2_labels.tsv" "$CLIN" "$OUT/v113/methylome_scores.tsv" "$ROB/clinical_eda" "$FIG"

log "4b | review checks, corrections and figure redraws (overwrite the v11.5 versions of the same figures)"
$PY workflow/stages/s48_review_checks.py .
$PY workflow/stages/s49_corrections.py .
$PY workflow/stages/s50_corrections_v119.py . "$OUT/bench_data" "$LUNG" "$CLIN"
$PY workflow/stages/s51_target_score_lists.py . "$OUT/bench_data"
$PY workflow/stages/s52_target_gene_expression.py . "$RNA"
$PY workflow/figures/figs_v116.py . "$FIG"
$PY $F/fig_methylome_landscape.py "$LUNG" $DMP "$OUT/cpg_annotation.tsv" "$OUT/v113" "$ROB/corrections" "$FIG"
$PY workflow/figures/fig_methylation_mirna_corrected.py . "$OUT/bench_data" "$FIG"

log "5 | single source of truth and tests"
$PY workflow/stages/s99_metrics_manifest.py "$OUT" $V data/frozen/project/tcga_nrf2_scores_cnv.tsv "$LUNG" results/metrics_manifest.json
if [ -f config/canonical_numbers.tsv ]; then
  LUSC_RESULTS="$OUT" $PY -m pytest -q tests
else
  log "config/canonical_numbers.tsv missing: review results/metrics_manifest.json, then run s99 with --init-canonical"
fi
$RS tests/test_progeny.R --package
log "done"
