# LEGACY (code v7): run order of code v6.3 / thesis v11.3. Superseded by run_v12.sh (offline cBioPortal via s22 instead of s35a,
# frozen inputs, figures to results/v12/figures, robustness stages, tests). Kept for provenance only.
#!/usr/bin/env bash
# Complete run order for thesis v11. Set WS (workspace with tcga_nrf2_scores_cnv.tsv, ov/ verification table, ext/ label JSON),
# LUNG (benchmark release directory), PKG (MOGONET package data), RNA (prep_tcga_rna.parquet), DMP (paired methylation table).
set -euo pipefail
export PYTHONPATH=$PWD/src
OUT=${OUT:-results/v11}; mkdir -p $OUT
python workflow/stages/s23_nrf2_label.py $WS $PKG $OUT
Rscript workflow/R/s18_paired_limma_trend.R $LUNG $OUT/de_s18
python workflow/stages/s25b_factor_gene_correlations.py $WS $RNA $OUT
Rscript workflow/R/s33a_mirdb_targets.R $OUT/mirdb_targets.tsv.gz
Rscript workflow/R/s24_enrichment.R $OUT/de_s18/paired_limma_trend_RNA.tsv $OUT/factor_gene_correlations.tsv $OUT
python workflow/stages/s34_mofa_covariates.py $WS $OUT
python workflow/stages/s25_mofa_associations.py $WS $OUT
python workflow/stages/s26_nrf2_benchmark_prepare.py $PKG $OUT $OUT/bench_data
Rscript workflow/R/s32a_cpg_annotation.R $OUT/cpgs.txt $OUT/cpg_annotation.tsv
python workflow/stages/s32_methylation_context.py $DMP $OUT/cpg_annotation.tsv $OUT/bench_data $OUT/omics
python workflow/stages/s33_mirna_targets.py $OUT/bench_data $OUT/de_s18 $OUT/mirdb_targets.tsv.gz $OUT/omics
python workflow/benchmark/enet_nrf2.py $OUT/bench_data $OUT/bench_enet 8
for v in rna meth mirna; do python workflow/benchmark/mogonet_nrf2.py --config workflow/benchmark/mogonet_full.yaml --data $OUT/bench_data --views $v --out $OUT/bench_mogonet --no-importance; done
python workflow/benchmark/mogonet_nrf2.py --config workflow/benchmark/mogonet_full.yaml --data $OUT/bench_data --views rna,meth,mirna --out $OUT/bench_mogonet
python workflow/stages/s27_nrf2_benchmark_eval.py $WS $OUT/bench_data $OUT/bench_mogonet $OUT/bench_enet $OUT/bench_eval
python workflow/stages/s28_nrf2_biomarkers.py $OUT/bench_data $OUT/bench_mogonet/rna+meth+mirna_* $OUT/bench_enet $OUT $OUT/bench_biomarkers
python workflow/stages/s29_bench_macros.py $OUT/bench_eval $OUT/bench_mogonet $OUT/bench_biomarkers $OUT/bench_macros.tex
python workflow/stages/s30_biomarker_tables.py $OUT/bench_data $OUT/bench_biomarkers $OUT/biomarkers_top.tex
python workflow/stages/s31_appendix_tables.py $OUT/de_s18 $DMP $OUT/factor_gene_correlations.tsv $OUT
# v11.3 single-omic landscape figures (s35 needs ext/cbio_landscape.json from the cBioPortal API; see docs/DATASETS_GUIDE.md)
python workflow/stages/s35a_fetch_cbio_landscape.py $WS
python workflow/stages/s35_landscape_inputs.py $WS $LUNG $OUT $OUT/v113
Rscript workflow/R/s36_limma_diagnostics.R $LUNG $OUT/v113
Rscript workflow/R/s37_fgsea_curves.R $OUT/de_s18/paired_limma_trend_RNA.tsv $OUT/v113
python workflow/stages/s38_methylome_scores.py $LUNG $DMP $OUT/cpg_annotation.tsv $OUT/v113/tumour_annotation.tsv $OUT/v113
# figures
F=workflow/figures
python $F/fig_study_design_v11.py $OUT; python $F/fig_nrf2_schematic.py $OUT $OUT
python $F/fig_pca_v11.py $WS $LUNG $OUT $OUT; python $F/fig_enrichment.py $OUT $OUT $OUT/v113
python $F/fig_nrf2_oncoprint.py $WS $OUT $OUT; python $F/fig_nrf2_targets.py $WS $RNA $OUT $OUT
python $F/fig_factor_genes.py $WS $OUT $OUT; python $F/fig_mofa_overview.py $WS $OUT $OUT; python $F/fig_mofa_nrf2.py $WS $OUT $OUT
python $F/fig_methylation_mirna.py $OUT/omics $OUT/bench_data $OUT
python $F/fig_tumour_normal_volcano.py $OUT/de_s18 $DMP $OUT
python $F/fig_rna_de_detail.py $OUT/v113 $LUNG $OUT
python $F/fig_progeny.py $WS $LUNG config $OUT/v113 $OUT
python $F/fig_subtypes.py $OUT/v113 $LUNG $OUT
python $F/fig_methylome_landscape.py $LUNG $DMP $OUT/cpg_annotation.tsv $OUT/v113 $OUT
python $F/fig_mirna_landscape.py $LUNG $OUT/de_s18 $OUT/omics $OUT/v113 $OUT
python $F/fig_mofa_views.py $WS $LUNG $OUT $OUT/v113 $OUT
# reproduced third-party figures (pinned GitHub commits; publisher PDFs in $ARTICLES); writes literature_figures_provenance.tsv
python $F/fetch_literature_figures.py ${ARTICLES:-articles} $OUT/literature_figures
python $F/fig_nrf2_benchmark.py $OUT/bench_eval $OUT
python $F/fig_biomarkers.py $OUT/bench_data $OUT/bench_biomarkers $OUT
