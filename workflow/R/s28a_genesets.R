# Stage 28a (code v7) - gene sets read by s28_nrf2_biomarkers.py: MSigDB C5 GO:BP, C2 CP:KEGG_LEGACY (the collections of
# s24_enrichment.R) and the WikiPathways NRF2 pathway (C2 CP:WIKIPATHWAYS, WP_NRF2_PATHWAY), via msigdbr 26.1.0.
# The export step was missing from code v6.3 (s28 read a file that no stage wrote); added in v7 and validated by
# reproducing the cached results/v11/bench_biomarkers tables.
# Usage: Rscript s28a_genesets.R <out.tsv.gz>
suppressMessages({library(msigdbr); library(data.table)})
a <- commandArgs(TRUE)
get <- function(col, sub) as.data.table(msigdbr(species = "Homo sapiens", collection = col, subcollection = sub))[, .(gs_name, gene_symbol)]
wp <- get("C2", "CP:WIKIPATHWAYS")
x <- unique(rbind(get("C5", "GO:BP"), get("C2", "CP:KEGG_LEGACY"), wp[gs_name == "WP_NRF2_PATHWAY"]))
stopifnot(uniqueN(x[gs_name == "WP_NRF2_PATHWAY", gene_symbol]) > 0)
fwrite(x, a[1], sep = "\t"); cat("sets", uniqueN(x$gs_name), "pairs", nrow(x), "| WP_NRF2_PATHWAY genes", uniqueN(x[gs_name == "WP_NRF2_PATHWAY", gene_symbol]), "\n")
