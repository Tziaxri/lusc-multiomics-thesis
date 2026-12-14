# Export miRDB predicted targets (MSigDB C3 MIR:MIRDB via msigdbr 26.1.0) for the microRNA-target analysis (thesis v11, Chapter 3).
# Usage: Rscript s33a_mirdb_targets.R <out.tsv.gz>
suppressMessages({library(msigdbr); library(data.table)})
a <- commandArgs(TRUE)
x <- as.data.table(msigdbr(species = "Homo sapiens", collection = "C3", subcollection = "MIR:MIRDB"))[, .(gs_name, gene_symbol)]
x <- unique(x); fwrite(x, a[1], sep = "\t"); cat("sets", uniqueN(x$gs_name), "pairs", nrow(x), "\n")
