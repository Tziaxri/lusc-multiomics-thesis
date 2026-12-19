# GO:BP and KEGG gene-set enrichment (fgsea) for the paired tumour-normal RNA contrast and the 13 MOFA2 factors (thesis v11).
# Ranking statistics: limma-trend moderated t (tumour vs paired normal); for factors, the Pearson correlation of each gene with
# the factor score across the 494 eligible tumours (factor_gene_correlations.tsv). Gene sets: MSigDB C5 GO:BP and
# C2 CP:KEGG_LEGACY via msigdbr; sizes 15-500; fgseaMultilevel; BH FDR within each ranking and collection.
# Usage: Rscript s24_enrichment.R <de_table.tsv> <factor_gene_correlations.tsv> <out_dir>
# Keep the original backend for the historical runner. The revised pipeline
# can use a serial backend without creating sockets or sharing worker RNGs.
if (identical(Sys.getenv("LUSC_FGSEA_SERIAL"), "1")) {
  if (!nzchar(Sys.getenv("R_PARALLEL_PORT"))) Sys.setenv(R_PARALLEL_PORT = "11234")
  options(warn = 1)
  BiocParallel::register(BiocParallel::SerialParam())
}
suppressMessages({library(fgsea); library(msigdbr); library(data.table)})
a <- commandArgs(TRUE); dir.create(a[3], showWarnings = FALSE)
sets <- list(
  GOBP = split(msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")[, c("gs_name", "gene_symbol")],
               ~gs_name),
  KEGG = split(msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")[, c("gs_name", "gene_symbol")],
               ~gs_name))
sets <- lapply(sets, function(s) lapply(s, function(d) unique(d$gene_symbol)))
run <- function(stat, label) {
  stat <- stat[is.finite(stat)]; stat <- stat[!duplicated(names(stat))]
  out <- lapply(names(sets), function(cl) {
    set.seed(20261203)
    r <- fgsea(pathways = sets[[cl]], stats = stat, minSize = 15, maxSize = 500, eps = 0)
    r$collection <- cl; r$ranking <- label; r
  })
  rbindlist(out)
}
de <- fread(a[1]); setnames(de, 1, "id")
de[, gene := sub("\\|.*$", "", id)]; de <- de[gene != "?"]
t <- setNames(de$t, de$gene)
res_de <- run(t, "tumour_vs_normal")
fc <- fread(a[2]); setnames(fc, 1, "gene")
res_f <- rbindlist(lapply(grep("^Factor", names(fc), value = TRUE), function(f) run(setNames(fc[[f]], fc$gene), f)))
fmt <- function(r) { r[, leadingEdge := vapply(leadingEdge, function(x) paste(head(x, 15), collapse = ";"), "")]; r }
fwrite(fmt(res_de)[order(collection, padj)], file.path(a[3], "enrichment_de.tsv"), sep = "\t")
fwrite(fmt(res_f)[order(ranking, collection, padj)], file.path(a[3], "enrichment_factors.tsv"), sep = "\t")
cat("DE: significant (FDR<0.05) GO:BP", res_de[collection == "GOBP" & padj < 0.05, .N], "KEGG", res_de[collection == "KEGG" & padj < 0.05, .N], "\n")
print(res_f[padj < 0.05, .N, by = .(ranking, collection)][order(ranking)])
