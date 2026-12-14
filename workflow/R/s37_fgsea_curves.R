# Running enrichment-score curves for selected gene sets (thesis v11.3), using fgsea::plotEnrichmentData, the data behind
# fgsea::plotEnrichment in the package's GitHub code, on the same ranking as stage s24 (moderated t of the paired tumour-normal
# RNA contrast, s18) and the same MSigDB collections. No new test is run; NES and FDR are taken from s24.
# Usage: Rscript s37_fgsea_curves.R <paired_limma_trend_RNA.tsv> <out_dir>
suppressMessages({library(fgsea); library(msigdbr); library(data.table)})
a <- commandArgs(TRUE); dir.create(a[2], showWarnings = FALSE, recursive = TRUE)
SETS <- c("KEGG_DNA_REPLICATION", "GOBP_MITOTIC_SISTER_CHROMATID_SEGREGATION",
          "KEGG_COMPLEMENT_AND_COAGULATION_CASCADES", "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_PEPTIDE_ANTIGEN")
m <- rbind(msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP")[, c("gs_name", "gene_symbol")],
           msigdbr(species = "Homo sapiens", collection = "C2", subcollection = "CP:KEGG_LEGACY")[, c("gs_name", "gene_symbol")])
m <- m[m$gs_name %in% SETS, ]; sets <- lapply(split(m$gene_symbol, m$gs_name), unique)
de <- fread(a[1]); setnames(de, 1, "id"); de[, gene := sub("\\|.*$", "", id)]; de <- de[gene != "?"]
stat <- setNames(de$t, de$gene); stat <- stat[is.finite(stat)]; stat <- stat[!duplicated(names(stat))]
curves <- list(); ticks <- list()
for (s in SETS) {
  d <- plotEnrichmentData(sets[[s]], stat)
  curves[[s]] <- data.table(set = s, rank = d$curve$rank, ES = d$curve$ES)
  ticks[[s]] <- data.table(set = s, rank = d$ticks$rank, gene = names(sort(stat, decreasing = TRUE))[d$ticks$rank])
}
fwrite(rbindlist(curves), file.path(a[2], "fgsea_curves.tsv"), sep = "\t")
fwrite(rbindlist(ticks), file.path(a[2], "fgsea_ticks.tsv"), sep = "\t")
fwrite(data.table(rank = seq_along(stat), t = sort(stat, decreasing = TRUE)), file.path(a[2], "fgsea_ranked_stat.tsv"), sep = "\t")
cat("ranked genes", length(stat), "| sets", length(sets), "\n")
