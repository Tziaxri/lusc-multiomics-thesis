# Robustness r01 (code v7): gene / enhancer / chromosome annotation of the benchmark CpG panel
# (IlluminaHumanMethylation450kanno.ilmn12.hg19 0.6.1), input of prep_mofa.py.
# Usage: Rscript r01_cpg_anno450k.R <cpgs.txt> <out_tsv>
suppressMessages(library(IlluminaHumanMethylation450kanno.ilmn12.hg19))
a <- commandArgs(TRUE)
data(Other); data(Locations)
x <- data.frame(cpg = rownames(Other), gene = Other$UCSC_RefGene_Name, enh = Other$Enhancer, dhs = Other$DHS,
                chr = Locations[rownames(Other), "chr"])
x <- x[x$cpg %in% readLines(a[1]), ]
aut <- x[!x$chr %in% c("chrX", "chrY"), ]
cat("panel", nrow(x), "| autosomal", nrow(aut), "| gene or enhancer", sum(aut$gene != "" | aut$enh != ""), "\n")
write.table(x, a[2], sep = "\t", quote = FALSE, row.names = FALSE)
