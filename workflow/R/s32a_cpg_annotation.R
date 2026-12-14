# Annotation of the benchmark CpGs (Illumina 450K, hg19): chromosome, position, UCSC RefGene name and group, relation to CpG island.
# Usage: Rscript s32a_cpg_annotation.R <cpgs.txt> <out.tsv>
suppressMessages({library(IlluminaHumanMethylation450kanno.ilmn12.hg19); library(data.table)})
a <- commandArgs(TRUE); ids <- readLines(a[1])
an <- as.data.frame(getAnnotation(IlluminaHumanMethylation450kanno.ilmn12.hg19))
x <- an[intersect(ids, rownames(an)), c("chr", "pos", "UCSC_RefGene_Name", "UCSC_RefGene_Group", "Relation_to_Island")]
x$cpg <- rownames(x); fwrite(x, a[2], sep = "\t"); cat("annotated", nrow(x), "of", length(ids), "\n")
