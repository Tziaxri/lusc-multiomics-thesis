# Paired tumour-normal limma-trend for the benchmark RNA and microRNA matrices (thesis Section 3.x).
# RNA: log2(RSEM+1); genes with RSEM >= 1 in >= 20% of tumours; unannotated ('?|') identifiers removed.
# microRNA: log2(RPM+1); RPM >= 1 in >= 20% of tumours.  Design: ~ patient + tissue; eBayes(trend = TRUE).
# Calls: FDR < 0.05 and |log2FC| >= 1.  Usage: Rscript s18_paired_limma_trend.R <benchmark_dir> <out_dir>
suppressMessages(library(limma))
a <- commandArgs(TRUE); B <- a[1]; O <- a[2]; dir.create(O, showWarnings = FALSE)
rd <- function(f) { x <- read.table(file.path(B, f), header = TRUE, row.names = 1, check.names = FALSE, sep = "", quote = ""); x <- as.matrix(x)
  rownames(x) <- gsub('"', "", rownames(x)); colnames(x) <- gsub('"', "", colnames(x)); x }
run <- function(X, name, floor = 1) {
  st <- substr(sapply(strsplit(colnames(X), "\\."), `[`, 4), 1, 2); pt <- sapply(strsplit(colnames(X), "\\."), function(z) paste(z[1:3], collapse = "-"))
  tum <- X[, st == "01"]; keep <- rowMeans(tum >= floor) >= 0.2
  cat(name, "features in", nrow(X), "| expressed", sum(keep), "\n")
  if (name == "RNA") { keep <- keep & !startsWith(rownames(X), "?|"); cat(name, "after removing unannotated", sum(keep), "\n") }
  pairs <- intersect(pt[st == "01"], pt[st == "11"]); sel <- pt %in% pairs & st %in% c("01", "11")
  Y <- log2(X[keep, sel] + 1); tissue <- factor(ifelse(st[sel] == "01", "T", "N"), levels = c("N", "T")); patient <- factor(pt[sel])
  fit <- eBayes(lmFit(Y, model.matrix(~ patient + tissue)), trend = TRUE)
  tt <- topTable(fit, coef = "tissueT", number = Inf, sort.by = "none")
  cat(name, "pairs", length(pairs), "| up", sum(tt$adj.P.Val < 0.05 & tt$logFC >= 1), "| down", sum(tt$adj.P.Val < 0.05 & tt$logFC <= -1), "\n")
  write.table(tt, file.path(O, paste0("paired_limma_trend_", name, ".tsv")), sep = "\t", quote = FALSE, col.names = NA)
}
run(rd("exp"), "RNA"); run(rd("mirna"), "miRNA")
