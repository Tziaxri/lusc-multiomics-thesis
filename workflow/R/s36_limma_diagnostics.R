# limma-trend diagnostics for the paired RNA contrast (thesis v11.3). Refits exactly the s18 model (patient + tissue,
# eBayes(trend = TRUE)) and writes, per gene, the average log-expression, the residual SD, the prior (trend) variance and the
# contrast statistics, plus the fitted hyperparameters. Used by fig_rna_de_detail.py (plotSA- and plotMA-style panels).
# Usage: Rscript s36_limma_diagnostics.R <benchmark_dir> <out_dir>
suppressMessages(library(limma))
a <- commandArgs(TRUE); B <- a[1]; O <- a[2]; dir.create(O, showWarnings = FALSE, recursive = TRUE)
X <- read.table(file.path(B, "exp"), header = TRUE, row.names = 1, check.names = FALSE, sep = "", quote = "")
X <- as.matrix(X); rownames(X) <- gsub('"', "", rownames(X)); colnames(X) <- gsub('"', "", colnames(X))
st <- substr(sapply(strsplit(colnames(X), "\\."), `[`, 4), 1, 2)
pt <- sapply(strsplit(colnames(X), "\\."), function(z) paste(z[1:3], collapse = "-"))
tum <- X[, st == "01"]; keep <- rowMeans(tum >= 1) >= 0.2 & !startsWith(rownames(X), "?|")
pairs <- intersect(pt[st == "01"], pt[st == "11"]); sel <- pt %in% pairs & st %in% c("01", "11")
Y <- log2(X[keep, sel] + 1); tissue <- factor(ifelse(st[sel] == "01", "T", "N"), levels = c("N", "T")); patient <- factor(pt[sel])
fit <- eBayes(lmFit(Y, model.matrix(~ patient + tissue)), trend = TRUE)
tt <- topTable(fit, coef = "tissueT", number = Inf, sort.by = "none")
D <- data.frame(gene = rownames(Y), Amean = fit$Amean, sigma = fit$sigma, s2_prior = fit$s2.prior,
                logFC = tt$logFC, t = tt$t, adj_P = tt$adj.P.Val)
write.table(D, file.path(O, "rna_limma_diagnostics.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
H <- data.frame(genes = nrow(Y), pairs = length(pairs), df_residual = fit$df.residual[1], df_prior = fit$df.prior,
                s2_prior_min = min(fit$s2.prior), s2_prior_max = max(fit$s2.prior),
                up = sum(tt$adj.P.Val < 0.05 & tt$logFC >= 1), down = sum(tt$adj.P.Val < 0.05 & tt$logFC <= -1))
write.table(H, file.path(O, "rna_limma_hyperparameters.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
print(H)
