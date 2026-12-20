#!/usr/bin/env Rscript
# Rscript paired_expression.R LUNG RESULTS
# Repeat both expression fits. Restrict the detection filter to eligible
# primary tumours, including unpaired tumours. Retain the historical contrast
# before filtering the seven treatment exclusions as a sensitivity analysis.
suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2)
out <- args[2]
annot <- read.delim(file.path(out, "v113/tumour_annotation.tsv"), check.names = FALSE)
stopifnot(!anyDuplicated(annot$patient))
write_tsv <- function(x, path, ids = FALSE) {
    write.table(x, file.path(out, path), sep = "\t", quote = FALSE, row.names = ids,
                col.names = if (ids) NA else TRUE)
}
dir.create(file.path(out, "de_s18"), showWarnings = FALSE)
analyse <- function(file, view) {
    x <- as.matrix(read.table(file.path(args[1], file), header = TRUE, row.names = 1,
                              check.names = FALSE, sep = "", quote = ""))
    rownames(x) <- gsub('"', "", rownames(x))
    sample <- gsub(".", "-", gsub('"', "", colnames(x)), fixed = TRUE)
    tissue <- substr(sample, 14, 15)
    id <- substr(sample, 1, 12)
    tumour <- tissue == "01"
    eligible <- id %in% annot$patient
    stopifnot(!anyDuplicated(paste(id, tissue)), all(tissue %in% c("01", "11")),
              !anyDuplicated(rownames(x)), all(is.finite(x)), all(x >= 0))
    pairs <- intersect(id[tumour & eligible], id[!tumour])
    sel <- id %in% pairs
    stopifnot(setequal(pairs, intersect(id[tumour], id[!tumour])), sum(sel) == 2L * length(pairs))
    design <- model.matrix(~ patient + cancer, data.frame(patient = factor(id[sel]),
                                                         cancer = as.integer(tumour[sel])))
    run <- function(pool) {
        keep <- rowMeans(x[, pool, drop = FALSE] >= 1) >= .2 & !startsWith(rownames(x), "?|")
        y <- log2(x[keep, sel] + 1)
        fit <- eBayes(lmFit(y, design), trend = TRUE)
        tt <- topTable(fit, coef = "cancer", number = Inf, sort.by = "none", confint = TRUE)
        stopifnot(all(fit$df.residual == length(pairs) - 1), !anyNA(tt$P.Value),
                  isTRUE(all.equal(tt$adj.P.Val, p.adjust(tt$P.Value, "BH"))))
        list(fit = fit, tab = tt, summary = data.frame(view = view, patients = sum(pool),
             genes = nrow(y), pairs = length(pairs), df_residual = fit$df.residual[1],
             df_prior = fit$df.prior, s2_prior_min = min(fit$s2.prior),
             s2_prior_max = max(fit$s2.prior), q05 = sum(tt$adj.P.Val < .05),
             up = sum(tt$adj.P.Val < .05 & tt$logFC >= 1),
             down = sum(tt$adj.P.Val < .05 & tt$logFC <= -1)))
    }
    current <- run(tumour & eligible)
    previous <- run(tumour)
    tt <- current$tab
    fit <- current$fit
    old <- previous$tab
    common <- intersect(rownames(tt), rownames(old))
    stopifnot(max(abs(tt[common, "logFC"] - old[common, "logFC"])) < 1e-10)
    calls <- function(t) rownames(t)[t$adj.P.Val < .05 & abs(t$logFC) >= 1]
    changed <- union(setdiff(calls(tt), calls(old)), setdiff(calls(old), calls(tt)))
    write_tsv(data.frame(feature = changed, included_now = changed %in% calls(tt),
                         in_legacy_screen = changed %in% rownames(old)),
              paste0("de_s18/changed_", view, ".tsv"))
    write_tsv(tt, paste0("de_s18/paired_limma_trend_", view, ".tsv"), TRUE)
    if (view == "RNA") {
        diag <- data.frame(gene = rownames(tt), Amean = fit$Amean, sigma = fit$sigma,
                           s2_prior = fit$s2.prior, logFC = tt$logFC, t = tt$t, adj_P = tt$adj.P.Val)
        write_tsv(diag, "v113/rna_limma_diagnostics.tsv")
        write_tsv(current$summary, "v113/rna_limma_hyperparameters.tsv")
    }
    rbind(data.frame(screen = "eligible", current$summary),
          data.frame(screen = "all_primary", previous$summary))
}
checks <- rbind(analyse("exp", "RNA"), analyse("mirna", "miRNA"))
write_tsv(checks, "de_s18/summary.tsv")
print(checks)
