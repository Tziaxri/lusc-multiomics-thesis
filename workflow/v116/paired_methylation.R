#!/usr/bin/env Rscript
# Rscript paired_methylation.R LUNG OUTPUT/omics [ARCHIVED_DMP_CSV]
# Use patient blocks on clipped logit-2 M-values and raw paired differences
# for effects on the beta scale. Re-estimate the robust prior after filtering.
suppressPackageStartupMessages(library(limma))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 2:3)
out <- args[2]
beta <- as.matrix(read.table(file.path(args[1], "methy"), header = TRUE,
                             row.names = 1, check.names = FALSE))
qc <- read.delim(file.path(out, "probe_qc.tsv"), row.names = 1, check.names = FALSE)
stopifnot(!anyDuplicated(rownames(qc)), identical(rownames(qc), rownames(beta)),
          all(is.finite(beta)), all(beta >= 0 & beta <= 1))
sample <- gsub(".", "-", colnames(beta), fixed = TRUE)
type <- substr(sample, 14, 15)
id <- substr(sample, 1, 12)
stopifnot(!anyDuplicated(paste(id, type)), all(type %in% c("01", "11")))
pair <- sort(intersect(id[type == "01"], id[type == "11"]))
n <- length(pair)
ix <- match(c(paste0(pair, "-11"), paste0(pair, "-01")), substr(sample, 1, 15))
stopifnot(n > 1, !anyNA(ix), identical(unname(id[ix]), rep(pair, 2)))
design <- model.matrix(~ factor(rep(pair, 2)) + tumour,
                       data.frame(tumour = rep(0:1, each = n)))
stopifnot(qr(design)$rank == n + 1L)

model <- function(probes) {
    b <- beta[probes, ix, drop = FALSE]
    m <- qlogis(pmin(pmax(b, 1e-3), 1 - 1e-3)) / log(2)
    fit <- eBayes(lmFit(m, design), trend = FALSE, robust = TRUE)
    tab <- topTable(fit, coef = "tumour", number = Inf, sort.by = "none", confint = TRUE)
    tab$delta_beta <- rowMeans(b[, n + seq_len(n)] - b[, seq_len(n)])
    tab$direction <- ifelse(tab$adj.P.Val < 0.05 & tab$delta_beta >= 0.2, "up",
                            ifelse(tab$adj.P.Val < 0.05 & tab$delta_beta <= -0.2, "down", "ns"))
    tab$prior_df <- fit$df.prior
    tab$prior_variance <- fit$s2.prior
    tab$residual_df <- fit$df.residual
    stopifnot(all(tab$residual_df == n - 1), !anyNA(tab$P.Value),
              isTRUE(all.equal(tab$adj.P.Val, p.adjust(tab$P.Value, "BH"))))
    tab
}

selected <- rownames(qc)[qc$decision == "test"]
stopifnot(all(grepl("^cg[0-9]+$", selected)))
updated <- model(selected)
write.csv(updated[order(updated$P.Value), ], file.path(out, "dmp.csv"))
summary <- data.frame(pairs = n, tested = nrow(updated), q05 = sum(updated$adj.P.Val < 0.05),
                      gained = sum(updated$direction == "up"), lost = sum(updated$direction == "down"),
                      boundary = sum(abs(updated$delta_beta) == 0.2),
                      clipped = sum(beta[selected, ix] < 1e-3 | beta[selected, ix] > 1 - 1e-3))
print(summary)
write.table(summary, file.path(out, "dmp_summary.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
if (length(args) == 3) {
    frozen <- read.csv(args[3], row.names = 1)
    legacy <- rownames(qc)[!is.na(qc$chr38) & !qc$chr38 %in% c("chrX", "chrY") &
                            !as.logical(qc$mask_general)]
    stopifnot(setequal(legacy, rownames(frozen)), all(selected %in% legacy))
    original <- model(legacy)
    original <- original[rownames(frozen), ]
    audit <- do.call(rbind, lapply(c("logFC", "AveExpr", "t", "P.Value", "adj.P.Val", "B", "delta_beta"), function(k) {
        data.frame(statistic = k,
                   max_abs_reproduction_error = max(abs(original[[k]] - frozen[[k]])),
                   max_abs_change_after_QC = max(abs(updated[[k]] - frozen[selected, k])))
    }))
    stopifnot(identical(as.character(original$direction), as.character(frozen$direction)))
    print(audit)
    write.table(audit, file.path(out, "dmp_audit.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
}
