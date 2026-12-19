#!/usr/bin/env Rscript
# Recalculate the entire filtered panel from the two source matrices in base R.
a <- commandArgs(TRUE)
stopifnot(length(a) == 2L)
results <- function(p) read.delim(file.path(a[2], p), check.names = FALSE)
meta <- results("v113/patient_tracks.tsv")
meta <- meta[meta$has_methy == 1, ]
z <- results("omics/cis_filtered.tsv")
qc <- results("omics/probe_qc.tsv")
d <- results("omics/methylation_cis.tsv")
stopifnot(!anyDuplicated(z$cpg), setequal(z$cpg, intersect(d$cpg, qc$cpg[qc$decision == "test"])))
design <- model.matrix(~ factor(subtype) + rank(ESTIMATE), data = meta)
load_mat <- function(f) {
    t <- read.table(file.path(a[1], f), header = TRUE, row.names = 1, check.names = FALSE)
    colnames(t) <- chartr(".", "-", colnames(t))
    as.matrix(t[, paste0(meta$patient, "-01")])
}
x <- load_mat("methy")[z$cpg, ]
expr <- load_mat("exp")
y <- expr[match(z$gene, sub("\\|.*", "", rownames(expr))), ]
stopifnot(!anyNA(x), !anyNA(y))
bench <- meta$patient %in% results("bench_data/labels.tsv")$patient
calc <- t(vapply(seq_len(nrow(z)), function(i) {
    r <- rank(x[i, ])
    s <- rank(y[i, ])
    rx <- lm.fit(design, r)$residuals
    ry <- lm.fit(design, s)$residuals
    c(cor(rx, ry), cor(r, s), cor(x[i, bench], y[i, bench], method = "spearman"),
      cor.test(r, s, method = "pearson")$p.value)
}, numeric(4)))
calc[, 4] <- p.adjust(calc[, 4], "BH")
ref <- as.matrix(z[, c("rho_partial", "rho_primary", "rho_restricted", "q_primary")])
errors <- apply(abs(calc - ref), 2, max)
stopifnot(all(errors < 1e-10))
cat("Passed", nrow(calc), "CpG–expression pairs. Maximum absolute differences\n")
print(errors)
