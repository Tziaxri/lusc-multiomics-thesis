#!/usr/bin/env Rscript
# Verify post hoc examples independently in base R against the rounded package
# and pre-export values. No predictions or fitted models are changed.
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
results <- function(p, ...) read.delim(file.path(args[2], p), check.names = FALSE, ...)
meta <- results("bench_data/labels.tsv")
subjects <- meta$patient
stopifnot(length(subjects) == 329L, !anyDuplicated(subjects), sum(meta$nrf2) == 95L)
sites <- c("cg01857475", "cg03817911", "cg26614816")
genes <- c("TXNRD1", "EID3")
hairpin <- "hsa-mir-100"
matrix_part <- function(f, keys) {
    file <- file.path("bench_data", paste0(f, ".tsv.gz"))
    cols <- names(results(file, nrows = 0))
    keep <- c("patient", keys)
    stopifnot(all(keep %in% cols))
    z <- results(file, colClasses = ifelse(cols %in% keep, NA, "NULL"))
    stopifnot(setequal(z$patient, subjects), !anyDuplicated(z$patient))
    as.matrix(z[match(subjects, z$patient), keys, drop = FALSE])
}
source_part <- function(f, keys) {
    tab <- read.table(file.path(args[1], f), header = TRUE, row.names = 1, check.names = FALSE)
    colnames(tab) <- chartr(".", "-", colnames(tab))
    symbols <- sub("\\|.*", "", rownames(tab))
    stopifnot(all(table(factor(symbols, levels = keys)) == 1L))
    t(as.matrix(tab[match(keys, symbols), paste0(subjects, "-01")]))
}
tx <- matrix_part("rna_log2rsem", genes)
x <- matrix_part("methylation_mvalues", sites)
mi <- matrix_part("mirna_log2", hairpin)
tx.raw <- log2(source_part("exp", genes) + 1)
beta <- source_part("methy", sites)
m.raw <- log2(beta/(1-beta))
stopifnot(max(abs(tx - tx.raw)) < .00005001, max(abs(x - m.raw)) < .00005001)
cis <- results("omics/cis_filtered.tsv")
orient <- cis[match(sites, cis$cpg), ]
stopifnot(all(orient$gene == "TXNRD1"), identical(orient$dmp, c("ns", "ns", "gained")))
rho <- function(y, z, sel) cor(y[sel, ], z[sel, ], method = "spearman")
groups <- list(all = rep(TRUE, nrow(meta)), reference = meta$nrf2 == 0, altered = meta$nrf2 == 1)
packaged <- lapply(groups, function(g) rho(tx, x, g))
raw <- lapply(groups, function(g) rho(tx.raw, m.raw, g))
stopifnot(max(abs(packaged$all[1, ] - orient$rho)) < 1e-12,
          max(abs(raw$all[1, ] - orient$rho_restricted)) < 1e-12)
expected <- list(c(-.524,-.484,-.485, -.686,-.658,-.657),
                 c(-.136,-.090,-.103, -.571,-.555,-.561),
                 c(-.522,-.566,-.507, -.320,-.273,-.200))
for (i in seq_along(expected)) {
    stopifnot(all(round(c(t(packaged[[i]])), 3) == expected[[i]]))
}
print(packaged)
cat("Largest absolute rank difference after four-place export by DNA group\n")
print(mapply(function(a, b) max(abs(a - b)), raw, packaged))
co <- results("bench_enet/enet_rna+meth+mirna_coef.tsv")
keys <- c(paste0("meth:", sites), paste0("mirna:", hairpin))
sel <- co[co$feature %in% keys, ]
stopifnot(!anyDuplicated(sel[c("feature", "repeat", "outer_fold")]))
z <- split(sel$coef, factor(sel$feature, levels = keys))
d <- mean(mi[groups$altered, ]) - mean(mi[groups$reference, ])
stopifnot(identical(unname(lengths(z)), c(23L, 24L, 24L, 17L)),
          all(round(sapply(z, mean), 3) == c(-.035, -.049, -.053, .040)),
          all(z[[4]] > 0), round(d, 3) == -.139)
cat("Verified all 18 correlations, 88 non-zero coefficients and mir-100 contrast\n")
