#!/usr/bin/env Rscript
# Cross-check the illustrated RNA and miRNA panels directly from paired differences.
# Usage: Rscript --vanilla tests/test_publication_molecular.R LUNG RESULTS
args <- commandArgs(TRUE)
stopifnot(length(args) == 2L)
suppressPackageStartupMessages({
    library(limma)
    library(fgsea)
})
read_tab <- function(path, ...) read.delim(file.path(args[2], path), check.names = FALSE, ...)
same <- function(x, y, tag, tol = 1e-9) {
    stopifnot(length(x) == length(y), all(is.finite(x)), all(is.finite(y)))
    gap <- max(abs(x-y))
    cat(tag, length(x), sprintf("largest absolute difference %.3g\n", gap))
    if (gap > tol) stop("Check ", tag)
}
eligible <- read_tab("v113/patient_tracks.tsv")$patient
stopifnot(length(eligible) == 494L, !anyDuplicated(eligible))
fit_pairs <- function(file, view, expected) {
    x <- as.matrix(read.table(file.path(args[1], file), header = TRUE, row.names = 1, check.names = FALSE))
    colnames(x) <- chartr(".", "-", colnames(x))
    columns <- function(suffix) paste(eligible, suffix, sep = "-")
    tumour <- intersect(columns("01"), colnames(x))
    adjacent <- intersect(columns("11"), colnames(x))
    paired <- intersect(substr(tumour, 1, 12), substr(adjacent, 1, 12))
    use <- rowSums(x[, tumour] >= 1) >= ceiling(length(tumour)*.2)
    if (view == "RNA") use <- use & !startsWith(rownames(x), "?|")
    a <- log2(1 + x[use, paste0(paired, "-01")])
    b <- log2(1 + x[use, paste0(paired, "-11")])
    stopifnot(!anyDuplicated(colnames(x)), !anyDuplicated(rownames(x)),
              all(c(length(tumour), ncol(a), nrow(a)) == expected))
    # The residual SSE from the original patient fixed effects model is half
    # the centred sum of squares of the paired differences. Preserve the average
    # of the paired log abundances as the covariate for the limma trend.
    fit <- lmFit((a-b)/sqrt(2), matrix(1/sqrt(2), ncol(a), 1L, dimnames = list(NULL, "difference")))
    fit$Amean <- rowMeans((a+b)/2)
    fit <- eBayes(fit, trend = TRUE)
    tab <- read_tab(paste0("de_s18/paired_limma_trend_", view, ".tsv"), row.names = 1)
    stopifnot(identical(rownames(a), rownames(tab)), all(fit$df.residual == ncol(a)-1))
    same(fit$coef[, 1], tab$logFC, paste(view, "paired change"))
    same(fit$t[, 1], tab$t, paste(view, "moderated t"))
    same(p.adjust(fit$p.value[, 1], "BH"), tab$adj.P.Val, paste(view, "BH"))
    stopifnot(all((p.adjust(fit$p.value[, 1], "BH") < .05 & abs(fit$coef[, 1]) >= 1) ==
                  (tab$adj.P.Val < .05 & abs(tab$logFC) >= 1)))
    if (view == "RNA") {
        diag <- read_tab("v113/rna_limma_diagnostics.tsv")
        stopifnot(identical(rownames(a), diag$gene))
        same(fit$Amean, diag$Amean, "MA horizontal positions")
        same(sqrt(fit$sigma), sqrt(diag$sigma), "SA vertical positions")
        same(fit$s2.prior^.25, diag$s2_prior^.25, "SA trend")
        # Run the installed upstream plotting methods with no output device file.
        grDevices::pdf(NULL)
        on.exit(grDevices::dev.off())
        limma::plotSA(fit)
        limma::plotMA(fit, coef = 1)
    }
    invisible(tab)
}
rna <- fit_pairs("exp", "RNA", c(494, 51, 18072))
fit_pairs("mirna", "miRNA", c(340, 45, 416))
cpg <- read.csv(file.path(args[2], "omics/dmp.csv"), row.names = 1)
stopifnot(nrow(cpg) == 4564L)
same(p.adjust(cpg$P.Value, method = "BH"), cpg$adj.P.Val, "Methylation BH")

# Reconstruct curve coordinates from full memberships and signed test statistics.
# These are displays of the existing fit. No new pathway tests are performed.
names_rna <- sub("\\|.*", "", rownames(rna))
stats <- setNames(rna$t, names_rna)
stats <- stats[is.finite(stats) & names_rna != "?"]
stats <- stats[!duplicated(names(stats))]
ranked <- sort(stats, decreasing = TRUE)
frame <- read_tab("v113/fgsea_ranked_stat.tsv")
same(unname(ranked), frame$t, "RNA ranks")
ticks <- read_tab("v113/fgsea_ticks.tsv")
curves <- read_tab("v113/fgsea_curves.tsv")
mapping <- read_tab("genesets_gobp_kegg_wpnrf2.tsv.gz")
stopifnot(length(unique(curves$set)) == 4L, nrow(curves) == 648L)
for (key in unique(curves$set)) {
    pathway <- unique(mapping$gene_symbol[mapping$gs_name == key])
    a <- fgsea::plotEnrichmentData(pathway, stats)
    shown <- curves[curves$set == key, ]
    marks <- ticks[ticks$set == key, ]
    stopifnot(identical(a$ticks$rank, marks$rank),
              identical(names(ranked)[a$ticks$rank], marks$gene),
              all(a$curve$rank == shown$rank))
    same(a$curve$ES, shown$ES, key, tol = 1e-11)
}
cat("Paired fits and native limma and fgsea graphics checks passed.\n")
