#!/usr/bin/env Rscript
# Rscript workflow/v116/enrichment.R RESULTS [WORKERS]
# Serial BiocParallel inside each independent ranking. Fork workers are optional.
# Save one aggregate table per ranking so interrupted runs can be inspected.
if (!nzchar(Sys.getenv("R_PARALLEL_PORT"))) Sys.setenv(R_PARALLEL_PORT = "11234")
suppressPackageStartupMessages({
    library(fgsea)
    library(BiocParallel)
    library(data.table)
})
setDTthreads(1L)
options(warn = 1)
a <- commandArgs(trailingOnly = TRUE)
out <- a[1]
workers <- if (length(a) > 1L) as.integer(a[2]) else 1L
stopifnot(is.finite(workers), workers >= 1L)
if (.Platform$OS.type == "windows") workers <- 1L
subdir <- file.path(out, "gsea")
dir.create(subdir, recursive = TRUE, showWarnings = FALSE)
all <- read.delim(gzfile(file.path(out, "genesets_gobp_kegg_wpnrf2.tsv.gz")),
                  quote = "", comment.char = "", stringsAsFactors = FALSE)
all <- all[all$gs_name != "WP_NRF2_PATHWAY", ]
stopifnot(all(grepl("^(GOBP|KEGG)_", all$gs_name)))
groups <- split(all, sub("_.*", "", all$gs_name))
sets <- lapply(groups, function(x) lapply(split(x$gene_symbol, x$gs_name), unique))
de <- fread(file.path(out, "de_s18/paired_limma_trend_RNA.tsv"))
fc <- fread(file.path(out, "factor_gene_correlations.tsv"))
symbols <- sub("\\|.*$", "", de[[1]])
rankings <- list(tumour_vs_normal = setNames(de$t, symbols))
for (nm in grep("^Factor", names(fc), value = TRUE)) rankings[[nm]] <- setNames(fc[[nm]], fc[[1]])
stopifnot(length(rankings) == 14L)
one <- function(label) {
    stat <- rankings[[label]]
    stat <- stat[is.finite(stat) & names(stat) != "?"]
    stat <- stat[!duplicated(names(stat))]
    tests <- lapply(names(sets), function(cl) {
        set.seed(20261203)
        estimate <- function(pathways, draws) {
            ans <- fgseaMultilevel(pathways, stat, minSize = 15, maxSize = 500, eps = 0,
                                    scoreType = "std", gseaParam = 1, nPermSimple = draws,
                                    BPPARAM = SerialParam())
            ans[, simple_draws := draws]
        }
        est <- estimate(sets[[cl]], 10000L)
        # Retry only unavailable tail estimates. Never choose between finite P values.
        retry <- est[!is.finite(pval), pathway]
        if (length(retry)) {
            set.seed(20261204)
            more <- estimate(sets[[cl]][retry], 100000L)
            stopifnot(setequal(retry, more$pathway))
            est <- rbindlist(list(est[is.finite(pval)], more), use.names = TRUE)
        }
        stopifnot(!anyDuplicated(est$pathway))
        # Preserve NA for the individual P value if a tail is not estimable.
        # Count every eligible set toward the multiplicity denominator.
        est[, padj := p.adjust(pval, method = "BH", n = .N)]
        est[, collection := cl]
        est[, ranking := label]
        est[, ranked_genes := length(stat)]
        est[, leadingEdge := vapply(leadingEdge, paste, collapse = ";", FUN.VALUE = "")]
        est
    })
    d <- rbindlist(tests)
    setorder(d, collection, padj, pathway, na.last = TRUE)
    file <- file.path(subdir, paste0(label, ".tsv"))
    fwrite(d, file, sep = "\t")
    message(label, " | ", nrow(d), " tested | ", sum(!is.finite(d$pval)), " unavailable")
    file
}
files <- parallel::mclapply(names(rankings), one, mc.cores = workers, mc.preschedule = FALSE)
if (any(vapply(files, function(x) !is.character(x) || inherits(x, "try-error") || !file.exists(x), logical(1)))) {
    stop("Incomplete gene-set evaluation")
}
results <- rbindlist(lapply(files, fread))
summary <- results[, .(eligible = .N, finite = sum(is.finite(pval)),
                       unavailable = sum(!is.finite(pval)), significant = sum(padj < .05, na.rm = TRUE),
                       positive = sum(padj < .05 & NES > 0, na.rm = TRUE),
                       negative = sum(padj < .05 & NES < 0, na.rm = TRUE),
                       unknown_precision = sum(is.finite(pval) & !is.finite(log2err))),
                   by = .(ranking, collection, ranked_genes)]
fwrite(summary, file.path(subdir, "families.tsv"), sep = "\t")
fwrite(results[ranking == "tumour_vs_normal"], file.path(out, "enrichment_de.tsv"), sep = "\t")
fwrite(results[ranking != "tumour_vs_normal"], file.path(out, "enrichment_factors.tsv"), sep = "\t")
print(summary)
