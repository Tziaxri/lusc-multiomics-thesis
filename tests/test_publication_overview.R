# Independent checks of all five panels and their data on an exported paper figure.
# Usage: Rscript --vanilla tests/test_publication_overview.R RESULTS OVERVIEW/thesis
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
tab <- function(path) read.delim(file.path(args[1], path), check.names = FALSE, na.strings = c("", "NA"))
index <- jsonlite::read_json(file.path(args[2], "figure_index.json"), simplifyVector = TRUE)
stopifnot(identical(names(index), "nrf2-summary"))
drawn <- index[[1]]$checks
same <- function(x, y, label) {
    if (length(x) != length(y) || any(!is.finite(c(x, y))) ||
        max(abs(as.numeric(x) - as.numeric(y))) > 2e-11) stop("Check ", label)
}
dna <- tab("nrf2_labels.tsv")
dna <- dna[as.logical(dna$profiled), ]
score <- tab("nrf2_target_score.tsv")
z <- tab("nrf2_target_z.tsv")
stopifnot(nrow(dna) == 476L, nrow(score) == 476L, nrow(z) == 476L, ncol(z) == 20L,
          !anyDuplicated(dna$patient), !anyDuplicated(score$patient), !anyDuplicated(z$patient))
score <- score[match(dna$patient, score$patient), ]
z <- z[match(dna$patient, z$patient), ]
y <- with(dna, pmax(NFE2L2_alt, KEAP1_alt, CUL3_alt))
same(y, score$nrf2, "three-gene label")
same(rowMeans(z[, -1]), score$score, "19-gene means")
stopifnot(sum(y) == 145L, setequal(unique(score$subtype), names(drawn$subtypes)))
for (group in names(drawn$subtypes)) {
    at <- score$subtype == group
    same(c(sum(y[at]), sum(at)), drawn$subtypes[[group]], group)
}
cat("A 476 tumour scores, 145 labels and all four subtype counts agree\n")
s <- tab("latent/mofa_stability.tsv")
keys <- paste0("Factor", 1:13)
s <- s[match(keys, s$factor), ]
f <- drawn$factors
same(as.matrix(s[, c("pct_mRNA", "pct_methylation", "pct_miRNA")]), f$variance_pct, "factor variances")
same(s$recovered, f$recovery, "nine alternative starts")
d <- tab("latent/mofa_nrf2_sensitivities.tsv")
a <- d[d$model == "subtype_estimate", ]
stopifnot(nrow(a) == 13L, all(a$n == 476), all(a$n_altered == 145))
a <- a[match(keys, a$factor), ]
same(a$difference_sd, f$adjusted_sd, "adjusted differences")
same(p.adjust(a$p, method = "BH"), f$adjusted_q, "adjusted family")
cat("B–C 39 reconstruction values, 13 recoveries, adjusted effects and BH corrections agree\n")

# Rank-sum AUROC and step AP with ties at a common threshold. No sklearn calls.
auc <- function(y, p) {
    m <- sum(y == 1)
    n <- sum(y == 0)
    (sum(rank(p, ties.method = "average")[y == 1]) - m*(m+1)/2)/(n*m)
}
ap <- function(y, p) {
    thresholds <- sort(unique(p), decreasing = TRUE)
    pos <- vapply(thresholds, function(t) sum(y[p == t]), numeric(1L))
    count <- vapply(thresholds, function(t) sum(p >= t), numeric(1L))
    sum(pos * cumsum(pos)/count)/sum(y)
}
same(c(auc(c(1, 0), c(.5, .5)), ap(c(1, 0), c(.5, .5))), c(.5, .5), "ties")
pred <- tab("benchmark/predictions.tsv")
mods <- c("Elastic net (RNA)", "Elastic net (3 views)", "Target score (19 genes)", "MOGONET (3 views)")
ids <- dna$patient[as.logical(dna$three_view)]
pred <- pred[pred$model %in% mods, ]
stopifnot(length(ids) == 329L, setequal(ids, pred$patient), nrow(pred) == 329*5*4,
          !anyDuplicated(pred[, c("model", "patient", "repeat")]),
          all(pred$y == y[match(pred$patient, dna$patient)]))
for (metric in c("AUROC", "AP")) {
    fn <- if (metric == "AUROC") auc else ap
    out <- matrix(NA_real_, 25, 4)
    for (r in 1:5) for (k in 1:5) {
        rows <- pred[pred[["repeat"]] == r & pred$outer_fold == k, ]
        stopifnot(length(unique(rows$patient)) %in% 65:66, all(table(rows$patient) == 4))
        for (m in seq_along(mods)) {
            x <- rows[rows$model == mods[m], ]
            out[(r-1)*5+k, m] <- fn(x$y, x$p)
        }
    }
    paired <- out[, -1] - out[, 1]
    obs <- colMeans(paired)
    margin <- apply(paired, 2, sd) * sqrt(1/25 + 1/4) * qt(.975, 24)
    g <- drawn$prediction[[metric]]
    same(colMeans(out), g$means, paste(metric, "means"))
    same(paired[, 1], g$split_differences, paste(metric, "split differences"))
    same(cbind(obs, obs-margin, obs+margin), g$vs_rna, paste(metric, "paired intervals"))
    cat("D–E", metric, "100 fold estimates and 3 corrected intervals agree. Three-view wins",
        sum(paired[, 1] > 0), "of 25\n")
}
