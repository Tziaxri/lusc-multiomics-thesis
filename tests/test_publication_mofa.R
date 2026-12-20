# Run from the repository root with the archived fit and private plot inputs.
# Usage: Rscript --vanilla tests/test_publication_mofa.R fit.hdf5 RESULTS DETAILS [PROFILE]
# No model training, figure editing or download is performed here.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 3:4)
suppressPackageStartupMessages(library(MOFA2))
read_tab <- function(path) read.delim(path, check.names = FALSE, na.strings = c("NA", ""))
compare <- function(x, y, what, tol = 1e-10) {
    stopifnot(length(x) == length(y), all(is.na(x) == is.na(y)))
    delta <- abs(as.numeric(x) - as.numeric(y))
    delta <- delta[!is.na(x)]
    if (!length(delta) || !is.finite(max(delta)) || max(delta) > tol) {
        stop("Difference in ", what, " exceeds ", tol)
    }
    cat(what, length(delta), sprintf("max |difference| %.3g\n", max(delta)))
}
warn <- character()
fit <- withCallingHandlers(
    load_model(args[1], sort_factors = FALSE, remove_inactive_factors = FALSE,
               remove_outliers = FALSE),
    warning = function(w) warn <<- c(warn, conditionMessage(w)))
cat("MOFA2", as.character(packageVersion("MOFA2")), "\n")
# MOFA2 1.18.0 issues its assay-level warning at load time. Retain the message.
stopifnot(length(fit@data) == 3L, length(fit@data[[1]]) == 1L)
ori <- read_tab("data/frozen/msc_thesis_a2ca82ca/outputs/node03/factor_orientation.tsv")
tracks <- read_tab(file.path(args[2], "v113/patient_tracks.tsv"))
means <- read_tab(file.path(args[3], "mofa_means.tsv"))
variance <- read_tab(file.path(args[2], "latent/mofa_reconstruction.tsv"))
top <- read_tab(file.path(args[2], "latent/mofa_top_weights.tsv"))
order_by <- function(given, wanted) {
    stopifnot(!anyDuplicated(given), !anyDuplicated(wanted), setequal(given, wanted))
    match(wanted, given)
}
scores <- get_factors(fit)[[1]]
features <- colnames(scores)
patients <- rownames(scores)
views <- c("mRNA", "methylation", "miRNA")
stopifnot(identical(features, paste0("Factor", 1:13)), nrow(scores) == 494L)
signs <- setNames(ori$sign[order_by(ori$factor, features)], features)
stopifnot(all(signs %in% c(-1, 1)))
z <- sweep(scores, 2, signs, "*")
compare(z, as.matrix(tracks[order_by(tracks$patient, patients), features]), "Oriented scores")

# Upstream plot_data_overview reports whether a sample has any data in each view.
overview <- plot_data_overview(fit)$data
stopifnot(nrow(overview) == 1482L)
raw <- get_data(fit, as.data.frame = FALSE)
mu <- vapply(views, function(view) {
    x <- raw[[view]][[1]]
    x <- x[, order_by(colnames(x), patients)]
    observations <- colSums(is.finite(x))
    stopifnot(all(observations %in% c(0L, nrow(x))))
    rows <- overview[as.character(overview$view) == view, ]
    show <- rows$value[order_by(as.character(rows$sample), patients)]
    stopifnot(all(show == (observations > 0)))
    colMeans(x, na.rm = TRUE)
}, numeric(length(patients)))
stopifnot(all(colSums(!is.na(mu)) == c(494L, 368L, 340L)))
compare(mu, as.matrix(means[order_by(means$patient, patients), views]), "Observed sample means", 1e-11)
r <- cor(z, mu, use = "pairwise.complete.obs")
flagged <- which(abs(r) > .75, arr.ind = TRUE)
stopifnot(identical(as.integer(flagged[, 1]), c(4L, 3L)),
          identical(as.integer(flagged[, 2]), c(1L, 2L)))
cat("Absolute sample-mean correlation > 0.75\n")
for (i in seq_len(nrow(flagged))) {
    f <- flagged[i, 1]
    v <- flagged[i, 2]
    cat(features[f], views[v], sprintf("%+.6f\n", r[f, v]))
}

# Compare stored, freshly calculated, and plot-extracted percentages by key.
stored <- get_variance_explained(fit)
fresh <- calculate_variance_explained(fit)
pdat <- plot_variance_explained(fit)$data
keys <- function(x) paste(x$factor, x$view, sep = "|")
compare(pdat$value[order_by(keys(pdat), keys(variance))], variance$marginal_pct,
        "Upstream variance plot")
stopifnot(nrow(variance) == 39L)
for (stat in list(stored, fresh)) {
    ind <- cbind(as.character(variance$factor), as.character(variance$view))
    compare(stat$r2_per_factor[[1]][ind], variance$marginal_pct, "Per-factor variance")
    totals <- stat$r2_total[[1]]
    compare(totals[as.character(variance$view)], variance$total_pct, "Total variance")
}

# Upstream plots rescale weights by default. Keep the fit units and align signs
# after reading the plot data. Verify pole selection independently in each view.
stopifnot(nrow(top) == 780L)
for (view in views) {
    w <- plot_weights(fit, view = view, factors = 1:13, scale = FALSE, return_data = TRUE)
    all_w <- w$value * signs[as.character(w$factor)]
    key <- paste(w$feature, w$factor, sep = "|")
    sel <- top[top$view == view, ]
    which_sel <- match(paste(sel$feature, sel$factor, sep = "|"), key)
    stopifnot(!anyDuplicated(key), !anyNA(which_sel), !anyDuplicated(which_sel))
    compare(all_w[which_sel], sel$weight, paste(view, "selected weights"))
    for (f in features) {
        u <- sort(all_w[as.character(w$factor) == f])
        compare_poles <- sel$weight[sel$factor == f]
        stopifnot(length(compare_poles) == 20L,
                  max(abs(sort(compare_poles) - c(head(u, 10), tail(u, 10)))) < 1e-10)
    }
}
if (length(args) == 4L) {
    manifest <- jsonlite::read_json(file.path(args[4], "R/figure_index.json"), simplifyVector = TRUE)
    test <- manifest[["mofa-levels"]]$checks
    stopifnot(identical(test$views, views), all(test$observed == colSums(!is.na(mu))),
              identical(dim(test$pearson_r), dim(r)), test$flag_cutoff == .75)
    compare(test$pearson_r, r, "Signed correlations in the R figure")
}
cat("MOFA2 overview, factor orientation, variance, weights and assay-level checks passed.\n")
