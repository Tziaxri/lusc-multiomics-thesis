#!/usr/bin/env Rscript
# Independent Wilcoxon rank-sum route to within- and between-subtype AUROC.
base <- commandArgs(trailingOnly = TRUE)[1]
inputs <- function(x) read.delim(file.path(base, x), check.names = FALSE)
pred <- inputs("benchmark/predictions.tsv")
labels <- inputs("cohort/centroids.tsv")
target <- inputs("benchmark/strata.tsv")
stopifnot(nrow(target) == 12, !anyDuplicated(labels$patient))
counts <- function(data) {
  n <- sum(data$y)
  c(pairs = n * (nrow(data) - n),
    credit = sum(rank(data$p, ties.method = "average")[data$y == 1]) - n * (n + 1) / 2)
}
fold <- function(data) {
  overall <- counts(data)
  within <- Reduce("+", lapply(split(data, data$subtype), counts))
  out <- c(overall[1], within[1], within[1] / overall[1],
           within[2] / overall[1], (overall[2] - within[2]) / overall[1],
           overall[2] / overall[1])
  unname(out)
}
for (k in seq_len(nrow(target))) {
  row <- target[k, ]
  p <- pred[pred$model == row$model, ]
  p$subtype <- labels[[row$assignment]][match(p$patient, labels$patient)]
  stopifnot(!anyNA(p$subtype))
  values <- vapply(split(p, interaction(p[["repeat"]], p$outer_fold)), fold, numeric(6))
  w <- mean(values[3, ])
  actual <- c(sum(values[1, ]), sum(values[2, ]), w, mean(values[4, ]) / w,
              mean(values[5, ]) / (1 - w), mean(values[6, ]))
  stopifnot(ncol(values) == 25, max(abs(actual - unlist(row[3:8]))) < 1e-12)
}
cat("Passed independent rank-sum check of 12 model and assignment combinations over 25 folds.\n")
