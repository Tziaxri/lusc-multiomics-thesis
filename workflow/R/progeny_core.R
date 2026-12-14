# Pure helpers for the Human, perm=1 PROGENy calculation. No cohort I/O.
progeny_model <- function(full, top = 100L) {
  stopifnot(length(top) == 1L, is.finite(top), top >= 1, top == as.integer(top))
  stopifnot(all(c("gene", "pathway", "weight", "p.value") %in% names(full)))
  if (anyDuplicated(full[c("gene", "pathway")])) stop("Duplicate gene/pathway weights")
  # Match dplyr::top_n(top, wt=-p.value): keep cutoff ties; omit NA ranks.
  keep <- do.call(rbind, lapply(split(full, full$pathway), function(d) {
    d <- d[!is.na(d$p.value), , drop = FALSE]
    if (!nrow(d)) return(d)
    threshold <- sort(d$p.value)[min(top, nrow(d))]
    d[d$p.value <= threshold, , drop = FALSE]
  }))
  if (!nrow(keep) || any(!is.finite(keep$weight))) stop("Invalid model weights")
  genes <- sort(unique(as.character(keep$gene)))
  pathways <- sort(unique(as.character(keep$pathway)))
  model <- matrix(0, length(genes), length(pathways), dimnames = list(genes, pathways))
  model[cbind(match(keep$gene, genes), match(keep$pathway, pathways))] <- keep$weight
  model
}

progeny_scores <- function(expr, model, scale. = TRUE) {
  common <- intersect(rownames(expr), rownames(model))
  result <- t(expr[common, , drop = FALSE]) %*% model[common, , drop = FALSE]
  if (scale. && nrow(result) > 1L) {
    rn <- rownames(result)
    result <- apply(result, 2, scale)
    rownames(result) <- rn
  }
  result
}

progeny_compare <- function(got, expected, tolerance = 1e-10) {
  if (anyDuplicated(rownames(got)) || anyDuplicated(colnames(got)) ||
      !setequal(rownames(got), rownames(expected)) ||
      !setequal(colnames(got), colnames(expected))) stop("Score labels do not match")
  got <- got[rownames(expected), colnames(expected), drop = FALSE]
  if (any(!is.finite(got)) || any(!is.finite(expected))) stop("Non-finite validation scores")
  difference <- apply(abs(got - expected), 2, max)
  data.frame(pathway = colnames(expected), max_abs_diff = unname(difference),
             pearson_r = vapply(colnames(expected), function(p) {
               if (sd(got[, p]) == 0 || sd(expected[, p]) == 0) return(NA_real_)
               cor(got[, p], expected[, p])
             }, numeric(1)),
             reproduced_exactly = unname(difference < tolerance), row.names = NULL)
}

progeny_assert <- function(check, label = "PROGENy validation") {
  if (!all(check$reproduced_exactly)) {
    stop(label, " failed: ", paste(check$pathway[!check$reproduced_exactly], collapse = ", "))
  }
  invisible(check)
}
