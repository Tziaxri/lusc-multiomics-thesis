#!/usr/bin/env Rscript
# Verify all 78 non-survival factor comparisons with a second implementation.
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 2L)
d <- read.delim(file.path(args[1], "tcga.tsv"), stringsAsFactors = FALSE)
reported <- read.delim(file.path(args[2], "mofa_covariates.tsv"))
d$stage <- match(d$stage, c("I", "II", "III", "IV"))
covs <- c("Subtype" = "subtype", "Age" = "age", "Stage" = "stage",
          "Pack-years" = "pack_years", "Sex (male vs female)" = "sex", "ESTIMATE purity" = "ESTIMATE")
stopifnot(nrow(d) == 494L, nrow(reported) == 78L,
          !anyDuplicated(reported[c("factor", "covariate")]),
          setequal(reported$covariate, names(covs)))
rows <- lapply(names(covs), function(nm) {
    y <- d[[covs[[nm]]]]
    family <- lapply(paste0("Factor", 1:13), function(fac) {
        keep <- complete.cases(d[[fac]], y)
        x <- d[[fac]][keep]
        g <- y[keep]
        if (nm == "Subtype") {
            effect <- summary(lm(x ~ factor(g)))$r.squared
            p <- kruskal.test(x, factor(g))$p.value
        } else if (nm == "Sex (male vs female)") {
            a <- x[g == "Male"]
            b <- x[g == "Female"]
            stopifnot(length(x) == length(a) + length(b))
            effect <- mean(sign(outer(a, b, "-")))
            p <- wilcox.test(a, b, exact = FALSE, correct = TRUE)$p.value
        } else {
            effect <- cor(rank(x), rank(g))
            p <- cor.test(x, g, method = "spearman", exact = FALSE)$p.value
        }
        data.frame(factor = fac, covariate = nm, n = sum(keep), effect = effect, p = p)
    })
    family <- do.call(rbind, family)
    family$q <- p.adjust(family$p, "BH")
    family
})
all <- merge(reported, do.call(rbind, rows), by = c("factor", "covariate", "n"))
stopifnot(nrow(all) == 78L)
for (key in c("effect", "p", "q")) {
    error <- max(abs(all[[paste0(key, ".x")]] - all[[paste0(key, ".y")]]))
    cat(key, "maximum absolute difference", format(error), "\n")
    stopifnot(is.finite(error), error < 1e-10)
}
cat("Passed independent verification of 78 factor associations in six comparison families.\n")
