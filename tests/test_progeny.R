# Run from the repository root: Rscript tests/test_progeny.R [--package] [--write-audit]
# --package requires the installed reference implementation; it never silently skips.
source("workflow/R/progeny_core.R")   # v7: path fixed (v6.3 pointed to src/R/, which does not exist)
fx <- "tests/fixtures/progeny"
ref <- "tests/fixtures/progeny/reference_tcga-lusc-multiomics_22f8291"   # v7: reference outputs frozen from tcga-lusc-multiomics@22f8291 (SOURCES.tsv: git blob + SHA-256)
full <- read.delim(file.path(fx, "human_top101_long.tsv"), check.names = FALSE)
expr <- as.matrix(read.csv(file.path(fx, "human_input.csv"), row.names = 1, check.names = FALSE))
expected <- as.matrix(read.csv(file.path(fx, "human_def_expected.csv"), row.names = 1, check.names = FALSE))
m10 <- progeny_model(full, 10)
m100 <- progeny_model(full, 100)
check10 <- progeny_compare(progeny_scores(expr, m10), expected)
check100 <- progeny_compare(progeny_scores(expr, m100), expected)
progeny_assert(check10)
stopifnot(nrow(check10) == 14L, all(check10$max_abs_diff < 1e-10))
corrected <- read.delim(file.path(ref, "progeny_fixture_check.tsv"))
corrected <- corrected[match(check10$pathway, corrected$pathway), ]
stopifnot(nrow(corrected) == 14L, all(corrected$reproduced_exactly),
          max(abs(check10$max_abs_diff - corrected$max_abs_diff)) < 1e-10)
stopifnot(setequal(check100$pathway[!check100$reproduced_exactly], c("EGFR", "MAPK", "NFkB", "TNFa")))
legacy <- read.delim(file.path(ref, "historical_top100_fixture_check.tsv"))
legacy <- legacy[match(check100$pathway, legacy$pathway), ]
stopifnot(max(abs(check100$max_abs_diff - legacy$max_abs_diff)) < 1e-6)
stopifnot(max(abs(check100$pearson_r - legacy$pearson_r)) < 1e-6)
saved <- as.matrix(read.delim(file.path(ref, "progeny_model_weights.tsv"), row.names = 1, check.names = FALSE))
progeny_assert(progeny_compare(m100, saved), "Saved cohort model")

must_fail <- function(code) stopifnot(inherits(try(force(code), silent = TRUE), "try-error"))
# Regression: partial agreement, absent pathways, NaN and one bad value cannot pass.
must_fail(progeny_assert(check100))
must_fail(progeny_compare(expected[, -1], expected))
bad <- expected; bad[1, 1] <- NA_real_; must_fail(progeny_compare(bad, expected))
bad <- expected; bad[1, 1] <- bad[1, 1] + 0.01
must_fail(progeny_assert(progeny_compare(bad, expected)))
progeny_assert(progeny_compare(expected[8:1, 14:1], expected))

# Small hand-calculated examples test sign, missing genes, zero filling and scaling.
small <- data.frame(gene = c("a", "b", "c", "a"), pathway = c("P", "P", "P", "Q"),
                    weight = c(2, -1, 4, 3), p.value = c(.01, .02, .02, .01))
sm <- progeny_model(small, 2)
stopifnot(sum(sm[, "P"] != 0) == 3L, sm["b", "Q"] == 0) # cutoff ties retained
stopifnot(identical(sm, progeny_model(small[c(4, 3, 1, 2), ], 2)))
must_fail(progeny_model(rbind(small, small[1, ]), 2))
x <- matrix(c(1, 2, 3, 4, 5, 8), 2, dimnames = list(c("a", "b"), c("s1", "s2", "s3")))
hand <- cbind(P = c(0, 2, 2), Q = c(3, 9, 15)); rownames(hand) <- colnames(x)
stopifnot(isTRUE(all.equal(progeny_scores(x, sm, FALSE), hand)))
stopifnot(isTRUE(all.equal(unname(progeny_scores(x, sm)), unname(scale(hand)), check.attributes = FALSE)))
stopifnot(isTRUE(all.equal(progeny_scores(x[, 1, drop = FALSE], sm), hand[1, , drop = FALSE])))
stopifnot(isTRUE(all.equal(progeny_scores(x[2:1, ], sm), progeny_scores(x, sm))))

package_checked <- "--package" %in% commandArgs(TRUE)
parity_checks <- list()
if (package_checked) {
  if (!requireNamespace("progeny", quietly = TRUE)) stop("--package requires progeny")
  for (n in c(10L, 100L)) {
    actual_full <- progeny::model_human_full
    ours <- progeny_model(actual_full, n)
    reference <- as.matrix(progeny::getModel("Human", top = n))
    progeny_assert(progeny_compare(ours, reference), "Native getModel")
    parity_checks[[length(parity_checks) + 1L]] <- data.frame(
      comparison = "native_model", top = n, scaled = NA,
      max_abs_diff = max(progeny_compare(ours, reference)$max_abs_diff))
    progeny_assert(progeny_compare(ours, progeny_model(full, n)), "Pinned model snapshot")
    for (scaled in c(FALSE, TRUE)) {
      native <- progeny::progeny(expr, scale = scaled, organism = "Human", top = n, perm = 1)
      progeny_assert(progeny_compare(progeny_scores(expr, ours, scaled), native), "Native scores")
      parity_checks[[length(parity_checks) + 1L]] <- data.frame(
        comparison = "native_scores", top = n, scaled = scaled,
        max_abs_diff = max(progeny_compare(progeny_scores(expr, ours, scaled), native)$max_abs_diff))
    }
  }
  cat("Native package parity passed at top=10 and top=100, raw and scaled.\n")
}

if ("--write-audit" %in% commandArgs(TRUE)) {
  out <- "results/v12/progeny_validation"
  dir.create(out, recursive = TRUE, showWarnings = FALSE)
  write.table(check10, file.path(out, "fixture_top10_check.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  detail <- data.frame(pathway = check10$pathway, top10_max_abs_diff = check10$max_abs_diff,
                       top100_max_abs_diff = check100$max_abs_diff, top100_pearson_r = check100$pearson_r)
  write.table(detail, file.path(out, "fixture_parameter_comparison.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  if (package_checked) write.table(do.call(rbind, parity_checks),
      file.path(out, "native_package_parity.tsv"), sep = "\t", row.names = FALSE, quote = FALSE)
  writeLines(c(paste("native_package_parity:", package_checked), capture.output(sessionInfo())), file.path(out, "session.txt"))
}
cat("PASS: 14/14 top=10 fixture; legacy four failures reproduced at top=100; saved top=100 model unchanged.\n")
cat("PASS: strict failure gates, signed sums, missing genes, ties, ordering, scaling and singleton handling.\n")
