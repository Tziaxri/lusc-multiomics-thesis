# PROGENy pathway activity (Schubert et al., Nature Communications 2018).
#
# Signalling activity is inferred from the expression of downstream RESPONSIVE
# genes rather than from pathway membership, which is what makes it a statement
# about activity instead of about transcript abundance of the pathway's own genes.
#
# The authors' implementation is used when the package loads. Where it cannot be
# attached - progeny imports Biobase, and environments that refuse to load
# compiled libraries from a writable path cannot attach it - the script falls back
# to the authors' model weights read straight from the installed package and the
# computation exactly as progeny:::progeny.matrix performs it:
#
#     model  = top-n genes per pathway by p-value, spread to a gene x pathway
#              weight matrix with zero fill
#     scores = t(expr[common, ]) %*% model[common, ]        (samples x pathways)
#     scale  = column-wise z-score across samples
#
# The upstream fixture tests top=10, while cohort scoring uses top=100.
# All fixture pathways must pass; when the package loads, model and score parity
# are also checked at both settings. See docs/PROGENY_REPRODUCIBILITY.md.
#
# Usage:  Rscript src/R/s03c_progeny.R [interim_dir] [results_dir]
# Inputs: <interim>/progeny_expr.f32, progeny_genes.txt, progeny_samples.txt
# Output: <results>/03_rna_functional/progeny_pathway_activity.tsv

TOP <- 100
SCALE <- TRUE
FIXTURE_TOP <- 10L
TOLERANCE <- 1e-10
script_arg <- grep("^--file=", commandArgs(), value = TRUE)
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg[1])))
source(file.path(script_dir, "progeny_core.R"))

args <- commandArgs(trailingOnly = TRUE)
INT <- if (length(args) >= 1) args[1] else file.path("..", "interim")
RES <- if (length(args) >= 2) args[2] else file.path("..", "results")

ulib <- file.path(Sys.getenv("LOCALAPPDATA"), "R", "win-library", paste(R.version$major,
                  strsplit(R.version$minor, ".", fixed = TRUE)[[1]][1], sep = "."))
if (dir.exists(ulib)) .libPaths(c(ulib, .libPaths()))
PK <- system.file(package = "progeny")
if (!nchar(PK)) stop("the progeny package is not installed")

have_pkg <- suppressWarnings(requireNamespace("progeny", quietly = TRUE))

if (have_pkg) {
  full <- progeny::model_human_full
} else {
  e <- new.env()
  lazyLoad(file.path(PK, "data", "Rdata"), envir = e)
  full <- get("model_human_full", envir = e)
}
model <- progeny_model(full, TOP)

# ---- fixture validation: match upstream tests/testthat/test-progeny_pipeline.R
fx_in <- file.path(PK, "extdata", "human_input.csv")
fx_out <- file.path(PK, "extdata", "human_def_expected.csv")
if (!file.exists(fx_in) || !file.exists(fx_out)) {
  stop("PROGENy fixture missing; refusing to score an unvalidated installation")
}
ein <- as.matrix(read.csv(fx_in, row.names = 1, check.names = FALSE))
expected <- as.matrix(read.csv(fx_out, row.names = 1, check.names = FALSE))
if (ncol(expected) != 14L) stop("Expected a 14-pathway Human fixture")
fixture_model <- progeny_model(full, FIXTURE_TOP)
fixture_check <- progeny_compare(progeny_scores(ein, fixture_model), expected, TOLERANCE)
progeny_assert(fixture_check, "Human top=10 fixture")
cat("fixture check: all 14 pathways pass at top=10 (absolute tolerance 1e-10)\n")

if (have_pkg) {
  for (n in c(FIXTURE_TOP, TOP)) {
    ours <- progeny_model(full, n)
    native <- as.matrix(progeny::getModel("Human", top = n))
    progeny_assert(progeny_compare(ours, native, TOLERANCE), "Package model parity")
    for (scaled in c(FALSE, TRUE)) {
      native_scores <- progeny::progeny(ein, scale = scaled, organism = "Human", top = n, perm = 1)
      progeny_assert(progeny_compare(progeny_scores(ein, ours, scaled), native_scores,
                                     TOLERANCE), "Package score parity")
    }
  }
} else {
  message("Package namespace unavailable; fixture validated; native package parity not run")
}
cat(sprintf("cohort model: %d genes x %d pathways (top %d per pathway)\n",
            nrow(model), ncol(model), TOP))

# ---- cohort ------------------------------------------------------------------
genes <- readLines(file.path(INT, "progeny_genes.txt"))
samples <- readLines(file.path(INT, "progeny_samples.txt"))
con <- file(file.path(INT, "progeny_expr.f32"), "rb")
v <- readBin(con, "numeric", n = length(genes) * length(samples), size = 4); close(con)
if (length(v) != length(genes) * length(samples)) stop("Truncated expression input")
E <- matrix(v, nrow = length(genes), ncol = length(samples),
            dimnames = list(genes, samples)); rm(v)
cat(sprintf("expression: %d genes x %d samples\n", nrow(E), ncol(E)))

if (have_pkg) {
  act <- progeny::progeny(E, scale = SCALE, organism = "Human", top = TOP, perm = 1)
} else {
  act <- progeny_scores(E, model)
}
cat(sprintf("model genes present in the cohort: %d of %d\n",
            length(intersect(rownames(E), rownames(model))), nrow(model)))

outdir <- file.path(RES, "03_rna_functional")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
write.table(data.frame(sample = rownames(act), act, check.names = FALSE),
            file.path(outdir, "progeny_pathway_activity.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
write.table(data.frame(gene = rownames(model), model, check.names = FALSE),
            file.path(outdir, "progeny_model_weights.tsv"),
            sep = "\t", row.names = FALSE, quote = FALSE)
if (!is.null(fixture_check))
  write.table(fixture_check, file.path(outdir, "progeny_fixture_check.tsv"),
              sep = "\t", row.names = FALSE, quote = FALSE)
writeLines(c(paste("cohort_top:", TOP), paste("fixture_top:", FIXTURE_TOP),
             paste("scale:", SCALE), "organism: Human", "perm: 1",
             paste("absolute_tolerance:", TOLERANCE),
             paste("progeny_version:", read.dcf(file.path(PK, "DESCRIPTION"))[1, "Version"]),
             paste("native_package_parity:", have_pkg),
             paste("fixture_input_md5:", unname(tools::md5sum(fx_in))),
             paste("fixture_expected_md5:", unname(tools::md5sum(fx_out))),
             paste("exported_model_md5:", unname(tools::md5sum(file.path(outdir, "progeny_model_weights.tsv")))),
             capture.output(sessionInfo())), file.path(outdir, "progeny_validation_session.txt"))
cat("written:", file.path(outdir, "progeny_pathway_activity.tsv"), "\n")
