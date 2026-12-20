#!/usr/bin/env Rscript
# Report the graphics library independently of the numerical environment.
args <- commandArgs(TRUE)
stopifnot(length(args) == 0L || identical(args, "--mofa-check"))
needed <- c("grid", "ggplot2", "ComplexHeatmap", "circlize", "digest", "jsonlite",
            "systemfonts", "svglite", "ragg")
if (length(args)) needed <- c(needed, "MOFA2")
cat("Graphics environment", R.version.string, "\n")
missing <- setdiff(needed, rownames(installed.packages()))
if (length(missing)) stop("Missing R graphics dependencies: ", paste(missing, collapse = ", "))
if (!capabilities("cairo")) stop("R needs Cairo PDF support")
for (pkg in needed) cat(pkg, as.character(packageVersion(pkg)), "\n")
families <- systemfonts::system_fonts()
if (!any(families$family == "Liberation Sans")) stop("Install Liberation Sans before rendering")
cat("Cairo PDF and Liberation Sans available\n")
