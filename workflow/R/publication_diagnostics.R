# Obtain the actual plot.cox.zph smooth and its conventional two-SE envelope.
# Inputs come from the same participant assembly used by workflow/v116/survival.py.
args <- commandArgs(trailingOnly=TRUE)
stopifnot(length(args)==4L)
source(args[1])
options(warn=2)
d <- prepare(read.delim(args[2], na.strings="NA", stringsAsFactors=FALSE))$data
previous <- read.delim(args[3], stringsAsFactors=FALSE)
core <- c("age10", "male", "stage3", "purity")
one <- function(endpoint, model, variable, coefficient) {
  eligible <- population(d, endpoint)
  if (model=="clinical") {
    terms <- c("age10", "male", "stage3", "pack20")
    x <- model_data(eligible, terms)
  } else {
    x <- model_data(eligible, c(core, FACTORS))
    x$score <- x[[variable]]
    terms <- c("score", core)
    if (model=="factor") terms[terms=="stage3"] <- "strata(stage3)"
  }
  fitted <- fit_model(x, terms)
  z <- cox.zph(fitted, transform="km", terms=FALSE)
  old <- previous[previous$endpoint==endpoint & previous$model==model & previous$term==coefficient, ]
  tab <- ph_example(fitted, coefficient)
  stopifnot(nrow(tab)==nrow(old), nrow(tab)>0, all(old$n==fitted$n), all(old$events==fitted$nevent))
  for (field in setdiff(colnames(tab), "term")) {
    stopifnot(isTRUE(all.equal(tab[[field]], old[[field]], tolerance=1e-10)))
  }
  # The upstream survival method returns x and the three displayed curves.
  lines <- plot(z, var=coefficient, plot=FALSE, df=4L, nsmo=40L, se=TRUE)
  stopifnot(nrow(lines$y)==40L, ncol(lines$y)==3L, all(is.finite(lines$y)))
  data.frame(endpoint=endpoint, model=model, term=coefficient, km_x=lines$x,
             estimate=lines$y[,1], lower=lines$y[,3], upper=lines$y[,2])
}
summary_curves <- rbind(
  one("OS", "clinical", NA_character_, "pack20"),
  one("PFI", "factor_stage_covariate", "Factor1", "stage3III-IV"),
  one("DSS", "factor", "Factor12", "score"),
  one("PFI", "factor", "Factor12", "score"))
stopifnot(nrow(summary_curves)==160, all(summary_curves$upper>=summary_curves$estimate),
          all(summary_curves$lower<=summary_curves$estimate))
write.table(summary_curves, file=args[4], sep="\t", quote=FALSE, row.names=FALSE)
message("Verified all four event-day series. Wrote the native survival smooths.")
