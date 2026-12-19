# Rscript --vanilla tests/test_v116_survival.R [directory of harmonised results]
source("workflow/v116/survival.R")

# Simultaneous events with two recorded statuses and a censor on day 1.
x <- data.frame(days = c(1L, 1L, 1L, 2L, 3L, 4L), event = c(1, 1, 0, 1, 0, 1),
                death_status = c("with_tumour", "unknown", "censored",
                                 "tumour_free", "censored", "with_tumour"))
aj <- aj_estimate(x)
stopifnot(isTRUE(all.equal(aj$with_tumour[2], 1/6)),
          isTRUE(all.equal(aj$unknown[2], 1/6)),
          isTRUE(all.equal(aj$tumour_free[3], 2/9)),
          nrow(aj) == 5L, aj$at_risk[2] == 6L, aj$at_risk[3] == 3L)
km <- km_estimate(x, "OS", "all")
stopifnot(all.equal(km$curve$survival, aj$survival), km$risk$at_risk[1] == 6L,
          is.na(km$summary$surv_5y))

# A stratified Cox sensitivity must use exactly the same people as the
# adjusted model. A three-df natural spline adds two degrees of freedom.
set.seed(37)
n <- 180L
d <- data.frame(days = sample.int(1200, n, replace = TRUE), event = rbinom(n, 1, .6),
                score = rnorm(n), age10 = rnorm(n), male = rbinom(n, 1, .5),
                stage3 = factor(rep(c("I", "II", "III-IV"), length.out = n)), purity = rnorm(n))
d$stage3[1:4] <- NA
z <- model_data(d, c("score","age10","male","stage3","purity"))
m <- fit_model(z, c("score","age10","male","stage3","purity"))
s <- fit_model(z, c("score","age10","male","strata(stage3)","purity"))
stopifnot(m$n == n - 4L, s$n == m$n, m$nevent == s$nevent,
          identical(rownames(m$x), rownames(s$x)),
          nonlinear_test(m, z, "score")$df == 2L,
          nonlinear_test(s, z, "score")$df == 2L)
# Investigate the modified term only, in the same model.
diag <- influence_test(m, z, "score")
i <- which.max(abs(residuals(m, type="dfbetas")[, "score" == names(coef(m))]))
direct <- fit_model(z[-i,], c("score","age10","male","stage3","purity"))
stopifnot(isTRUE(all.equal(diag$hr_without, unname(exp(coef(direct)["score"])))))
# Exact deletion paths should have one row per person, including censored
# rows. Compare low-level fits with a direct refit after deleting one case.
for (fit in list(m, s)) {
  path <- deletion_path(fit)
  i <- which.max(abs(residuals(fit,type="dfbetas")[,1]))
  leave <- fit_model(z[-i,], attr(terms(fit), "term.labels"))
  stopifnot(nrow(path)==nrow(z), isTRUE(all.equal(path$HR[i], unname(exp(coef(leave)["score"])))),
            abs(path$p[i] - summary(leave)$coefficients["score",5]) < 1e-10)
}
terms <- split_effect(z, c("score","age10","male","strata(stage3)","purity"), "score")
stopifnot(nrow(terms)==2L, sum(terms$events)==s$nevent, terms$n[1] == s$n,
          all(terms$p_change > 0 & terms$p_change <= 1))
cat("Passed simulated tied-time, Cox, spline, influence and split-effect checks.\n")

a <- commandArgs(trailingOnly=TRUE)
if (length(a)) {
  read_check <- function(name) read.delim(file.path(a[1], paste0(name, ".tsv")))
  check <- read_check("stage_sensitivity")
  stopifnot(nrow(check)==39L, all(check$n[check$endpoint=="PFI"]==479L),
            all(check$events[check$endpoint=="PFI"]==141L))
  loo <- read_check("deletion_ranges")
  stopifnot(nrow(loo)==39, sum(loo$n)==13*(478+428+479),
            all(loo$min_q <= loo$max_q), all(loo$min_HR <= loo$max_HR))
  cv <- read_check("clinical_cv")
  stopifnot(nrow(cv)==50L, max(cv$legacy_abs_error)<1e-8,
            all(tapply(cv$n_test, cv$repeat_id, sum)==334),
            all(tapply(cv$events, cv$repeat_id, sum)==136))
  cur <- read_check("aj_curve")
  stopifnot(max(abs(rowSums(cur[c("survival","with_tumour","tumour_free","unknown")])-1))<1e-12)
  hr <- read_check("survival_by_endpoint")
  stopifnot(all(hr$lo < hr$HR & hr$hi > hr$HR), all(hr$p >= 0 & hr$p <= 1))
  cat("Passed full-cohort aggregate checks.\n")
}
