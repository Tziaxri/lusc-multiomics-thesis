# Stage 42 (code v7) - proportional-hazards (PH) diagnostics for the thesis Cox models (robustness analysis).
# Grambsch-Therneau tests via survival::cox.zph (reference implementation), for every factor model of thesis Section 4.4
# (score per SD + age/10 + male + stage I/II/III-IV + ESTIMATE purity; Efron ties) on OS and PFI, plus:
#   - functional form: penalised spline (df = 3) vs linear score, likelihood-ratio test;
#   - influence: maximum |dfbetas| of the score;
#   - remedy for PFI (stage violates PH): stage-stratified refit;
#   - F12 on PFI: time-split hazard ratio (<= 24 vs > 24 months);
#   - clinical model (age/10 + stage + pack-years/20) and NRF2 models (alteration; 19-gene score per SD);
#   - scaled Schoenfeld residuals for pack-years (clinical OS) and stage III-IV (F1 PFI model) for plotting.
# Usage: Rscript s42_ph_tests.R <aligned_tsv> <out_dir>
suppressPackageStartupMessages({library(survival); library(data.table)})
a <- commandArgs(TRUE); d <- fread(a[1]); O <- a[2]; dir.create(O, showWarnings = FALSE, recursive = TRUE)
d[, age10 := age / 10][, male := as.integer(sex == "Male")]
d[, stage3 := factor(ifelse(stage %in% c("III", "IV"), "III-IV", stage), levels = c("I", "II", "III-IV"))]
d[, pack20 := pack_years / 20]
facs <- paste0("Factor", 1:13)
prep <- function(endpoint) { nm <- if (endpoint == "OS") "os" else "pfi"
  use <- d$os_valid == TRUE & !is.na(d[[paste0(nm, "_months")]]) & d[[paste0(nm, "_months")]] > 0
  x <- d[use]; x$time <- x[[paste0(nm, "_months")]]; x$event <- x[[paste0(nm, "_event")]]
  x$purity <- as.numeric(scale(x$ESTIMATE)); x }
run_ph <- function(endpoint) {
  x <- prep(endpoint); ref_use <- d$os_valid == TRUE & !is.na(d[[paste0(if (endpoint == "OS") "os" else "pfi", "_months")]]) &
    d[[paste0(if (endpoint == "OS") "os" else "pfi", "_months")]] > 0
  rbindlist(lapply(facs, function(f) {
    ref <- d[[f]][ref_use]; x$score <- (x[[f]] - mean(ref)) / sd(ref)
    m <- coxph(Surv(time, event) ~ score + age10 + male + stage3 + purity, data = x, ties = "efron")
    zk <- cox.zph(m, transform = "km")$table; zi <- cox.zph(m, transform = "identity")$table; zr <- cox.zph(m, transform = "rank")$table
    msp <- coxph(Surv(time, event) ~ pspline(score, df = 3) + age10 + male + stage3 + purity, data = x, ties = "efron")
    lr <- 2 * (msp$loglik[2] - m$loglik[2]); dfn <- sum(msp$df) - sum(m$df)
    data.table(endpoint = endpoint, factor = f, n = m$n, events = m$nevent, hr = exp(coef(m)[["score"]]),
               p = summary(m)$coefficients["score", "Pr(>|z|)"], zph_score_km = zk["score", "p"], zph_global_km = zk["GLOBAL", "p"],
               zph_score_identity = zi["score", "p"], zph_score_rank = zr["score", "p"], zph_age = zk["age10", "p"],
               zph_male = zk["male", "p"], zph_stage = zk["stage3", "p"], zph_purity = zk["purity", "p"],
               nonlin_LR = lr, nonlin_df = dfn, nonlin_p = pchisq(lr, max(dfn, 1), lower.tail = FALSE),
               max_abs_dfbetas = max(abs(residuals(m, type = "dfbetas")[, 1])))
  }))
}
ph <- rbind(run_ph("OS"), run_ph("PFI"))
ph[, zph_score_km_fdr := p.adjust(zph_score_km, "BH"), by = endpoint][, zph_global_fdr := p.adjust(zph_global_km, "BH"), by = endpoint]
fwrite(ph, file.path(O, "ph_factor_tests.tsv"), sep = "\t")
strat <- rbindlist(lapply(c("OS", "PFI"), function(ep) { x <- prep(ep)
  rbindlist(lapply(facs, function(f) { x$score <- (x[[f]] - mean(x[[f]])) / sd(x[[f]])
    m0 <- coxph(Surv(time, event) ~ score + age10 + male + stage3 + purity, data = x)
    ms <- coxph(Surv(time, event) ~ score + age10 + male + strata(stage3) + purity, data = x)
    zs <- cox.zph(ms, transform = "km")$table
    data.table(endpoint = ep, factor = f, hr_adj = exp(coef(m0)[["score"]]), p_adj = summary(m0)$coefficients["score", 5],
               hr_stagestrat = exp(coef(ms)[["score"]]), p_stagestrat = summary(ms)$coefficients["score", 5],
               zph_score_strat = zs["score", "p"], zph_global_strat = zs["GLOBAL", "p"]) })) }))
strat[, fdr_stagestrat := p.adjust(p_stagestrat, "BH"), by = endpoint][, fdr_adj := p.adjust(p_adj, "BH"), by = endpoint]
fwrite(strat, file.path(O, "ph_stage_stratified.tsv"), sep = "\t")
x <- prep("PFI"); x$score <- (x$Factor12 - mean(x$Factor12)) / sd(x$Factor12)
xs <- survSplit(Surv(time, event) ~ ., data = x, cut = 24, episode = "period")
mt <- coxph(Surv(tstart, time, event) ~ score:strata(period) + age10 + male + strata(stage3) + purity, data = xs)
ci <- summary(mt)$conf.int; ci <- ci[grep("score", rownames(ci)), , drop = FALSE]
fwrite(data.table(term = c("F12 <= 24 months", "F12 > 24 months"), hr = ci[, 1], lo = ci[, 3], hi = ci[, 4]), file.path(O, "ph_timesplit_F12_PFI.tsv"), sep = "\t")
cl <- list(); hrs <- list()
for (ep in c("OS", "PFI")) { x <- prep(ep)
  mods <- list(clinical = list(f = Surv(time, event) ~ age10 + stage3 + pack20, dat = x))
  for (v in c("nrf2_altered", "nrf2score")) { xx <- x[!is.na(x[[v]])]; xx$v <- as.numeric(xx[[v]]); if (v == "nrf2score") xx$v <- as.numeric(scale(xx$v))
    mods[[v]] <- list(f = Surv(time, event) ~ v + age10 + male + stage3 + purity, dat = xx) }
  for (nm in names(mods)) { m <- coxph(mods[[nm]]$f, data = mods[[nm]]$dat); zt <- cox.zph(m, transform = "km")$table
    cl[[paste(ep, nm)]] <- data.table(endpoint = ep, model = nm, n = m$n, events = m$nevent, term = rownames(zt), zph_p = zt[, "p"])
    s <- summary(m)$conf.int; hrs[[paste(ep, nm)]] <- data.table(endpoint = ep, model = nm, coef = rownames(s), hr = s[, 1], lo = s[, 3], hi = s[, 4], p = summary(m)$coefficients[, 5]) } }
fwrite(rbindlist(cl), file.path(O, "ph_clinical_nrf2.tsv"), sep = "\t"); fwrite(rbindlist(hrs), file.path(O, "cox_clinical_nrf2_hr.tsv"), sep = "\t")
# scaled Schoenfeld residuals for the two flagged terms
x <- prep("OS"); m <- coxph(Surv(time, event) ~ age10 + stage3 + pack20, data = x); z <- cox.zph(m, transform = "km")
s1 <- data.table(panel = "pack-years (clinical OS)", time = z$time, x = z$x, beta_t = z$y[, "pack20"], beta = coef(m)[["pack20"]])
x <- prep("PFI"); x$score <- (x$Factor1 - mean(x$Factor1)) / sd(x$Factor1)
m <- coxph(Surv(time, event) ~ score + age10 + male + stage3 + purity, data = x); z <- cox.zph(m, transform = "km", terms = FALSE)
s2 <- data.table(panel = "stage III-IV (PFI, F1 model)", time = z$time, x = z$x, beta_t = z$y[, "stage3III-IV"], beta = coef(m)[["stage3III-IV"]])
fwrite(rbind(s1, s2), file.path(O, "schoenfeld_examples.tsv"), sep = "\t")
cat("OS factor-term zph p min", signif(min(ph[endpoint == "OS"]$zph_score_km), 3), "| OS global min", signif(min(ph[endpoint == "OS"]$zph_global_km), 3),
    "| PFI stage zph range", signif(range(ph[endpoint == "PFI"]$zph_stage), 3), "\n")
