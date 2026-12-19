# Harmonised TCGA-CDR models. Use the Python wrapper to validate identifiers
# and input schemas, verify the estimates independently and publish tables.
suppressPackageStartupMessages(library(survival))
DAYS_MONTH <- 365.25 / 12
CAUSES <- c("with_tumour", "tumour_free", "unknown")
ENDPOINTS <- c("OS", "DSS", "PFI", "DFI")
FACTORS <- paste0("Factor", 1:13)

write_table <- function(x, directory, name) {
  write.table(x, file.path(directory, paste0(name, ".tsv")), sep="\t",
              quote=FALSE, row.names=FALSE, na="NA")
}

bind <- function(rows) {
  ans <- do.call(rbind, rows)
  rownames(ans) <- NULL
  ans
}

prepare <- function(d) {
  d$age10 <- d$age / 10
  d$male <- as.integer(d$sex == "Male")
  d$stage3 <- factor(ifelse(d$stage %in% c("III", "IV"), "III-IV", d$stage),
                     levels=c("I", "II", "III-IV"))
  d$subtype <- factor(d$subtype, levels=c("basal", "classical", "primitive", "secretory"))
  d$pack20 <- d$pack_years / 20
  d$year5 <- (d$year_dx - 2009) / 5
  d$purity <- d$ESTIMATE
  # The same reference SD across endpoints and sensitivities makes changes
  # in log HR interpretable without also changing the measurement unit.
  continuous <- c(FACTORS, "purity", intersect("target", names(d)))
  ref <- data.frame(term=continuous,
                    n=sapply(d[continuous], function(v) sum(!is.na(v))),
                    mean=sapply(d[continuous], mean, na.rm=TRUE),
                    sd=sapply(d[continuous], sd, na.rm=TRUE))
  stopifnot(all(is.finite(ref$sd)), all(ref$sd > 0))
  for (v in continuous) d[[v]] <- (d[[v]] - ref[v, "mean"]) / ref[v, "sd"]
  list(data=d, reference=ref)
}

population <- function(d, ep) {
  stopifnot(ep %in% ENDPOINTS)
  day <- d[[paste0(ep, "_days")]]
  y <- d[[ep]]
  keep <- !is.na(day) & day > 0 & !is.na(y)
  x <- d[keep, , drop=FALSE]
  x$days <- day[keep]
  x$event <- y[keep]
  stopifnot(length(x$days)>0, all(x$event %in% 0:1))
  x
}

km_estimate <- function(x, ep, group) {
  fit <- survfit(Surv(days, event) ~ 1, data=x, conf.type="log-log", na.action=na.fail)
  reverse <- survfit(Surv(days, 1-event) ~ 1, data=x, conf.type="log-log", na.action=na.fail)
  med <- function(f) {
    tab <- summary(f)$table
    unname(tab[c("median", "0.95LCL", "0.95UCL")]) / DAYS_MONTH
  }
  m <- med(fit)
  r <- med(reverse)
  curve <- data.frame(endpoint=ep, group=group, days=c(0, fit$time),
                      months=c(0, fit$time / DAYS_MONTH), at_risk=c(nrow(x), fit$n.risk),
                      events=c(0, fit$n.event), censored=c(0, fit$n.censor),
                      survival=c(1, fit$surv), lo=c(1, fit$lower), hi=c(1, fit$upper))
  # A landmark beyond the last observation is unsupported.
  at <- function(months) {
    day <- months * DAYS_MONTH
    if (day > max(x$days)) return(c(NA_real_, NA_real_, NA_real_))
    as.numeric(curve[findInterval(day, curve$days), c("survival", "lo", "hi")])
  }
  v3 <- at(36)
  v5 <- at(60)
  summary <- data.frame(endpoint=ep, group=group, n=nrow(x), events=sum(x$event),
                        censored=sum(x$event==0), median_months=m[1], median_lo=m[2], median_hi=m[3],
                        reverse_km_months=r[1], reverse_lo=r[2], reverse_hi=r[3],
                        surv_3y=v3[1], lo_3y=v3[2], hi_3y=v3[3],
                        surv_5y=v5[1], lo_5y=v5[2], hi_5y=v5[3],
                        at_risk_5y=sum(x$days >= 60 * DAYS_MONTH))
  # Counts just before the landmark. The survival step includes events on it.
  risk <- bind(lapply(seq(0, 120, by=12), function(t) {
    earlier <- x$days < t * DAYS_MONTH
    data.frame(endpoint=ep, group=group, months=t, at_risk=sum(!earlier),
               prior_events=sum(x$event[earlier]), prior_censors=sum(x$event[earlier]==0))
  }))
  stopifnot(all(risk$at_risk + risk$prior_events + risk$prior_censors == nrow(x)))
  list(summary=summary, curve=curve, risk=risk)
}

aj_estimate <- function(x) {
  # One transition from the alive state into one of three absorbing
  # recorded statuses. All deaths on a day share its pre-event risk set.
  x$status <- factor(x$death_status, levels=c("censored", CAUSES))
  stopifnot(!anyNA(x$status), all(x$event == as.integer(x$status != "censored")))
  aj <- survfit(Surv(days, status) ~ 1, data=x, conf.type="log-log", na.action=na.fail)
  stopifnot(identical(colnames(aj$pstate)[-1], CAUSES))
  ans <- data.frame(days=c(0, aj$time), months=c(0, aj$time / DAYS_MONTH),
                    at_risk=c(nrow(x), aj$n.risk[,1]), censored=c(0, aj$n.censor[,1]),
                    survival=c(1, aj$pstate[,1]))
  for (j in seq_along(CAUSES)) {
    v <- CAUSES[j]
    ans[[v]] <- c(0, aj$pstate[,j+1])
    ans[[paste0(v, "_lo")]] <- c(0, aj$lower[,j+1])
    ans[[paste0(v, "_hi")]] <- c(0, aj$upper[,j+1])
    ans[[paste0(v, "_events")]] <- c(0, aj$n.event[,j+1])
  }
  stopifnot(max(abs(rowSums(ans[c("survival", CAUSES)]) - 1)) < 1e-12)
  ans
}

descriptive <- function(d, out) {
  fits <- list()
  lr <- list()
  missing <- list()
  for (ep in ENDPOINTS) {
    x <- population(d, ep)
    fits[[ep]] <- km_estimate(x, ep, "all")
    variables <- intersect(c("age", "sex", "stage", "pack_years", "ESTIMATE",
                            "dna", "year_dx", "prospective", "target"), names(x))
    missing[[ep]] <- data.frame(endpoint=ep, variable=variables,
                                n_valid_time=nrow(x), missing=sapply(x[variables], function(v) sum(is.na(v))))
    if (ep == "DFI") next
    for (g in c("dna", "subtype")) {
      z <- x[!is.na(x[[g]]), , drop=FALSE]
      z$group <- as.factor(z[[g]])
      test <- survdiff(Surv(days, event) ~ group, data=z, rho=0)
      df <- length(test$n) - 1L
      lr[[paste(ep, g)]] <- data.frame(endpoint=ep, variable=g, n=nrow(z), events=sum(z$event),
                                      chisq=test$chisq, df=df, p=pchisq(test$chisq, df, lower.tail=FALSE))
      for (lev in levels(z$group)) {
        label <- paste0(g, "_", lev)
        fits[[paste(ep, label)]] <- km_estimate(z[z$group==lev, ], ep, label)
      }
    }
  }
  all <- bind(lapply(fits, "[[", "summary"))
  write_table(all[all$group=="all", ], out, "endpoint_summary")
  write_table(all, out, "km_summary")
  write_table(bind(lapply(fits, "[[", "curve")), out, "km_curve")
  write_table(bind(lapply(fits, "[[", "risk")), out, "km_risk")
  write_table(bind(lr), out, "logrank")
  write_table(bind(missing), out, "missingness")
  os <- population(d, "OS")
  aj <- aj_estimate(os)
  write_table(aj, out, "aj_curve")
  k <- findInterval(60 * DAYS_MONTH, aj$days)
  stopifnot(max(aj$days) >= 60 * DAYS_MONTH)
  point <- bind(lapply(CAUSES, function(status)
    data.frame(status=status, n=nrow(os), at_risk=sum(os$days >= 60 * DAYS_MONTH),
               months=60, incidence=aj[[status]][k], lo=aj[[paste0(status,"_lo")]][k],
               hi=aj[[paste0(status,"_hi")]][k])))
  write_table(point, out, "aj_5y")
}

model_data <- function(x, variables) {
  vars <- unique(c("days", "event", variables))
  z <- x[complete.cases(x[vars]), , drop=FALSE]
  stopifnot(all(z$days > 0), all(z$event %in% 0:1), sum(z$event) > 0)
  z
}

fit_model <- function(x, rhs) {
  f <- reformulate(rhs, response="Surv(days, event)")
  m <- coxph(f, data=x, ties="efron", na.action=na.fail, x=TRUE, y=TRUE,
             model=TRUE, singular.ok=FALSE)
  stopifnot(m$n == nrow(x), m$nevent == sum(x$event), all(is.finite(coef(m))))
  m
}

nonlinear_test <- function(m, x, term) {
  # A 3-df natural cubic spline contains the linear effect. Use the actual
  # coefficient counts and the identical complete-case population.
  rhs <- attr(terms(m), "term.labels")
  stopifnot(sum(rhs == term) == 1L)
  rhs[rhs==term] <- paste0("splines::ns(", term, ", df=3)")
  alt <- fit_model(x, rhs)
  df <- length(coef(alt)) - length(coef(m))
  lr <- 2*(alt$loglik[2] - m$loglik[2])
  stopifnot(df==2L, lr >= -1e-8, identical(rownames(alt$x), rownames(m$x)))
  data.frame(term=term, lr=max(lr,0), df=df, p=pchisq(max(lr,0), df, lower.tail=FALSE))
}

influence_test <- function(m, x, term) {
  # Exact case deletion after ranking the absolute standardized dfbeta for
  # the focal coefficient. The chosen individual can differ by term.
  i <- match(term, names(coef(m)))
  dfb <- as.matrix(residuals(m, type="dfbetas"))[, i]
  stopifnot(length(dfb) == nrow(x), all(is.finite(dfb)))
  omit <- which.max(abs(dfb))
  leave <- fit_model(x[-omit, , drop=FALSE], attr(terms(m), "term.labels"))
  data.frame(term=term, max_abs_dfbetas=abs(dfb[omit]), hr=exp(coef(m)[[term]]),
             hr_without=exp(coef(leave)[[term]]),
             p_without=summary(leave)$coefficients[term, "Pr(>|z|)"])
}

deletion_path <- function(m) {
  # Refit the fixed design after each deletion, including censored rows.
  # coxph.fit avoids reconstructing the unchanged formula thousands of times.
  # No identifiers or individual estimates are exported.
  j <- match("score", names(coef(m)))
  stopifnot(!is.na(j), m$method=="efron", nrow(m$x)==m$n)
  values <- vapply(seq_len(m$n), function(i) {
    strata <- if (is.null(m$strata)) NULL else as.integer(m$strata[-i])
    fit <- coxph.fit(m$x[-i,,drop=FALSE], m$y[-i,,drop=FALSE], strata=strata,
                     offset=NULL, init=NULL, control=coxph.control(), weights=NULL,
                     method="efron", rownames=NULL, resid=FALSE, nocenter=c(-1,0,1))
    beta <- fit$coefficients[[j]]
    se <- sqrt(fit$var[j,j])
    c(HR=exp(beta), p=2*pnorm(-abs(beta/se)))
  }, numeric(2))
  stopifnot(all(is.finite(values)))
  data.frame(HR=values[1,], p=values[2,])
}

deletion_summary <- function(paths, ep) {
  # A single omission always removes the same patient in all 13 models
  # for this endpoint. Reapply BH to each of those 13-test families.
  stopifnot(length(paths)==length(FACTORS))
  p <- do.call(cbind, lapply(paths, function(row) row$p))
  q <- t(apply(p, 1, p.adjust, method="BH"))
  bind(lapply(seq_along(paths), function(i) {
    row <- paths[[i]]
    data.frame(endpoint=ep, predictor=paste0("F", i), n=nrow(row),
               min_HR=min(row$HR), max_HR=max(row$HR), min_p=min(row$p), max_p=max(row$p),
               min_q=min(q[,i]), max_q=max(q[,i]), q_below_05=sum(q[,i] < .05))
  }))
}

split_effect <- function(x, rhs, term) {
  # Piecewise log HR with the same risk sets on each side of 24 months.
  # The later coefficient is the sum of the exposure and change terms.
  cut <- 24 * DAYS_MONTH
  parts <- survSplit(Surv(days, event) ~ ., data=x, cut=cut, episode="window",
                     start="entry", end="days", event="event")
  parts$change <- parts[[term]] * as.integer(parts$window == 2)
  f <- reformulate(c(rhs, "change"), response="Surv(entry, days, event)")
  m <- coxph(f, data=parts, ties="efron", na.action=na.fail, singular.ok=FALSE)
  keep <- c(term, "change")
  L <- rbind(c(1,0), c(1,1))
  beta <- drop(L %*% coef(m)[keep])
  se <- sqrt(diag(L %*% vcov(m)[keep,keep] %*% t(L)))
  stopifnot(all(is.finite(se)), m$nevent==sum(x$event))
  data.frame(term=term, period=c("through_24_months", "after_24_months"),
             n=c(nrow(x), sum(x$days > cut)),
             events=as.numeric(tapply(parts$event, parts$window, sum)),
             HR=exp(beta), lo=exp(beta-qnorm(.975)*se), hi=exp(beta+qnorm(.975)*se),
             p_change=summary(m)$coefficients["change","Pr(>|z|)"])
}

effect_rows <- function(m) {
  s <- summary(m)
  data.frame(term=names(coef(m)), log_hr=unname(coef(m)), se=s$coefficients[, "se(coef)"],
             HR=s$conf.int[, "exp(coef)"], lo=s$conf.int[, "lower .95"],
             hi=s$conf.int[, "upper .95"], p=s$coefficients[, "Pr(>|z|)"],
             apparent_c=unname(s$concordance["C"]), coefficients=length(coef(m)),
             events_per_coefficient=m$nevent/length(coef(m)), row.names=NULL)
}

ph_rows <- function(m) {
  tab <- cox.zph(m, transform="km")$table
  data.frame(term=rownames(tab), chisq=tab[, "chisq"], df=tab[, "df"], p=tab[, "p"],
             p_identity=cox.zph(m, transform="identity")$table[rownames(tab),"p"],
             p_rank=cox.zph(m, transform="rank")$table[rownames(tab),"p"],
             row.names=NULL)
}

ph_example <- function(m, term) {
  # Use an individual coefficient test for the displayed series. Grouped
  # stage or subtype tests are separately reported in ph_tests.
  fit <- cox.zph(m, transform="km", terms=FALSE)
  z <- data.frame(days=fit$time, months=fit$time/DAYS_MONTH, km_x=fit$x, beta_t=fit$y[,term])
  by_day <- aggregate(z$beta_t, by=list(days=z$days), FUN=mean)
  data.frame(term=term, days=by_day$days, months=by_day$days / DAYS_MONTH,
             events_on_day=tabulate(match(z$days, by_day$days)), beta_t=by_day$x,
             km_x=z$km_x[match(by_day$days, z$days)], beta=coef(m)[[term]],
             p_coefficient=fit$table[term,"p"])
}

adjust_factor_family <- function(x, term, field="p") {
  # Separate diagnostic and association families. Within each, correction
  # is over all 13 factors, separately by model and endpoint.
  out <- rep(NA_real_, nrow(x))
  rows <- which(x$term == term & grepl("^F[0-9]+$", x$predictor))
  for (ii in split(rows, paste(x$endpoint[rows], x$model[rows]))) {
    if (length(ii)==length(FACTORS)) {
      stopifnot(length(unique(x$predictor[ii])) == length(FACTORS))
      out[ii] <- p.adjust(x[[field]][ii], method="BH")
    }
  }
  out
}

design_check <- function(m, x) {
  # Descriptive collinearity of the model design, not an outcome-weighted
  # information measure. Remove stratum means for a stratified model.
  design <- m$x
  if (!is.null(m$strata)) {
    design <- apply(design, 2, function(v) v - ave(v, m$strata, FUN=mean))
  }
  design <- scale(design)
  rank <- qr(design)$rank
  stopifnot(rank == ncol(design))
  vif <- diag(solve(cor(design)))
  data.frame(design_rank=rank, design_columns=ncol(design),
             condition_number=kappa(design, exact=TRUE),
             score_vif=vif[["score"]], purity_vif=vif[["purity"]],
             max_vif=max(vif), purity_rho=cor(x$score, x$purity, method="spearman"))
}

cox_analyses <- function(d, out) {
  estimates <- ph <- curved <- influential <- examples <- splits <- sensitivity <- collinearity <- deleted <- list()
  record <- function(ep, model, predictor, x, rhs, watch=character(), spline=character(),
                     example=NULL, split=NULL, diagnose=TRUE) {
    id <- paste(ep, model, predictor, sep="_")
    stopifnot(is.null(estimates[[id]]))
    m <- fit_model(x, rhs)
    tags <- function(table) {
      data.frame(endpoint=ep, model=model, predictor=predictor,
                 n=m$n, events=m$nevent, stage_stratified=("strata(stage3)" %in% rhs),
                 table, row.names=NULL)
    }
    estimates[[id]] <<- tags(effect_rows(m))
    if (diagnose) ph[[id]] <<- tags(ph_rows(m))
    if (model=="factor") collinearity[[id]] <<- tags(design_check(m, x))
    if (length(spline)) {
      curved[[id]] <<- tags(bind(lapply(spline, function(v) nonlinear_test(m, x, v))))
    }
    if (length(watch)) {
      influential[[id]] <<- tags(bind(lapply(watch, function(v) influence_test(m, x, v))))
    }
    if (!is.null(example)) examples[[id]] <<- tags(ph_example(m, example))
    if (!is.null(split)) {
      splits[[id]] <<- data.frame(endpoint=ep, model=model, predictor=predictor,
                                  split_effect(x, rhs, split))
    }
    invisible(m)
  }
  core <- c("age10", "male", "stage3", "purity")
  clinical <- c("age10", "male", "stage3", "pack20")
  covar <- c("score", core)
  strat <- c("score", "age10", "male", "strata(stage3)", "purity")
  adjustment <- function(terms, ep) {
    if (ep!="OS") terms[terms=="stage3"] <- "strata(stage3)"
    terms
  }
  for (ep in c("OS", "DSS", "PFI")) {
    endpoint <- population(d, ep)
    base <- model_data(endpoint, c(core, FACTORS))
    paths <- vector("list", length(FACTORS))
    for (i in seq_along(FACTORS)) {
      f <- paste0("F", i)
      x <- base
      x$score <- x[[FACTORS[i]]]
      # Paired stage treatments on exactly the same complete cases.
      if (ep!="OS") {
        ma <- record(ep, "factor_stage_covariate", f, x, covar,
                     example=if (i==1) "stage3III-IV")
        ms <- record(ep, "factor", f, x, strat, watch="score", spline="score",
                     example=if (i==12) "score", split="score")
      } else {
        ma <- record(ep, "factor", f, x, covar, watch="score", spline="score", split="score")
        ms <- record(ep, "factor_stage_stratified", f, x, strat)
      }
      stopifnot(identical(rownames(ma$x), rownames(ms$x)), ma$nevent == ms$nevent)
      focal <- if (ep=="OS") ma else ms
      stopifnot(identical(rownames(focal$x), rownames(base)))
      paths[[i]] <- deletion_path(focal)
      sa <- summary(ma)
      ss <- summary(ms)
      sensitivity[[paste(ep, f)]] <- data.frame(
        endpoint=ep, predictor=f, n=ma$n, events=ma$nevent,
        HR_covariate=exp(coef(ma)[["score"]]), p_covariate=sa$coefficients["score",5],
        HR_stratified=exp(coef(ms)[["score"]]), p_stratified=ss$coefficients["score",5])
      rhs <- adjustment(covar, ep)
      record(ep, "factor_unadjusted_matched", f, x, "score", diagnose=FALSE)
      record(ep, "factor_measured_methylation", f, x[x$has_methy==1, ], rhs, diagnose=FALSE)
      if (ep=="DSS") {
        # Scenario analysis. HRs need not be monotone under reclassification.
        z <- model_data(population(d, "OS"), c(core, FACTORS))
        z$score <- z[[FACTORS[i]]]
        z$event <- as.integer(z$death_status == "with_tumour")
        record(ep, "factor_unknown_censored", f, z, rhs, diagnose=FALSE)
        z$event <- as.integer(z$death_status %in% c("with_tumour", "unknown"))
        record(ep, "factor_unknown_events", f, z, rhs, diagnose=FALSE)
      }
      if (i %in% c(5, 6, 7, 9)) {
        record(ep, "factor_subtype", f, x, c(rhs, "subtype"), diagnose=FALSE)
        if (ep=="DSS") {
          record(ep, "factor_subtype_stage_covariate", f, x, c(covar, "subtype"), diagnose=FALSE)
        }
        era <- c("year5", intersect("prospective", names(x)))
        z <- model_data(x, c("subtype", era))
        record(ep, "factor_era_matched_base", f, z, rhs, diagnose=FALSE)
        record(ep, "factor_era", f, z, c(rhs, era), diagnose=FALSE)
        record(ep, "factor_subtype_era", f, z, c(rhs, "subtype", era), diagnose=FALSE)
        if (ep=="DSS") {
          record(ep, "factor_era_stage_covariate", f, z, c(covar, era), diagnose=FALSE)
          record(ep, "factor_subtype_era_stage_covariate", f, z, c(covar, "subtype", era), diagnose=FALSE)
        }
      }
    }

    deleted[[ep]] <- deletion_summary(paths, ep)

    # The clinical association model includes sex. Historical clinical
    # prediction used a separate three-term comparator, evaluated below.
    clinical_x <- model_data(endpoint, clinical)
    watch <- c("age10", "male", "pack20", if (ep=="OS") c("stage3II","stage3III-IV"))
    record(ep, "clinical", "clinical", clinical_x, adjustment(clinical, ep), watch=watch,
           spline=c("age10","pack20"), example=if (ep!="PFI") "pack20",
           split=if (ep!="PFI") "pack20")
    if (ep!="OS") record(ep, "clinical_stage_covariate", "clinical", clinical_x, clinical)
    if (ep=="OS") record(ep, "clinical_no_sex", "clinical", clinical_x, setdiff(clinical, "male"))
    x <- model_data(endpoint, c("dna", "age10", "stage3"))
    if (ep!="OS") record(ep, "dna_age_stage_covariate", "NRF2 altered", x, c("dna","age10","stage3"))
    record(ep, "dna_age_stage", "NRF2 altered", x, adjustment(c("dna", "age10", "stage3"), ep),
           watch="dna", spline="age10")
    record(ep, "dna_unadjusted", "NRF2 altered", model_data(endpoint, "dna"), "dna")
    x <- model_data(endpoint, c("dna", core))
    if (ep!="OS") record(ep, "dna_full_stage_covariate", "NRF2 altered", x, c("dna",core))
    record(ep, "dna_full", "NRF2 altered", x, adjustment(c("dna",core), ep),
           watch="dna", spline=c("age10", "purity"))
    if ("target" %in% names(d)) {
      z <- model_data(endpoint, c("target", core))
      if (ep!="OS") record(ep, "target_stage_covariate", "NRF2 target score", z, c("target",core))
      record(ep, "target", "NRF2 target score", z, adjustment(c("target",core), ep),
             watch="target", spline="target")
    }
    z <- model_data(endpoint, c("subtype", core))
    if (ep!="OS") record(ep, "subtype_stage_covariate", "subtype", z, c("subtype",core))
    record(ep, "subtype", "subtype", z, adjustment(c("subtype",core), ep),
           watch=c("subtypeclassical", "subtypeprimitive", "subtypesecretory"))
  }

  # Each observed death status is a competing terminal event. Retain all
  # other deaths in the risk set up to their recorded day, including those
  # with unknown tumour status. Also show the older exclusion convention.
  x <- model_data(population(d, "OS"), clinical)
  for (status in CAUSES) {
    x$event <- as.integer(x$death_status == status)
    record("OS", "status_specific", status, x, clinical,
           watch=c("age10","stage3III-IV","pack20"))
    if (status!="unknown") {
      known <- x[x$death_status!="unknown", ]
      record("OS", "status_known_only", status, known, clinical)
    }
  }

  effects <- bind(estimates)
  effects$fdr_factors <- adjust_factor_family(effects, "score")
  # Supplement the endpoint-specific analyses with a single BH family
  # covering both secondary endpoints, plus a 39-test sensitivity family.
  main <- effects$model=="factor" & effects$term=="score"
  second <- main & effects$endpoint!="OS"
  stopifnot(sum(main)==39L, sum(second)==26L)
  effects$q_secondary_26 <- effects$q_all_39 <- NA_real_
  effects$q_secondary_26[second] <- p.adjust(effects$p[second], method="BH")
  effects$q_all_39[main] <- p.adjust(effects$p[main], method="BH")
  write_table(effects, out, "cox_models")
  forest <- effects[main |
                     (effects$model=="dna_full" & effects$term=="dna") |
                     (effects$model=="target" & effects$term=="target") |
                     (effects$model=="subtype" & startsWith(effects$term, "subtype")), ]
  is_subtype <- forest$model=="subtype"
  forest$predictor[is_subtype] <- paste("Subtype", sub("^subtype", "", forest$term[is_subtype]), "vs basal")
  write_table(forest, out, "survival_by_endpoint")
  write_table(effects[startsWith(effects$model, "dna_") &
                       effects$term=="dna", ], out, "dna_models")
  write_table(effects[effects$model=="clinical", ], out, "clinical_cox")
  write_table(effects[effects$model %in% c("status_specific", "status_known_only"), ],
              out, "status_specific_hazards")
  check <- effects$model %in% c("factor", "factor_subtype", "factor_era_matched_base",
                                 "factor_era", "factor_subtype_era") &
    effects$term=="score" & effects$predictor %in% c("F5","F6","F7","F9")
  write_table(effects[check, ], out, "survival_confounding_checks")
  ph <- bind(ph)
  ph$q_factor <- adjust_factor_family(ph, "score")
  ph$q_global <- adjust_factor_family(ph, "GLOBAL")
  write_table(ph, out, "ph_tests")
  nl <- bind(curved)
  nl$q <- adjust_factor_family(nl, "score")
  write_table(nl, out, "nonlinearity")
  write_table(bind(influential), out, "influence")
  write_table(bind(collinearity), out, "collinearity")
  write_table(bind(examples), out, "schoenfeld_examples")
  split_table <- bind(splits)
  split_table$q_factor <- NA_real_
  for (period in unique(split_table$period)) {
    idx <- split_table$period == period
    split_table$q_factor[idx] <- adjust_factor_family(split_table[idx, ], "score", "p_change")
  }
  write_table(split_table, out, "split_effects")
  write_table(bind(deleted), out, "deletion_ranges")
  both <- bind(sensitivity)
  both$q_covariate <- ave(both$p_covariate, both$endpoint, FUN=function(p) p.adjust(p, "BH"))
  both$q_stratified <- ave(both$p_stratified, both$endpoint, FUN=function(p) p.adjust(p, "BH"))
  write_table(both, out, "stage_sensitivity")
}

# Clinical discrimination is ancillary to the adjusted association models.
# Replay the ten historical five-fold splits, then evaluate harmonised days.
impute_fold <- function(train, test) {
  for (v in c("age10", "pack20")) {
    val <- median(train[[v]], na.rm=TRUE)
    train[[v]][is.na(train[[v]])] <- val
    test[[v]][is.na(test[[v]])] <- val
  }
  mode_stage <- names(which.max(table(train$stage3)))
  train$stage3[is.na(train$stage3)] <- mode_stage
  test$stage3[is.na(test$stage3)] <- mode_stage
  g <- c("GCLC","GCLM","TXNRD1")
  centre <- colMeans(train[g])
  spread <- sapply(train[g], sd)
  stopifnot(all(is.finite(spread) & spread > 0))
  train$redox <- rowMeans(scale(train[g], center=centre, scale=spread))
  test$redox <- rowMeans(scale(test[g], center=centre, scale=spread))
  list(train=train, test=test)
}

held_out_c <- function(train, test, terms) {
  m <- fit_model(train, terms)
  lp <- as.numeric(predict(m, newdata=test, type="lp"))
  stopifnot(length(lp)==nrow(test), all(is.finite(lp)))
  c <- concordance(Surv(days, event) ~ lp, data=test, reverse=TRUE)$concordance
  # Enumerate comparable pairs in the small test set. At a shared time,
  # a death is observed before a censor. Two simultaneous deaths are tied
  # on time and excluded. Equal predictors receive half credit.
  ii <- which(test$event==1)
  gap <- outer(test$days[ii], test$days, "-")
  comparable <- gap < 0 | (gap==0 & matrix(test$event==0, nrow=length(ii),
                                            ncol=nrow(test), byrow=TRUE))
  delta <- outer(lp[ii], lp, "-")[comparable]
  stopifnot(length(delta)>0L, abs(mean((delta>0)+0.5*(delta==0)) - c) < 1e-10)
  c
}

cv_fold <- function(x, folds, k, repetition) {
  imputed <- impute_fold(x[folds!=k, ], x[folds==k, ])
  train <- imputed$train
  test <- imputed$test
  rhs <- c("age10", "stage3", "pack20")
  base <- held_out_c(train, test, rhs)
  full <- held_out_c(train, test, c(rhs, "male"))
  redox <- held_out_c(train, test, c(rhs, "redox"))
  # The archived comparator used mixed historical month conversions.
  train$days <- train$os_months
  test$days <- test$os_months
  legacy <- held_out_c(train, test, rhs)
  data.frame(repeat_id=repetition, fold=k, n_train=nrow(train), n_test=nrow(test),
             events=sum(test$event), legacy=legacy, clinical=base, clinical_sex=full,
             clinical_redox=redox, delta_sex=full-base, delta_redox=redox-base)
}

clinical_cv <- function(d, reference, out) {
  x <- population(d, "OS")
  x <- x[x$three_view==1, ]
  stopifnot(nrow(x)==334L, sum(x$event)==136L)
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  trials <- bind(lapply(seq_len(10), function(repetition) {
    set.seed(20261028L + repetition)
    folds <- integer(nrow(x))
    for (event in 0:1) {
      ii <- which(x$event==event)
      folds[ii] <- sample(rep(seq_len(5), length.out=length(ii)))
    }
    stopifnot(all(folds %in% 1:5))
    bind(lapply(1:5, function(k) cv_fold(x, folds, k, repetition)))
  }))
  old <- read.delim(reference)
  old <- old[old$model=="Clinical", ]
  keys <- paste(old$rep, old$fold)
  idx <- match(paste(trials$repeat_id, trials$fold), keys)
  stopifnot(length(idx)==50L, length(keys)==50L, !anyDuplicated(keys),
            !anyNA(idx), !anyDuplicated(idx))
  trials$legacy_abs_error <- abs(trials$legacy - old$harrell_c[idx])
  stopifnot(max(trials$legacy_abs_error)<1e-8)
  measures <- c("legacy", "clinical", "clinical_sex", "clinical_redox", "delta_sex", "delta_redox")
  means <- aggregate(trials[measures], list(repeat_id=trials$repeat_id), mean)
  summary <- data.frame(
    measure=measures, mean=colMeans(trials[measures]), sd_folds=sapply(trials[measures], sd),
    min_repeat_mean=sapply(means[measures], min), max_repeat_mean=sapply(means[measures], max))
  write_table(trials, out, "clinical_cv")
  write_table(means, out, "clinical_cv_repeats")
  write_table(summary, out, "clinical_cv_summary")
}

main <- function(args) {
  stopifnot(length(args)==3L)
  options(warn=2)
  d <- read.delim(args[1], na.strings="NA", stringsAsFactors=FALSE)
  prep <- prepare(d)
  out <- args[3]
  write_table(prep$reference, out, "standardisation")
  descriptive(prep$data, out)
  cox_analyses(prep$data, out)
  clinical_cv(prep$data, args[2], out)
  write_table(data.frame(package=c("R", "survival", "splines"),
                         version=c(as.character(getRversion()), as.character(packageVersion("survival")),
                                   as.character(packageVersion("splines")))), out, "software")
}

if (sys.nframe()==0L) main(commandArgs(trailingOnly=TRUE))
