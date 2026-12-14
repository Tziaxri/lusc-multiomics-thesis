# Refit the archived factor associations, the clinical Cox model of thesis Section 4.4, and the clinical
# cross-validation comparator. Every refit is checked against the archived source table (|error| < 1e-7).
# Usage (code v7): Rscript workflow/R/thesis_survival.R <inputs_dir> <out_dir>
#   <inputs_dir> holds tcga.tsv, factor_survival_cox.tsv and mprs_cv_folds.tsv (written by thesis_prepare_inputs.py).
# v7 change: explicit input/output directories; new table clinical_cox.tsv (previously reported in the thesis but not saved).
suppressPackageStartupMessages(library(survival))
args <- commandArgs(TRUE)
inputs <- args[1]
out <- args[2]
dir.create(out, showWarnings = FALSE, recursive = TRUE)
read_input <- function(name) read.delim(file.path(inputs, name), check.names = FALSE)
write_result <- function(x, name) {
  write.table(x, file.path(out, name), sep = "\t", row.names = FALSE, quote = FALSE)
}
d <- read_input("tcga.tsv")
d$age10 <- d$age / 10
d$male <- as.integer(d$sex == "Male")
d$stage3 <- factor(ifelse(d$stage %in% c("III", "IV"), "III-IV", d$stage),
                   levels = c("I", "II", "III-IV"))
d$pack20 <- d$pack_years / 20
factors <- paste0("Factor", seq_len(13))

factor_results <- function(endpoint, restrict_methylation) {
  # Preserve the historical OS-valid gate for both endpoints. Scale before complete-case removal.
  nm <- if (endpoint == "OS") "os" else "pfi"
  time <- d[[paste0(nm, "_months")]]
  event <- d[[paste0(nm, "_event")]]
  use <- as.logical(d$os_valid) & !is.na(time) & time > 0
  if (restrict_methylation) use <- use & d$has_methy == 1
  x <- d[use, ]
  x$time <- time[use]
  x$event <- event[use]
  x$purity <- as.numeric(scale(x$ESTIMATE))
  # Fixed units across both populations make the HR magnitudes comparable.
  # The full endpoint SD is the historical convention.
  original <- as.logical(d$os_valid) & !is.na(time) & time > 0
  fit_one <- function(fac) {
    ref <- d[[fac]][original]
    x$score <- (x[[fac]] - mean(ref)) / sd(ref)
    unadjusted <- coxph(Surv(time, event) ~ score, data = x, ties = "efron")
    adjusted <- coxph(Surv(time, event) ~ score + age10 + male + stage3 + purity,
                      data = x, ties = "efron")
    get_effect <- function(model) {
      beta <- unname(coef(model)["score"])
      se <- sqrt(vcov(model)["score", "score"])
      c(hr = exp(beta), lo = exp(beta - 1.96 * se), hi = exp(beta + 1.96 * se),
        p = 2 * pnorm(-abs(beta / se)))
    }
    a <- get_effect(unadjusted)
    b <- get_effect(adjusted)
    data.frame(endpoint, cohort = if (restrict_methylation) "measured_methylation" else "all",
               factor = fac, n = unadjusted$n, events = unadjusted$nevent,
               hr = a[1], lo = a[2], hi = a[3], p = a[4],
               n_adj = adjusted$n, events_adj = adjusted$nevent,
               hr_adj = b[1], lo_adj = b[2], hi_adj = b[3], p_adj = b[4], row.names = NULL)
  }
  res <- do.call(rbind, lapply(factors, fit_one))
  res$fdr <- p.adjust(res$p, method = "BH")
  res$fdr_adj <- p.adjust(res$p_adj, method = "BH")
  res
}
all_fits <- do.call(rbind, lapply(c("OS", "PFI"), function(e)
  rbind(factor_results(e, FALSE), factor_results(e, TRUE))))
reference <- read_input("factor_survival_cox.tsv")
checked <- merge(subset(all_fits, cohort == "all"), reference, by = c("factor", "endpoint"),
                 suffixes = c("_new", "_source"))
stopifnot(nrow(checked) == 26)
fields <- c("n", "events", "n_adj", "hr", "lo", "hi", "p", "hr_adj", "lo_adj", "hi_adj",
            "p_adj", "fdr", "fdr_adj")
audit <- data.frame(field = fields, max_abs_error = sapply(fields, function(k)
  max(abs(checked[[paste0(k, "_new")]] - checked[[paste0(k, "_source")]]))))
stopifnot(max(audit$max_abs_error) < 1e-7)
write_result(all_fits, "factor_refits.tsv")
write_result(audit, "factor_agreement.tsv")

# Clinical Cox model reported in thesis Section 4.4 (complete cases among patients with valid OS):
#   Surv ~ age per 10 years + male sex + stage (I ref; II; III-IV) + pack-years per 20, Efron ties.
clinical_model <- function(endpoint) {
  nm <- if (endpoint == "OS") "os" else "pfi"
  x <- d[as.logical(d$os_valid) & !is.na(d[[paste0(nm, "_months")]]) & d[[paste0(nm, "_months")]] > 0, ]
  x$time <- x[[paste0(nm, "_months")]]; x$event <- x[[paste0(nm, "_event")]]
  x <- x[complete.cases(x[, c("time", "event", "age10", "male", "stage3", "pack20")]), ]
  m <- coxph(Surv(time, event) ~ age10 + male + stage3 + pack20, data = x, ties = "efron")
  s <- summary(m)
  data.frame(endpoint = endpoint, term = rownames(s$conf.int), n = m$n, events = m$nevent,
             hr = s$conf.int[, "exp(coef)"], lo = s$conf.int[, "lower .95"], hi = s$conf.int[, "upper .95"],
             p = s$coefficients[, "Pr(>|z|)"],
             zph_term_p = cox.zph(m, transform = "km")$table[sub("^stage3.*", "stage3", rownames(s$conf.int)), "p"],
             row.names = NULL)
}
clinical <- rbind(clinical_model("OS"), clinical_model("PFI"))
write_result(clinical, "clinical_cox.tsv")

# Repeat the clinical comparator using the historical seeds and participant order.
cohort <- d[as.logical(d$in_intersect) & as.logical(d$os_valid), ]
cohort <- cohort[order(cohort$row), ]
stopifnot(nrow(cohort) == 334, sum(cohort$os_event) == 136)
targets <- c("GCLC", "GCLM", "TXNRD1")
fit_split <- function(fold_ids, fold, repetition) {
  train <- cohort[fold_ids != fold, ]
  test <- cohort[fold_ids == fold, ]
  for (k in c("age10", "pack20")) {
    fill <- median(train[[k]], na.rm = TRUE)
    train[[k]][is.na(train[[k]])] <- fill
    test[[k]][is.na(test[[k]])] <- fill
  }
  fill <- names(which.max(table(train$stage3)))
  train$stage3[is.na(train$stage3)] <- fill
  test$stage3[is.na(test$stage3)] <- fill
  mu <- colMeans(train[, targets])
  sigma <- vapply(train[, targets], sd, numeric(1))
  stopifnot(all(is.finite(sigma) & sigma > 0))
  train$redox <- rowMeans(scale(as.matrix(train[, targets]), center = mu, scale = sigma))
  test$redox <- rowMeans(scale(as.matrix(test[, targets]), center = mu, scale = sigma))
  baseline <- coxph(Surv(os_months, os_event) ~ age10 + stage3 + pack20, data = train)
  augmented <- coxph(Surv(os_months, os_event) ~ age10 + stage3 + pack20 + redox, data = train)
  score <- function(model) {
    lp <- as.numeric(predict(model, newdata = test, type = "lp"))
    concordance(Surv(os_months, os_event) ~ lp, data = test, reverse = TRUE)$concordance
  }
  base_c <- score(baseline)
  extra_c <- score(augmented)
  data.frame(rep = repetition, fold = fold, n_test = nrow(test), events = sum(test$os_event),
             clinical = base_c, clinical_redox = extra_c, delta = extra_c - base_c)
}
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
fold_results <- do.call(rbind, lapply(seq_len(10), function(r) {
  set.seed(20261028L + r)
  folds <- integer(nrow(cohort))
  for (event in 0:1) {
    idx <- which(cohort$os_event == event)
    folds[idx] <- sample(rep(seq_len(5), length.out = length(idx)))
  }
  do.call(rbind, lapply(seq_len(5), function(k) fit_split(folds, k, r)))
}))
historical <- subset(read_input("mprs_cv_folds.tsv"), model == "Clinical")
comp <- merge(fold_results, historical, by = c("rep", "fold"))
stopifnot(nrow(comp) == 50, max(abs(comp$clinical - comp$harrell_c)) < 1e-8)
fold_results$baseline_abs_error <- abs(comp$clinical - comp$harrell_c)[match(
  paste(fold_results$rep, fold_results$fold), paste(comp$rep, comp$fold))]
write_result(fold_results, "clinical_cv.tsv")
cat("Reproduced 26 endpoint/factor rows and 50 held-out clinical concordances.\n")
print(colMeans(fold_results[c("clinical", "clinical_redox", "delta")]))
