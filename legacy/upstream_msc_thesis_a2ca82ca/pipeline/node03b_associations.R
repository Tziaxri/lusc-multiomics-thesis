#!/usr/bin/env Rscript
# Node 3B: characterise the best-ELBO MOFA2 model (union design) produced by node03a.
#   - per-view variance explained and factor categories (tri-modal / bi-modal / modality-specific);
#   - factor associations: OS and PFI (univariable; adjusted for age, sex, stage and ESTIMATE purity),
#     Wilkerson subtype, PROGENy, TF activities, deconvolution fractions, clinical covariates;
#   - technical audit: site, platforms, missing-view pattern (AUC of each factor for missing
#     methylation / miRNA, requested as a check that no factor tracks the missing-platform pattern);
#   - Hallmark enrichment of each factor (rank test on the factor-gene correlations, all genes);
#   - regulatory triads CpG -> mRNA <- miRNA from the top 5% weights of each shared factor;
#   - purity-residualised factor scores for Node 4; state workflow_state/03_mofa2_factors.rds.
src <- sub("--file=", "", grep("--file=", commandArgs(FALSE), value = TRUE))
source(file.path(dirname(src), "node01_common.R"))
suppressPackageStartupMessages(library(MASS))
OUT3 <- file.path(ROOT, "outputs", "node03")
w3 <- function(x, f) fwrite(as.data.table(x), file.path(OUT3, f), sep = "\t", na = "NA")
r3 <- function(f) fread(file.path(OUT3, f))
ACTIVE_R2 <- 1      # percent of view variance; a factor is active in a view at or above this
TOP_FRAC <- 0.05
VIEWS <- c("mRNA", "methylation", "miRNA")

M <- load_manifest(); pt <- M$patients
P1 <- readRDS(file.path(STATE, "01_processed_omics.rds"))
N2 <- readRDS(file.path(STATE, "02_progeny_deconv.rds"))
summ_a <- jsonlite::fromJSON(file.path(OUT3, "node03a_summary.json"))

Zt <- r3("mofa_Z_union.tsv"); setnames(Zt, 1, "participant")
fac <- grep("^Factor", names(Zt), value = TRUE); K <- length(fac)
Z <- as.matrix(Zt[, ..fac]); rownames(Z) <- Zt$participant
r2 <- as.matrix(r3("mofa_r2_union.tsv")[, ..fac]); rownames(r2) <- VIEWS
W <- lapply(setNames(VIEWS, VIEWS), function(v) {
  x <- fread(file.path(OUT3, sprintf("mofa_W_union_%s.tsv.gz", v)))
  m <- as.matrix(x[, ..fac]); rownames(m) <- x[[1]]; m
})

# ---- factor orientation ------------------------------------------------------------------------
# Factor signs are arbitrary. Orient each so that its largest-|weight| mRNA gene has a positive
# weight (a factor then reads "high = high expression of its lead gene"); weights flip with it.
flip <- sapply(fac, function(k) sign(W$mRNA[which.max(abs(W$mRNA[, k])), k]))
flip[flip == 0] <- 1
w3(data.table(factor = fac, sign = flip), "factor_orientation.tsv")
Z <- sweep(Z, 2, flip, `*`)
for (v in VIEWS) W[[v]] <- sweep(W[[v]], 2, flip, `*`)

# ---- variance explained and categories ------------------------------------------------------------
act <- r2 >= ACTIVE_R2
category <- sapply(fac, function(k) {
  a <- act[, k]
  if (all(a)) "Tri-modal shared"
  else if (a["mRNA"] && a["methylation"]) "Bi-modal epigenetic-transcriptomic"
  else if (a["mRNA"] && a["miRNA"]) "Bi-modal transcriptomic-miRNA"
  else if (a["methylation"] && a["miRNA"]) "Bi-modal epigenetic-miRNA"
  else paste0(VIEWS[a], "-specific")
})
category_2pct <- sapply(fac, function(k) sum(r2[, k] >= 2))
stab <- r3("mofa_stability_union.tsv")
uc <- r3("mofa_union_vs_complete.tsv")
lev <- r3("mofa_leverage_union.tsv"); lev <- lev[round == max(round)]
lev[, factor := paste0("Factor", factor)]
ftab <- data.table(factor = fac, k = seq_len(K), r2_mRNA = r2["mRNA", ], r2_methylation = r2["methylation", ],
                   r2_miRNA = r2["miRNA", ], r2_sum = colSums(r2), category = category,
                   n_views_ge_2pct = category_2pct)
ftab <- merge(ftab, stab[, .(k = factor, min_abs_r, median_abs_r, n_above, reproducible, partially_reproducible)],
              by = "k")
ftab <- merge(ftab, uc[, .(k = union_factor, complete_factor, abs_r_complete = abs_r)], by = "k", all.x = TRUE)
ftab <- merge(ftab, lev[, .(factor, max_sample_leverage, top5_leverage)], by = "factor")
setorder(ftab, k)

# ---- covariates ------------------------------------------------------------------------------------
S <- copy(N2$scores)
S <- merge(S, N2$purity[, .(participant, ESTIMATE_purity = ESTIMATE, ABSOLUTE, CPE)], by = "participant")
cimp <- P1$methylation$cimp
cov <- merge(pt[, .(participant, age, age10, male, stage3, stage_group, smoking_status, pack_years, year_dx,
                    tss = as.character(tss), methy450_plate, has_methy, has_mirna,
                    time = os_months, event = os_event, os_valid, pfi_months, pfi_event)],
             S, by = "participant")
cov <- merge(cov, cimp[, .(participant, cimp_index)], by = "participant", all.x = TRUE)
cov[, missing_pattern := paste0(ifelse(has_methy == 1, "M", "-"), ifelse(has_mirna == 1, "R", "-"))]
D <- merge(data.table(participant = rownames(Z), Z), cov, by = "participant")
zs <- function(v) as.numeric(scale(v))

# ---- survival ----------------------------------------------------------------------------------------
sv <- D[os_valid == TRUE]
cox_fac <- function(k, tcol, ecol) {
  d <- sv[!is.na(get(tcol)) & get(tcol) > 0]
  d[, x := zs(get(k))]; d[, pur := zs(ESTIMATE_purity)]
  su <- Surv(d[[tcol]], d[[ecol]])
  u <- coxph(su ~ x, data = d)
  a <- coxph(su ~ x + age10 + male + stage3 + pur, data = d)
  cu <- summary(u)$coefficients; ca <- summary(a)$coefficients
  zph <- tryCatch(cox.zph(u)$table["x", "p"], error = function(e) NA_real_)
  data.table(factor = k, n = u$n, events = u$nevent, hr = exp(cu["x", 1]),
             lo = exp(cu["x", 1] - 1.96 * cu["x", 3]), hi = exp(cu["x", 1] + 1.96 * cu["x", 3]), p = cu["x", 5],
             n_adj = a$n, hr_adj = exp(ca["x", 1]), lo_adj = exp(ca["x", 1] - 1.96 * ca["x", 3]),
             hi_adj = exp(ca["x", 1] + 1.96 * ca["x", 3]), p_adj = ca["x", 5], zph_p = zph,
             c_index = unname(concordance(su ~ x, data = d, reverse = TRUE)$concordance))
}
surv <- rbind(rbindlist(lapply(fac, cox_fac, "time", "event"))[, endpoint := "OS"],
              rbindlist(lapply(fac, cox_fac, "pfi_months", "pfi_event"))[, endpoint := "PFI"])
surv[, `:=`(fdr = p.adjust(p, "BH"), fdr_adj = p.adjust(p_adj, "BH")), by = endpoint]
w3(surv, "factor_survival_cox.tsv")

# ---- subtype, clinical and technical associations --------------------------------------------------
eta2 <- function(z, g) { ok <- !is.na(g) & !is.na(z); if (length(unique(g[ok])) < 2) return(NA_real_)
  a <- anova(lm(z[ok] ~ factor(g[ok]))); a[1, "Sum Sq"] / sum(a[, "Sum Sq"]) }
peta_site <- function(z, d) { a <- anova(lm(z ~ subtype + tss, data = d)); a["tss", "Sum Sq"] / (a["tss", "Sum Sq"] + a["Residuals", "Sum Sq"]) }
auc <- function(score, y) { ok <- !is.na(score) & !is.na(y); r <- rank(score[ok]); y <- y[ok]
  n1 <- sum(y == 1); n0 <- sum(y == 0); (sum(r[y == 1]) - n1 * (n1 + 1) / 2) / (n1 * n0) }
cat_assoc <- rbindlist(lapply(fac, function(k) {
  z <- D[[k]]
  kw <- function(g) { ok <- !is.na(g); kruskal.test(z[ok] ~ factor(g[ok]))$p.value }
  meth_d <- D[has_methy == 1]
  data.table(factor = k,
             subtype_eta2 = eta2(z, D$subtype), subtype_p = kw(D$subtype),
             ecosystem_eta2 = eta2(z, D$ecosystem), ecosystem_p = kw(D$ecosystem),
             stage_eta2 = eta2(z, D$stage3), stage_p = kw(D$stage3),
             sex_p = kw(D$male), smoking_p = kw(D$smoking_status),
             site_eta2 = eta2(z, D$tss), site_p = kw(D$tss), site_partial_eta2_given_subtype = peta_site(z, D),
             plate_eta2 = eta2(meth_d[[k]], meth_d$methy450_plate),
             plate_p = kruskal.test(meth_d[[k]] ~ factor(meth_d$methy450_plate))$p.value,
             missing_pattern_eta2 = eta2(z, D$missing_pattern), missing_pattern_p = kw(D$missing_pattern),
             auc_missing_methylation = auc(z, 1 - D$has_methy), auc_missing_mirna = auc(z, 1 - D$has_mirna),
             year_rho = suppressWarnings(cor(z, D$year_dx, method = "spearman", use = "complete.obs")),
             age_rho = cor(z, D$age, method = "spearman", use = "complete.obs"),
             packyears_rho = cor(z, D$pack_years, method = "spearman", use = "complete.obs"),
             cimp_rho = cor(z, D$cimp_index, method = "spearman", use = "complete.obs"))
}))
cat_assoc[, auc_missing_max_dev := pmax(abs(auc_missing_methylation - 0.5), abs(auc_missing_mirna - 0.5)) + 0.5]
for (p in grep("_p$", names(cat_assoc), value = TRUE)) cat_assoc[, (sub("_p$", "_fdr", p)) := p.adjust(get(p), "BH")]
# Platform is not a within-view batch here: every methylation profile is 450k (the 27k tumours have
# no methylation view) and every miRNA profile is HiSeq or of unrecorded platform, so the platform
# effect is the missing-view pattern. The within-view batch for methylation is the 450k plate.
cat_assoc[, max_batch_eta2 := pmax(site_eta2, plate_eta2, missing_pattern_eta2, na.rm = TRUE)]
w3(cat_assoc, "factor_categorical_associations.tsv")
ftab <- merge(ftab, cat_assoc[, .(factor, max_batch_eta2)], by = "factor")
setorder(ftab, k)
sub_means <- D[, lapply(.SD, mean), by = subtype, .SDcols = fac]
w3(sub_means, "factor_means_by_subtype.tsv")
miss_means <- D[, c(.N, lapply(.SD, mean)), by = missing_pattern, .SDcols = fac]
w3(miss_means, "factor_means_by_missing_pattern.tsv")

# ---- continuous associations: PROGENy, TFs, deconvolution, purity ----------------------------------
cont <- c(grep("^PROGENy_|^TF_|^quanTIseq_|^EPIC_|^MCP_|^ESTIMATE_", names(S), value = TRUE),
          "cytotoxic", "stromal", "ESTIMATE_purity", "ABSOLUTE", "CPE")
cont <- unique(setdiff(cont, "ESTIMATE_TumorPurity"))
cc <- rbindlist(lapply(fac, function(k) rbindlist(lapply(cont, function(v) {
  ok <- !is.na(D[[v]]); ct <- suppressWarnings(cor.test(D[[k]][ok], D[[v]][ok], method = "spearman", exact = FALSE))
  data.table(factor = k, variable = v, n = sum(ok), rho = unname(ct$estimate), p = ct$p.value)
}))))
cc[, family := fcase(grepl("^PROGENy_", variable), "PROGENy", grepl("^TF_", variable), "TF",
                     grepl("^quanTIseq_|^EPIC_|^MCP_", variable), "Deconvolution", default = "Purity/TME")]
cc[, fdr := p.adjust(p, "BH")]
w3(cc, "factor_continuous_associations.tsv")

# ---- Hallmark enrichment: Wilcoxon rank test of factor-gene correlations over all genes -------------
Lg <- P1$mrna$log2[, rownames(Z)]
Lg <- Lg[apply(Lg, 1, sd) > 0, ]
gmt <- strsplit(readLines(file.path(ROOT, "sota", "results", "_resources", "h.all.v2025.1.Hs.symbols.gmt")), "\t")
hs <- setNames(lapply(gmt, function(z) z[-(1:2)]), sub("^HALLMARK_", "", sapply(gmt, `[`, 1)))
gene_cor <- cor(t(Lg), Z)
enr <- rbindlist(lapply(fac, function(k) {
  r <- gene_cor[, k]; rk <- rank(r); n <- length(r)
  rbindlist(lapply(names(hs), function(h) {
    inset <- names(r) %in% hs[[h]]; m <- sum(inset)
    if (m < 10) return(NULL)
    u <- sum(rk[inset]) - m * (m + 1) / 2
    mu <- m * (n - m) / 2; sdv <- sqrt(m * (n - m) * (n + 1) / 12)
    zz <- (u - mu) / sdv
    data.table(factor = k, hallmark = h, size = m, mean_r_in = mean(r[inset]), mean_r_out = mean(r[!inset]),
               z = zz, p = 2 * pnorm(-abs(zz)))
  }))
}))
enr[, fdr := p.adjust(p, "BH"), by = factor]
w3(enr, "factor_hallmark_enrichment.tsv")

# ---- top weights per view --------------------------------------------------------------------------
mann <- P1$methylation$annotation
cpg_gene <- setNames(as.character(mann$genes), mann$probe)
top_w <- rbindlist(lapply(fac, function(k) rbindlist(lapply(VIEWS, function(v) {
  w <- W[[v]][, k]; o <- order(-abs(w))[1:10]
  data.table(factor = k, view = v, rank = 1:10, feature = names(w)[o], weight = w[o],
             gene = if (v == "methylation") cpg_gene[names(w)[o]] else NA_character_)
}))))
w3(top_w, "factor_top_weights.tsv")

# ---- regulatory triads ------------------------------------------------------------------------------
shared <- ftab[category %in% c("Tri-modal shared", "Bi-modal epigenetic-transcriptomic",
                               "Bi-modal transcriptomic-miRNA", "Bi-modal epigenetic-miRNA"), factor]
top_set <- function(v, k) { w <- abs(W[[v]][, k]); names(w)[w >= quantile(w, 1 - TOP_FRAC)] }
Mm <- P1$methylation$M; Lm <- P1$mrna$log2; Rm <- P1$mirna$log2
cm <- intersect(colnames(Mm), colnames(Lm))
graph <- fread(file.path(ROOT, "outputs", "node01", "mirna_target_graph.tsv"))
eqtm <- rbindlist(lapply(shared, function(k) {
  cpgs <- top_set("methylation", k); gtop <- top_set("mRNA", k)
  pairs <- rbindlist(lapply(cpgs, function(cg) {
    g <- unique(strsplit(cpg_gene[cg], ";")[[1]]); g <- g[!is.na(g) & g %in% rownames(Lm)]
    if (!length(g)) return(NULL)
    data.table(cpg = cg, gene = g)
  }))
  if (!nrow(pairs)) return(NULL)
  pairs[, rho := mapply(function(a, b) cor(Mm[a, cm], Lm[b, cm], method = "spearman"), cpg, gene)]
  pairs[, `:=`(factor = k, gene_in_top_mrna = gene %in% gtop,
               context = mann$context[match(cpg, mann$probe)], promoter = mann$promoter[match(cpg, mann$probe)],
               w_cpg = W$methylation[cpg, k], w_gene = ifelse(gene %in% rownames(W$mRNA), W$mRNA[pmatch(gene, rownames(W$mRNA), duplicates.ok = TRUE), k], NA_real_))]
  pairs
}))
n_cm <- length(cm)
eqtm[, p := 2 * pt(-abs(rho * sqrt((n_cm - 2) / (1 - rho^2))), n_cm - 2)]
eqtm[, fdr := p.adjust(p, "BH")]
eqtm[, eqtm := rho < 0 & fdr < 0.05]
eqtm[, weight_discordant := sign(w_cpg) != sign(w_gene)]
w3(eqtm, "factor_eqtm_pairs.tsv")
mirg <- rbindlist(lapply(shared, function(k) {
  mirs <- top_set("miRNA", k); gtop <- top_set("mRNA", k)
  e <- graph[precursor %in% mirs]
  e[, `:=`(factor = k, gene_in_top_mrna = gene %in% gtop)]
  e
}))
w3(mirg[supported == TRUE & gene_in_top_mrna == TRUE], "factor_mirna_mrna_pairs.tsv")
tri <- merge(eqtm[eqtm == TRUE, .(factor, cpg, gene, context, promoter, rho_cpg = rho, fdr_cpg = fdr,
                                  gene_in_top_mrna)],
             mirg[supported == TRUE, .(factor, gene, precursor, evidence, rho_mir = rho, fdr_mir = fdr)],
             by = c("factor", "gene"), allow.cartesian = TRUE)
w3(tri, "factor_regulatory_triads.tsv")
tri_sum <- rbindlist(lapply(shared, function(k) data.table(
  factor = k, cpg_top = length(top_set("methylation", k)), cpg_with_gene = eqtm[factor == k, uniqueN(cpg)],
  pairs_tested = eqtm[factor == k, .N], eqtm = eqtm[factor == k & eqtm == TRUE, .N],
  eqtm_genes = eqtm[factor == k & eqtm == TRUE, uniqueN(gene)],
  eqtm_gene_in_top_mrna = eqtm[factor == k & eqtm == TRUE & gene_in_top_mrna == TRUE, uniqueN(gene)],
  mir_top = length(top_set("miRNA", k)), mir_pairs_predicted = mirg[factor == k, .N],
  mir_pairs_supported = mirg[factor == k & supported == TRUE, .N],
  mir_pairs_supported_top_gene = mirg[factor == k & supported == TRUE & gene_in_top_mrna == TRUE, .N],
  triads = tri[factor == k, .N], triad_genes = tri[factor == k, uniqueN(gene)])))
w3(tri_sum, "factor_triad_summary.tsv")
# Example triad for Figure 4: the one whose weaker arm is strongest (max of min(|rho_CpG|, |rho_miR|)).
if (nrow(tri)) {
  ex <- tri[order(-pmin(abs(rho_cpg), abs(rho_mir)))][1]
  cmr <- intersect(cm, colnames(Rm))
  w3(data.table(participant = cmr, cpg_M = Mm[ex$cpg, cmr], gene_log2 = Lm[ex$gene, cmr],
                mirna_log2 = Rm[ex$precursor, cmr], factor = ex$factor, cpg = ex$cpg, gene = ex$gene,
                precursor = ex$precursor), "triad_example_values.tsv")
}

# ---- purity-residualised factors (tumour-intrinsic axis for Node 4) ---------------------------------
pur <- D$ESTIMATE_purity
Zr <- sapply(fac, function(k) residuals(rlm(D[[k]] ~ pur, maxit = 100)))
rownames(Zr) <- D$participant
pur_r <- sapply(fac, function(k) cor(D[[k]], pur, method = "spearman"))
ftab[, rho_purity := pur_r[factor]]
ftab[, tme_related := abs(rho_purity) >= 0.5]
w3(ftab, "factor_summary.tsv")

saveRDS(list(contract = "node03_mofa2_factors_v1", created = format(Sys.time(), "%Y-%m-%d %H:%M"),
             hdf5 = "workflow_state/03_mofa2_fitted.hdf5", orientation = flip,
             Z = Z[D$participant, ], Z_purity_residualised = Zr, weights = W, r2 = r2, factors = ftab,
             survival = surv, categorical = cat_assoc, continuous = cc, hallmark = enr,
             eqtm = eqtm, triads = tri, triad_summary = tri_sum),
        file.path(STATE, "03_mofa2_factors.rds"), compress = "xz")

gate <- list(
  factors = K, categories = as.list(table(category)),
  reproducible = ftab[reproducible == TRUE, factor], partially_reproducible = ftab[partially_reproducible == TRUE, factor],
  max_sample_leverage = max(ftab$max_sample_leverage), max_batch_eta2 = max(ftab$max_batch_eta2),
  max_auc_missing = max(cat_assoc$auc_missing_max_dev),
  max_missing_pattern_eta2 = max(cat_assoc$missing_pattern_eta2),
  os_fdr_hits = surv[endpoint == "OS" & fdr < 0.05, factor], os_adj_fdr_hits = surv[endpoint == "OS" & fdr_adj < 0.05, factor],
  triads = nrow(tri), triad_genes = uniqueN(tri$gene), eqtm_pairs = sum(eqtm$eqtm), eqtm_tested = nrow(eqtm))
jsonlite::write_json(gate, file.path(OUT3, "node03b_summary.json"), auto_unbox = TRUE, pretty = TRUE, digits = NA)
print(ftab)
print(str(gate))
