# Stage 46 (code v7) - redundancy-reduced GO:BP themes (defence backup; not a thesis claim).
# The 1,391 GO:BP sets with FDR < 0.05 in the paired tumour-normal fgsea ranking overlap heavily. Terms are clustered by
# semantic similarity (simplifyEnrichment::GO_similarity, Sim_XGraSM_2013, org.Hs.eg.db annotation) with binary cut
# (Gu & Hubschmann 2022), overall and separately for up- and down-regulated terms; factor-level GO:BP sets
# (FDR < 0.05, |NES| >= 2; factors 1, 2, 3, 4, 5, 6, 8, 9, 13) are grouped the same way. Seed 2026.
# Usage: Rscript s46_go_themes.R <enrichment_de.tsv> <enrichment_factors.tsv> <out_dir>
suppressPackageStartupMessages({library(data.table); library(msigdbr); library(simplifyEnrichment); library(org.Hs.eg.db)})
a <- commandArgs(TRUE); O <- a[3]; dir.create(O, showWarnings = FALSE, recursive = TRUE)
de <- fread(a[1]); ef <- fread(a[2])[collection == "GOBP"]
gs <- as.data.table(msigdbr(species = "Homo sapiens", collection = "C5", subcollection = "GO:BP"))
id_map <- unique(gs[, .(pathway = gs_name, go_id = gs_exact_source)])
stopw <- c("of","the","and","to","in","by","process","regulation","positive","negative","cellular","response","involved","via","cell",
           "biological","from","into","on","or","a","with","activity","pathway","mediated","signaling","metabolic","biosynthetic")
summarise <- function(r) r[, { w <- unlist(strsplit(term, " ")); w <- w[!w %in% stopw & nchar(w) > 2]
  le <- unlist(strsplit(leadingEdge, "[;, |]+")); le <- le[le != ""]
  list(n_terms = .N, n_up = sum(NES > 0), n_down = sum(NES < 0), median_NES = median(NES), rep_term = term[which.max(abs(NES))],
       rep_NES = NES[which.max(abs(NES))], keywords = paste(head(names(sort(table(w), decreasing = TRUE)), 4), collapse = ", "),
       top_leading_edge = paste(head(names(sort(table(le), decreasing = TRUE)), 6), collapse = ", ")) }, by = cluster][order(-n_terms)]
sig <- merge(de[collection == "GOBP" & padj < 0.05], id_map, by = "pathway")
sig[, term := tolower(gsub("_", " ", sub("^GOBP_", "", pathway)))]
S <- GO_similarity(unique(sig$go_id), ont = "BP", db = "org.Hs.eg.db", measure = "Sim_XGraSM_2013")
set.seed(2026); cl <- binary_cut(S)
terms <- merge(data.table(go_id = rownames(S), cluster = as.integer(cl)), sig, by = "go_id")
fwrite(terms[, .(cluster, go_id, pathway, term, NES, padj, size)], file.path(O, "go_themes_de_terms.tsv"), sep = "\t")
fwrite(summarise(terms), file.path(O, "go_themes_de.tsv"), sep = "\t")
dirs <- rbindlist(lapply(c("up", "down"), function(d) { ids <- terms[if (d == "up") NES > 0 else NES < 0, go_id]
  set.seed(2026); c2 <- binary_cut(S[ids, ids]); r <- merge(data.table(go_id = ids, cluster = paste0(toupper(substr(d, 1, 1)), as.integer(c2))), terms[, !"cluster"], by = "go_id")
  s <- summarise(r); s[, direction := d]; s }))
fwrite(dirs, file.path(O, "go_themes_de_directional.tsv"), sep = "\t")
fsel <- paste0("Factor", c(1, 2, 3, 4, 5, 6, 8, 9, 13))
sigf <- unique(ef[ranking %in% fsel & padj < 0.05 & abs(NES) >= 2, pathway])
idf <- unique(id_map[pathway %in% sigf, go_id])
Sf <- GO_similarity(idf, ont = "BP", db = "org.Hs.eg.db", measure = "Sim_XGraSM_2013")
set.seed(2026); clf <- binary_cut(Sf)
m <- merge(data.table(go_id = rownames(Sf), cluster = paste0("T", as.integer(clf))), id_map, by = "go_id")
efm <- merge(ef[ranking %in% fsel, .(pathway, ranking, NES, padj)], m, by = "pathway")
lab <- efm[, .(rep_term = tolower(gsub("_", " ", sub("^GOBP_", "", pathway[which.max(abs(NES))]))), n_terms = uniqueN(pathway)), by = cluster]
if ("simple_draws" %in% names(ef)) {
  # All eligible terms remain in the denominator of the discovery fraction.
  # A non-estimable tail gives no direction and cannot enter a median.
  hm <- merge(efm[, .(median_NES = if (any(is.finite(NES))) median(NES, na.rm = TRUE) else NA_real_,
                       finite = sum(is.finite(NES)), unavailable = sum(!is.finite(NES)),
                       frac_sig = sum(padj < 0.05 & abs(NES) >= 2, na.rm = TRUE) / .N),
                   by = .(cluster, ranking)], lab, by = "cluster")
  fwrite(data.table(go_id = setdiff(idf, rownames(Sf))),
         file.path(O, "unclustered_factor_terms.tsv"), sep = "\t")
  fwrite(data.table(go_id = setdiff(sig$go_id, rownames(S))),
         file.path(O, "unclustered_de_terms.tsv"), sep = "\t")
} else {
  hm <- merge(efm[, .(median_NES = median(NES), frac_sig = mean(padj < 0.05 & abs(NES) >= 2)), by = .(cluster, ranking)], lab, by = "cluster")
}
fwrite(hm, file.path(O, "go_themes_factors.tsv"), sep = "\t")
cat("DE GO:BP terms", nrow(terms), "| clusters", uniqueN(terms$cluster), "| >=5 terms", sum(table(terms$cluster) >= 5),
    "| up clusters", dirs[direction == "up", .N], "(>=5:", dirs[direction == "up" & n_terms >= 5, .N], ") down clusters", dirs[direction == "down", .N],
    "(>=5:", dirs[direction == "down" & n_terms >= 5, .N], ") | factor terms", length(idf), "-> themes", uniqueN(m$cluster), "(>=5:", lab[n_terms >= 5, .N], ")\n")
