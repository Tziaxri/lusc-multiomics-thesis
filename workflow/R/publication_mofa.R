# Adaptation of the MOFA2 mean-feature diagnostic in R/QC.R.
# Source links and interpretation are given in docs/FIGURE_METHODS.md.
# This file is sourced by publication_panels.R, which sets up the print devices.
level_page <- function() {
    tracks <- table_in("v113/patient_tracks.tsv")
    means <- table_in("private/mofa_means.tsv")
    stopifnot(!anyDuplicated(tracks$patient), !anyDuplicated(means$patient),
              setequal(tracks$patient, means$patient))
    views <- c("mRNA", "methylation", "miRNA")
    scores <- paste0("Factor", 1:13)
    x <- means[match(tracks$patient, means$patient), views]
    z <- tracks[, scores]
    # The package tests absolute Pearson r with pairwise-complete records.
    # Preserve the sign in the reporting orientation for all 39 cells.
    rs <- cor(z, x, use = "pairwise.complete.obs", method = "pearson")
    counts <- colSums(is.finite(as.matrix(x)))
    flags <- abs(rs) > .75
    stopifnot(identical(as.integer(counts), c(494L, 368L, 340L)),
              sum(flags) == 2, flags["Factor4", "mRNA"], flags["Factor3", "methylation"],
              !anyNA(rs), all(tracks$subtype %in% names(sub_col)))
    shades <- circlize::colorRamp2(c(-1, -.5, 0, .5, 1),
              c("#163f72", "#72accf", "#fbfaf6", "#eb935c", "#9d2227"), space = "LAB")
    taxa <- names(sub_col)
    marks <- setNames(c(16, 15, 17, 18), taxa)
    projection <- function(view, factor_id, xlabel) {
        keep <- is.finite(x[[view]])
        ds <- data.frame(value = x[keep, view], score = z[keep, factor_id],
                         subtype = tracks$subtype[keep])
        stopifnot(isTRUE(all.equal(cor(ds$value, ds$score), rs[factor_id, view])))
        ggplot(ds, aes(value, score)) +
            geom_point(aes(colour = subtype, shape = subtype), size = 1.03, stroke = 0, alpha = .72) +
            scale_shape_manual(values = marks) + scale_colour_manual(values = sub_col) +
            scale_x_continuous(breaks = if (view == "mRNA") c(-.5, 0, .5) else c(-1, -.5, 0, .5, 1),
                               expand = expansion(mult = .065)) +
            scale_y_continuous(breaks = seq(-4, 6, 2), expand = expansion(mult = .07)) +
            labs(x = xlabel, y = paste(sub("Factor", "F", factor_id), "score")) +
            theme_classic(base_size = pt(8), base_family = font) +
            theme(axis.text = element_text(colour = ink, size = pt(7.5)),
                  axis.title = element_text(size = pt(7.9)),
                  line = element_line(linewidth = if (style == "communications") .50 else .23),
                  legend.position = "none", axis.ticks.length = unit(.95, "mm"),
                  plot.margin = margin(1.0, 1.25, 1, .9, "mm"))
    }
    RNA <- projection("mRNA", "Factor4", "Mean scaled RNA")
    CpG <- projection("methylation", "Factor3", "Mean scaled methylation")
    draw_page <- function() {
        heading(1, 3.2, "a", "Correlation with assay mean")
        heading(54.5, 3.2, "b", "F4 and RNA")
        heading(105.4, 3.2, "c", "F3 and methylation")
        for (i in seq_len(13)) {
            y <- 14 + (i-1)*4.06
            txt(7.8, y, paste0("F", i), 7.25, "right",
                if (any(flags[i, ])) "bold" else "plain")
            for (j in seq_len(3)) {
                pos <- 15.9+(j-1)*13.05
                if (i == 1) txt(pos, 9.1, c("RNA", "CpG", "miRNA")[j], 7.45, "centre")
                v <- rs[i, j]
                grid.rect(mm(pos), unit(1, "npc")-mm(y), mm(12.83), mm(3.92),
                          gp = gpar(fill = shades(v), col = if (flags[i,j]) ink else NA,
                                    lwd = if (style == "communications") 1.4 else 1.18))
                # Avoid a minus sign on a value rounding to zero.
                label <- sub("-", "−", sprintf("%.2f", if (abs(v) < .005) 0 else v))
                txt(pos, y, label, 7.15, "centre", if (flags[i, j]) "bold" else "plain",
                    col = if (abs(v) > .705) "white" else ink)
            }
        }
        ramp(3.3, 69.7, "Pearson r", c(-1, 0, 1), shades)
        for (i in 1:2) {
            k <- c(4, 3)[i]
            txt(59.6 + (i-1)*50.9, 9.2,
                sub("-", "−", sprintf("r = %.3f  (n = %d)", rs[k, i], counts[i])), 7.6)
        }
        put_plot(RNA, 53, 12, 49.8, 52.3)
        put_plot(CpG, 104, 12, 50.2, 52.3)
        for (i in seq_along(taxa)) {
            pos <- c(56, 83, 105, 132)[i]
            grid.points(mm(pos), unit(1, "npc")-mm(71), pch = marks[i], size = mm(2.36),
                        gp = gpar(col = sub_col[i]))
            txt(pos+2.35, 71, taxa[i], 7.5)
        }
    }
    emit("mofa-levels", 77.8, draw_page, "Factor correlations with mean input values",
         paste("Only F4 with average RNA and F3 with average methylation exceed 0.75 in absolute",
               "correlation. Each scatter plot uses the tumours with observed measurements in that view.",
               "These comparisons cannot separate biological variation from technical effects."),
         c("a Correlation with assay mean", "b F4 and RNA", "c F3 and methylation"),
         list(views = views, observed = counts, pearson_r = unname(rs), flag_cutoff = .75))
}
