#!/usr/bin/env Rscript
# Patient coverage and linked DNA/RNA plots with ggplot2 and ComplexHeatmap.
# See docs/FIGURE_METHODS.md for the source revisions and departures from the papers.
suppressPackageStartupMessages({
    library(grid)
    library(ggplot2)
    library(ComplexHeatmap)
})
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) %in% 4:5, length(args) == 4 || args[5] == "draft")
input <- args[1]
output <- args[2]
style <- args[3]
details <- args[4]
draft <- length(args) == 5 && args[5] == "draft"
widths <- c(thesis = 155, nature = 183, communications = 180, science = 184, bioinformatics = 178)
stopifnot(style %in% names(widths), dir.exists(input), dir.exists(details))
if (dir.exists(output) && length(list.files(output, all.files = TRUE, no.. = TRUE))) {
    stop("Use a fresh export directory for the R plots.")
}
if (file.exists(output) && !dir.exists(output)) stop("Output is not a directory")
# Resolve existing parents even for an output with more than one new component.
parent <- output
while (!dir.exists(parent)) {
    if (dirname(parent) == parent) stop("Invalid output path")
    parent <- dirname(parent)
}
if (any(startsWith(paste0(normalizePath(parent), "/"), paste0(normalizePath(c(input, details)), "/")))) {
    stop("Use a separate directory outside the analysis results")
}
dir.create(output, recursive = TRUE, showWarnings = FALSE)
stopifnot(dir.exists(output))
root <- dirname(dirname(dirname(normalizePath(sub("--file=", "", grep("^--file=", commandArgs(), value = TRUE))))))
locks <- jsonlite::read_json(file.path(root, "config/v117_art_sources.json"))
sha <- function(path) digest::digest(file = path, algo = "sha256", serialize = FALSE)
inputs <- list()
table_in <- function(relative) {
    path <- if (startsWith(relative, "private/")) file.path(details, basename(relative)) else file.path(input, relative)
    actual <- sha(path)
    if (!identical(actual, locks[[relative]])) stop(paste("Source mismatch for", relative))
    inputs[[relative]] <<- actual
    read.delim(path, na.strings = c("NA", ""), check.names = FALSE, stringsAsFactors = FALSE)
}
mm <- function(x) unit(x * size_factor, "mm")
width <- unname(widths[style])
size_factor <- width/155
font <- "Liberation Sans"
ink <- if (style == "nature") "black" else "#171b20"
scale_pt <- switch(style, nature = .845, communications = .97, science = .94, 1)
cap <- switch(style, nature = 7, communications = 8.5, science = 8.5, bioinformatics = 9, 10)
pt <- function(x) pmin(cap, pmax(5.5, x * scale_pt))
stroke <- if (style == "communications") 1.4 else .85
sex_col <- c(Female = "#286c9c", Male = "#b5492e")
sub_col <- c(Classical = "#bd7b14", Basal = "#337ab0", Secretory = "#008572", Primitive = "#955c9d")
dcol <- c(Reference = "#326b94", Altered = "#b9402c")
txt <- function(x, y, label, size = 7.6, just = "left", face = "plain", rot = 0, col = ink) {
    grid.text(label, x = mm(x), y = unit(1, "npc")-mm(y), just = c(just, "centre"), rot = rot,
              gp = gpar(col = col, fontfamily = font, fontface = face, fontsize = pt(size)))
}
heading <- function(x, y, tag, title) {
    txt(x, y, if (style == "science") toupper(tag) else tag, 10, face = "bold")
    txt(x+5.1, y, title, 8.55, face = "bold")
}
put_plot <- function(plot, x, y, w, h) {
    pushViewport(viewport(x = mm(x), y = unit(1, "npc")-mm(y), just = c("left", "top"),
                          width = mm(w), height = mm(h)))
    # A ggplot linewidth of .50 maps to about 1.07 PDF points in Cairo.
    # Do not stroke the white plot background.
    if (style == "communications") {
        plot <- plot + theme(plot.background = element_rect(colour = NA, fill = "white"))
    }
    grid.draw(ggplotGrob(plot))
    popViewport()
}
swatch <- function(x, y, colour, text, size = 7.25) {
    grid.rect(mm(x+1.1), unit(1, "npc")-mm(y), mm(2.2), mm(2.2), gp = gpar(fill = colour, col = NA))
    txt(x+3.1, y, text, size)
}
index <- list()
emit <- function(key, h, draw_page, title, description, panels, checks) {
    dpi <- if (draft) 174L else if (style == "bioinformatics") 1200L else 600L
    types <- if (draft) "png" else c("pdf", "svg", if (style == "bioinformatics") "tif" else "png")
    files <- list()
    w_in <- width/25.4
    h_in <- h*size_factor/25.4
    for (ext in types) {
        name <- paste0(key, ".", ext)
        f <- file.path(output, name)
        switch(ext,
            pdf = cairo_pdf(f, width = w_in, height = h_in, family = font, fallback_resolution = dpi),
            svg = svglite::svglite(f, width = w_in, height = h_in, system_fonts = list(sans = font)),
            png = ragg::agg_png(f, width = w_in, height = h_in, res = dpi, units = "in"),
            tif = ragg::agg_tiff(f, width = w_in, height = h_in, res = dpi, units = "in", compression = "lzw"))
        grid.newpage()
        draw_page()
        invisible(dev.off())
        files[[name]] <- sha(f)
    }
    index[[key]] <<- list(title = title, description = description, panels = panels, inputs = inputs,
                         files = files,
                         script = if (key == "mofa-levels") "workflow/R/publication_mofa.R" else "workflow/R/publication_panels.R",
                         renderer = switch(key, "linked-atlas" = "atlas_page", "mofa-levels" = "level_page", "cohort_page"),
                         width_mm = width,
                         height_mm = h * size_factor, dpi = dpi, profile = style, draft = draft, checks = checks)
    inputs <<- list()
    message(key, "  ", paste(types, collapse = "  "))
}

cohort_page <- function() {
    # Adapt De Zuani et al. Figure 1B and 1G-I. Each point or count represents
    # a different person. Denominators are patients with eligible primary tumours.
    pop <- table_in("00_cohort/canonical_cohort.tsv")
    clinical <- table_in("v113/patient_tracks.tsv")
    summary <- table_in("cohort/characteristics.tsv")
    pop <- pop[pop$eligible == "True", ]
    stopifnot(!anyDuplicated(pop$patient), !anyDuplicated(clinical$patient),
              setequal(pop$patient, clinical$patient))
    z <- clinical[match(pop$patient, clinical$patient), ]
    levels_x <- c("All three", "Incomplete")
    z$group <- factor(ifelse(pop$complete == "True", levels_x[1], levels_x[2]), levels = levels_x)
    z$stage <- factor(ifelse(is.na(z$stage), "Missing", z$stage), levels = c("I","II","III","IV","Missing"))
    stopifnot(!anyNA(z$stage), !anyNA(z$sex), all(z$sex %in% names(sex_col)))
    tab <- as.data.frame(table(group = z$group, stage = z$stage))
    counts <- summary[match(c("three_view", "incomplete"), summary$group), ]
    stopifnot(all(as.numeric(table(z$group)) == counts$n),
              all(tapply(z$sex == "Male", z$group, sum) == counts$male),
              all(tapply(is.na(z$age), z$group, sum) == counts$age_missing),
              all(tapply(z$age, z$group, median, na.rm = TRUE) == counts$age_median),
              all(tab$Freq == unlist(counts[c("stage_I", "stage_II", "stage_III",
                                               "stage_IV", "stage_missing")], use.names = FALSE)))
    meta <- data.frame(measure = c("ABSOLUTE purity", "Smoking exposure", "Diagnosis year",
                                   "DNA label", "Smoking status", "Age", "Overall survival", "Stage"))
    absent <- with(counts, rbind(n-absolute, pack_years_missing, year_dx_missing, n-dna, smoking_missing,
                                age_missing, n-valid_os, stage_missing))
    stopifnot(sum(counts$n) == nrow(z), all(absent >= 0), all(absent <= rep(counts$n, each = nrow(absent))))
    missing <- do.call(rbind, lapply(seq_len(nrow(counts)), function(i) {
        data.frame(y = rev(seq_len(nrow(meta))), measure = meta$measure, group = levels_x[i],
                   pct = absent[,i] / counts$n[i] * 100)
    }))
    available <- z[!is.na(z$age), ]
    # Jitter only the categorical coordinate. Keep every observed age unchanged.
    theme_pub <- theme_classic(base_size = pt(8), base_family = font) +
        theme(axis.text = element_text(colour = ink, size = pt(7.5)), axis.title = element_text(size = pt(8)),
              line = element_line(linewidth = if (style == "communications") .50 else .23),
              legend.position = "none", axis.ticks.length = unit(1.0, "mm"),
              plot.margin = margin(1.0, 1.35, 1, 1.0, "mm"))
    medians <- data.frame(x = seq_along(levels_x), y = counts$age_median)
    left <- ggplot(available, aes(group, age)) +
        geom_point(aes(colour = sex, shape = sex), size = 1.04, stroke = 0, alpha = .62,
                   position = position_jitter(width = .33, height = 0, seed = 116)) +
        geom_segment(data = medians, aes(x = x-.105, xend = x+.105, y = y, yend = y),
                     inherit.aes = FALSE, colour = "white", linewidth = .97) +
        geom_segment(data = medians, aes(x = x-.105, xend = x+.105, y = y, yend = y),
                     inherit.aes = FALSE, colour = ink, linewidth = .54) +
        scale_shape_manual(values = c(Female = 16, Male = 17)) + scale_colour_manual(values = sex_col) +
        scale_x_discrete(labels = paste0(levels_x, "\n(n = ", counts$n-counts$age_missing, ")")) +
        scale_y_continuous(breaks = seq(40, 90, 10)) + labs(x = NULL, y = "Age at diagnosis (years)") + theme_pub
    stage_col <- c(I = "#22557c", II = "#4997a0", III = "#e8ac55", IV = "#ae432b", Missing = "#cad1d7")
    right <- ggplot(tab, aes(group, Freq, fill = stage)) +
        geom_col(position = position_fill(reverse = TRUE), width = .56) +
        scale_fill_manual(values = stage_col) +
        scale_y_continuous(breaks = seq(0, 1, .25), labels = seq(0, 100, 25), expand = c(0, 0)) +
        scale_x_discrete(labels = paste0(levels_x, "\n(n = ", counts$n, ")")) +
        labs(x = NULL, y = "Patients (%)") + theme_pub
    frac <- 100*sweep(absent, 2, counts$n, "/")
    seg <- data.frame(y = rev(seq_len(nrow(meta))), x1 = frac[,1], x2 = frac[,2])
    # Stagger nearly equal proportions vertically, leaving their x values exact.
    close <- abs(seg$x2-seg$x1) < 1.3
    seg$y1 <- seg$y + .112*close
    seg$y2 <- seg$y - .112*close
    missing$y <- c(seg$y1, seg$y2)
    coverage <- c("All three" = "#007869", Incomplete = "#86579d")
    # Keep the numerator and denominator at the exact same y level as the label.
    # Text lives outside the panel. Its x position scales with the panel width.
    numbers <- do.call(rbind, lapply(1:2, function(i) {
        data.frame(y = seg$y, pos = c(56.8, 68.3)[i],
                   label = paste0(absent[, i], "/", counts$n[i]))
    }))
    bottom <- ggplot(missing, aes(pct, y)) +
        geom_segment(data = seg, aes(x = x1, xend = x2, y = y1, yend = y2), linewidth = if (style == "communications") .50 else .4,
                     colour = "#9ca6ad") +
        geom_point(aes(shape = group, colour = group), size = 1.73, stroke = 0) +
        scale_shape_manual(values = c("All three" = 16, Incomplete = 18)) +
        scale_colour_manual(values = coverage) +
        scale_y_continuous(breaks = seg$y, labels = meta$measure, expand = c(0, 0)) +
        geom_text(data = numbers, aes(x = pos, y = y, label = label), inherit.aes = FALSE,
                  family = font, size = pt(7.4), size.unit = "pt", colour = ink) +
        geom_text(data = data.frame(pos = c(56.8, 68.3), group = levels_x),
                  aes(x = pos, label = group), y = 8.76, inherit.aes = FALSE,
                  family = font, size = pt(7.35), size.unit = "pt", fontface = "bold", colour = ink) +
        scale_x_continuous(breaks = seq(0, 50, 10), expand = c(0, 0)) +
        coord_cartesian(xlim = c(-1.3, 51), ylim = c(.5, 8.5), clip = "off", expand = FALSE) +
        labs(y = NULL, x = "Patients without a usable value (%)") + theme_pub +
        theme(axis.ticks.y = element_blank(), axis.line.y = element_blank(),
              panel.grid.major.x = element_line(linewidth = if (style == "communications") .50 else .18,
                                                colour = "#d9dfe1"))
    draw_page <- function() {
        heading(1, 3.4, "a", "Age by molecular coverage")
        heading(80, 3.4, "b", "Stage at diagnosis")
        for (i in 1:2) {
            x <- 21+(i-1)*21
            grid.points(mm(x), unit(1, "npc")-mm(10), pch = c(16, 17)[i],
                        size = mm(2.3), gp = gpar(col = sex_col[i]))
            txt(x+2, 10, names(sex_col)[i], 7.5)
            x <- 86+(i-1)*25
            grid.points(mm(x), unit(1, "npc")-mm(75), pch = c(16, 18)[i],
                        size = mm(2.45), gp = gpar(col = coverage[i]))
            txt(x+2, 75, names(coverage)[i], 7.5)
        }
        for (j in 1:5) swatch(88+(j-1)*11.5, 10, stage_col[j], names(stage_col)[j])
        put_plot(left, 0, 14, 73, 54)
        put_plot(right, 79, 14, 75, 54)
        heading(1, 75, "c", "Unavailable values by molecular coverage")
        put_plot(bottom, 0, 80, 116, 49.5)
    }
    emit("clinical-coverage", 131, draw_page, "Clinical measurements by availability of the three molecular assays",
         paste("There are 339 tumours with all three views and 155 with fewer assays.",
               "Nine ages and four stages are missing. ABSOLUTE estimates are unavailable for 164 of 339",
               "complete tumours and 8 of 155 incomplete tumours."),
         c("a Age by molecular coverage", "b Stage at diagnosis", "c Unavailable values by molecular coverage"),
         list(n = counts$n, age_observed = nrow(available), median_age = counts$age_median,
              stage_counts = tab$Freq, absent = unname(absent), variables = meta$measure))
}


stripe <- function(x, y, w, h, fill) {
    n <- length(fill)
    grid.rect(mm(x+w*(seq_len(n)-.5)/n), unit(1, "npc")-mm(y+h/2), mm(w/n), mm(h),
              gp = gpar(fill = fill, col = NA))
}
ramp <- function(x, y, name, limits, colour) {
    txt(x, y+1, name, 7.4)
    start <- x+16.2
    stripe(start, y, 26, 2.2, colour(seq(limits[1], limits[3], length.out = 128)))
    for (j in 1:3) {
        zz <- format(limits[j], trim = TRUE)
        txt(start+(j-1)*13, y+4.65, sub("-", "−", zz), 7.05, "centre")
    }
}
rect_port <- function(ht, x, top, w, h) {
    pushViewport(viewport(x = mm(x), y = unit(1, "npc")-mm(top), width = mm(w), height = mm(h),
                          just = c("left", "top")))
    result <- draw(ht, newpage = FALSE, background = if (style == "communications") NA else "white",
                   show_heatmap_legend = FALSE, show_annotation_legend = FALSE,
                   padding = unit(rep(0, 4), "mm"))
    popViewport()
    stopifnot(identical(as.integer(unlist(column_order(result))), seq_len(476L)))
}
atlas_page <- function() {
    lab <- table_in("nrf2_labels.tsv")
    meta <- table_in("v113/patient_tracks.tsv")
    z <- table_in("nrf2_target_z.tsv")
    panel <- table_in("nrf2_target_score.tsv")
    for (t in list(lab, meta, z, panel)) stopifnot(!anyDuplicated(t$patient))
    lab <- lab[lab$profiled == "True", ]
    ids <- lab$patient
    stopifnot(setequal(ids, z$patient), setequal(ids, panel$patient), all(ids %in% meta$patient))
    meta <- meta[match(ids, meta$patient), ]
    stopifnot(identical(meta$nrf2_altered, lab$nrf2_altered) ||
              isTRUE(all.equal(meta$nrf2_altered, lab$nrf2_altered)))
    ii <- order(match(meta$subtype, names(sub_col)), -lab$nrf2_altered, -meta$ESTIMATE, ids, method = "radix")
    lab <- lab[ii, ]
    meta <- meta[ii, ]
    gene <- c("NFE2L2", "KEAP1", "CUL3")
    ids <- lab$patient
    rna <- t(as.matrix(z[match(ids, z$patient), -1]))
    score <- panel$score[match(ids, panel$patient)]
    stopifnot(all(dim(rna) == c(19L, 476L)), max(abs(score-colMeans(rna))) < 1e-10,
              max(abs(rna)) < 4.2, max(abs(score)) < 1.8, all(meta$ESTIMATE >= 0 & meta$ESTIMATE <= 1))
    row_ids <- seq_len(nrow(rna))
    n <- length(ids)
    blocks <- rle(meta$subtype)
    stopifnot(identical(blocks$values, names(sub_col)))
    counts <- table(factor(meta$subtype, levels = names(sub_col)), lab$nrf2_altered)
    pal <- c(Missense = "#008371", InFrame = "#c18119", Truncating = "#24262b", Splice = "#9254a2",
             AMP = "#be3528", DEL = "#27559a")
    key <- c(Missense_Mutation = "Missense", In_Frame_Del = "InFrame", Nonsense_Mutation = "Truncating",
             Frame_Shift_Del = "Truncating", Frame_Shift_Ins = "Truncating", Splice_Site = "Splice")
    type_matrix <- function(g) {
        classes <- lab[[paste0(g, "_mut")]]
        copy <- lab[[paste0(g, "_cna")]]
        events <- lapply(strsplit(ifelse(is.na(classes), "", classes), ";", fixed = TRUE), function(cl) {
            stopifnot(all(cl %in% names(key)))
            unique(key[cl])
        })
        stopifnot(all(na.omit(copy) %in% if (g == "NFE2L2") "AMP" else "DEL"))
        vapply(seq_len(n), function(j) {
            ev <- events[[j]]
            if (!is.na(copy[j])) ev <- c(ev, copy[j])
            paste(ev, collapse = ";")
        }, character(1))
    }
    cells <- t(vapply(gene, type_matrix, character(n)))
    positive <- colSums(cells != "") > 0
    stopifnot(all(positive == lab$nrf2_altered), sum(positive) == 145,
              all(rowSums(cells != "") == c(87, 47, 28)))
    # Vectorised callbacks draw every co-occurrence separately. Give the
    # within-cell pairs their own geometry before adding the copy strip.
    normalise_cell <- function(v) {
        events <- strsplit(v, ";", fixed = TRUE)[[1]]
        classes <- intersect(names(pal)[1:4], events)
        tag <- if (length(classes)) paste(classes, collapse = "+") else NULL
        paste(c(tag, intersect(names(pal)[5:6], events)), collapse = ";")
    }
    cells[] <- vapply(cells, normalise_cell, character(1))
    glyphs <- unique(unlist(strsplit(as.vector(cells), ";", fixed = TRUE)))
    callback <- function(tag) {
        parts <- strsplit(tag, "+", fixed = TRUE)[[1]]
        stopifnot(all(parts %in% names(pal)))
        function(x, y, w, h) {
            if (tag %in% c("AMP", "DEL")) {
                grid.rect(x, y-h*.345, w, h*.25, gp = gpar(fill = pal[tag], col = NA))
            } else {
                for (j in seq_along(parts)) {
                    grid.rect(x, y+h*(.47-.65*(j-.5)/length(parts)), w, h*.65/length(parts),
                              gp = gpar(fill = pal[parts[j]], col = NA))
                }
            }
        }
    }
    layers <- c(list(background = function(x, y, w, h) {
        grid.rect(x, y, w, h*.94, gp = gpar(fill = "#eceff0", col = NA))
    }), setNames(lapply(glyphs, callback), glyphs))
    layer_colours <- setNames(vapply(glyphs, function(m) pal[strsplit(m, "+", fixed = TRUE)[[1]][1]],
                                     character(1)), glyphs)
    stopifnot(sum(grepl("+", cells, fixed = TRUE)) == 4L,
              sum(grepl(";", cells, fixed = TRUE)) == 3L)
    signed_col <- function(lim) circlize::colorRamp2(seq(-lim, lim, length.out = 7),
           c("#163f72","#5898be","#c5e0ec","#fbfaf6","#f9d1af","#dc714d","#9d2227"), space = "RGB")
    purity <- circlize::colorRamp2(c(0,.5,1), c("#f3f6f7","#499fa2","#142748"), space = "RGB")
    left <- 17.5
    span <- 135.9
    split <- factor(meta$subtype, levels = names(sub_col))
    gap <- .76
    usable <- span - (length(blocks$lengths)-1)*gap
    lens <- usable*blocks$lengths/n
    starts <- left+c(0, head(cumsum(lens+gap), -1))
    groups <- split.default(seq_len(n), split)
    track <- function(y, h, cols) {
        for (i in seq_along(groups)) stripe(starts[i], y, lens[i], h, cols[groups[[i]]])
    }
    draw_page <- function() {
        ht <- suppressMessages(oncoPrint(
            cells, name = "Events", get_type = function(v) strsplit(v, ";", fixed = TRUE)[[1]],
            alter_fun = layers, alter_fun_is_vectorized = TRUE, col = layer_colours,
            column_split = split, column_gap = mm(gap), column_title = NULL, cluster_column_slices = FALSE,
            row_order = 1:3, column_order = seq_len(n), remove_empty_columns = FALSE,
            show_row_names = FALSE, show_column_names = FALSE, show_pct = FALSE,
            top_annotation = NULL, right_annotation = NULL, show_heatmap_legend = FALSE))
        heading(1, 3.2, "a", "Sequence and copy-number changes in 476 tumours")
        txt(154, 3.2, "145 altered, 331 reference", 7.7, "right")
        centers <- starts + lens/2
        for (i in seq_along(centers)) {
            txt(centers[i], 9.1, blocks$values[i], 7.35, "centre", "bold")
            txt(centers[i], 13.2, paste0("(", blocks$lengths[i], ")"), 7.1, "centre")
        }
        track(15.7, 2.1, sub_col[meta$subtype])
        txt(left-1.6, 16.7, "Subtype", 7.25, "right")
        rect_port(ht, left, 18.4, span, 17.1)
        for (j in 1:3) txt(left-1.6, 18.4+(j-.5)*5.7, gene[j], 7.5, "right", "italic")
        track(36, 3.4, dcol[1L+positive])
        txt(left-1.6, 37.7, "DNA", 7.35, "right")
        track(40, 3.4, purity(meta$ESTIMATE))
        txt(left-1.6, 41.7, "Purity", 7.35, "right")
        lab_name <- c("Missense", "In-frame deletion", "Truncating", "Splice site", "Amplification", "Deep deletion")
        for (j in 1:6) swatch(c(3, 25, 55, 79, 99.5, 126)[j], 48, pal[j], lab_name[j])
        swatch(3, 54, dcol[2], "Altered DNA")
        swatch(28.5, 54, dcol[1], "Reference DNA")
        txt(154, 54, "Lower strip in each gene row shows copy number", 7.35, "right")
        heading(1, 60.1, "b", "Expression of the 19-gene panel")
        txt(154, 60.1, "Tumour order follows the DNA map", 7.5, "right")
        expr <- Heatmap(rna, name = "Gene z", col = signed_col(4.2), show_row_names = FALSE,
                        show_column_names = FALSE, cluster_rows = FALSE, cluster_columns = FALSE,
                        row_order = row_ids, column_order = seq_len(n), show_heatmap_legend = FALSE,
                        column_split = split, column_gap = mm(gap), column_title = NULL, cluster_column_slices = FALSE,
                        use_raster = FALSE)
        rect_port(expr, left, 64.5, span, 58.9)
        for (j in row_ids) txt(left-1.6, 64.5+(j-.5)*3.1, rownames(rna)[j], 7.25, "right", "italic")
        for (i in c(3,6,11,16)) {
            grid.lines(mm(c(left, left+span)), unit(1, "npc")-mm(rep(64.5+i*3.1, 2)),
                       gp = gpar(col = "white", lwd = stroke))
        }
        track(124.3, 3.5, signed_col(1.8)(score))
        txt(left-1.6, 126, "Score", 7.35, "right")
        ramp(3.2, 132.7, "Purity", c(0,.5,1), purity)
        ramp(55, 132.7, "Gene z", c(-4.2,0,4.2), signed_col(4.2))
        ramp(107, 132.7, "Score", c(-1.8,0,1.8), signed_col(1.8))
    }
    emit("linked-atlas", 141, draw_page, "DNA events and expression on the same tumour axis",
         paste("Both matrices show all 476 profiled tumours. The subtype and DNA tracks put",
               "target expression in the context of alteration category and RNA-derived purity."),
         c("a Sequence and copy-number changes", "b Expression of the 19-gene panel"),
         list(positive = sum(positive), altered_by_subtype = counts[,2], gene_counts = rowSums(cells != ""),
              reference_by_subtype = counts[,1], z_range = range(rna), score_range = range(score)))
}
source(file.path(root, "workflow/R/publication_mofa.R"))
cohort_page()
atlas_page()
level_page()
jsonlite::write_json(index, file.path(output, "figure_index.json"), auto_unbox = TRUE, pretty = TRUE, digits = 12)
