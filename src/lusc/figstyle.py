"""Shared publication figure style for the LUSC multi-omics thesis figures.

Conventions follow current practice in the computational-cancer-biology journals
(Nature Cancer, Cancer Discovery, Nucleic Acids Research, Briefings in
Bioinformatics): figures are drawn at true column width rather than shrunk to fit,
type has a floor of ~5.5 pt at final size, the categorical palette is the
Okabe-Ito colour-vision-safe set, series are direct-labelled in preference to
legend boxes, distributions are shown as raw points with a median rule rather than
as bars, and the vector PDF is the primary output.

An entity keeps the same colour in every figure of the thesis.
"""
from __future__ import annotations
import os
import numpy as np
import matplotlib as mpl
import matplotlib.pyplot as plt

# ---- physical sizes ---------------------------------------------------------
MM = 1 / 25.4
W1 = 89 * MM          # single column
W15 = 136 * MM        # 1.5 column
W2 = 183 * MM         # double column

BASE, SMALL, TICK = 8.0, 7.0, 6.0
GREY = "#4D4D4D"
LIGHT = "#C8C8C8"
FAINT = "#E8E8E8"

# ---- Okabe-Ito categorical palette -----------------------------------------
OI = {"blue": "#0072B2", "orange": "#E69F00", "green": "#009E73",
      "sky": "#56B4E9", "vermillion": "#D55E00", "purple": "#CC79A7",
      "yellow": "#F0E442", "black": "#000000"}

TISSUE = {"Tumour": OI["vermillion"], "Normal": OI["blue"]}
LAYER = {"RNA": OI["blue"], "Methylation": OI["orange"], "miRNA": OI["purple"],
         "Clinical": GREY, "Expression": OI["blue"]}
DIRECTION = {"Up": OI["vermillion"], "Down": OI["blue"], "ns": LIGHT}
METH_DIR = {"Hyper": OI["vermillion"], "Hypo": OI["blue"]}
SUBTYPE = {"S1": OI["blue"], "S2": OI["vermillion"], "S3": OI["green"], "S4": OI["purple"]}
LUSC = {"Classical": OI["orange"], "Basal": OI["vermillion"],
        "Secretory": OI["green"], "Primitive": OI["purple"]}
MODEL = {"MOGONET": OI["vermillion"], "MO-GAT": OI["orange"], "MO-VAE": OI["purple"],
         "Elastic net": OI["blue"], "Random forest": OI["sky"],
         "Gradient boosting": OI["green"], "MOFA + logistic": GREY}
SEQ = "viridis"
SEQ_R = "magma_r"
DIV = "RdBu_r"


def apply_style(sizes=(BASE, SMALL, TICK)):
    b, s, t = sizes
    mpl.rcParams.update({
        "figure.dpi": 150, "savefig.dpi": 400, "savefig.bbox": "tight",
        "savefig.pad_inches": 0.02, "figure.facecolor": "white",
        "font.family": "sans-serif",
        "font.sans-serif": ["Arial", "Helvetica", "DejaVu Sans"],
        "font.size": b, "axes.titlesize": b, "axes.labelsize": b,
        "legend.fontsize": s, "xtick.labelsize": t, "ytick.labelsize": t,
        "axes.titleweight": "normal", "axes.titlelocation": "left",
        "axes.titlepad": 5.0, "axes.labelpad": 3.8,
        "axes.spines.top": False, "axes.spines.right": False,
        "axes.edgecolor": "black", "axes.linewidth": 0.6,
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 2.4, "ytick.major.size": 2.4,
        "xtick.minor.size": 1.3, "ytick.minor.size": 1.3,
        "xtick.major.width": 0.6, "ytick.major.width": 0.6,
        "xtick.color": "black", "ytick.color": "black",
        "axes.labelcolor": "black", "text.color": "black",
        "legend.frameon": False, "legend.handlelength": 1.1,
        "legend.handletextpad": 0.45, "legend.columnspacing": 1.0,
        "legend.borderaxespad": 0.15, "legend.labelspacing": 0.25,
        "lines.linewidth": 1.1, "lines.markersize": 3.2,
        "grid.color": FAINT, "grid.linewidth": 0.45,
        "errorbar.capsize": 1.8, "patch.linewidth": 0.5,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
    })


# ---- panel primitives -------------------------------------------------------
def strip_with_median(ax, groups, colors, width=0.30, jitter=0.075, size=3.0,
                      alpha=0.45, seed=0, median_lw=1.9):
    """Raw points with a median rule, the default for categorical x numeric."""
    rng = np.random.default_rng(seed)
    for i, (name, v) in enumerate(groups.items()):
        v = np.asarray(v, float)
        v = v[np.isfinite(v)]
        if len(v) == 0:
            continue
        c = colors[name] if isinstance(colors, dict) else colors[i]
        ax.scatter(rng.normal(i, jitter, len(v)), v, s=size, c=c, alpha=alpha,
                   linewidths=0, rasterized=len(v) > 800)
        ax.plot([i - width, i + width], [np.median(v)] * 2, lw=median_lw,
                color=c, solid_capstyle="butt", zorder=5)
    ax.set_xticks(range(len(groups)))
    ax.set_xticklabels(list(groups), fontsize=TICK)


def end_of_line_labels(ax, series, colors, x_frac=1.01, fontsize=None):
    """Direct-label each series at the right end of its line (no legend box)."""
    for name, (x, y) in series.items():
        ax.text(x[-1] + (max(x) - min(x)) * (x_frac - 1.0), y[-1], f" {name}",
                color=colors[name] if isinstance(colors, dict) else colors,
                fontsize=fontsize or SMALL, va="center", ha="left")


def n_annotation(ax, text, loc="upper right", pad=0.015, fontsize=None):
    """State n / unit of replication inside the panel (figure-style 1.5)."""
    xy = {"upper right": (1 - pad, 1 - pad, "right", "top"),
          "upper left": (pad, 1 - pad, "left", "top"),
          "lower right": (1 - pad, pad, "right", "bottom"),
          "lower left": (pad, pad, "left", "bottom")}[loc]
    ax.text(xy[0], xy[1], text, transform=ax.transAxes, ha=xy[2], va=xy[3],
            fontsize=fontsize or TICK, linespacing=1.45)


def panel_letter(ax, letter, dx=-0.085, dy=1.06, size=None):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=size or (BASE + 2),
            fontweight="bold", va="top", ha="left")


def figure_letter(fig, letter, x=0.005, y=0.995, size=None):
    fig.text(x, y, letter, fontsize=size or (BASE + 2), fontweight="bold",
             va="top", ha="left")


def log_axis(ax, which="x", ticks=(0.5, 1, 2, 4)):
    """Log axis with human-readable ticks and no minor labels (figure-style 3.3)."""
    from matplotlib.ticker import NullFormatter
    a = ax.xaxis if which == "x" else ax.yaxis
    (ax.set_xscale if which == "x" else ax.set_yscale)("log")
    (ax.set_xticks if which == "x" else ax.set_yticks)(list(ticks))
    lbl = [("%g" % t) for t in ticks]
    (ax.set_xticklabels if which == "x" else ax.set_yticklabels)(lbl, fontsize=TICK)
    a.set_minor_formatter(NullFormatter())


def colorbar(fig, im, ax, label, fraction=0.030, pad=0.015, ticks=None):
    cb = fig.colorbar(im, ax=ax, fraction=fraction, pad=pad, ticks=ticks)
    cb.set_label(label, fontsize=TICK)
    cb.ax.tick_params(labelsize=TICK, length=1.8, width=0.5)
    cb.outline.set_linewidth(0.4)
    return cb


def inset_colorbar(fig, im, ax, label, rect=(1.015, 0.0, 0.020, 0.30), ticks=None):
    """Colour bar pinned inside the axes' own coordinate frame.

    Unlike fig.colorbar(..., ax=ax), this survives tight_layout on a gridspec: the
    bar cannot drift into a neighbouring panel because its position is expressed
    in the host axes' transform.
    """
    cax = ax.inset_axes(rect)
    cb = fig.colorbar(im, cax=cax, ticks=ticks)
    cb.set_label(label, fontsize=TICK)
    cb.ax.tick_params(labelsize=TICK, length=1.8, width=0.5)
    cb.outline.set_linewidth(0.4)
    return cb


def embed_axes(ax, xlab="PC1", ylab="PC2"):
    """Dimensionality-reduction convention: no ticks, corner arrow pair."""
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ("left", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.annotate("", xy=(0.17, 0.02), xytext=(0.02, 0.02), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="->", lw=0.8, color=GREY))
    ax.annotate("", xy=(0.02, 0.17), xytext=(0.02, 0.02), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="->", lw=0.8, color=GREY))
    ax.text(0.19, 0.02, xlab, transform=ax.transAxes, fontsize=TICK, color=GREY,
            va="center", ha="left")
    ax.text(0.02, 0.19, ylab, transform=ax.transAxes, fontsize=TICK, color=GREY,
            va="bottom", ha="left", rotation=90)


def save(fig, stem, outdir, also_pdf=True, thesis_dir=None):
    """Write the vector PDF (the deliverable) and a PNG preview."""
    os.makedirs(outdir, exist_ok=True)
    paths = []
    if also_pdf:
        pdf = os.path.join(outdir, stem + ".pdf")
        fig.savefig(pdf)
        paths.append(pdf)
    png = os.path.join(outdir, stem + ".png")
    fig.savefig(png)
    paths.append(png)
    if thesis_dir:
        os.makedirs(thesis_dir, exist_ok=True)
        for p in paths:
            import shutil
            shutil.copy2(p, os.path.join(thesis_dir, os.path.basename(p)))
    return paths


def bbox_report(fig):
    """Geometric overlap check (figure-style §9.1). Returns list of offending pairs."""
    r = fig.canvas.get_renderer()
    texts = [(t, t.get_window_extent(r)) for t in fig.findobj(mpl.text.Text)
             if t.get_text().strip() and t.get_visible()]
    spines = [(s, s.get_window_extent(r)) for ax in fig.axes
              for s in ax.spines.values() if s.get_visible()]
    tickl = {ax: set(ax.get_xticklabels(which="both") + ax.get_yticklabels(which="both"))
             for ax in fig.axes}
    out = [(a.get_text(), b.get_text()) for i, (a, ba) in enumerate(texts)
           for b, bb in texts[i + 1:] if ba.overlaps(bb)]
    out += [(t.get_text(), "spine") for t, bt in texts for s, bs in spines
            if bt.overlaps(bs) and t not in tickl.get(s.axes, set())]
    return out


# Artboard measurements use mm throughout. No tight crop or global rescaling
# of individual panels. The SVG keeps text editable. The PDF embeds TrueType.
ARTBOARDS = {"thesis": (155, 600), "nature": (183, 600),
             "science": (184, 600), "bioinformatics": (178, 1200)}


def article_style(profile="thesis"):
    width, dpi = ARTBOARDS[profile]
    apply_style((8.5, 7.6, 7.4))
    mpl.rcParams.update({
        "figure.dpi": 120, "savefig.dpi": dpi, "savefig.bbox": None,
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "svg.hashsalt": "lusc-v116", "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
        "mathtext.fontset": "dejavusans", "axes.edgecolor": "#677889",
        "axes.labelcolor": "#162e44", "axes.labelpad": 2.8,
        "text.color": "#162e44", "axes.linewidth": .65,
        "xtick.color": "#253d53", "ytick.color": "#253d53",
        "xtick.major.pad": 2.3, "ytick.major.pad": 2.3,
        "grid.color": "#d9e2e8", "grid.linewidth": .5,
        "legend.handlelength": 1.65, "axes.axisbelow": True,
    })
    return width, dpi


def artboard_report(fig, tolerance_pt=.5):
    """Report out-of-bounds text and label collisions on the final artboard."""
    from itertools import combinations
    fig.canvas.draw()
    renderer = fig.canvas.get_renderer()
    tolerance = tolerance_pt * fig.dpi / 72
    labels = []
    issues = []
    # Matplotlib constructs surplus tick labels outside the current view.
    # Only labels actually drawn by the axis can overlap printed content.
    excluded = set()
    for ax in fig.axes:
        for axis in (ax.xaxis, ax.yaxis):
            lim = sorted(axis.get_view_interval())
            for tick in axis.get_major_ticks() + axis.get_minor_ticks():
                if (not ax.axison or not axis.get_visible() or
                        not lim[0] - 1e-10 <= tick.get_loc() <= lim[1] + 1e-10):
                    excluded.update([tick.label1, tick.label2])
    for item in fig.findobj(mpl.text.Text):
        if item in excluded:
            continue
        if not item.get_visible() or not item.get_text().strip():
            continue
        if item.axes is not None and not item.axes.get_visible():
            continue
        box = item.get_window_extent(renderer)
        if box.width < 1 or box.height < 1:
            continue
        # Hidden tick labels in a suppressed axis do not print.
        if box.x0 == 0 and box.y0 == 0 and not item.get_position()[0]:
            continue
        if (box.x0 < -tolerance or box.x1 > fig.bbox.width + tolerance or
                box.y0 < -tolerance or box.y1 > fig.bbox.height + tolerance):
            issues.append(["edge", item.get_text()])
        labels.append((item.get_text(), box))
    for (a, u), (b, v) in combinations(labels, 2):
        if (min(u.x1, v.x1) - max(u.x0, v.x0) > tolerance and
                min(u.y1, v.y1) - max(u.y0, v.y0) > tolerance):
            issues.append(["overlap", a, b])
    return issues


# The publication edition adjusts the actual artists for each physical width.
# The historical profile and its geometry above stay reproducible.
PRINT_PROFILES = {
    # width in mm, raster dpi, text scale, upper bound on text in points, panel pt
    "thesis": (155, 600, 1.0, 10.0, 10.0),
    "nature": (183, 600, .83, 7.0, 7.0),
    "communications": (180, 600, .97, 8.5, 8.5),
    "science": (184, 600, .94, 8.5, 8.5),
    "bioinformatics": (178, 1200, 1.0, 9.0, 9.0),
}


def journal_style(profile="thesis"):
    """Local printing context for the publication renderer."""
    _, dpi, scale, cap, _ = PRINT_PROFILES[profile]
    line_width = 1.0 if profile == "communications" else .62
    return mpl.rc_context(rc={
        "figure.dpi": 240, "savefig.dpi": dpi, "savefig.bbox": None,
        "figure.facecolor": "white", "axes.facecolor": "white",
        "savefig.facecolor": "white", "savefig.transparent": False,
        "font.family": "sans-serif", "font.sans-serif": ["Liberation Sans", "DejaVu Sans"],
        "font.size": min(8.1 * scale, cap), "text.color": "#171b20",
        "pdf.fonttype": 42, "ps.fonttype": 42, "svg.fonttype": "none",
        "svg.hashsalt": "lusc-publication", "mathtext.fontset": "dejavusans",
        "axes.linewidth": line_width, "axes.edgecolor": "#30353a",
        "axes.labelsize": min(8.0 * scale, cap), "axes.labelcolor": "#171b20",
        "axes.labelpad": 2.4, "axes.spines.top": False, "axes.spines.right": False,
        "axes.axisbelow": True, "axes.grid": False,
        "axes.titleweight": "normal", "axes.titlesize": min(8.2 * scale, cap),
        "lines.linewidth": 1.03, "lines.solid_capstyle": "round",
        "lines.solid_joinstyle": "round", "patch.linewidth": .52,
        "legend.frameon": False, "legend.fontsize": 7.45 * scale,
        "legend.handlelength": 1.35, "legend.columnspacing": 1.3,
        "legend.handletextpad": .42, "legend.labelspacing": .42,
        "legend.borderaxespad": .3, "legend.borderpad": .12,
        "grid.linewidth": .42, "grid.color": "#dfe3e6", "grid.linestyle": "-",
        "xtick.labelsize": 7.3 * scale, "ytick.labelsize": 7.3 * scale,
        "xtick.color": "#202427", "ytick.color": "#202427",
        "xtick.direction": "out", "ytick.direction": "out",
        "xtick.major.size": 2.5, "ytick.major.size": 2.5,
        "xtick.major.pad": 2.0, "ytick.major.pad": 2.0,
        "xtick.major.width": line_width, "ytick.major.width": line_width,
        "axes.unicode_minus": True, "path.simplify": False,
    })
