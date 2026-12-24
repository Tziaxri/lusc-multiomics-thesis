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
import matplotlib.font_manager  # noqa: F401  (mpl.font_manager)
import matplotlib.pyplot as plt

# ---- physical sizes ---------------------------------------------------------
MM = 1 / 25.4
W1 = 89 * MM          # single column
W15 = 136 * MM        # 1.5 column
W2 = 183 * MM         # double column
WTEXT = 160 * MM      # text width of the thesis page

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
        "font.sans-serif": ["Arial", "Liberation Sans", "Helvetica", "DejaVu Sans"],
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


# ---- thesis pages (v11.9) ----------------------------------------------------
def thesis_figure(height):
    """Figure at the thesis text width, saved uncropped, so type prints at its nominal size.

    Returns the figure and box(x, y, w, h), which adds axes from inches measured from the top left corner.
    """
    have = {f.name for f in mpl.font_manager.fontManager.ttflist}
    face = next((f for f in mpl.rcParams["font.sans-serif"] if f in have), "DejaVu Sans")
    mpl.rcParams.update({"savefig.bbox": "standard", "mathtext.fontset": "custom", "mathtext.rm": face,
                         "mathtext.it": f"{face}:italic", "mathtext.sf": f"{face}:italic", "mathtext.bf": f"{face}:bold"})
    fig = plt.figure(figsize=(WTEXT, height))

    def box(x, y, w, h, **k):
        return fig.add_axes((x / WTEXT, 1 - (y + h) / height, w / WTEXT, h / height), **k)
    return fig, box


def panel_letters(fig, panels):
    """Bold letters level with the top of each panel title; panels = [(axes, letter, x in inches from the left)]."""
    fig.canvas.draw(); r = fig.canvas.get_renderer(); inv = fig.transFigure.inverted()
    for ax, letter, x in panels:
        top = ax._left_title.get_window_extent(r).transformed(inv).y1
        fig.text(x / fig.get_figwidth(), top + 0.001, letter, fontsize=9.5, fontweight="bold", va="top", ha="left")


def gene(symbol):
    """Gene symbol in italics inside upright text (the sf slot is italic here, because mathtext keeps digits upright in \\it)."""
    return f"$\\mathsf{{{symbol}}}$"


def signed(text):
    """Typographic minus sign for numbers formatted in Python."""
    return str(text).replace("-", "\u2212")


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


def embed_axes(ax, xlab="PC1", ylab="PC2"):
    """Dimensionality-reduction convention: no ticks, corner arrow pair."""
    ax.set_xticks([]); ax.set_yticks([])
    for sp in ("left", "bottom"):
        ax.spines[sp].set_visible(False)
    ax.annotate("", xy=(0.17, 0.02), xytext=(0.02, 0.02), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="->", lw=0.7, color="black"))
    ax.annotate("", xy=(0.02, 0.17), xytext=(0.02, 0.02), xycoords="axes fraction",
                arrowprops=dict(arrowstyle="->", lw=0.7, color="black"))
    ax.text(0.185, 0.02, xlab, transform=ax.transAxes, fontsize=TICK, va="center", ha="left")
    ax.text(0.02, 0.185, ylab, transform=ax.transAxes, fontsize=TICK, va="bottom",
            ha="left", rotation=90)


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


def panel_letter(ax, letter, dx=-0.085, dy=1.06, size=None):
    ax.text(dx, dy, letter, transform=ax.transAxes, fontsize=size or (BASE + 2),
            fontweight="bold", va="top", ha="left")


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
