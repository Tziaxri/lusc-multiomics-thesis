"""Physical layout, input recording and export for the v11.6 figures."""
from hashlib import sha256
from pathlib import Path
import inspect
import json
import numpy as np
import pandas as pd
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D
from matplotlib.patches import Rectangle, FancyArrowPatch, Circle
from matplotlib.colors import LinearSegmentedColormap
from lusc.figstyle import article_style, artboard_report, MM

INK, GREY, PALE, LINE = "#142e43", "#465f71", "#eff4f7", "#c5d3dc"
BLUE, RED, TEAL, VIOLET, GOLD = "#006ba6", "#bb4312", "#007b6b", "#7d4e9b", "#ac7000"
UP, DOWN, POS, REF = RED, BLUE, RED, BLUE
SUB = {"Classical": "#bd7c00", "Basal": "#c4491b", "Secretory": "#007d70", "Primitive": "#8f5899"}
SHAPE = ["o", "^", "s", "D"]
DIV = LinearSegmentedColormap.from_list("paired", [BLUE, "#fbfcfc", RED])
SEQ = LinearSegmentedColormap.from_list("sequential", ["#f3f6f7", "#70bcb4", "#005456"])


def digest(file):
    with open(file, "rb") as stream:
        return sha256(stream.read()).hexdigest()


def qfmt(value):
    if not np.isfinite(value):
        return "—"
    if value < .001:
        return "<0.001"
    return f"{value:.3f}"


def fnum(s):
    return s.replace("Factor", "F")


class Book:
    """Track all source tables read between successive exports, by SHA-256."""

    def __init__(self, base, out, profile="thesis", draft=False):
        self.base, self.out = Path(base), Path(out)
        self.out.mkdir(parents=True, exist_ok=True)
        self.width, self.dpi = article_style(profile)
        self.profile, self.draft = profile, draft
        self.records, self.inputs = {}, {}

    def table(self, name, **kwargs):
        path = self.base / name
        self.inputs[name] = digest(path)
        if path.suffix == ".csv":
            return pd.read_csv(path, **kwargs)
        return pd.read_table(path, **kwargs)

    def start(self, key, height):
        return Page(self, key, height)

    def finish(self):
        if not self.records or self.inputs:
            raise RuntimeError("No outputs or tables left without a figure")
        (self.out / "figure_index.json").write_text(json.dumps(self.records, indent=2, ensure_ascii=False) + "\n")


class Page:
    """Use a 155 mm grid from the top left. The print width is a profile setting."""

    def __init__(self, book, key, height):
        self.book, self.key, self.h = book, key, height
        self.scale = book.width / 155
        self.fig = plt.figure(figsize=(book.width * MM, height * self.scale * MM))
        self.board = self.axes(0, 0, 155, height)
        self.board.set(xlim=(0, 155), ylim=(height, 0))
        self.board.set_axis_off()
        self.board.set_xticks([])
        self.board.set_yticks([])
        self.panels = []

    def axes(self, x, y, w, h):
        return self.fig.add_axes([x / 155, 1 - (y+h) / self.h, w / 155, h / self.h])

    def label(self, x, y, s, size=8.3, col=INK, bold=False, ha="left", **kw):
        return self.board.text(x, y, s, va="center", ha=ha, color=col, size=size,
                               weight="bold" if bold else "regular", **kw)

    def head(self, x, y, letter, title):
        self.panels.append(str(letter) + " " + title)
        self.label(x, y, letter, 10.1, TEAL, True)
        self.label(x + 5.2, y, title, 9.0, INK, True)

    def line(self, x, y, x1, y1, color=LINE, lw=.7, **kw):
        self.board.plot([x, x1], [y, y1], c=color, lw=lw, solid_capstyle="butt", **kw)

    def arrow(self, x, y, xx, yy, color=GREY, lw=1.1, **kw):
        self.board.add_patch(FancyArrowPatch((x, y), (xx, yy), arrowstyle="-|>", color=color,
                                              shrinkA=0, shrinkB=0, mutation_scale=8, lw=lw, **kw))

    def rect(self, x, y, w, h, color=PALE, **kw):
        self.board.add_patch(Rectangle((x, y), w, h, facecolor=color, **kw))

    def dot(self, x, y, color, r=1, **kw):
        self.board.add_patch(Circle((x, y), r, facecolor=color, **kw))

    def keyline(self, x, y, title, color=INK, marker="o", size=7.8):
        self.board.plot(x, y, marker=marker, markersize=4.4, c=color, lw=0)
        self.label(x + 2.4, y, title, size)

    def save(self, title, alt, checks=None):
        where = inspect.stack()[1]
        issues = artboard_report(self.fig)
        if self.key in self.book.records:
            raise ValueError(f"Duplicate figure {self.key}")
        paths = {}
        formats = ["png"] if self.book.draft else ["pdf", "svg", "png"]
        meta = {"pdf": {"CreationDate": None, "Title": title, "Subject": alt},
                "svg": {"Date": None, "Title": title, "Description": alt},
                "png": {"Title": title, "Description": alt}}
        for ext in formats:
            path = self.book.out / (self.key + "." + ext)
            self.fig.savefig(path, dpi=168 if self.book.draft else self.book.dpi, metadata=meta[ext])
            paths[path.name] = digest(path)
        plt.close(self.fig)
        rec = dict(title=title, description=alt, panels=self.panels, inputs=self.book.inputs,
                   files=paths, script="workflow/figures/" + Path(where.filename).name, function=where.function,
                   width_mm=self.book.width, height_mm=round(self.h*self.scale, 2),
                   dpi=168 if self.book.draft else self.book.dpi, profile=self.book.profile,
                   checks=checks or {}, layout_flags=issues)
        self.book.records[self.key] = rec
        self.book.inputs = {}
        print(self.key, len(issues), "flags", issues[:5] if issues else "", flush=True)


def numeric_axis(ax, axis="x", zero=False, baseline=0):
    ax.grid(axis=axis)
    if zero:
        (ax.axvline if axis == "x" else ax.axhline)(baseline, color=GREY, lw=.75, ls="--", zorder=1)


def labels(ax, y, names):
    ax.set_yticks(y, names)
    ax.tick_params(axis="y", length=0, pad=4)
    ax.spines["left"].set_visible(False)


def points(ax, x, y, lo, hi, col=BLUE, marker="o", size=4.4, open_mark=False):
    x, lo, hi = np.asarray(x), np.asarray(lo), np.asarray(hi)
    if not ((lo <= x).all() and (hi >= x).all()):
        raise ValueError("Estimate outside interval")
    return ax.errorbar(x, y, xerr=np.vstack([x-lo, hi-x]), color=col, marker=marker, ms=size, lw=1.05,
                       mfc="white" if open_mark else col, mew=.9, capsize=0, ls="none", zorder=4)


def raw(ax, values, pos, color, width=.18, seed=9, marker="o", size=5.5, vertical=True):
    val = pd.Series(values).dropna().to_numpy()
    tie = np.random.default_rng(seed).uniform(pos-width, pos+width, len(val))
    x, y = (tie, val) if vertical else (val, tie)
    ax.scatter(x, y, s=size, marker=marker, color=color, linewidths=0, alpha=.5, zorder=3)
    v = np.median(val)
    h = [pos - width - .05, pos + width + .05]
    ax.plot(*(h, [v, v]) if vertical else ([v, v], h), c=INK, lw=1.5, zorder=5)


def grid_text(ax, data, xlabels, ylabels, vmax, signed=True, fmt=".1f", missing="—", size=7.5):
    m = np.asarray(data, dtype=float)
    low = -vmax if signed else 0
    if np.nanmax(m) > vmax + 1e-10 or np.nanmin(m) < low - 1e-10:
        raise ValueError("Cell outside colour scale")
    ax.pcolormesh(m, cmap=DIV if signed else SEQ, vmin=low, vmax=vmax, edgecolor="white", linewidth=.55)
    ax.set(xlim=(0, m.shape[1]), ylim=(m.shape[0], 0))
    ax.set_xticks(np.arange(len(xlabels)) + .5, xlabels)
    ax.set_yticks(np.arange(len(ylabels)) + .5, ylabels)
    ax.tick_params(length=0, labeltop=True, labelbottom=False, pad=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for (i, j), val in np.ndenumerate(m):
        text = format(val, "z" + fmt).replace("-", "−") if np.isfinite(val) else missing
        ax.text(j+.5, i+.5, text, ha="center", va="center", fontsize=size,
                color="white" if abs(val) > .67*vmax else INK)


def symbols(order, colors, shapes):
    return [Line2D([0], [0], color=c, marker=m, ms=4, lw=0, label=name)
            for name, c, m in zip(order, colors, shapes)]
