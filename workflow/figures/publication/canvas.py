"""Physical coordinates, colour scales, data checks and reproducible export."""
import gzip
from hashlib import file_digest
import inspect
import json
from pathlib import Path

import matplotlib as mpl
import matplotlib.pyplot as plt
import numpy as np
import pandas as pd
from matplotlib.colors import LinearSegmentedColormap, to_rgb
from matplotlib.patches import FancyArrowPatch
from lusc.figstyle import PRINT_PROFILES, artboard_report
from artwork import Page as BasePage, digest

INK, SECOND, FAINT, LINE, VOID = "#171b20", "#424b52", "#eff1f2", "#bfc5ca", "#d0d3d5"
BLUE, CORAL, GREEN, VIOLET, GOLD = "#216b9b", "#bb452d", "#007869", "#86579d", "#aa6b14"
RED = CORAL
COLD, WARM = "#497fad", "#c65b44"
TUMOUR, NORMAL = WARM, COLD
ALT, CONTROL = "#b9402c", "#326b94"
RNA, CPG, MIR = BLUE, "#b4771e", VIOLET
SUB = {"Classical": "#bd7b14", "Basal": "#337ab0", "Secretory": "#008572", "Primitive": "#955c9d"}
SHAPE = ["o", "s", "^", "D"]
DIV = LinearSegmentedColormap.from_list("blue_clay", ["#163f72", "#5898be", "#c5e0ec", "#fbfaf6",
                                                        "#f9d1af", "#dc714d", "#9d2227"], N=513)
SEQ = LinearSegmentedColormap.from_list("marine", ["#f3f6f7", "#b8dedd", "#499fa2", "#1a6387", "#142748"])
DARK, WHITE = "#223955", "#ffffff"


def require(ok, message):
    if not ok:
        raise ValueError(message)


def contrast(rgb):
    vals = np.array(to_rgb(rgb))
    vals = np.where(vals <= .04045, vals / 12.92, ((vals + .055) / 1.055)**2.4)
    return float(vals @ [.2126, .7152, .0722])


def text_on(rgb):
    return "#ffffff" if contrast(rgb) < .179 else "#090909"


def qfmt(value):
    return "–" if not np.isfinite(value) else "<0.001" if value < .001 else f"{value:.3f}"


def fmt(x, digits=1):
    return format(x, f"z.{digits}f").replace("-", "−")


def signed(x, digits=2):
    return format(x, f"+z.{digits}f").replace("-", "−")


def _native(v):
    if isinstance(v, np.ndarray):
        return v.tolist()
    if isinstance(v, np.generic):
        return v.item()
    raise TypeError(type(v))


def source_digest(path):
    """Hash analytical contents, ignoring gzip container name and timestamp."""
    opener = gzip.open if path.suffix == ".gz" else open
    with opener(path, "rb") as stream:
        return file_digest(stream, "sha256").hexdigest()


class Book:
    """Track only the input digests for each page. No sample identifiers in metadata."""

    def __init__(self, base, out, profile="thesis", draft=False, formats=None, locked=None, details=None):
        self.base, self.out = Path(base), Path(out)
        self.width, self.dpi, self.scale, self.cap, self.panel = PRINT_PROFILES[profile]
        self.profile, self.draft = profile, draft
        self.formats = ["png"] if draft else (formats or ["pdf", "svg", "png"])
        require(len(self.formats) == len(set(self.formats)), "Duplicate requested format")
        require(draft or locked, "A reviewed source lock is required for final export")
        require(not self.out.exists() or not any(self.out.iterdir()), "Choose an empty export directory")
        self.out.mkdir(parents=True, exist_ok=True)
        self.records, self.inputs = {}, {}
        self.locked = locked
        self.details = Path(details) if details else None

    def source(self, name):
        require(not Path(name).is_absolute() and ".." not in Path(name).parts, "Invalid source path")
        if name.startswith("frozen/"):
            folder = Path(__file__).resolve().parents[3] / "data/frozen/msc_thesis_a2ca82ca/outputs/node03"
            path = folder / Path(name).name
        elif name.startswith("private/"):
            require(self.details is not None, "Prepare private figure inputs and provide --details")
            path = self.details / Path(name).name
        else:
            path = self.base / name
        actual = source_digest(path)
        if self.locked is not None:
            require(self.locked.get(name) == actual, "Unreviewed source or digest mismatch: " + name)
        self.inputs[name] = actual
        return path

    def table(self, name, **kwargs):
        path = self.source(name)
        return pd.read_csv(path, sep="," if path.suffix == ".csv" else "\t", **kwargs)

    def start(self, key, height):
        require(key.replace("-", "").isalnum() and key not in self.records, "Invalid or duplicate figure key")
        require(0 < height <= 143, "Figure exceeds the planned maximum physical size")
        return Page(self, key, height)

    def finish(self):
        require(bool(self.records) and not self.inputs, "Empty release or unconsumed tables")
        index = json.dumps(self.records, indent=2, ensure_ascii=False, allow_nan=False, default=_native)
        (self.out / "figure_index.json").write_text(index + "\n")
        flags = {n: v["layout_flags"] for n, v in self.records.items() if v["layout_flags"]}
        if flags and not self.draft:
            raise ValueError(f"Unresolved label geometry in {list(flags)}")


class Page(BasePage):
    """Plan a page in nominal 155 mm coordinates, with the origin at top left."""

    def size(self, size):
        return min(size * self.book.scale, self.book.cap)

    def axes(self, x, y, w, h):
        require(0 <= x < x+w <= 155.001 and 0 <= y < y+h <= self.h+.001, "Axes outside page")
        ax = super().axes(x, y, w, h)
        ax.patch.set_facecolor("none")
        return ax

    def label(self, x, y, s, size=8.0, col=INK, bold=False, ha="left", **kw):
        return self.board.text(x, y, s, va=kw.pop("va", "center"), ha=ha, color=col, size=self.size(size),
                               weight="bold" if bold else "regular", zorder=kw.pop("zorder", 9), **kw)

    def head(self, x, y, letter, title, offset=5.1):
        self.panels.append(str(letter) + " " + title)
        letter = letter.upper() if self.book.profile == "science" else letter
        self.label(x, y, letter, 9.9, INK, True).set_fontsize(self.book.panel)
        if title:
            self.label(x+offset, y, title, 8.55, INK, True)

    def line(self, x, y, xx, yy, color=LINE, lw=.62, **kw):
        self.board.plot([x, xx], [y, yy], c=color, lw=lw, solid_capstyle="butt", **kw)

    def arrow(self, x, y, xx, yy, color=SECOND, lw=.85, **kw):
        self.board.add_patch(FancyArrowPatch((x, y), (xx, yy), arrowstyle=kw.pop("arrowstyle", "-|>"),
                                           color=color, shrinkA=0, shrinkB=0,
                                           mutation_scale=kw.pop("ms", 7.0), lw=lw, **kw))

    def keyline(self, x, y, title, color=INK, marker="o", size=7.55, **kw):
        self.board.plot(x, y, marker=marker, markersize=kw.pop("ms", 4.7), c=color, lw=0, **kw)
        self.label(x+2, y, title, size)

    def ramp(self, x, y, w, lo, hi, cmap=DIV, labels=None, height=2.1, size=7.1):
        """Short continuous horizontal colour scale with printed end values."""
        ax = self.axes(x, y, w, height)
        ax.pcolormesh(np.linspace(lo, hi, 120)[None], cmap=cmap, vmin=lo, vmax=hi,
                      linewidth=0, edgecolors="face", antialiased=False)
        ax.set_axis_off()
        if labels is None:
            labels = [str(lo), "0", str(hi)] if lo < 0 < hi else [str(lo), str(hi)]
        for xx, s in zip(np.linspace(x, x+w, len(labels)), labels):
            self.label(xx, y+height+2.55, str(s).replace("-", "−"), size, ha="center")

    def _finalise(self):
        """Apply type limits to tick labels and in-axis annotations as well."""
        self.fig.canvas.draw()
        for text in self.fig.findobj(mpl.text.Text):
            text.set_fontsize(max(5.5, min(text.get_fontsize(), self.book.cap)))
            if self.book.profile == "nature" and mpl.colors.to_rgba(text.get_color())[3]:
                text.set_color(WHITE if contrast(text.get_color()) > .75 else "black")
        if self.book.profile == "communications":
            # Annotation leaders are owned by Text objects rather than axes.patches.
            for note in self.fig.findobj(mpl.text.Annotation):
                if note.arrow_patch is not None and 0 < note.arrow_patch.get_linewidth() < 1:
                    note.arrow_patch.set_linewidth(1.)
            for line in self.fig.findobj(mpl.lines.Line2D):
                if 0 < line.get_linewidth() < 1:
                    line.set_linewidth(1.)
                if 0 < line.get_markeredgewidth() < 1:
                    line.set_markeredgewidth(1.)
            for ax in self.fig.axes:
                for patch in [*ax.patches, *ax.spines.values()]:
                    if 0 < patch.get_linewidth() < 1 and patch.get_edgecolor()[-1] > 0:
                        patch.set_linewidth(1.)
                for artist in ax.collections:
                    widths = np.asarray(artist.get_linewidths())
                    if len(artist.get_edgecolors()) and np.any((widths > 0) & (widths < 1)):
                        artist.set_linewidth(np.where(widths > 0, np.maximum(widths, 1), 0))
        return artboard_report(self.fig, tolerance_pt=.08)

    def save(self, title, alt, checks=None):
        where = inspect.stack()[1]
        issues = self._finalise()
        require(self.key not in self.book.records, "Duplicate figure " + self.key)
        letters = [i.split()[0] for i in self.panels]
        # A standalone plot has no panel letter.
        require(letters == list("abcdefghijklmnopqrstuvwxyz"[:len(letters)]), self.key + " panel order")
        paths = {}
        meta = {"pdf": {"CreationDate": None, "Title": title, "Subject": alt},
                "svg": {"Date": None, "Title": title, "Description": alt},
                "png": {"Title": title, "Description": alt},
                "eps": {"Creator": "Matplotlib, TCGA-LUSC study"}}
        dpi = 174 if self.book.draft else self.book.dpi
        for ext in self.book.formats:
            path = self.book.out / (self.key + "." + ext)
            if ext == "tif":
                from PIL import Image
                from io import BytesIO
                buf = BytesIO()
                self.fig.savefig(buf, format="png", dpi=dpi)
                buf.seek(0)
                with Image.open(buf) as image:
                    image.convert("RGB").save(path, compression="tiff_lzw", dpi=(dpi, dpi))
            else:
                self.fig.savefig(path, dpi=dpi, metadata=meta[ext])
            paths[path.name] = digest(path)
        plt.close(self.fig)
        rec = dict(title=title, description=alt, panels=self.panels, inputs=self.book.inputs,
                   files=paths, script="workflow/figures/publication/" + Path(where.filename).name,
                   function=where.function, width_mm=self.book.width, height_mm=round(self.h*self.scale, 3),
                   dpi=dpi, profile=self.book.profile, draft=self.book.draft, checks=checks or {}, layout_flags=issues)
        self.book.records[self.key] = rec
        self.book.inputs = {}
        print(self.key, len(issues), "flags", issues[:12] if issues else "", flush=True)


def numeric_axis(ax, axis="x", zero=False, baseline=0):
    if zero:
        (ax.axvline if axis == "x" else ax.axhline)(baseline, color="#636d75", lw=.65,
                                                  ls=(0, (3, 2.3)), zorder=1)


def labels(ax, y, names, gene=False):
    ax.set_yticks(y, names, fontstyle="italic" if gene else "normal")
    ax.tick_params(axis="y", length=0, pad=3.5)
    ax.spines["left"].set_visible(False)


def points(ax, x, y, lo, hi, col=BLUE, marker="o", size=4.2, open_mark=False, **kw):
    x, lo, hi = np.asarray(x), np.asarray(lo), np.asarray(hi)
    require((lo <= x).all() and (hi >= x).all(), "Estimate outside interval")
    return ax.errorbar(x, y, xerr=np.vstack([x-lo, hi-x]), color=col, marker=marker, ms=size, lw=1.0,
                       mfc="white" if open_mark else col, mew=.8, capsize=kw.pop("capsize", 1.6),
                       ls="none", zorder=4, **kw)


def spread(values, width=.33, bins=32):
    """Deterministic quasirandom offsets within local bins, preserving all ordinates."""
    v = np.asarray(values, float)
    require(v.size > 0 and np.isfinite(v).all(), "Missing value in point layer")
    keys = np.floor((v-v.min()) / max(np.ptp(v), 1.e-12) * bins).astype(int)
    peak = np.bincount(keys).max()
    off = np.zeros(len(v))
    for k in np.unique(keys):
        idx = np.flatnonzero(keys == k)
        idx = idx[np.argsort(v[idx], kind="stable")]
        a = (np.arange(len(idx)) * .618033988749895 + .5) % 1.
        off[idx] = width*(a*2-1)*np.sqrt(len(idx)/peak)
    return off


def raw(ax, values, pos, color, width=.34, marker="o", size=5.4, vertical=True, iqr=True):
    val = pd.Series(values).dropna().to_numpy()
    off = pos+spread(val, width, bins=25)
    x, y = (off, val) if vertical else (val, off)
    ax.scatter(x, y, s=size, marker=marker, color=color, linewidths=0, alpha=.62, zorder=3)
    q1, med, q3 = np.percentile(val, [25, 50, 75])
    if iqr:
        ax.plot(*([pos]*2, [q1, q3]) if vertical else ([q1, q3], [pos]*2),
                c=INK, lw=1.8, zorder=4, solid_capstyle="butt")
    h = [pos-width*.69, pos+width*.69]
    for lw, c in [(2.6, WHITE), (1.45, INK)]:
        ax.plot(*(h, [med]*2) if vertical else ([med]*2, h), c=c, lw=lw, zorder=5, solid_capstyle="butt")


def grid_text(ax, data, xlabels, ylabels, vmax, signed=True, fmt=".1f", missing="–", size=7.4):
    m = np.asarray(data, dtype=float)
    low = -vmax if signed else 0
    require(np.nanmax(m) <= vmax+1e-10 and np.nanmin(m) >= low-1e-10, "Cell outside colour scale")
    cm = (DIV if signed else SEQ).with_extremes(bad=VOID)
    image = ax.pcolormesh(m, cmap=cm, vmin=low, vmax=vmax, edgecolor="white", linewidth=.48)
    ax.set(xlim=(0, m.shape[1]), ylim=(m.shape[0], 0))
    ax.set_xticks(np.arange(len(xlabels))+.5, xlabels)
    ax.set_yticks(np.arange(len(ylabels))+.5, ylabels)
    ax.tick_params(length=0, labeltop=True, labelbottom=False, pad=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    for (i, j), val in np.ndenumerate(m):
        text = format(val, "z"+fmt).replace("-", "−") if np.isfinite(val) else missing
        ax.text(j+.5, i+.5, text, ha="center", va="center", fontsize=size,
                color=text_on(image.to_rgba(val)))



def asinh_scale(page, x, y, w, bound, step, size=7.15):
    """Key with positions computed using the same continuous asinh mapping as the cells."""
    page.ramp(x, y, w, -1, 1, labels=[])
    for v in [-int(bound), -int(step), 0, int(step), int(bound)]:
        u = x+w/2 + w/2*np.arcsinh(v/(step*.25))/np.arcsinh(bound/(step*.25))
        page.line(u, y+2.1, u, y+2.8, INK, .52)
        page.label(u, y+5, str(v).replace("-", "−"), size, ha="center")


def colour_asinh(v, bound, step):
    """Symmetric transform for colour only. Extreme values remain distinguishable."""
    a = np.asarray(v, dtype=float)
    require(np.isfinite([step, bound]).all() and min(step, bound) > 0
            and a.size > 0 and np.max(np.abs(a)) <= bound, "Colour limits too narrow")
    return np.arcsinh(a/(step*.25))/np.arcsinh(bound/(step*.25))


def subtype_sort(pat):
    """Keep the same subtype and label order for cross-figure reading."""
    x = pat.assign(sub_order=pat.subtype.map({name: i for i, name in enumerate(SUB)}))
    require(pat.index.is_unique and x.sub_order.notna().all(), "Unknown subtype or duplicated patient")
    return x.sort_index().sort_values(["sub_order", "nrf2_altered", "ESTIMATE"],
                                      ascending=(True, False, False), na_position="last", kind="stable")


def column_groups(n, breaks, gap=2.):
    """Return column slices with true whitespace between groups.

    Gaps are measured in column widths. Separators over a dense heatmap can
    erase the only patient in a group, even when drawn with thin strokes.
    """
    cuts = np.asarray([0, *breaks, n])
    require(n > 0 and np.isfinite(gap) and gap >= 0 and np.issubdtype(cuts.dtype, np.integer)
            and (np.diff(cuts) > 0).all(), "Invalid column groups")
    total = n + gap * (len(cuts) - 2)
    return [(slice(start, stop), start + k*gap, stop + k*gap, total)
            for k, (start, stop) in enumerate(zip(cuts[:-1], cuts[1:]))]


def block_mesh(ax, data, breaks, **options):
    """Share identical column positions across the assay, score and label tracks."""
    a = np.asarray(data)
    require(a.ndim == 2 and a.shape[0] > 0, "A nonempty matrix is required")
    for indices, left, right, total in column_groups(a.shape[1], breaks):
        x = np.arange(indices.stop - indices.start + 1) + left
        require(x[-1] == right, "Heatmap boundary mismatch")
        ax.pcolormesh(x, np.arange(a.shape[0]+1), a[:, indices], ec="none", lw=0,
                      antialiased=False, **options)
    ax.set(xlim=(0, total), ylim=(a.shape[0], 0))


def state_strip(ax, state, breaks, colours, absent=VOID):
    """Combine contiguous identical marks to prevent anti-aliasing seams.

    Every rectangle spans the precise count of adjacent patients with that state.
    No merging across assay or subtype boundaries. Missingness is a third state.
    """
    s = np.asarray(state, dtype=float)
    require(s.ndim == 1 and np.all(np.isnan(s) | np.isin(s, [0., 1.])), "Invalid strip values")
    runs = []
    for indices, left, _, total in column_groups(len(s), breaks):
        values = np.nan_to_num(s[indices], nan=2).astype(int)
        edges = np.r_[0, np.flatnonzero(np.diff(values)) + 1, len(values)]
        for start, stop in zip(edges[:-1], edges[1:]):
            code = values[start]
            colour = absent if code == 2 else colours[code]
            runs.append((left + start, stop - start, code))
            ax.add_patch(mpl.patches.Rectangle((left + start, 0), stop - start, 1,
                         facecolor=colour, edgecolor="none", lw=0., antialiased=False))
    require(sum(size for _, size, _ in runs) == len(s), "Incomplete state strip")
    ax.set(xlim=(0, total), ylim=(1, 0))
    return runs


def subtype_labels(page, pat, x, y, w, n=True, height=2.3):
    """Draw subtype strips with leaders when groups are narrow."""
    counts = [int(pat.subtype.eq(name).sum()) for name in SUB]
    breaks = np.cumsum(counts)[:-1].tolist()
    groups = column_groups(len(pat), breaks)
    for j, (name, c) in enumerate(SUB.items()):
        indices, lo, hi, total = groups[j]
        g = counts[j]
        require(pat.iloc[indices].subtype.eq(name).all(), "Incorrect subtype order")
        left, mid = x + w*lo/total, x + w*(lo+hi)/(2*total)
        span = w*g/total
        page.rect(left, y, span, height, c, lw=0.)
        title = f"{name} ({g})" if n else name
        label_x = min(mid, 144.3 if n else 147.5)
        if j == 2:
            label_x = min(label_x, x+w*.745)
        if j == 3:
            label_x = min(144.3 if n else 147.5, max(label_x, x+w*.941))
        page.label(label_x, y-3.1, title, 7.4, bold=False, ha="center")
        if abs(label_x-mid) > 1.8:
            page.line(label_x, y-1.6, mid, y, c, .62)
    return breaks
