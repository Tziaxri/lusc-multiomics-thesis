#!/usr/bin/env python3
"""Measure a verified print export in a separate environment with PyMuPDF.

Usage: python tools/measure_print.py FIGURE_DIR > report.csv
Run workflow/figures/verify_publication.py first. These checks cover drawing
geometry and typography. They do not establish editorial acceptance.
"""
import argparse
import csv
from hashlib import file_digest
import itertools
import json
from pathlib import Path
import re
import sys

import pymupdf as pdf

LIMITS = {"thesis": (155, 10), "nature": (183, 7), "communications": (180, 8.5),
          "science": (184, 8.5), "bioinformatics": (178, 9)}
PRIVATE = re.compile(r"(TCGA-[a-zA-Z0-9]{2}-[a-zA-Z0-9]{4}|/home/|/Users/|file://|\ufffd)")


def overlaps(boxes):
    """Flag span collisions for review, allowing the edge bearings of adjacent glyphs."""
    for u, v in itertools.combinations(boxes, 2):
        inter = u & v
        if not inter.is_empty and inter.width > .24 and inter.height > .24:
            if inter.get_area() > .055 * min(u.get_area(), v.get_area()):
                yield inter


def inspect(path, rec):
    profile = rec["profile"]
    width, cap = LIMITS[profile]
    flags = []
    with path.open("rb") as stream:
        if file_digest(stream, "sha256").hexdigest() != rec["files"][path.name]:
            raise ValueError(f"{path.name} differs from its manifest")
    with pdf.open(path) as doc:
        if len(doc) != 1:
            raise ValueError("Expected one page per figure")
        p = doc[0]
        w, h = p.rect.width * 25.4 / 72, p.rect.height * 25.4 / 72
        # The Cairo PDF device rounds its media box to whole points.
        tol = .36 if rec["script"].endswith(".R") else .002
        if abs(w-width) > tol or abs(h-rec["height_mm"]) > tol or (profile == "nature" and h > 170):
            flags.append("physical dimensions")
        fonts = p.get_fonts()
        if not fonts or not all(f[1] == "ttf" and len(doc.extract_font(f[0])[-1]) > 300 for f in fonts):
            flags.append("embedded TrueType")
        blocks = p.get_text("dict", flags=3, clip=pdf.INFINITE_RECT())["blocks"]
        chars = [s for block in blocks for line in block.get("lines", []) for s in line["spans"]
                 if s["text"].strip()]
        if not chars:
            raise ValueError("PDF has no selectable text")
        if PRIVATE.search(" ".join(s["text"] for s in chars)):
            flags.append("check identifiers and glyphs")
        if profile == "nature" and any(s["color"] not in (0, 0xffffff) for s in chars):
            flags.append("coloured text")
        pts = [s["size"] for s in chars]
        if max(pts) > cap+.03 or min(pts) < 5:
            flags.append("type size")
        boxes = [pdf.Rect(s["bbox"]) for s in chars]
        if any(not (p.rect + (-.1, -.1, .1, .1)).contains(b) for b in boxes):
            flags.append("text outside artboard")
        if any(overlaps(boxes)):
            flags.append("check overlapping text")
        for panel in rec["panels"]:
            tag = panel[0].upper() if profile == "science" else panel[0]
            if not any(s["text"].strip().split()[0] == tag for s in chars):
                flags.append("panel "+tag)
        images = p.get_image_info()
        for im in images:
            box = pdf.Rect(im["bbox"])
            if im["width"]*72/box.width < 299 or im["height"]*72/box.height < 299:
                flags.append("low-resolution embedded matrix")
        min_line = None
        if profile == "communications":
            widths = [v["width"] for v in p.get_cdrawings() if v.get("color") is not None]
            min_line = min(widths, default=None)
            if min_line is not None and min_line < .99999:
                flags.append("stroke under one point")
        return dict(profile=profile, figure=path.stem, width_mm=round(w, 3), height_mm=round(h, 3),
                    min_pt=round(min(pts), 2), max_pt=round(max(pts), 2), fonts=len(fonts),
                    images=len(images), min_stroke_pt=min_line, flags=" | ".join(flags))


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path)
    args = parser.parse_args()
    pdf.TOOLS.set_small_glyph_heights(True)
    rows = []
    for index in sorted(args.directory.rglob("figure_index.json")):
        if index.is_symlink() or index.parent.is_symlink():
            parser.error("Use a regular print directory")
        for key, rec in json.loads(index.read_text()).items():
            if not re.fullmatch(r"[a-z0-9-]+", key) or rec["draft"]:
                parser.error("Use a final print export")
            path = index.parent / (key+".pdf")
            if path.is_symlink():
                parser.error("Expected a regular PDF")
            rows.append(inspect(path, rec))
    if not rows:
        parser.error("No figure index found")
    writer = csv.DictWriter(sys.stdout, rows[0], lineterminator="\n")
    writer.writeheader()
    writer.writerows(rows)
    print("Measured", len(rows), "PDFs", file=sys.stderr)
    return int(any(row["flags"] for row in rows))


if __name__ == "__main__":
    sys.exit(main())
