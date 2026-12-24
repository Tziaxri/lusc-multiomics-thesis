"""Reproduced (third-party) figures of the thesis: download, crop and verify six of the ten (Figs 1.4, 1.6, 2.2-2.5 of v11.9).
Figs 1.1, 1.2, 1.3 and 1.5 were added by hand; docs/FIGURE_CREDITS.txt lists the source and sha256 of all ten.
GitHub images are fetched at pinned commits and must match the recorded sha256 exactly. Figures from published articles are
rendered from the publisher PDF (pdftoppm, 600 dpi) or extracted from it (pdfimages) and cropped with the recorded page
fractions; because rasterisation can differ between poppler versions, their sha256 values are reported, not enforced.
No image is modified beyond cropping to the figure area (captions are not included).
Requires: pdftoppm/pdfimages (poppler), Pillow, numpy. Usage:
    python fetch_literature_figures.py <article_pdf_dir> <out_dir>
<article_pdf_dir> holds the open-access PDFs named by DOI with '/' replaced by '_' (e.g. 10.1038_nature11404.pdf)."""
import sys, os, hashlib, subprocess, tempfile, urllib.request
import numpy as np
from PIL import Image
Image.MAX_IMAGE_PIXELS = None
PDF, OUT = sys.argv[1:3]; os.makedirs(OUT, exist_ok=True)

GITHUB = [  # (output file, repository, commit, path, repository licence, sha256)
    ("mofa2_overview_github.png", "bioFAM/MOFA2", "e7c31c4463", "images/mofa_overview.png", "LGPL-3.0",
     "d7e01c9fdee2a1e4303e007f40ce69103d3bda84ab5a67422d996ff20c0687ce"),
    ("mogonet_overview_github.png", "txWang/MOGONET", "9ed714f5c6", "MOGONET.png", "none stated (artwork = Fig. 1 of Wang et al. 2021, CC BY 4.0)",
     "98bc14ba68038383eb974d8d05ad0c6dfbdcb8b7e3e4f5e064769e637e4deb6f"),
    ("decoupler_mlm_github.png", "saezlab/decoupler-py", "48ecbcee73", "docs/_static/images/mlm.png", "BSD-3-Clause",
     "07c9cb43f0f71e92ab1d401dc1aa4daf2603f55a811963cc535a01b6839ce28d"),
]
ARTICLES = [  # (output file, DOI, page, method, crop fractions x0, y0, x1, y1, licence, sha256 of the thesis copy)
    ("tcga2012_lusc_fig2.png", "10.1038/nature11404", 3, "render", (0.06, 0.068, 0.725, 0.29), "CC BY-NC-SA 3.0",
     "b5e2d3c6f12c61caa278de32e6b5ed1721f995183fb6ac703c07a3dc7f9b65b3"),
    ("yoshihara2013_estimate_fig1.png", "10.1038/ncomms3612", 2, "render", (0.13, 0.498, 0.87, 0.918), "CC BY-NC-SA 3.0",
     "dd1f46e191501322f7a5d1fb715760727b7095bb9f5201ea1d40e5833dcaf402"),
    ("cantini2021_jdr_fig1.png", "10.1038/s41467-020-20430-7", 3, "extract", None, "CC BY 4.0",
     "9b9e99e412167f65608c13fbd991ffa04d4665ebe0a7f08e06f5bbd7b5998192"),
]
sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest()

def github(fn, repo, commit, path, lic, h):
    with urllib.request.urlopen(f"https://raw.githubusercontent.com/{repo}/{commit}/{path}", timeout=60) as f: data = f.read()
    open(os.path.join(OUT, fn), "wb").write(data)
    got = hashlib.sha256(data).hexdigest()
    if got != h: raise SystemExit(f"{fn}: sha256 mismatch ({got})")
    return got

def article(fn, doi, page, method, box, lic, h):
    pdf = os.path.join(PDF, doi.replace("/", "_") + ".pdf")
    with tempfile.TemporaryDirectory() as td:
        if method == "extract":   # the figure is one embedded raster image on the page
            subprocess.run(["pdfimages", "-png", "-f", str(page), "-l", str(page), pdf, os.path.join(td, "img")], check=True)
            Image.open(os.path.join(td, sorted(os.listdir(td))[0])).save(os.path.join(OUT, fn))
        else:                     # vector figure: render the page and crop to the figure, trimming white margins
            subprocess.run(["pdftoppm", "-r", "600", "-png", "-f", str(page), "-l", str(page), "-singlefile", pdf, os.path.join(td, "p")], check=True)
            im = Image.open(os.path.join(td, "p.png")).convert("RGB"); W, H = im.size
            c = im.crop((int(box[0] * W), int(box[1] * H), int(box[2] * W), int(box[3] * H)))
            ys, xs = np.where(np.asarray(c).min(2) < 245); pad = 20
            c = c.crop((max(xs.min() - pad, 0), max(ys.min() - pad, 0), min(xs.max() + pad, c.size[0]), min(ys.max() + pad, c.size[1])))
            c.save(os.path.join(OUT, fn), dpi=(600, 600))
    return sha(os.path.join(OUT, fn))

rows = ["file\tsource\tlicence\tsha256\tmatches_thesis_copy"]
for fn, repo, commit, path, lic, h in GITHUB:
    got = github(fn, repo, commit, path, lic, h); rows.append(f"{fn}\tgithub.com/{repo}@{commit}:{path}\t{lic}\t{got}\tTrue")
for fn, doi, page, method, box, lic, h in ARTICLES:
    got = article(fn, doi, page, method, box, lic, h); rows.append(f"{fn}\tdoi:{doi} p{page} ({method})\t{lic}\t{got}\t{got == h}")
open(os.path.join(OUT, "literature_figures_provenance.tsv"), "w").write("\n".join(rows) + "\n")
print("\n".join(rows))
