"""Original vector diagrams. All tissue and molecular geometry is schematic."""
import numpy as np
from matplotlib.patches import Ellipse, Polygon, PathPatch
from matplotlib.path import Path
from scipy.spatial import Voronoi
from .canvas import (BLUE, GREEN, VIOLET, GOLD, CORAL, SECOND, INK, WHITE, RNA, CPG, MIR, require)


def _oval(p, x, y, w, h, fill, edge="none", angle=0, lw=.5, z=2):
    item = Ellipse((x, y), w, h, angle=angle, facecolor=fill, edgecolor=edge, lw=lw, zorder=z)
    p.board.add_patch(item)
    return item


def _curve(p, pts, fill, edge, lw=.7, z=2, tension=.86):
    """Smooth closed vector contour through the given landmarks."""
    vertices = np.asarray(pts, float)
    coordinates = [vertices[0]]
    codes = [Path.MOVETO]
    for i, current in enumerate(vertices):
        after, next2 = vertices[(i+1) % len(pts)], vertices[(i+2) % len(pts)]
        coordinates.extend([current+tension*(after-vertices[i-1])/6,
                            after-tension*(next2-current)/6, after])
        codes.extend([Path.CURVE4]*3)
    patch = PathPatch(Path(coordinates, codes), fc=fill, ec=edge, lw=lw, zorder=z)
    p.board.add_patch(patch)
    return patch


def _nucleus(p, x, y, w, h, tilt, colour, z=4):
    _oval(p, x, y, w, h, colour, angle=tilt, z=z)
    _oval(p, x-.12*w, y-.07*h, .27*h, .23*h, "#f7e5ef", z=z+1)
    _oval(p, x+.16*w, y+.13*h, .13*h, .13*h, "#d0acc6", z=z+1)


def _lymphocyte(p, x, y):
    _oval(p, x, y, 3.6, 3.8, "#d5eee4", "#438679")
    _nucleus(p, x+.12, y-.08, 2.45, 2.8, 24, "#2a756b")


def _fibroblast(p, x, y, angle):
    _oval(p, x, y, 8, 1.65, "#e5d6e7", "#9a7ba6", angle)
    _oval(p, x, y, 3.5, 1.05, "#7c5390", angle=angle, z=4)


def _leader(p, *pts):
    x, y = zip(*pts)
    p.board.plot(x, y, color=WHITE, lw=1.6, zorder=6)
    p.board.plot(x, y, color=INK, lw=.55, zorder=7)
    p.dot(x[-1], y[-1], INK, .42, zorder=8)


def _alveoli(p):
    # The upper and lower pockets meet at an attenuated interalveolar septum.
    outline = [(5, 23), (12, 16), (21, 17), (31, 14), (43, 16), (50, 15),
               (65, 17), (72, 26), (69, 37), (72, 47), (60, 53), (42, 51),
               (29, 55), (19, 51), (8, 52), (4, 42), (6, 32)]
    _curve(p, outline, "#f4e3df", "#cda59f", .55)
    spaces = [
        [(7, 23), (12, 18), (20, 19), (25, 23), (23, 31), (14, 33), (9, 29)],
        [(24, 19), (31, 16.4), (42, 18), (45, 24), (39, 28), (30, 25)],
        [(49, 18), (60, 18), (68, 23), (63, 32), (54, 30), (47, 25)],
        [(27, 28), (39, 30), (46, 27), (51, 35), (46, 43), (30, 42), (25, 36)],
        [(8, 35), (20, 34), (24, 41), (19, 48), (9, 49), (6, 43)],
        [(22, 49), (28, 44), (38, 45), (42, 49), (31, 52.3)],
        [(53, 33), (65, 35), (70, 45), (59, 50.4), (48, 47), (51, 40)]]
    for pts in spaces:
        _curve(p, pts, WHITE, "#779db3", 1.5)
        _curve(p, pts, WHITE, "#bbddea", .84)
    for x, y, tilt in [(9, 20, -44), (15, 33, 2), (25, 25, 60), (31, 16.5, -10),
                       (36, 27, 17), (51, 17.5, -5), (61, 32, 4), (67, 26, -65),
                       (6, 41, -80), (16, 49, -10), (28, 41, 22), (32, 52.2, 0),
                       (41, 42.8, 3), (50, 41, -66), (61, 50, -18), (68, 40, 63)]:
        _oval(p, x, y, 4.25, 1.42, "#6797af", angle=tilt, z=3)
    for x, y, theta in [(28, 28, .4), (20.7, 46.4, -2.35), (55, 30, -1.2), (51.7, 45, -.4)]:
        t = np.linspace(0, 2*np.pi, 6, endpoint=False)+theta
        _curve(p, np.c_[x+3.1*np.cos(t), y+2.9*np.sin(t)], "#a9d8e9", "#2d6890", .68, 3)
        _nucleus(p, x, y, 3.1, 3.2, 6, "#345778")
        for a in theta+np.linspace(-.9, .8, 6):
            p.line(x+3*np.cos(a), y+2.68*np.sin(a), x+3.7*np.cos(a), y+3.45*np.sin(a),
                   "#2b6f91", .44, zorder=4)
    for a in [(9.1, 32.1), (45, 47), (65.5, 33.6)]:
        _lymphocyte(p, *a)
    _fibroblast(p, 46, 20.7, 77)
    p.label(38.3, 35.6, "Air space", 7.3, SECOND, ha="center")
    p.label(3, 10.1, "Type II cell", 7.5)
    p.label(17.7, 10.1, "(SFTPC)", 7.5, style="italic")
    _leader(p, (22, 12.5), (24, 17), (27, 25.9))
    p.label(48, 10.1, "Thin type I lining", 7.5)
    _leader(p, (57, 12.5), (56, 14.2), (52.2, 17.5))
    p.label(9, 58.2, "Septum", 7.5)
    _leader(p, (15, 56.1), (23.8, 53.6), (26.4, 42.8))


def _nest(p, x, y, w, h, rng, pearl=False):
    """An uneven epithelial boundary with adjoining polygonal cells."""
    angle = np.linspace(0, 2*np.pi, 16, endpoint=False)
    r = 1+.08*np.sin(3*angle)+.055*np.cos(5*angle)
    boundary = _curve(p, np.c_[x+r*w*np.cos(angle), y+r*h*np.sin(angle)],
                      "#fae5d9", "#ab675e", .85)
    a, b = np.meshgrid(np.arange(-w-12, w+15, 5.2), np.arange(-h-11, h+15, 4.75))
    sites = np.column_stack([a.ravel(), b.ravel()])+rng.uniform(-1.25, 1.25, (a.size, 2)) + [x, y]
    tess = Voronoi(sites)
    for (u, v), index in zip(sites, tess.point_region):
        region = tess.regions[index]
        if -1 in region or not region or ((u-x)/w)**2+((v-y)/h)**2 > 2.3:
            continue
        colour = rng.choice(["#f5c5b6", "#f7d0bc", "#f6dfc9", "#f9d4c8", "#f5baad"])
        poly = Polygon(tess.vertices[region], closed=True, fc=colour, ec="#b47873", lw=.42, zorder=2)
        poly.set_clip_path(boundary)
        p.board.add_patch(poly)
        if ((u-x)/w)**2+((v-y)/h)**2 < .70:
            _nucleus(p, u, v, rng.uniform(2.4, 3.35), rng.uniform(1.7, 2.65),
                     rng.uniform(0, 180), rng.choice(["#864159", "#a14c53", "#863348"]))
    if pearl:
        for i in range(5):
            _oval(p, x+.16*i, y-.11*i, 13-2.1*i, 9.5-1.6*i, "#f6dfb4" if i % 2 else "#f8c491",
                  "#c48957", -21, .5, 6)


def _carcinoma(p):
    rng = np.random.default_rng(202612)
    _curve(p, [(83, 22), (96, 14.6), (110, 17), (129, 14), (149, 18.5), (147, 32),
               (151, 44), (142, 52), (126, 51), (108, 54), (95, 51), (82, 47)],
           "#f5eeea", "#d0beb4", .55)
    _nest(p, 103.5, 32, 18.5, 13.6, rng, True)
    _nest(p, 135, 23, 10.8, 6.9, rng)
    _nest(p, 131.5, 42.3, 13.8, 7.35, rng)
    for a in [(99, 48, 4), (115.5, 17.9, 26), (121.3, 24.7, 57), (135, 32.6, 6),
              (146.6, 37, 46), (87, 42.7, 55), (123.2, 33.5, -12), (91.6, 46.5, 31)]:
        _fibroblast(p, *a)
    for a in [(90, 19.8), (86.1, 23.3), (109, 49.2), (114.2, 45.7),
              (124, 29.8), (142.6, 31), (146.8, 46)]:
        _lymphocyte(p, *a)
    p.label(82, 10.1, "Keratin pearl", 7.5)
    _leader(p, (93, 12.4), (98, 18), (103, 30.8))
    p.label(122, 10.1, "Tumour nest", 7.5)
    _leader(p, (133, 12.4), (134.5, 16.3), (136.8, 19.8))
    p.label(83, 58.2, "Fibroblast", 7.5)
    _leader(p, (93, 56.2), (95, 53.1), (98.2, 48))
    p.label(112, 58.2, "Lymphocyte", 7.5)
    _leader(p, (117.5, 56), (113.6, 53), (109.3, 49.6))


def _helix(p, x, y, width, colour=BLUE):
    u = np.linspace(0, width, 300)
    z = 1.52*np.sin(2*np.pi*u/10)
    p.board.vlines(x+u[::9], y-z[::9], y+z[::9], color="#88a8bb", lw=.65, zorder=3)
    p.board.plot(x+u, y+z, color=colour, lw=1.05, zorder=4)
    p.board.plot(x+u, y-z, color="#567383", lw=1.0, zorder=4)


def tissue(book):
    p = book.start("tissue", 97)
    p.head(1, 3.1, "a", "Adjacent lung")
    p.head(80, 3.1, "b", "Squamous carcinoma")
    _alveoli(p)
    _carcinoma(p)
    p.head(1, 66.4, "c", "Measurements in bulk tissue")
    for x, name, desc in [(4, "RNA", "Transcript abundance"), (54, "DNA methylation", "Signal at selected CpG sites"),
                          (105, "MicroRNA", "Reads grouped by hairpin")]:
        p.label(x, 86, name, 8, bold=True)
        p.label(x, 91.4, desc, 7.7)
    for k in range(3):
        x = np.linspace(5, 28+5*k, 100)
        p.board.plot(x, 73+3.1*k+.81*np.sin(.85*x+k), c=RNA, lw=1.12)
        for t in (x[-1]+1.5, x[-1]+2.9, x[-1]+4.3):
            p.dot(t, 73+3.1*k, RNA, .38)
    _helix(p, 54, 78.9, 41)
    for i, x in enumerate([56.5, 61.5, 71.5, 76.5, 91.5]):
        p.line(x, 77.3, x, 74, GOLD, .82)
        p.dot(x, 73, CPG if i in (0, 3, 4) else WHITE, 1.13, ec=GOLD, lw=.76, zorder=5)
    x = np.linspace(106, 113, 80)
    for i in [-1, 1]:
        p.board.plot(x, 76+i*(1.72+.57*np.sin((x-113)*.95)), color=MIR, lw=1.3)
        p.line(113, 76+i*1.72, 131.5, 76+i*1.72, MIR, 1.3)
    for x in np.arange(114, 131.6, 1.85):
        p.line(x, 74.4, x, 77.6, "#957b9f", .8)
    a = np.linspace(-2.66, 2.66, 100)
    p.board.plot(134.7+3.7*np.cos(a), 76+3.7*np.sin(a), c=MIR, lw=1.3)
    p.save("Tissue composition and bulk molecular measurements",
           "An illustrated alveolar septum carries flattened type I and scattered SFTPC-expressing "
           "type II cells. Squamous tumour nests contain a keratin pearl, with fibroblasts and "
           "lymphocytes nearby. Separate drawings show transcripts, CpGs and a microRNA hairpin.",
           {"illustration": True, "anatomy_to_scale": False})


TARGET_GROUPS = [
    ("Glutathione synthesis and cystine uptake", ["GCLC", "GCLM", "SLC7A11"]),
    ("Thiol redox control", ["TXN", "TXNRD1", "SRXN1"]),
    ("Carbon and NADPH metabolism", ["G6PD", "PGD", "TKT", "TALDO1", "ME1"]),
    ("Quinone and carbonyl reduction", ["NQO1", "AKR1C1", "AKR1C2", "AKR1C3", "AKR1B10"]),
    ("Efflux transport", ["ABCC1", "ABCC2", "ABCC3"]),
]


def _ribbon(p, path, width, border, fill):
    x, y = zip(*path)
    p.board.plot(x, y, color=border, lw=width+1.25, solid_capstyle="round", zorder=2)
    p.board.plot(x, y, color=fill, lw=width, solid_capstyle="round", zorder=2)


def _proteasome(p, x, y):
    for i, col in enumerate(["#ccd4de", "#acbace", "#acbace", "#ccd4de"]):
        d = x+i*3.15
        _oval(p, d, y, 4.25, 10.1, col, "#596378", 0, .6, 4)
        for k in (-2.4, 0, 2.4):
            p.line(d-1.6, y+k, d+1.6, y+k, "#738095", .52, zorder=4)
    for d, j in [(x-1.25, -1), (x+10.7, 1)]:
        _curve(p, [(d, y-4.9), (d+j*2.7, y-4), (d+j*3, y-1.7), (d+j*1.6, y),
                   (d+j*3.3, y+1.7), (d+j*2.45, y+4.4), (d, y+5)],
               "#e1e6ee", "#596378", .68, 5)
    for a, b in [(1.2, -2.6), (2.5, 1.8), (2.7, -.5), (5.5, -1.5), (5, 3.1)]:
        p.line(x+14+a, y+b, x+15+a, y+b+.55, CORAL, 1.1)


def mechanism(book):
    # Bind the expression grouping to the actual analytical feature names.
    observed = book.table("nrf2_target_z.tsv", index_col="patient")
    genes = [g for _, group in TARGET_GROUPS for g in group]
    require(list(observed) == genes and len(set(genes)) == 19, "Response panel changed")
    p = book.start("mechanism", 116)
    p.head(1, 3, "a", "Basal turnover")
    p.head(80, 3, "b", "Reduced turnover")
    p.label(4, 10.4, "CUL3–RBX1 ubiquitin ligase", 7.7)
    # KEAP1 dimerisation at the BTB end with two separate recognition pockets.
    _ribbon(p, [(7, 27), (10, 23), (15, 20), (22, 18.7), (31, 18.7)], 9, "#3e796a", "#c5e1d7")
    _oval(p, 7.6, 28.1, 8.6, 7, "#b2d8ca", "#478777", 20, .8)
    _leader(p, (17, 12.6), (20, 16.7))
    for j in [-1, 1]:
        t = 36+j*3
        k = 36+j*13.8
        _ribbon(p, [(t, 18.7), (t+j*1.8, 24.7), (k, 31.7)], 8.1, "#346d94", "#a9cfe5")
        _oval(p, t, 19, 6.6, 8.7, "#adcee6", "#346d94", 0, .65)
        _curve(p, [(k-7.5, 32.6), (k-3.2, 28.3), (k+4.3, 28.6), (k+7.5, 32.6),
                   (k+5.7, 37), (k+2, 37), (k, 35.6), (k-2, 37), (k-5.7, 37)],
               "#b6d8ed", "#346d94", .78, 4)
        p.label(k, 32.5, "KEAP1", 7.5, ha="center")
    p.label(53.8, 15, "KEAP1 dimer", 7.4)
    _leader(p, (52.5, 15.3), (47, 15.3), (40.7, 17.9))
    x = np.linspace(5, 70, 260)
    y = 40+.75*np.sin(.58*x)-3.4*np.exp(-((x-22.2)/2.0)**2)-3.2*np.exp(-((x-49.8)/2.2)**2)
    p.board.plot(x, y, c=CORAL, lw=2.28, zorder=5)
    p.label(4.5, 44.8, "NRF2", 7.6, bold=True)
    for xx, name in [(22.2, "DLG"), (49.8, "ETGE")]:
        p.label(xx, 44.8, name, 7.6, ha="center")
        p.line(xx, 38.6, xx, 42.6, SECOND, .52, zorder=6)
    for j, (xx, yy) in enumerate([(35.5, 37.6), (33.4, 34.2), (36.2, 31.4), (34.4, 28.1)]):
        p.line(ux if j else 35.5, uy if j else 40, xx, yy, GOLD, .9, zorder=6)
        p.dot(xx, yy, "#f5d477", 1.77, ec="#956611", lw=.65, zorder=7)
        ux, uy = xx, yy
    p.label(59, 24.4, "Ubiquitin", 7.4)
    _leader(p, (57.4, 24.4), (49, 24.4), (36.1, 28.2))
    p.arrow(35.5, 42.8, 35.5, 48, lw=.78)
    _proteasome(p, 30.7, 54)
    p.label(4.4, 54, "Proteasome", 7.6)
    p.line(21.3, 54, 25.9, 54, INK, .52)
    p.label(55.2, 54, "Peptides", 7.4)
    # The nucleus, DNA binding site and downstream transcription are schematic.
    p.label(82.5, 10.4, "Oxidative stress or disruption of the ligase complex", 7.7)
    p.arrow(107, 13.2, 107, 17)
    _oval(p, 107, 21, 14.8, 6.8, "#f9c2a8", "#aa4729", 0, .8)
    p.label(107, 21, "NRF2", 7.6, ha="center", bold=True)
    p.label(118, 21, "Stabilised protein", 7.5)
    _oval(p, 118, 44.4, 68, 37.8, "#e0e9f2", "#7792ae", 0, .76)
    _oval(p, 118, 44.4, 65.2, 35, "#f2f6fa", "#9aaebe", 0, .64, 3)
    p.label(126.2, 32.5, "Nucleus", 7.4, SECOND)
    p.arrow(107, 24.85, 107, 33.15, INK, .85, zorder=5)
    for i, (x, name, col, edge) in enumerate([(106, "NRF2", "#f9c2a8", "#aa4729"),
                                               (120, "sMaf", "#ddd2ea", "#79599a")]):
        _oval(p, x, 38.5, 15.1, 7.85, col, edge, 0, .78, 4)
        p.label(x, 38.5, name, 7.6, ha="center")
        _oval(p, x-1+2*i, 44.3, 3.6, 6.9, col, edge, 15-30*i, .72, 4)
    _helix(p, 90, 48, 56, "#396282")
    p.line(101.6, 51.3, 124.3, 51.3, "#384250", .97, zorder=5)
    p.label(113, 55, "Antioxidant response element", 7.05, ha="center")
    p.line(131, 46, 131, 42.7, INK, .82, zorder=4)
    p.arrow(131, 42.7, 141, 42.7, INK, .82, zorder=4)
    p.head(1, 69, "c", "DNA alteration rule")
    p.head(48, 69, "d", "Expression panel")
    for i, (name, state) in enumerate([("NFE2L2", "Amplification"), ("KEAP1", "Deep deletion"),
                                       ("CUL3", "Deep deletion")]):
        y = 85.5+5.45*i
        p.label(3, y, name, 7.65, style="italic")
        p.label(19.2, y, state, 7.65)
    p.label(3, 76.6, "Qualifying mutation or", 7.65)
    p.label(3, 80.4, "the copy change below", 7.65)
    p.label(3, 105, "Any one of the three genes", 7.3, SECOND)
    p.label(3, 109.2, "can define a positive case.", 7.3, SECOND)
    for j, (desc, group) in enumerate(TARGET_GROUPS):
        y = 76.6+7.3*j
        p.line(49, y-1.85, 49, y+1.85, [GREEN, BLUE, GOLD, VIOLET, CORAL][j], 2.45)
        p.label(51, y, desc, 7.15)
        p.label(100, y, ", ".join(group), 7.1, style="italic")
    p.label(51, 112.3, "The score averages the 19 standardised abundances.", 7.45, SECOND)
    p.save("NRF2 degradation, transcription and molecular readouts",
           "KEAP1 binds NRF2 through DLG and ETGE and positions it for ubiquitination. "
           "Stabilised NRF2 can bind DNA with small Maf. The study measures three DNA loci and "
           "19 expression targets. Neither assay measures protein turnover.", {"target_genes": genes})
