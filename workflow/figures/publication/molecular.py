"""Matched molecular profiles, pathway models and differences among tumours."""
import numpy as np
import pandas as pd
from matplotlib.colors import ListedColormap
from scipy import stats
from .canvas import (require, INK, SECOND, WHITE, LINE, VOID, BLUE, GREEN, VIOLET, CORAL, ALT, CONTROL,
                     NORMAL, TUMOUR, DIV, SEQ, labels, points, SUB, SHAPE, numeric_axis, raw, grid_text,
                     text_on, fmt, signed, qfmt, asinh_scale, colour_asinh, subtype_sort, subtype_labels, block_mesh, state_strip,
                     spread)

UP, DOWN, NEUTRAL = "#bc4328", "#21699e", "#8d999e"


def effect_groups(x, q, cutoff):
    require(np.isfinite(x).all() and (q > 0).all() and (q <= 1).all(), "Invalid volcano statistic")
    high = (x >= cutoff) & (q < .05)
    low = (x <= -cutoff) & (q < .05)
    return [(~high & ~low, NEUTRAL, "o"), (low, DOWN, "v"), (high, UP, "^")]


def leader(ax, x, y, tx, ty, title, italic=False, direction="center", size=7.1):
    """Distinguish a named observation while retaining the point under its leader."""
    ax.annotate("", xy=(x, y), xytext=(tx, ty), textcoords="data",
                arrowprops=dict(arrowstyle="-", linewidth=.62, color=INK, shrinkA=5.1, shrinkB=2.2),
                annotation_clip=False, zorder=10)
    ax.text(tx, ty, title, color=INK, ha=direction, va="center", fontsize=size,
            fontstyle="italic" if italic else "normal", zorder=12)
    ax.scatter([x], [y], s=10, c=UP if x > 0 else DOWN, marker="^" if x > 0 else "v",
               linewidth=.56, ec=INK, zorder=11)


def paired(book):
    n = book.table("cohort/flow.tsv").set_index("key").n
    p = book.start("paired", 85)
    files = ("de_s18/paired_limma_trend_RNA.tsv", "omics/dmp.csv", "de_s18/paired_limma_trend_miRNA.tsv")
    # Independent x scales. Shared ordinate for all three assays.
    axes = [("RNA", n.paired_rna, "Δ log₂(RSEM + 1)", "logFC", 1., (-12.4, 11.6), [-10, -5, 0, 5, 10]),
            ("CpG", n.paired_methylation, "Mean Δβ", "delta_beta", .2, (-.9, .9), [-.6, -.3, 0, .3, .6]),
            ("miRNA", n.paired_mirna, "Δ log₂(RPM + 1)", "logFC", 1., (-5.1, 7.8), [-4, -2, 0, 2, 4, 6])]
    text = [[("AGER", -8.7, 33.), ("SFTPC", -9.3, 11.), ("KRT6A", 7.75, 33.), ("AKR1B10", 8.6, 8.5)],
            [("cg24377694", -.49, 33.), ("cg21039708", .42, 33.)],
            [("mir-101-2", -1.65, 33.), ("mir-30a", -3.37, 21.3), ("mir-210", 5.15, 33.),
             ("mir-205", 5.65, 8.)]]
    checks = {}
    for i, (name, pairs, lab, field, lim, xlim, xticks) in enumerate(axes):
        u = 12.35+i*48.25
        p.head(u-5.3, 3.2, "abc"[i], f"{name} ({pairs} pairs)")
        d = book.table(files[i], index_col=0)
        x, q = d[field], d["adj.P.Val"]
        y = -np.log10(q)
        require(x.min() > xlim[0] and x.max() < xlim[1] and y.max() < 30, "Volcano bounds changed")
        p.label(u, 9.2, f"{len(x):,} tested", 7.65, SECOND)
        ax = p.axes(u, 13, 43.1, 49.4)
        groups = effect_groups(x, q, lim)
        for mask, col, mark in groups:
            ax.scatter(x[mask], y[mask], s=[2.5, 4.3, 8.5][i], lw=0., marker=mark,
                       color=col, alpha=.56 if i == 0 else .7, clip_on=False, zorder=2)
        for cut in [-lim, lim]:
            ax.vlines(cut, 0, 30, color=SECOND, lw=.58, linestyles=(0, (2.1, 2.4)), zorder=3)
        ax.axhline(-np.log10(.05), color=SECOND, lw=.65, ls=(0, (4, 2.2)), zorder=3)
        ax.set(xlim=xlim, xticks=xticks, ylim=(0, 35.), yticks=np.arange(0, 31, 5), xlabel=lab)
        if i == 0:
            ax.set_ylabel("−log₁₀ (BH-adjusted P)")
        else:
            ax.tick_params(labelleft=False)
        record = {}
        names = d.index.str.split("|", regex=False).str[0].str.removeprefix("hsa-")
        for symbol, tx, ty in text[i]:
            which = names == symbol
            xy = x[which].item(), y[which].item()
            leader(ax, *xy, tx, ty, symbol, italic=(i == 0))
            record[symbol] = xy
        pos, neg = int(groups[2][0].sum()), int(groups[1][0].sum())
        p.keyline(u+1, 79.9, f"{neg:,} lower", DOWN, "v", 7.65)
        p.keyline(u+22.5, 79.9, f"{pos:,} higher", UP, "^", 7.65)
        checks[name] = dict(pairs=pairs, features=len(d), higher=pos, lower=neg, labels=record)
    p.save("Molecular changes within matched tissue pairs",
           "Each panel shows all tested features. Lower and higher RNA changes include SFTPC and KRT6A. "
           "CpG tests use M-values with effects shown as differences in beta. The two hairpins mir-205 "
           "and mir-210 increase in tumours. The vertical scale is common to the three panels.", checks)


def markers(book):
    pair = book.table("cohort/markers_paired.tsv")
    panel = book.table("cohort/markers.tsv").set_index("gene")
    diag = book.table("v113/rna_limma_diagnostics.tsv")
    limit = 1.
    genes = ["SFTPC", "SFTPA1", "SFTPA2", "AGER", "CLDN18", "ESAM",
             "KRT5", "KRT6A", "TP63", "SOX2", "KIF23", "PLK1"]
    dd = panel.loc[genes]
    a, b = [pair.pivot(index="gene", columns="pair", values=v).loc[genes] for v in ("normal", "tumour")]
    n = a.shape[1]
    require((dd.n == n).all() and np.isfinite(a+b).all().all(), "Incomplete marker set")
    np.testing.assert_allclose((b-a).mean(axis=1), dd.mean_delta)
    np.testing.assert_allclose((b-a).std(axis=1)*stats.t.ppf(.975, n-1)/np.sqrt(n), dd.ci_high-dd.mean_delta)
    joined = pd.concat([a, b], axis=1)
    z = joined.sub(joined.mean(axis=1), axis=0).div(joined.std(axis=1), axis=0)
    vmax = int(np.ceil(z.abs().max().max()))
    p = book.start("markers", 128)
    p.head(1, 3.1, "a", f"RNA abundance across {n} matched patients")
    p.head(103, 3.1, "b", "Paired differences")
    p.label(102.8, 10.1, "Mean and 95% CI", 7.65, SECOND)
    h, step = 49.8, 49.8/len(dd)
    for i, (title, c) in enumerate(zip(["Adjacent lung", "Tumour"], [NORMAL, TUMOUR])):
        x = 17.+i*41.4
        p.label(x+19.95, 10, title, 7.85, bold=True, ha="center")
        p.line(x, 13, x+40, 13, c, 2.3)
        ax = p.axes(x, 14.45, 40, h)
        m = z.values[:, i*n:(i+1)*n]
        ax.pcolormesh(m, vmin=-vmax, vmax=vmax, cmap=DIV, ec="none", lw=0, antialiased=False)
        ax.set(ylim=(len(dd), 0), xticks=[], yticks=[])
        ax.set_axis_off()
        for v in [6, 10]:
            ax.axhline(v, c=WHITE, lw=1.05)
    ax = p.axes(103.2, 14.45, 49.5, h)
    numeric_axis(ax, zero=True)
    for j, (gene, entry) in enumerate(dd.iterrows()):
        p.label(15.65, 14.45+(j+.5)*step, gene, 7.45, ha="right", fontstyle="italic")
        positive = entry.mean_delta > 0
        points(ax, entry.mean_delta, j, entry.ci_low, entry.ci_high, UP if positive else DOWN,
               marker="^" if positive else "v", size=3.45, capsize=1.38)
    ax.set(xlim=(-13, 11), ylim=(len(dd)-.5, -.5), xticks=[-10, -5, 0, 5, 10], yticks=[],
           xlabel="Δ log₂(RSEM + 1)")
    ax.spines["left"].set_visible(False)
    p.label(17, 69.15, "Within-gene z-score", 7.45)
    p.ramp(45.65, 67.8, 21, -vmax, vmax)
    p.head(1, 80., "c", "Within-patient changes")
    p.head(59.3, 80., "d", "Mean and change")
    p.head(107.3, 80., "e", "Residual variation")
    ax = p.axes(11.9, 91., 41.1, 28.7)
    for j, gene in enumerate(["SFTPC", "KRT6A"]):
        xx = np.array([3*j, 3*j+1.6])
        va, vb = a.loc[gene], b.loc[gene]
        ax.plot(xx, np.vstack([va, vb]), c="#65757e", alpha=.58, lw=.55)
        for xx0, col, arr in zip(xx, [NORMAL, TUMOUR], [va, vb]):
            ax.scatter(np.repeat(xx0, n), arr, c=col, s=6., alpha=.72, lw=0, zorder=3, clip_on=False)
        ax.text(xx.mean(), 1.06, gene, fontsize=p.size(7.7), fontstyle="italic", ha="center", va="bottom",
                transform=ax.get_xaxis_transform())
    ax.set_xticks([0, 1.6, 3, 4.6], ["Adj.", "Tumour"]*2)
    ax.set(xlim=(-.48, 5.22), ylim=(0, 20.5), ylabel="log₂(RSEM + 1)")
    ax = p.axes(64.4, 86.9, 38., 28.7)
    for selected, col, mark in effect_groups(diag.logFC, diag.adj_P, limit):
        ax.scatter(diag.Amean[selected], diag.logFC[selected], c=col, s=1.7, lw=0, alpha=.48, marker=mark)
    ax.axhline(0, c=INK, lw=.65, ls=(0, (3, 2)))
    ax.set(xticks=[0, 5, 10, 15], yticks=[-10, -5, 0, 5, 10], xlim=(0, 17.4),
           ylim=(-11.2, 10.5), xlabel="Mean log abundance", ylabel="Paired change")
    ax = p.axes(115.7, 86.9, 37.5, 28.7)
    # limma's plotSA places sqrt(residual SD) and the fourth root of prior variance on this scale.
    ax.scatter(diag.Amean, np.sqrt(diag.sigma), c="#506b7e", s=1.75, lw=0, alpha=.28)
    order = diag.sort_values("Amean")
    ax.plot(order.Amean, order.s2_prior**.25, c=UP, lw=1.3)
    ax.set(xticks=[0, 5, 10, 15], yticks=[.5, 1., 1.5, 2.], xlim=(0, 17.4),
           xlabel="Mean log abundance", ylabel="√(residual SD)")
    ax.text(.95, .96, "Prior", color=UP, size=p.size(7.55), weight="bold", transform=ax.transAxes,
            va="top", ha="right")
    p.save("Matched pulmonary marker profiles and RNA model diagnostics",
           f"Two aligned blocks show {n} adjacent and tumour profiles for 12 genes with mean paired differences "
           "and t intervals. SFTPC decreases and KRT6A increases in every pair. Mean–difference and "
           "mean–variance plots show all RNA tests, with the fitted limma trend in red.",
           {"pairs": n, "features": len(diag), "mean_change": dd.mean_delta.to_dict(), "heatmap": list(z.shape),
            "colour_max": vmax})



def running_enrichment(stat, hits):
    """Return the vertices in fgsea::plotEnrichmentData, gseaParam = 1.

    Positions are one-based in decreasing order of signed statistic. Between
    hits the score is linear. The last point uses the fgsea n + 1 convention.
    """
    v, h = np.asarray(stat, float), np.asarray(hits)
    require(v.ndim == h.ndim == 1 and np.issubdtype(h.dtype, np.integer), "Invalid enrichment arrays")
    h = h.astype(int)
    require(np.isfinite(v).all() and (np.diff(v) <= 0).all(), "Ranking out of order")
    require(0 < len(h) < len(v) and h[0] > 0 and h[-1] <= len(v) and (np.diff(h) > 0).all(),
            "Invalid hit positions")
    weights = np.abs(v[h-1])
    require(weights.sum() > 0, "Empty enrichment weights")
    cumulative = np.cumsum(weights)/weights.sum()
    top = cumulative - (h-np.arange(1, len(h)+1))/(len(v)-len(h))
    low = top-weights/weights.sum()
    rx = np.column_stack([h-1, h]).ravel()
    ry = np.column_stack([low, top]).ravel()
    return np.r_[0, rx, len(v)+1], np.r_[0, ry, 0]


def enrichment(book):
    d = book.table("enrichment_de.tsv").set_index("pathway")
    curves = book.table("v113/fgsea_curves.tsv")
    positions = book.table("v113/fgsea_ticks.tsv")
    ranking = book.table("v113/fgsea_ranked_stat.tsv")
    total = int(d.ranked_genes.iloc[0])
    require(np.array_equal(ranking["rank"], np.arange(1, total+1)), "Unexpected RNA ranking")
    terms = d[d.collection == "KEGG"]
    rows = pd.concat([terms[terms.NES*s > 0].sort_values(["padj", "pathway"]).head(4) for s in (1, -1)])
    rename = {"CELL_CYCLE": "Cell cycle", "DNA_REPLICATION": "DNA replication",
              "SPLICEOSOME": "Spliceosome", "MISMATCH_REPAIR": "Mismatch repair",
              "COMPLEMENT_AND_COAGULATION_CASCADES": "Complement and coagulation",
              "CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION": "Cytokine–receptor interaction",
              "CELL_ADHESION_MOLECULES_CAMS": "Cell adhesion molecules",
              "HEMATOPOIETIC_CELL_LINEAGE": "Haematopoietic lineage"}
    p = book.start("enrichment", 116)
    p.head(1, 3.2, "a", "KEGG pathways")
    p.head(76, 3.2, "b", "Running enrichment scores")
    p.keyline(3, 10.1, "Higher in tumour", UP, "^")
    p.keyline(36, 10.1, "Lower in tumour", DOWN, "v")
    p.label(51.2, 17.2, "Genes", 7.35, SECOND, ha="right")
    p.label(70.6, 17.2, "NES", 7.35, SECOND, ha="right")
    top, step = 19.9, 9.5
    ax = p.axes(2.4, top, 36., step*len(rows))
    ax.set(xlim=(-3.5, 3.5), yticks=[], xticks=[-3, 0, 3], ylim=(len(rows), 0), xlabel="NES")
    ax.spines["left"].set_visible(False)
    for i, (path, row) in enumerate(rows.iterrows()):
        val, col = row.NES, UP if row.NES > 0 else DOWN
        y = top + (i+.27)*step
        p.label(2.6, y, rename[path[5:]], 7.65)
        p.label(51.2, y, str(int(row["size"])), 7.65, ha="right")
        p.label(70.6, y, signed(val), 7.8, ha="right")
        ax.plot([-3.5, 3.5], [i+.69]*2, c="#dce0e3", lw=.67)
        ax.plot([0, 0], [i+.57, i+.81], c=INK, lw=.84)
        ax.plot([0, val], [i+.69]*2, c=col, lw=1.5)
        ax.plot(val, i+.69, color=col, marker="^" if val > 0 else "v", ms=4.2)
    require(rows.padj.max() < .001, "Adjust q label")
    p.label(3, 111.2, "All eight pathways have BH q < 0.001.", 7.5, SECOND)
    titles = {"KEGG_DNA_REPLICATION": "DNA replication",
              "GOBP_MITOTIC_SISTER_CHROMATID_SEGREGATION": "Mitotic sister chromatid segregation",
              "KEGG_COMPLEMENT_AND_COAGULATION_CASCADES": "Complement and coagulation",
              "GOBP_ANTIGEN_PROCESSING_AND_PRESENTATION_OF_EXOGENOUS_PEPTIDE_ANTIGEN":
              "Exogenous peptide antigen presentation"}
    check = {}
    for i, (path, label) in enumerate(titles.items()):
        rec = d.loc[path]
        v = curves.loc[curves.set == path]
        hits = positions.loc[positions.set == path, "rank"].values
        x, y = running_enrichment(ranking.t, hits)
        np.testing.assert_array_equal(x, v["rank"])
        np.testing.assert_allclose(y, v.ES, rtol=0, atol=1e-10)
        require(len(hits) == rec["size"] and np.isclose(y[np.abs(y).argmax()], rec.ES), "Wrong extremum")
        col = UP if rec.ES > 0 else DOWN
        y0 = 10.1+i*24.65
        p.label(81.4, y0, label, 7.5, bold=True)
        p.label(153.4, y0, f"{rec.collection.replace('GOBP','GO')}  {int(rec['size'])}", 7.35, ha="right")
        ax = p.axes(81.6, y0+3.1, 70.7, 14.45)
        ax.axhline(0, c=SECOND, lw=.55)
        ax.plot(x, y, c=col, lw=1.12)
        extreme = np.argmax(abs(y))
        ax.plot(x[extreme], y[extreme], marker="o", ms=3.45, c=col, lw=0)
        ax.set(yticks=[-.8, 0, .8], xticks=[], xlim=(0, total+1), ylim=(-.92, .92))
        ax.spines["bottom"].set_visible(False)
        side = 1 if rec.ES > 0 else 0
        ax.text(.96 if side else .04, .20 if side else .81, f"NES {signed(rec.NES)}", ha="right" if side else "left",
                va="center", size=p.size(7.25), transform=ax.transAxes)
        rug = p.axes(81.6, y0+18.1, 70.7, 2.45)
        rug.vlines(hits, 0, 1, lw=.57, color=col)
        rug.set(xlim=(0, total+1), ylim=(0, 1), yticks=[], xticks=[])
        rug.spines["left"].set_visible(False)
        if i < 3:
            rug.set_axis_off()
        else:
            rug.set_xticks([1, 6000, 12000, total], ["1", "6,000", "12,000", f"{total:,}"])
            rug.get_xticklabels()[-1].set_ha("right")
            rug.set_xlabel("Rank by decreasing moderated t")
        check[path] = {"genes": len(hits), "ES": rec.ES, "NES": rec.NES}
    p.save("Enrichment along the paired RNA ranking",
           f"Eight KEGG pathways and four running sums use the same {total:,} ranked genes. DNA replication "
           "and sister chromatid segregation accumulate towards the tumour-high end, whereas complement "
           "and antigen presentation accumulate towards the tumour-low end. Ticks show every set member.",
           {"genes": total, "normalised_scores": rows.NES.to_dict(), "curves": check})



def profile_matrix(p, x, y, w, h, values, breaks, cmap=DIV, vmin=-1, vmax=1, dense=False):
    """Use one explicitly aligned patient axis, including absent measurements."""
    ax = p.axes(x, y, w, h)
    a = np.asarray(values, dtype=float)
    require(np.nanmin(a) >= vmin-1e-10 and np.nanmax(a) <= vmax+1e-10, "Profile colour scale overflow")
    if isinstance(cmap, ListedColormap) and cmap.N == 2:
        require(a.ndim == 2 and a.shape[0] == 1, "Expected a single binary track")
        state_strip(ax, a[0], breaks, cmap.colors)
    else:
        block_mesh(ax, a, breaks, cmap=cmap.with_extremes(bad=VOID), vmin=vmin, vmax=vmax,
                   rasterized=dense)
    ax.set_axis_off()
    return ax


def footprints(book):
    d = book.table("latent/progeny_tumour_normal.tsv").sort_values("median_diff", ascending=False)
    m = book.table("latent/progeny_subtype_medians.tsv").set_index("pathway").loc[d.pathway]
    data = subtype_sort(book.table("v113/patient_tracks.tsv", index_col="patient"))
    scores = book.table("private/progeny_tumour_scores.tsv", index_col="patient").loc[data.index, d.pathway]
    raw_pairs = book.table("private/progeny_pair_differences.tsv", index_col="patient")[d.pathway]
    n = len(raw_pairs)
    np.testing.assert_allclose(scores.groupby(data.subtype).median().T[list(SUB)], m[list(SUB)], atol=1e-10)
    np.testing.assert_allclose(raw_pairs.median(), d.median_diff, atol=1e-10)
    np.testing.assert_array_equal(raw_pairs.gt(0).sum(axis=0), d.n_up)
    require(d.n_pairs.eq(n).all() and (m.n == len(data)).all() and (d.ci_coverage >= .95).all(),
            "Invalid PROGENy denominator or interval")
    titles = {"Trail": "TRAIL", "NFkB": "NF-κB", "TNFa": "TNF-α", "TGFb": "TGF-β", "Estrogen": "Oestrogen"}
    names = [titles.get(k, k) for k in m.index]
    p = book.start("footprints", 139)
    p.head(1, 3.2, "a", f"PROGENy scores in {len(data)} tumours")
    p.label(89, 3.3, "Score (asinh scale)", 7.4)
    asinh_scale(p, 118, 1.4, 33, 22, 4)
    brks = subtype_labels(p, data, 17.5, 14.7, 135.3)
    v = colour_asinh(scores.T, 22, 4)
    profile_matrix(p, 17.5, 17.7, 135.3, 47.6, v, brks)
    for i, t in enumerate(names):
        p.label(16, 17.7+(i+.5)*3.4, t, 7.3, ha="right")
    p.head(1, 72.3, "b", f"Tissue differences in {n} pairs")
    p.head(89, 72.3, "c", "Median scores by subtype")
    ax = p.axes(17.5, 81.7, 65.6, 44.8)
    numeric_axis(ax, zero=True)
    require(raw_pairs.abs().max().max() < 21, "Check raw differences")
    for j, r in enumerate(d.itertuples()):
        off = np.asarray(raw_pairs[r.pathway])
        ax.scatter(off, j+spread(off, width=.33, bins=12), s=3.0, c="#657788", alpha=.46, lw=0, zorder=2)
        points(ax, r.median_diff, j, r.lo, r.hi, UP if r.median_diff > 0 else DOWN, open_mark=r.q >= .05,
               size=3.65, capsize=1.5)
    labels(ax, np.arange(len(d)), names)
    ax.set(xlim=(-21, 21), ylim=(len(d)-.5, -.5), xticks=[-20, -10, 0, 10, 20], xlabel="Tumour minus adjacent score")
    ax = p.axes(89, 81.7, 64.4, 44.8)
    vmax = int(np.ceil(m[list(SUB)].abs().max().max()))
    grid_text(ax, m[list(SUB)], list(SUB), [""]*len(d), vmax, fmt=".1f")
    p.label(88.8, 132, "Median score", 7.45)
    p.ramp(111.2, 130.7, 30, -vmax, vmax)
    p.save("PROGENy activity by tumour subtype and tissue",
           f"Aligned columns display continuous pathway scores for {len(data)} tumours. All {n} paired "
           "differences per pathway are shown with median intervals. MAPK rises while JAK–STAT falls. "
           "The right panel summarises tumour-only score medians in each expression subtype.",
           {"pairs": n, "positive_p53": int((raw_pairs.p53 > 0).sum()), "tumour_matrix": list(v.shape),
            "paired_discoveries": int((d.q < .05).sum()), "subtype_discoveries": int((m.q < .05).sum())})


def subtypes(book):
    d = book.table("v113/subtype_tracks.tsv").set_index("key")
    pat = subtype_sort(book.table("v113/patient_tracks.tsv", index_col="patient"))
    cent = book.table("cohort/centroid_genes.tsv").query("model == 'original'").set_index("gene")
    profile = book.table("private/centred_rna.tsv", index_col="patient")
    require(set(profile.columns) == set(cent.index) and set(profile.index) == set(pat.index),
            "Centroid expression differs from reference")
    # Row blocks follow the largest centroid coefficient. Break ties by the stored ANOVA rank.
    cols = [s.lower() for s in SUB]
    winner = cent[cols].to_numpy().argmax(axis=1)
    order = cent.assign(winner=winner).sort_values(["winner", "rank"])
    expr = profile.loc[pat.index, order.index].T
    require(np.max(np.abs(expr.median(axis=1))) < 1e-8, "Gene centring has changed")
    p = book.start("subtypes", 142)
    p.head(1, 3.3, "a", f"Expression subtypes in {len(pat)} tumours")
    p.label(77.8, 3.5, "Centred log₂ RNA (asinh scale)", 7.35)
    asinh_scale(p, 119.9, 1.4, 30.9, 13, 2)
    left, span = 25.8, 127.6
    edges = subtype_labels(p, pat, left, 14., span)
    mat = colour_asinh(expr.values, 13, 2)
    profile_matrix(p, left, 17, span, 43.8, mat, edges, dense=True)
    p.label(6.7, 38.8, f"{len(order)} subtype genes", 7.75, rotation=90, ha="center")
    sizes = np.bincount(winner)
    offset = 0
    for i, (s, color) in enumerate(SUB.items()):
        h = sizes[i]/len(winner)*43.8
        p.rect(left-2.85, 17+offset/len(winner)*43.8, 2, h, color, lw=0)
        pos = np.mean([offset, offset+sizes[i]])/len(winner)*43.8+17
        p.label(20.9, pos, str(sizes[i]), 7.1, ha="right")
        offset += sizes[i]
    tracks = ["SOX2_amp", "TP63_amp", "PIK3CA_amp", "nrf2_altered", "TP53_mut",
              "CDKN2A_loss", "PTEN_loss", "stage34"]
    names = ["SOX2 amp.", "TP63 amp.", "PIK3CA amp.", "DNA label", "TP53 mut.",
             "CDKN2A event", "PTEN event", "Stage III or IV"]
    hits = [BLUE]*3+[ALT]+["#474758"]*3+["#196e62"]
    for i, (name, key) in enumerate(zip(names, tracks)):
        y = 62.5+i*3.61
        p.label(left-1.6, y+1.62, name, 7.25, ha="right")
        bg = "#f9f9f7"
        profile_matrix(p, left, y, span, 3.23, pat[[key]].T, edges, cmap=ListedColormap([bg, hits[i]]),
                       vmin=0, vmax=1)
        for group in SUB:
            g = pat.loc[pat.subtype == group, key]
            r = d.loc[key]
            require((g.count(), g.sum()) == (r[group+"_n"], r[group+"_events"]) and
                    np.isclose(g.mean(), r[group]), "Patient track mismatch for " + group + " " + key)
    for j, (key, title) in enumerate([("ESTIMATE", "Purity"), ("island_hyper", "Island β")]):
        y = 92.4+3.86*j
        p.label(left-1.6, y+1.62, title, 7.25, ha="right")
        profile_matrix(p, left, y, span, 3.28, pat[[key]].T, edges, cmap=SEQ, vmin=0, vmax=1)
    for i, c in enumerate(dict.fromkeys(hits)):
        p.rect(1.5+1.6*i, 103.15, 1.6, 2.1, c, lw=0)
    p.label(9.2, 104.2, "Present", 7.55)
    p.keyline(25.8, 104.2, "Absent", "#f4f4f2", "s", mec="#838383", mew=.54)
    p.keyline(43.2, 104.2, "Unknown", VOID, "s")
    p.label(83, 104.2, "Purity and island β", 7.4)
    p.ramp(110., 102.8, 28.7, 0, 1, SEQ)
    for i, (key, title, unit) in enumerate([("ESTIMATE", "RNA-derived purity", "Estimated fraction"),
                                            ("island_hyper", "Gained island sites", "Mean β")]):
        x = 1+78*i
        p.head(x, 113.1, "bc"[i], f"{title} ({int(d.loc[key, 'n'])} tumours)")
        ax = p.axes(x+12, 118, 60, 16.8)
        for j, (s, c) in enumerate(SUB.items()):
            v = pat.loc[pat.subtype == s, key]
            raw(ax, v, j, c, .29, SHAPE[j], 4.65)
            require(np.isclose(v.median(), d.loc[key, s]), f"{key} median mismatch")
        ax.set_xticks(np.arange(4), list(SUB))
        ax.set(ylabel=unit, yticks=[0, .5, 1], ylim=(-.025, 1.04), xlim=(-.5, 3.5))
    p.save("Expression-defined subtypes and aligned genomic and clinical features",
           f"The {len(cent)} genes used in the classifier are grouped by their highest reference centroid. "
           "Each tumour column links expression to DNA alterations, stage, ESTIMATE purity and island methylation. "
           "Unknown observations are grey. Raw points below show individual scores with medians and quartiles.",
           {"subtypes": pat.subtype.value_counts().to_dict(), "centroid_blocks": sizes,
            "track_denominators": pat[tracks+["ESTIMATE", "island_hyper"]].count().to_dict(),
            "classical_SOX2": d.loc["SOX2_amp", "Classical"]})



def methylation(book):
    hist = book.table("v113/beta_histogram.tsv")
    scores = book.table("v113/methylome_scores.tsv")
    odds = book.table("omics/methylation_context.tsv").query("axis == 'CpG-island context'")
    cis = book.table("omics/cis_filtered.tsv")
    detail = book.table("private/ddx43.tsv", index_col=0)
    assay = book.table("cohort/assays.tsv").set_index("view").loc["methylation"]
    dmp = book.table("omics/dmp.csv", index_col=0)
    require(np.allclose(hist.upper-hist.lower, .01) and len(dmp) == odds.query("direction == 'lost'").n_tested.sum(),
            "Invalid histogram or genomic context")
    p = book.start("methylation", 122)
    p.head(1, 3.2, "a", f"Panel of {int(assay.cpg):,} CpGs")
    ax = p.axes(11.9, 15, 52.3, 32.7)
    tissues = [("Normal", "Adjacent", NORMAL, "--"), ("Tumour", "Tumour", TUMOUR, "-")]
    for j, (field, name, col, ls) in enumerate(tissues):
        z, n = hist[field], scores.tissue.eq(field).sum()
        require(z.sum() == assay.cpg*n, "Bin counts inconsistent with selected panel")
        ax.stairs(z/z.sum()*100., np.r_[hist.lower, 1.], color=col, ls=ls, lw=1.2)
        u = 8.6+j*30.9
        p.line(u, 9.7, u+5.25, 9.7, col, 1.3, ls=ls)
        p.label(u+6.6, 9.7, f"{name} ({n})", 7.55)
    ax.set(xlabel="β value", ylabel="Values per bin (%)", xticks=[0, .25, .5, .75, 1], xlim=(0, 1),
           ylim=(0, None))
    p.head(73, 3.2, "b", f"Genomic context of {len(dmp):,} tested CpGs")
    keys = ["Island", "Shore", "Shelf", "OpenSea"]
    ax = p.axes(91.2, 15., 42.8, 32.7)
    numeric_axis(ax, zero=True, baseline=1)
    for j, (way, col, mark) in enumerate([("gained", UP, "^"), ("lost", DOWN, "v")]):
        o = odds[odds.direction == way].set_index("category").loc[keys]
        require(o.n_dmp.sum() == dmp.direction.eq({"gained": "up", "lost": "down"}[way]).sum(), "Methylation direction mismatch")
        points(ax, o.OR, np.arange(len(keys))+(j-.5)*.37, o.lo, o.hi, col, mark, size=3.8, capsize=1.4)
        p.keyline(92+23*j, 9.7, way.capitalize(), col, mark)
        for i, v in enumerate(o.n_dmp):
            p.label(145.5, 15+(i+.5+(j-.5)*.37)*32.7/4, f"{int(v):,}", 7.45, ha="center")
    p.label(145.5, 9.7, "Sites", 7.55, ha="center")
    labels(ax, np.arange(4), keys[:3]+["Open sea"])
    ax.set_xscale("log")
    ax.set_xticks([.125, .25, .5, 1, 2, 4, 8], ["⅛", "¼", "½", "1", "2", "4", "8"])
    ax.minorticks_off()
    ax.set(xlim=(.092, 11), ylim=(3.5, -.5), xlabel="Odds ratio and 95% CI")
    p.head(1, 65.2, "c", "Within-sample means")
    for j, (_, name, col, _) in enumerate(tissues):
        p.keyline(8.7+j*21, 72.5, name, col, ["o", "s"][j])
    ax = p.axes(11.6, 78., 36.7, 31.7)
    for i, var in enumerate(["island_hyper", "opensea_hypo"]):
        for j, (key, _, c, _) in enumerate(tissues):
            raw(ax, scores.loc[scores.tissue == key, var], i*2.7+j, c, .33, ["o", "s"][j], 4)
    ax.set_xticks([.5, 3.2], ["Island\ngains", "Open-sea\nlosses"])
    ax.set(ylabel="Mean β", yticks=[0, .5, 1], ylim=(-.015, 1.03), xlim=(-.75, 4.45))
    p.head(52.4, 65.2, "d", "CpG–RNA correlations")
    ax = p.axes(63.3, 78., 36.4, 31.7)
    counts = {}
    for j, (test, desc, col, ls) in enumerate([(cis.promoter, "Promoter", VIOLET, "-"),
                                               (cis.region == "Body", "Body", GREEN, "--")]):
        rho = cis.loc[test, "rho_primary"].sort_values().values
        counts[desc] = len(rho)
        ax.step(np.r_[-1, rho, 1], np.r_[0, np.arange(1, len(rho)+1)/len(rho), 1],
                where="post", c=col, ls=ls, lw=1.35)
        p.line(60.2, 70.7+j*4, 66.6, 70.7+j*4, col, 1.25, ls=ls)
        p.label(68, 70.7+j*4, f"{desc} ({len(rho):,})", 7.35)
    numeric_axis(ax, zero=True)
    ax.set(xlim=(-1, 1), ylim=(0, 1.045), xticks=[-1, -.5, 0, .5, 1], yticks=[0, .5, 1],
           xlabel="Spearman ρ", ylabel="Cumulative fraction")
    p.head(105.4, 65.2, "e", "First-exon site")
    rec = cis.set_index("cpg").loc["cg06797068"]
    rho = stats.spearmanr(detail.beta, detail.expression).statistic
    require(rec.dmp == "ns" and rec.n_all == len(detail) and np.isclose(rec.rho_primary, rho), "Cis mismatch")
    p.label(109.9, 72.6, f"ρ = {fmt(rho, 3)}   (n = {len(detail)})", 7.55)
    ax = p.axes(116.7, 78., 35.8, 31.7)
    ax.scatter(detail.beta, detail.expression, c=GREEN, s=5.8, alpha=.62, lw=0)
    ax.set(xlim=(0, 1), xticks=[0, .5, 1], xlabel="cg06797068 β", ylabel="DDX43 log₂(RSEM + 1)")
    above = scores.loc[scores.tissue == "Tumour", "island_hyper"].gt(
        scores.loc[scores.tissue == "Normal", "island_hyper"].max()).sum()
    p.save("Methylation by genomic location and nearby expression",
           f"All CpGs on the selected panel contribute to the histograms. Quality filtering leaves {len(dmp):,} "
           "tests. Island sites occur frequently among gains and open-sea sites among losses. Promoter "
           f"correlations tend to be negative. DDX43 RNA falls with first-exon beta among {len(detail)} tumours.",
           {"pairs_by_group": counts, "DDX43_rho": rho, "island_above_all_adjacent": above,
            "odds_ratios": odds.OR.to_list(), "profiles": len(scores)})



def shuffle_spread(x, groups, contrast, b, seed=20261219):
    """Repeat the registered within-subtype shuffles, retaining displayed null quantiles."""
    x = np.asarray(x)
    require(x.shape == contrast.shape and x.shape[0] == len(groups) and not pd.isna(groups).any(),
            "Invalid permutation dimensions")
    require(b > 0, "Empty reference distribution")
    parts = [np.flatnonzero(groups == g) for g in np.unique(groups)]
    rng = np.random.default_rng(seed)
    n = len(groups)
    draws = np.empty((b, x.shape[1]))
    for start in range(0, b, 64):
        order = np.tile(np.arange(n), (min(64, b-start), 1))
        for idx in parts:
            order[:, idx] = rng.permuted(order[:, idx], axis=1)
        draws[start:start+len(order)] = np.einsum("kij,ij->kj", x[order], contrast)/(n-1)
    return draws


def hairpin_checks(book, keys, main):
    """Reconstruct thresholds, contrasts and descriptive ZEB correlations on the same individuals."""
    from lusc.omics import standardised_ranks, matched_targets
    mapping = book.table("mirdb_targets.tsv.gz").groupby("gs_name").gene_symbol.agg(set).to_dict()
    x = book.table("bench_data/rna_log2rsem.tsv.gz", index_col=0)
    x = x.loc[:, (x.mean() > 1) & (x.std() > 0)]
    mi = book.table("bench_data/mirna_log2.tsv.gz", index_col=0).loc[x.index, keys]
    group = book.table("v113/tumour_annotation.tsv", index_col=0).loc[x.index, "subtype"]
    z = standardised_ranks(x.values)
    r = standardised_ranks(mi.values)
    contrast = np.empty_like(r)
    corr = np.clip(r.T @ z / (len(x)-1), -1, 1)
    zeb = ["ZEB1", "ZEB2"]
    mask_matrix = np.zeros((len(keys), len(zeb)), dtype=bool)
    for i, precursor in enumerate(keys):
        genes, _ = matched_targets(precursor, mapping)
        mask = x.columns.isin(genes)
        mask_matrix[i] = [gene in genes for gene in zeb]
        contrast[:, i] = z[:, mask].mean(axis=1)-z[:, ~mask].mean(axis=1)
        n1, n0 = mask.sum(), (~mask).sum()
        a, c = (corr[i, mask] <= -.30).sum(), (corr[i, ~mask] <= -.30).sum()
        t = main.loc[precursor]
        require((n1, n0, a, c) == (t.n_targets_expressed, t.n_other, t.anticorrelated_targets,
                                   t.anticorrelated_other), "Mismatch in target counts")
        np.testing.assert_allclose([a/n1, c/n0], [t.frac_target_rho_le_m03, t.frac_nontarget_rho_le_m03])
    b = int(main.permutations.unique().item())
    obs = np.einsum("ij,ij->j", r, contrast)/(len(x)-1)
    sim = shuffle_spread(r, group.values, contrast, b)
    pt = (1+(sim <= obs+1.e-14).sum(axis=0))/(b+1)
    np.testing.assert_allclose(sim.mean(axis=0), main.null_mean_subtype, rtol=0, atol=1e-12)
    np.testing.assert_allclose(pt, main.p_perm_subtype, rtol=0, atol=1e-12)
    np.testing.assert_allclose(obs, main.mean_rho_difference, rtol=0, atol=1e-12)
    return corr[:, x.columns.get_indexer(zeb)], mask_matrix, np.quantile(sim, [.025, .975], axis=0)


def mirna(book):
    ctrl = book.table("omics/mirna_target_control.tsv").set_index("mirna")
    markers = book.table("omics/mirna_zeb.tsv")
    levels = book.table("v113/mirna_marker_levels.tsv", index_col=0)
    pat = book.table("v113/patient_tracks.tsv", index_col=0).loc[levels.index]
    keys = ["200a", "200b", "200c", "141", "429", "205"]
    hairpins = ["hsa-mir-" + tag for tag in keys]
    main = ctrl.loc[hairpins]
    rho, predicted, (lo, hi) = hairpin_checks(book, hairpins, main)
    np.testing.assert_allclose(rho[:-1], markers.pivot(index="mirna", columns="gene", values="rho").loc[hairpins[:-1]])
    require(predicted[:-1].all() and np.array_equal(predicted[-1], [True, False]), "Check miRNA prediction sets")
    p = book.start("mirna", 124)
    p.head(1, 3.2, "a", "Strong inverse correlations")
    p.head(79, 3.2, "b", "Target contrast and shuffled profiles")
    ax = p.axes(16.7, 16., 42.8, 39.)
    y = np.arange(len(keys))
    for j, (field, name, col, mark) in enumerate([("frac_target_rho_le_m03", "Targets", VIOLET, "o"),
                                                 ("frac_nontarget_rho_le_m03", "Other genes", SECOND, "s")]):
        ax.scatter(main[field]*100, y, s=17, c=col, marker=mark, zorder=4)
        p.keyline(15.7+j*19, 10.1, name, col, mark)
    ax.hlines(y, main.frac_target_rho_le_m03*100, main.frac_nontarget_rho_le_m03*100, color=LINE, lw=1.2)
    ax.axhline(4.5, color=LINE, lw=.6)
    labels(ax, y, ["mir-"+k for k in keys])
    ax.set(ylim=(5.5, -.5), xticks=[0, 5, 10, 15], xlim=(0, 16.4), xlabel="Transcripts with ρ ≤ −0.30 (%)")
    p.label(67.3, 10.1, "BH q", 7.45, ha="center")
    ax = p.axes(95.2, 16, 43.1, 39)
    points(ax, main.null_mean_subtype, y, lo, hi, SECOND, "s", 3.5, open_mark=True, capsize=1.3)
    ax.scatter(main.mean_rho_difference, y, s=17, c=GREEN, marker="D", zorder=5)
    p.keyline(92, 10.1, "Observed", GREEN, "D")
    p.keyline(112.6, 10.1, "Shuffled", WHITE, "s", mec=SECOND, mew=.8)
    ax.axhline(4.5, color=LINE, lw=.6)
    numeric_axis(ax, zero=True)
    labels(ax, y, ["mir-"+k for k in keys])
    ax.set(ylim=(5.5, -.5), xlim=(min(-.095, min(lo)-.004), max(.009, max(hi)+.005)),
           xticks=[-.09, -.06, -.03, 0], xlabel="Mean ρ, targets minus others")
    p.label(146.7, 10.1, "BH q", 7.45, ha="center")
    for i, t in enumerate(main.itertuples()):
        for x, q in [(67.3, t.q), (146.7, t.q_perm_subtype)]:
            p.label(x, 16+(i+.5)*6.5, qfmt(q), 7.55, INK, q < .05, "center")
    p.head(1, 72.6, "c", f"ZEB correlations ({markers.n.iloc[0]} tumours)")
    for i, key in enumerate(keys):
        py = 86.8+5.25*i
        p.label(15.8, py, "mir-"+key, 7.4, ha="right")
        for j, name in enumerate(["ZEB1", "ZEB2"]):
            px = 17.6+j*18.2
            if i == 0:
                p.label(px+8.8, 80.8, name, 7.65, ha="center", fontstyle="italic")
            col = DIV((rho[i, j]+.65)/1.30)
            fg = text_on(col)
            p.rect(px, py-2.45, 17.9, 4.95, col, lw=0.)
            p.label(px+7.3, py, fmt(rho[i, j], 2), 7.55, fg, ha="center")
            if predicted[i, j]:
                p.board.plot(px+14.7, py, marker="D", ms=3.1, color=fg)
    p.label(65.4, 80.8, "ρ", 7.8, ha="center")
    p.ramp(59.3, 84.4, 12.2, -.65, .65, labels=["−0.65", "0.65"])
    p.keyline(18.6, 119.5, "Predicted target", INK, "D", ms=3.8)
    p.head(79, 72.6, "d", f"mir-429 abundance ({len(pat)} tumours)")
    ax = p.axes(91.4, 80.5, 60., 33.4)
    for j, (s, col) in enumerate(SUB.items()):
        raw(ax, levels.loc[pat.subtype == s, "hsa-mir-429"], j, col, .33, SHAPE[j], 6)
    ax.set_xticks(np.arange(4), list(SUB))
    ax.set(ylabel="log₂(RPM + 1)", xlim=(-.48, 3.48))
    p.save("The miR-200 family, mir-205 and predicted targets",
           "All five miR-200 hairpins and mir-205 show inverse correlations with both ZEB transcripts. "
           "The prediction sets for mir-205 include ZEB1 alone. Shuffled reference ranges use whole "
           "patient permutations within subtype. The last panel includes all tumours with miRNA data.",
           {"hairpins": keys, "tests_per_family": len(ctrl), "permutations": int(main.permutations.iat[0]),
            "within_subtype_null": np.vstack([lo, hi]), "ZEB": rho, "predicted": predicted})



def component_axes(p, x, y, d, meta, limits):
    require(len(d) == int(meta.n) and d[["PC1", "PC2"]].notna().all().all(), "PCA sample mismatch")
    ax = p.axes(x, y, 37.85, 37.85)
    for col, lim in zip(["PC1", "PC2"], limits):
        require(d[col].min() > lim[0] and d[col].max() < lim[1], "Principal component out of bounds")
        # Percentages from centred, sample-standardised features.
        require(np.isclose(d[col].var()/meta.features, meta[col], rtol=2e-5), "PC variance changed")
    ax.axhline(0, color=LINE, lw=.5, zorder=-1)
    ax.axvline(0, color=LINE, lw=.5, zorder=-1)
    ax.set(xlim=limits[0], ylim=limits[1], xticks=[-50, 0, 50], yticks=[-50, 0, 50],
           xlabel=f"PC1 ({meta.PC1*100:.1f}%)", ylabel=f"PC2 ({meta.PC2*100:.1f}%)")
    return ax


def components(book):
    from matplotlib import colormaps
    counts = book.table("v113/pca_summary.tsv").set_index("input")
    pat = book.table("v113/patient_tracks.tsv", index_col="patient")
    p = book.start("components", 135)
    for j, (key, name, limits) in enumerate([("rna", "RNA", [(-65, 95), (-80, 80)]),
                                              ("cpg_qc", "Methylation", [(-98, 78), (-98, 78)])]):
        t = book.table("v113/pca_"+key+".tsv")
        meta = counts.loc[key]
        u = 1.+j*52
        p.head(u, 3.3, "ab"[j], f"{name} across tissues")
        ax = component_axes(p, u+11.5, 14.4, t, meta, limits)
        for k, (tissue, col, mark) in enumerate([("Tumour", TUMOUR, "o"), ("Adjacent", NORMAL, "^")]):
            d = t[t.tissue == tissue]
            ax.scatter(d.PC1, d.PC2, s=6+4*k, c=col, lw=0., marker=mark, alpha=.55+.23*k)
            p.keyline(u+2.6+k*22.8, 9.5, f"{tissue} ({len(d)})", col, mark, size=7.15)
    p.head(105, 3.3, "c", "Extreme PC1 loadings")
    extremes = {}
    ax = p.axes(108., 12.1, 44., 40.2)
    ax.set(xlim=(-.039, .039), ylim=(3, 0), yticks=[], xticks=[-.03, 0, .03], xlabel="Feature loading")
    ax.spines["left"].set_visible(False)
    for j, (key, name) in enumerate([("rna", "RNA across tissues"), ("cpg_qc", "CpG across tissues"),
                                      ("tumours", "Tumour RNA")]):
        loads = book.table("v113/loadings_"+key+".tsv", index_col="feature").PC1
        require(np.isclose(loads.dot(loads), 1.) and len(loads) == counts.loc[key, "features"], "Loading scale")
        pos, neg = loads.idxmax(), loads.idxmin()
        extremes[key] = {neg: loads.min(), pos: loads.max()}
        top = 12.1+j*13.4
        p.label(130, top+.25, name, 7.55, bold=True, ha="center")
        for sign, label, c in [(-1, neg, BLUE), (1, pos, CORAL)]:
            label_x = 119 if sign < 0 else 141.2
            p.label(label_x, top+5.25, label.split("|")[0], 7.25, ha="center",
                    fontstyle="normal" if key == "cpg_qc" else "italic")
            y = j+.715
            ax.plot([0, loads[label]], [y, y], c=c, lw=1.2)
            ax.plot(loads[label], y, c=c, marker="<" if sign < 0 else ">", ms=4.3)
            ax.plot([0, 0], [y-.08, y+.08], lw=.75, color=INK)
    t = book.table("v113/pca_tumours.tsv").join(pat, on="patient", validate="one_to_one")
    require(t.subtype.notna().all() and t.ESTIMATE.notna().all(), "Missing PCA covariates")
    for j, name in enumerate(["Expression subtype", "ESTIMATE purity", "NRF2 DNA label"]):
        u = 1+j*52
        p.head(u, 70.7, "def"[j], name)
        ax = component_axes(p, u+11.5, 84.9, t, counts.loc["tumours"], [(-76, 76)]*2)
        if j == 0:
            for k, (s, col) in enumerate(SUB.items()):
                d = t[t.subtype == s]
                ax.scatter(d.PC1, d.PC2, s=7.75, color=col, lw=0, alpha=.77, marker=SHAPE[k])
                p.keyline(u+7.5+22.5*(k % 2), 76.6+4.3*(k//2), s, col, SHAPE[k], 7.35)
        elif j == 1:
            cm = colormaps["viridis"]
            ax.scatter(t.PC1, t.PC2, s=8.1, c=t.ESTIMATE, cmap=cm, lw=0, vmin=.2, vmax=1.)
            p.ramp(u+10.2, 75.8, 32, .2, 1, cm, labels=["0.2", "0.4", "0.6", "0.8", "1.0"])
        else:
            for k, (val, lab, c, symbol) in enumerate([(0, "Reference", CONTROL, "o"), (1, "Altered", ALT, "^"),
                                                        (-1, "Unknown", SECOND, "x")]):
                d = t[t.nrf2_altered.fillna(-1) == val]
                ax.scatter(d.PC1, d.PC2, s=[7.4, 9, 12][k], c=c, marker=symbol, lw=.92 if k == 2 else 0,
                           alpha=[.57, .82, 1.][k])
                p.keyline(u+1.5+25*(k % 2), 76.6+4.3*(k//2), f"{lab} ({len(d)})", c, symbol, 7.2)
    p.save("Principal components in tissues and tumours",
           "Separate RNA and CpG projections distinguish most adjacent profiles from tumours. The extreme "
           "loadings give the direction of PC1 in each fit. Three views of an identical tumour-only RNA "
           "projection show subtype overlap, a purity gradient and all three DNA label states.",
           {"PCA": counts[["n", "features", "PC1", "PC2"]].to_dict("index"), "PC1_extremes": extremes})
