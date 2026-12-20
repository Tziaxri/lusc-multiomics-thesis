"""A standalone overview of the NRF2 results for a cancer bioinformatics paper.

Summarise the same assays at three scales, with a different tumour order that
is independent of the DNA outcome within each expression subtype.
"""
import numpy as np
from sklearn import metrics
from .canvas import (require, SUB, SECOND, WHITE, VOID, BLUE, GREEN, CORAL, ALT, INK,
                     qfmt, column_groups, state_strip, grid_text, points, labels, numeric_axis)
from .integration import FACTORS, FN, VIEW, VIEW_NAMES
from .prediction import GENES, EN, RNET, TARGET, MG, aligned_predictions, recheck_interval


def tumour_rows(book):
    lab = book.table("nrf2_labels.tsv", index_col="patient")
    scores = book.table("nrf2_target_score.tsv", index_col="patient")
    z = book.table("nrf2_target_z.tsv", index_col=0)
    lab = lab[lab.profiled]
    require(lab.index.is_unique and scores.index.is_unique and z.index.is_unique and
            set(lab.index) == set(scores.index) == set(z.index) and
            z.shape == (476, 19) and not z.isna().any().any(), "Expression and DNA cohorts differ")
    r = lab.join(scores).assign(sub=lambda a: a.subtype.map({k: i for i, k in enumerate(SUB)}))
    require(r.nrf2.eq(r.nrf2_altered).all() and r["sub"].notna().all(), "Mismatched tumour labels")
    genes = r[[g+"_alt" for g in GENES]]
    require(genes.isin([0, 1]).all().all() and genes.max(axis=1).eq(r.nrf2).all(), "DNA definition changed")
    np.testing.assert_allclose(z.loc[r.index].mean(axis=1), r.score, atol=1e-12)
    return r.sort_index().sort_values(["sub", "score"], ascending=(True, False), kind="stable")


def aligned_profiles(p, r):
    p.head(1, 3.3, "a", f"NRF2 pathway in {len(r)} DNA-profiled tumours")
    for x, name, colour in [(79, "Gene event", ALT), (100, "Prediction set", INK), (124.5, "No event / excluded", "#dee3e5")]:
        p.keyline(x, 3.4, name, colour, "s", ms=5.)
    p.label(1.2, 10.4, "Altered\nvs total", 7.0, SECOND)
    x0, width = 18., 127.5
    cuts = np.flatnonzero(np.diff(r["sub"]))+1
    groups = column_groups(len(r), cuts)
    require(len(groups) == 4 and r.score.abs().max() < 2., "Check subtype or expression scale")
    table = {}
    ax = p.axes(x0, 29.6, width, 11.6)
    for (name, colour), (cells, a, b, total) in zip(SUB.items(), groups):
        part = r.iloc[cells]
        y = part.score.to_numpy()
        left, right = x0+width*a/total, x0+width*b/total
        table[name] = [int(part.nrf2.sum()), len(y)]
        centre = (left+right)/2
        p.label(centre, 8.6, name, 7.7, bold=True, ha="center")
        p.label(centre, 12.1, f"{table[name][0]} / {len(y)}", 7.0, SECOND, ha="center")
        p.line(left, 14.25, right, 14.25, colour, 1.65)
        require(part.subtype.eq(name).all() and np.all(np.diff(y) <= 0), "Column ordering error")
        edges = np.arange(len(y)+1)+a
        ax.stairs(y, edges, color=colour, linewidth=0, fill=True, baseline=0)
        ax.stairs(y, edges, color=INK, linewidth=.55, fill=False, baseline=None)
        ax.plot([a, b], [0, 0], color=SECOND, lw=.5)
    ax.set(xlim=(0, total), ylim=(-2., 2.), xticks=[], yticks=[-2, 0, 2])
    ax.tick_params(axis="y", length=1.5, pad=2)
    ax.spines["bottom"].set_visible(False)
    p.label(1.2, 35.4, "19-gene\nmean z", 7.4)
    for j, (field, name) in enumerate([(g+"_alt", g) for g in GENES]+[("three_view", "In subset")]):
        top = 15.18 + j*3.48
        p.label(x0-1.6, top+1.49, name, 7.4, ha="right", style="italic" if j < 3 else "normal")
        p.label(153.6, top+1.49, str(int(r[field].sum())), 7.4, bold=True, ha="right")
        ax = p.axes(x0, top, width, 3.04)
        state_strip(ax, r[field], cuts, ["#dee3e5", ALT if j < 3 else INK])
        ax.set_axis_off()
    p.label(153.6, 12.1, "n", 7.4, ha="right")
    return table


def factors(book, p):
    s = book.table("latent/mofa_stability.tsv", index_col="factor").loc[FACTORS]
    estimates = book.table("latent/mofa_nrf2_sensitivities.tsv")
    matrix = s[["pct_"+v for v in VIEW]].to_numpy()
    require(s.alternatives.eq(9).all() and s.recovered.between(0, 9).all(), "Recovery roster changed")
    p.head(1, 46.2, "b", "Variation reconstructed (%)")
    p.head(65.6, 46.2, "c", "Difference between altered and reference tumours")
    y0, h = 55.8, 41.6
    ax = p.axes(8.6, y0, 33, h)
    grid_text(ax, matrix, VIEW_NAMES, FN, 13., signed=False, size=p.size(7.25))
    p.label(52.4, 52.9, "Recovery", 7.4, ha="center")
    for j, n in enumerate(s.recovered):
        p.label(52.4, y0+h*(j+.5)/len(FN), f"{n} / 9", 7.2, INK if n == 9 else SECOND, n == 9, "center")
    p.line(61.2, 52, 61.2, y0+h, VOID)
    ax = p.axes(75., y0, 63.5, h)
    for step, (model, label, colour, marker) in enumerate([
            ("unadjusted", "Marginal", SECOND, "o"), ("subtype_estimate", "Subtype and purity", BLUE, "D")]):
        ef = estimates[estimates.model == model].set_index("factor").loc[FACTORS]
        require(ef.n.eq(476).all() and ef.n_altered.eq(145).all()
                and ef.lo.min() > -1.2 and ef.hi.max() < 1.2, "Unexpected population or effect range")
        points(ax, ef.difference_sd, np.arange(len(FN))+(step-.5)*.4, ef.lo, ef.hi,
               colour, marker, 3.1, step == 0, capsize=1.14)
        p.keyline(78.+step*23.5, 52.9, label, WHITE if step == 0 else colour, marker,
                  ms=3.5, mec=colour, mew=.8)
    p.label(148.15, 52.9, "BH q", 7.4, ha="center")
    for j, q in enumerate(ef.q):
        p.label(148.15, y0+h*(j+.5)/len(FN), qfmt(q), 7.15, ha="center", bold=q < .05)
    numeric_axis(ax, zero=True)
    labels(ax, np.arange(13), FN)
    ax.set(xlim=(-1.2, 1.2), xticks=[-1., -.5, 0, .5, 1.], ylim=(12.5, -.5))
    p.label(106.75, 105.5, "Difference in factor score (SD)", 7.55, ha="center")
    p.label(3, 102, "Recovery across nine alternative starts", 7.15, SECOND)
    p.label(3, 105.5, "Absolute score correlation > 0.85", 7.15, SECOND)
    return {"variance_pct": matrix, "recovery": s.recovered.to_numpy(),
            "adjusted_sd": ef.difference_sd.to_numpy(), "adjusted_q": ef.q.to_numpy()}


def held_out(book, p, r):
    models = [EN, TARGET, MG]
    scores, y = aligned_predictions(book, [RNET]+models)
    truth = y.groupby(level="patient").first()
    require(set(truth.index) == set(r.index[r.three_view])
            and (r.loc[truth.index, "nrf2"] == truth).all(), "Wrong nested cohort")
    contrasts = book.table("benchmark/contrasts.tsv")
    records = {}
    p.head(1, 111.1, "d", "AUROC difference by test fold")
    p.head(65.6, 111.1, "e", f"Prediction in {len(truth)} tumours")
    p.keyline(126., 115.3, "AUROC", GREEN, "o", ms=4.0)
    p.keyline(145.5, 115.3, "AP", CORAL, "^", ms=4.3)
    figax = p.axes(90.5, 117.5, 33.5, 15.1)
    for j, (metric, fn, colour, mark) in enumerate([
            ("AUROC", metrics.roc_auc_score, GREEN, "o"),
            ("AP", metrics.average_precision_score, CORAL, "^")]):
        vals = []
        order = []
        for pair, fold in scores.groupby(level=["repeat", "outer_fold"]):
            observed = y.loc[fold.index]
            order.append(pair)
            vals.append([fn(observed, fold[k]) for k in [RNET]+models])
        require(order == [(r, f) for r in range(1, 6) for f in range(1, 6)], "Unexpected split order")
        values = np.asarray(vals)
        delta = values[:, 1:] - values[:, :1]
        if metric == "AUROC":
            paired = delta[:, 0].reshape(5, 5)
            ax = p.axes(12.6, 119.5, 47.8, 18.8)
            grid_text(ax, paired*100, ["1", "2", "3", "4", "5"], [f"R{i}" for i in range(1, 6)],
                      7.5, fmt=".1f", size=p.size(7.3))
            p.label(36.5, 141.1, "Three-view minus RNA EN (percentage points)", 7.45, ha="center")
        rows = []
        for i, model in enumerate(models):
            data = contrasts[(contrasts.reference == RNET) & (contrasts.model == model)
                             & (contrasts.metric == metric)]
            require(len(data) == 1, "Expected paired comparison")
            row = data.iloc[0]
            recheck_interval(delta[:, i], row)
            require(-.16 < row.lo and row.hi < .10, "Prediction interval outside range")
            yy = i+(j-.5)*.43
            points(figax, row.difference*100, yy, row.lo*100, row.hi*100,
                   colour, mark, 3.75, capsize=1.42)
            p.label([131.5, 148.6][j], 117.5+15.1*(i+.5)/3, f"{row.difference*100:+.1f}".replace("-", "−"),
                    7.2, ha="center")
            rows.append([row.difference, row.lo, row.hi])
        records[metric] = {"means": values.mean(axis=0), "vs_rna": rows, "split_differences": delta[:, 0]}
    labels(figax, range(3), ["Three-view EN", "19-gene score", "MOGONET"])
    numeric_axis(figax, zero=True)
    figax.set(xlim=(-16, 10), xticks=[-15, -10, -5, 0, 5, 10], ylim=(2.5, -.5))
    p.label(107.25, 141.1, "Difference from RNA EN (percentage points)", 7.45, ha="center")
    return records


def nrf2_summary(book):
    p = book.start("nrf2-summary", 143)
    r = tumour_rows(book)
    totals = aligned_profiles(p, r)
    association = factors(book, p)
    prediction = held_out(book, p, r)
    p.save("Molecular correlates and prediction of NRF2-pathway alterations in TCGA-LUSC",
           "Ordering by mean expression of 19 genes reveals clustering of DNA alterations within subtypes. "
           "F2 reconstructs 11.1% of methylation variation and is lower in altered tumours after adjustment. "
           "In 329 complete cases, the mean three-view AUROC exceeds RNA alone by 0.9 percentage points. "
           "The corrected 95% interval includes zero.",
           {"subtypes": totals, "factors": association, "prediction": prediction})
