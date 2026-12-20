"""Patient-level DNA and expression evidence and prediction on identical held-out folds."""
import json
import numpy as np
import pandas as pd
from scipy.stats import t as student
from matplotlib.colors import ListedColormap
from sklearn import metrics
from artwork import fnum
from .canvas import (require, INK, SECOND, FAINT, WHITE, LINE, BLUE, GREEN, VIOLET, GOLD,
                     CORAL, CPG, MIR, ALT, CONTROL, DIV, SEQ, labels, points, SUB, SHAPE, numeric_axis,
                     raw, fmt, signed, qfmt, spread, subtype_labels, subtype_sort)
from .molecular import profile_matrix
from .illustrations import TARGET_GROUPS
from .planning import split_counts

EN = "Elastic net (3 views)"
RNET = "Elastic net (RNA)"
MG = "MOGONET (3 views)"
TARGET = "Target score (19 genes)"
SUBTYPE = "Subtype only"
CORE = [EN, RNET, TARGET, MG, SUBTYPE]
SHORT = ["Three-view EN", "RNA EN", "Target score", "MOGONET", "Subtype"]
COL = [GREEN, BLUE, VIOLET, CORAL, SECOND]
MG_RUN = "bench_mogonet/rna+meth+mirna_904318b2665a/"
GENES = ["NFE2L2", "KEAP1", "CUL3"]

# Class layers play the role of separate type matrices in ComplexHeatmap::oncoPrint.
MUT = {"Missense_Mutation": "Missense", "In_Frame_Del": "In-frame deletion",
       "Frame_Shift_Del": "Truncating", "Frame_Shift_Ins": "Truncating",
       "Nonsense_Mutation": "Truncating", "Splice_Site": "Splice site"}
EVENT_COLOURS = {"Missense": "#008371", "In-frame deletion": "#c18119",
                 "Truncating": "#24262b", "Splice site": "#9254a2", "AMP": "#be3528", "DEL": "#27559a"}


def alteration_order(label, totals):
    """Sort by gene combinations and split every multi-class event within a cell."""
    t = label[label.nrf2_altered == 1].copy()
    patterns, counts = [], {}
    for g in GENES:
        classes = t[g+"_mut"].fillna("").map(lambda v: tuple(v.split(";")) if v else ())
        for row in totals[totals.symbol == g].itertuples():
            number = sum(row.mutationType in cell for cell in classes)
            require(number == (row.patients if row.qualifies else 0), "Mutation class disagrees with audit")
        types = classes.map(lambda cell: tuple(dict.fromkeys(MUT[k] for k in cell)))
        copies = t[g+"_cna"].fillna("")
        require(set(copies) <= {"", "AMP" if g == "NFE2L2" else "DEL"}, "Unexpected copy call")
        require(((types.map(bool) | copies.ne("")) == t[g+"_alt"].astype(bool)).all(), "DNA union mismatch")
        t[g+"_type"] = types
        t[g+"_copy"] = copies
        t[g+"_order"] = types.map(lambda cell: "".join(str(list(EVENT_COLOURS).index(k)) for k in cell) or "9")
        patterns.append(g+"_alt")
        counts[g] = {"affected": t[g+"_alt"].sum(), "both": (types.map(bool) & copies.ne("")).sum(),
                     "multi_class": types.str.len().gt(1).sum()}
    require((t[patterns].sum(axis=1) > 0).all() and t.subtype.isin(SUB).all(), "Invalid positive profile")
    sort = patterns+[g+"_order" for g in GENES]+[g+"_copy" for g in GENES]+["subtype"]
    t = t.sort_index().sort_values(sort, ascending=[False]*3+[True]*3+[False]*3+[True], kind="stable")
    return t, counts


def protein_records(data, ranges):
    """Use the first named amino acid. The stored indel interval can start earlier."""
    changes = data.NFE2L2_prot.dropna().str.split(";").explode()
    pos = changes.str.extract(r"^(?P<res>[A-Z])(?P<start>[0-9]+)")
    require(pos.notna().all().all(), "Malformed NRF2 protein change")
    pos["start"] = pos.start.astype(int)
    pos["class_name"] = np.where(changes.str.endswith("del"), "In-frame deletion", "Missense")
    # Only observed reference residues, cross-checked against the reviewed human sequence Q16236.
    expected = "W24 Q26 D27 D29 L30 G31 R34 F37 D38 R42 A69 D77 E79 T80 G81 H107 M235 S270 F289 L370"
    require(set(pos.res+pos.start.astype(str)) == set(expected.split()), "Review variant annotation")
    masks = {"all": pos.start.gt(0), "1-97": pos.start.between(1, 97),
             "24-34 or 75-82": pos.start.between(24, 34) | pos.start.between(75, 82),
             "DLG or ETGE": pos.start.between(29, 31) | pos.start.between(79, 82)}
    for key, sel in masks.items():
        check = ranges.loc[key]
        require(sel.sum() == check.records and pos[sel].index.nunique() == check.patients,
                "Record or carrier count changed for "+key)
    return pos


def oncoprint(book):
    lab = book.table("nrf2_labels.tsv", index_col="patient").query("profiled")
    anno = book.table("v113/patient_tracks.tsv", index_col="patient")
    lab = lab.join(anno.subtype, validate="one_to_one")
    summary = book.table("cohort/mutation_types.tsv")
    t, gene_counts = alteration_order(lab, summary)
    ranges = book.table("cohort/nfe2l2_positions.tsv").query("cohort == 'dna'").set_index("protein_start")
    prot = protein_records(t, ranges)
    for symbol, cl in [("Missense_Mutation", "Missense"), ("In_Frame_Del", "In-frame deletion")]:
        expected = summary[(summary.symbol == GENES[0]) & (summary.mutationType == symbol)].records.item()
        require(prot.class_name.eq(cl).sum() == expected, "Protein count mismatch")
    p = book.start("oncoprint", 143)
    p.head(1, 3.2, "a", f"Qualifying DNA events in {len(t)} of {len(lab)} tumours")
    p.head(105.4, 3.2, "b", "By RNA subtype")
    ax = p.axes(16.2, 9.1, 79.3, 32.8)
    ax.set(xlim=(0, len(t)), ylim=(32.8, 0), xticks=[], yticks=[])
    ax.set_axis_off()
    for i, g in enumerate(GENES):
        y = 9*i
        ax.add_patch(rectangle(0, y, len(t), 5, "#edeff1"))
        ax.add_patch(rectangle(0, y+5.4, len(t), 2.45, "#edeff1"))
        for j, (types, cn) in enumerate(zip(t[g+"_type"], t[g+"_copy"])):
            for h, cl in enumerate(types):
                ax.add_patch(rectangle(j+.05, y+h*5/len(types), .9, 5/len(types), EVENT_COLOURS[cl]))
            if cn:
                ax.add_patch(rectangle(j+.05, y+5.4, .9, 2.45, EVENT_COLOURS[cn]))
        p.label(15., 13+y, g, 7.5, ha="right", fontstyle="italic")
        p.label(97.1, 13+y, str(int(gene_counts[g]["affected"])), 7.6, bold=True)
    for j, subtype in enumerate(t.subtype):
        ax.add_patch(rectangle(j, 27.1, 1, 3.75, SUB[subtype]))
    p.label(15, 38.1, "Subtype", 7.35, ha="right")
    for x, label, name in [(3.1, "Missense", "Missense"), (27.7, "In-frame deletion", "In-frame deletion"),
                           (60.5, "Truncating", "Truncating"), (85., "Splice site", "Splice site")]:
        p.keyline(x, 46, label, EVENT_COLOURS[name], "s", 7.35)
    p.keyline(3.1, 51.6, "Amplification", EVENT_COLOURS["AMP"], "s", 7.35)
    p.keyline(27.7, 51.6, "Deep deletion", EVENT_COLOURS["DEL"], "s", 7.35)
    p.label(57.9, 51.6, "Lower strip shows copy number", 7.3)
    frac = {}
    ax = p.axes(107.2, 7.4, 45, 37.2)
    for j, (s, col) in enumerate(SUB.items()):
        group = lab[lab.subtype == s].nrf2_altered
        frac[s] = [int(group.sum()), len(group)]
        yy = 7.4+(j+.24)*9.3
        p.label(107.2, yy, s, 7.45)
        p.label(152.2, yy, f"{int(group.sum())}/{len(group)}", 7.4, ha="right")
        ax.barh(j+.69, group.mean()*100, height=.35, color=col)
    ax.set(xlim=(0, 100), xticks=[0, 25, 50, 75, 100], ylim=(4, 0), yticks=[], xlabel="Altered (%)")
    ax.spines["left"].set_visible(False)
    p.head(1, 61.6, "c", f"NRF2 protein ({len(prot)} records in {prot.index.nunique()} patients)")
    p.label(153.1, 61.8, "Q16236, 605 residues", 7.5, ha="right")
    # Use the annotated length, including the long region without recorded variants.
    left, span = 15.1, 136.5
    def loc(i):
        return left+(i-1)/604*span
    p.rect(left, 75.6, span, 3.45, "#d4dde2", lw=0.)
    p.rect(left, 75.6, loc(97)-left, 3.45, "#acc9d8", lw=0.)
    p.label((left+loc(97))/2, 77.3, "Neh2", 7.05, ha="center")
    for v in sorted(prot.start.unique()):
        p.line(loc(v), 71.9, loc(v), 75.6, SECOND, .62)
    for v in [1, 97, 200, 300, 400, 500, 605]:
        p.label(loc(v), 81.9, str(v), 7.25, ha="center")
    p.label(loc(52), 68.5, f"{int(ranges.loc['1-97', 'records'])} in Neh2", 7.5, ha="center")
    for j, (v, tx) in enumerate(zip([107, 235, 270, 289, 370], [120, 213, 267, 317, 374])):
        p.line(loc(tx), 70, loc(v), 72, SECOND, .58)
        p.label(loc(tx), 68.3, (prot.loc[prot.start == v, "res"].iloc[0])+str(v), 7.1, ha="center")
    p.head(1, 90, "d", "First named residues around the KEAP1-binding motifs")
    p.label(153.1, 90.1, "Windows 24–34 and 75–82", 7.45, ha="right")
    focus = prot[prot.start.between(20, 97)]
    require(len(focus) == ranges.loc["1-97", "records"], "Amino acid outside detail area")
    ax = p.axes(15.1, 96.7, span, 34.8)
    for lo, hi, motif in [(24, 34, "DLG"), (75, 82, "ETGE")]:
        a, b = {"DLG": (29, 31), "ETGE": (79, 82)}[motif]
        ax.axvspan(lo-.5, hi+.5, color="#eaeff2", lw=0., zorder=-2)
        ax.axvspan(a-.5, b+.5, color="#bfd5e1", lw=0., zorder=-1)
        ax.text((a+b)/2, 18.5, motif, va="center", ha="center", fontsize=p.size(7.5), weight="bold")
    for start, g in focus.groupby("start"):
        ax.vlines(start, 0, len(g), color="#657478", lw=.65)
        for j, cl in enumerate(sorted(g.class_name, reverse=True)):
            ax.scatter(start, j+1, marker="o" if cl == "Missense" else "s", c=EVENT_COLOURS[cl],
                       lw=.28, edgecolor=WHITE, s=12.25, zorder=3)
    for v, tx in [(29, 25), (34, 39), (79, 72)]:
        num = int(focus.start.eq(v).sum())
        ax.text(tx, num+.1, f"{prot.loc[prot.start == v, 'res'].iat[0]}{v}", fontsize=p.size(7.3),
                va="center", ha="center")
        ax.plot([v+np.sign(tx-v)*.6, tx-np.sign(tx-v)*1.8], [num, num], c=SECOND, lw=.58)
    ax.set(ylim=(0, 19.8), xlim=(19, 97.6), xticks=[20, 29, 34, 40, 50, 60, 70, 79, 90, 97],
           yticks=[0, 5, 10, 15], xlabel="Amino acid position", ylabel="Variant records")
    p.save("Qualifying DNA alterations and the NRF2 protein sequence",
           "Each altered tumour has separate mutation and copy strips. The classical subtype has the "
           "largest fraction of altered tumours. The protein track spans the human sequence and the detail "
           "shows individual substitutions and deletions at their first named residues near DLG and ETGE.",
           {"genes": gene_counts, "subtype": frac, "positive": len(t), "total": len(lab),
            "records": len(prot), "carriers": prot.index.nunique(), "starts": prot.start.value_counts().to_dict()})


def rectangle(x, y, w, h, colour):
    from matplotlib.patches import Rectangle
    return Rectangle((x, y), w, h, facecolor=colour, lw=0., antialiased=False)



def expression(book):
    score = book.table("nrf2_target_score.tsv", index_col="patient")
    estimates = book.table("nrf2_target_score_stats.tsv", index_col="subtype").loc[["All", *SUB]]
    pat = subtype_sort(book.table("v113/patient_tracks.tsv", index_col="patient"))
    order = pat[pat.nrf2_altered.notna()]
    require(len(order) == len(score) and set(score.index) == set(order.index), "Different labelled tumours")
    score = score.loc[order.index]
    require(score.nrf2.eq(order.nrf2_altered).all() and score.subtype.eq(order.subtype).all(),
            "Expression panel does not match the DNA registry")
    genes = [gene for _, group in TARGET_GROUPS for gene in group]
    z = book.table("nrf2_target_z.tsv", index_col=0).loc[order.index, genes]
    np.testing.assert_allclose(z.mean(), 0, atol=1e-10)
    np.testing.assert_allclose(z.std(), 1, atol=1e-10)
    np.testing.assert_allclose(z.mean(axis=1), score.score, atol=1e-12)
    high = score.nrf2.eq(1)
    diff = z[high].mean()-z[~high].mean()
    require(diff.between(0, 1.56).all(), "Review signed expression effects")
    p = book.start("expression", 142)
    p.head(1, 3.2, "a", f"Target expression in {len(z)} DNA-profiled tumours")
    p.keyline(78, 3.2, "Altered", ALT, "s")
    p.keyline(96.8, 3.2, "Reference", CONTROL, "s")
    p.head(124, 3.2, "b", "Gene shifts")
    left, span, top, row_h = 19.8, 97.9, 26.1, 3.13
    edges = subtype_labels(p, order, left, 13.2, span, n=False, height=2.3)
    p.label(15.8, 18.1, "DNA", 7.3, ha="right")
    p.label(15.8, 22.8, "Score", 7.3, ha="right")
    profile_matrix(p, left, 16.25, span, 3.6, score[["nrf2"]].T, edges, cmap=ListedColormap([CONTROL, ALT]),
                   vmin=0, vmax=1)
    profile_matrix(p, left, 20.55, span, 4.3, score[["score"]].T, edges, vmin=-1.8, vmax=1.8)
    ax = profile_matrix(p, left, top, span, len(genes)*row_h, z.T, edges, vmin=-4.2, vmax=4.2)
    for j, gene in enumerate(genes):
        p.label(16, top+(j+.5)*row_h, gene, 7.15, ha="right", fontstyle="italic")
    count = 0
    for (_, ls), c in zip(TARGET_GROUPS, [GREEN, BLUE, GOLD, VIOLET, CORAL]):
        p.line(17.8, top+count*row_h+.15, 17.8, top+(count+len(ls))*row_h-.15, c, 2.45)
        if count:
            ax.axhline(count, c=WHITE, lw=.72)
        count += len(ls)
    p.label(137.8, 13.5, "Altered minus\nreference", 7.55, ha="center", linespacing=1.33)
    ax = p.axes(124.7, top, 27, len(genes)*row_h)
    ax.hlines(np.arange(len(z.columns)), 0, diff, lw=1.07, color="#a6c8c0")
    ax.scatter(diff, np.arange(len(diff)), marker="o", c=GREEN, s=12.8, lw=0., zorder=3)
    ax.set(ylim=(len(genes)-.5, -.5), xticks=[0, .5, 1, 1.5], yticks=[], xlim=(0, 1.61), xlabel="Mean Δz")
    p.label(16, 91.4, "Gene z", 7.45, ha="right")
    p.ramp(left+1, 90.2, 31, -4.2, 4.2)
    p.label(62.1, 91.4, "Panel mean", 7.45)
    p.ramp(83.8, 90.2, 31, -1.8, 1.8)
    p.head(1, 102, "c", "Mean of the 19 z-scores")
    ax = p.axes(12.1, 108.5, 40.1, 25.9)
    for j, (positive, col, mark) in enumerate([(False, CONTROL, "o"), (True, ALT, "^")]):
        raw(ax, score.loc[high == positive, "score"], j, col, .4, mark, 5.45)
    ax.set_xticks([0, 1], ["Reference", "Altered"])
    ax.set(ylabel="Panel score", ylim=(-1.9, 1.85), yticks=[-1.5, 0, 1.5], xlim=(-.55, 1.55))
    p.head(62, 102, "d", "Descriptive discrimination")
    p.label(138, 102, "Altered / reference", 7.4, ha="center")
    ax = p.axes(78.4, 107, 40.25, 23.1)
    numeric_axis(ax, zero=True, baseline=.5)
    for j, rec in enumerate(estimates.itertuples()):
        g = score if rec.Index == "All" else score[score.subtype == rec.Index]
        require(np.isclose(metrics.roc_auc_score(g.nrf2, g.score), rec.AUROC) and
                g.nrf2.sum() == rec.n_altered and (g.nrf2 == 0).sum() == rec.n_reference, "Wrong subtype AUROC")
        require(.30 < rec.auc_lo < rec.auc_hi <= 1., "Adjust AUC limits")
        points(ax, rec.AUROC, j, rec.auc_lo, rec.auc_hi, SUB.get(rec.Index, INK), ["D", *SHAPE][j], size=3.95)
        p.label(138., 107+(j+.5)*23.1/5., f"{rec.n_altered} / {rec.n_reference}", 7.55, ha="center")
    labels(ax, np.arange(len(estimates)), estimates.index)
    ax.set(ylim=(4.5, -.5), xticks=[.4, .6, .8, 1], xlim=(.30, 1.02), xlabel="AUROC and 95% CI")
    p.save("The 19-gene expression panel and a DNA-defined outcome",
           "Genes are grouped by function. All nineteen have higher means in altered tumours. The panel "
           "score overlaps between DNA groups, particularly within expression subtypes. Pointwise bootstrap "
           "intervals show limited precision in the basal and secretory groups.",
           {"heatmap": list(z.T.shape), "range": [z.min().min(), z.max().max()],
            "AUROC": estimates.AUROC.to_dict(), "differences": diff.to_dict()})


def adjusted(book):
    eff = book.table("latent/mofa_nrf2_sensitivities.tsv")
    p = book.start("adjusted", 124)
    factors = [f"Factor{k}" for k in range(1, 14)]
    p.head(1, 3.3, "a", "Differences by DNA label")
    p.head(77.8, 3.3, "b", "Choice of adjustment variables")
    ax = p.axes(8.7, 18.7, 45.4, 80.6)
    for i, (name, title, col, marker) in enumerate([("unadjusted", "Marginal", SECOND, "o"),
                                                   ("subtype_estimate", "Adjusted", BLUE, "D")]):
        t = eff[eff.model == name].set_index("factor").loc[factors]
        points(ax, t.difference_sd, np.arange(len(t))+(i-.5)*.37, t.lo, t.hi, col, marker, 3.6, i == 0,
               capsize=1.38)
        p.keyline(8.3+i*22., 10.1, title, col if i else WHITE, marker, mec=col, mew=.86)
        require(t.lo.min() > -1.2 and t.hi.max() < 1.2, "DNA interval outside limits")
    p.label(65.2, 10.1, "Adjusted", 7.45, ha="center")
    p.label(65.2, 14.6, "BH q", 7.45, ha="center")
    for j, v in enumerate(t.q):
        p.label(65.2, 18.7+(j+.5)*6.2, qfmt(v), 7.55, bold=bool(v < .05), ha="center")
    numeric_axis(ax, zero=True)
    labels(ax, range(len(factors)), [fnum(f) for f in factors])
    ax.set(ylim=(12.5, -.5), xlim=(-1.2, 1.2), xticks=[-1, -.5, 0, .5, 1], xlabel="Mean difference (SD)")
    models = ["unadjusted", "subtype_only", "estimate_only", "subtype_estimate", "matched_estimate",
              "subtype_absolute"]
    adjustments = ["None", "Subtype", "ESTIMATE", "Subtype and\nESTIMATE",
                   "Subtype and\nESTIMATE", "Subtype and\nABSOLUTE"]
    ax = p.axes(101.9, 18.7, 50.2, 80.6)
    numeric_axis(ax, zero=True)
    for j, (k, col, marker) in enumerate([(1, CORAL, "o"), (2, GREEN, "^"), (5, GOLD, "s"), (6, VIOLET, "D")]):
        sel = eff[eff.factor == "Factor"+str(k)].set_index("model").loc[models]
        require(sel.lo.min() > -1.2 and sel.hi.max() < 1.2, "Sensitivity interval outside limits")
        points(ax, sel.difference_sd, np.arange(len(sel))+(j-1.5)*.19, sel.lo, sel.hi, col, marker,
               size=3.5, capsize=1.2)
        p.keyline(96+j*15, 10.1, f"F{k}", col, marker)
    yy = np.arange(len(sel))
    ax.axhline(3.5, color=SECOND, lw=.7)
    ax.axhspan(3.5, 5.5, color=FAINT, lw=0., zorder=-1)
    labels(ax, yy, [f"{lab}\n(n = {n})" for lab, n in zip(adjustments, sel.n)])
    ax.set(ylim=(len(yy)-.5, -.5), xlim=(-1.2, 1.2), xticks=[-1, -.5, 0, .5, 1], xlabel="Mean difference (SD)")
    p.label(2, 116.6, "Adjusted for subtype and ESTIMATE purity", 7.4)
    p.label(79, 116.6, "Shading marks the same patients with both purity measures.", 7.35)
    p.save("Marginal and conditional factor contrasts",
           "The large F1 contrast approaches zero after adjustment for subtype. F2 and F6 remain negative. "
           "The last two rows compare RNA-derived and DNA-derived purity within the same patients. "
           "All estimates are conditional on the fitted factors.",
           {"models": models, "adjusted": t.difference_sd.to_dict(), "adjusted_q": t.q.to_dict(),
            "sensitivity_n": sel.n.to_dict()})


def checked_scores(pred, models, schedule, labels):
    """Align the same person and split across models before pooling or comparing."""
    ix = ["patient", "repeat", "outer_fold"]
    a = pred[pred.model.isin(models)]
    require(a[ix+["p", "y"]].notna().all().all() and len(models) == len(set(models)),
            "Missing prediction or duplicated model")
    split_counts(schedule, labels)
    expected = schedule.loc[schedule.set.eq("test"), ix].set_index(ix).sort_index()
    s = a.pivot(index=ix, columns="model", values="p").sort_index()
    require(s.index.equals(expected.index), "Patient or held-out split changed")
    require(set(s) == set(models) and s.shape == (1645, len(models)) and
            ((s >= 0) & (s <= 1)).all().all(), "Incomplete or incompatible test scores")
    require((a.groupby("patient").y.nunique() == 1).all(), "DNA label changed across scores")
    y = a.groupby(ix).y.first().reindex(s.index)
    require(np.array_equal(y.to_numpy(), labels.loc[s.index.get_level_values("patient")].to_numpy()),
            "Predictions disagree with the DNA labels")
    require((y.isin([0, 1])).all() and (s.groupby(level=0).size() == 5).all() and
            not s.index.droplevel(-1).duplicated().any(), "Repeated or invalid patient records")
    require((y.groupby(level=1).sum() == 95).all() and
            list(y.index.levels[1]) == list(range(1, 6)), "Repeat composition changed")
    return s, y


def aligned_predictions(book, names):
    return checked_scores(book.table("benchmark/predictions.tsv"), names,
                          book.table("bench_data/folds.tsv"),
                          book.table("bench_data/labels.tsv", index_col="patient").nrf2)


def curves(book):
    s, y = aligned_predictions(book, CORE)
    truth, mean = y.groupby(level=0).first(), s.groupby(level=0).mean()
    d = book.table("benchmark/summary.tsv", index_col="model").loc[CORE]
    p = book.start("curves", 103.5)
    p.head(1, 3.5, "a", "Receiver operating characteristic")
    p.label(153.5, 3.5, f"{len(truth)} patients, five test scores per patient", 7.7, SECOND, ha="right")
    p.head(1, 54.5, "b", "Precision and recall")
    p.label(153.5, 54.5, f"Positive fraction   {int(truth.sum())}/{len(truth)} ({truth.mean():.1%})",
            7.7, SECOND, ha="right")
    for i, (name, title, col) in enumerate(zip(CORE, SHORT, COL)):
        # As in the ranking routines in scikit-learn, retain ties at one threshold.
        fpr, tpr, _ = metrics.roc_curve(truth, mean[name], drop_intermediate=False)
        prec, rec, _ = metrics.precision_recall_curve(truth, mean[name], drop_intermediate=False)
        auc, ap = metrics.auc(fpr, tpr), -np.dot(np.diff(rec), prec[:-1])
        np.testing.assert_allclose([auc, ap], [d.loc[name, "pooled_auc"], d.loc[name, "pooled_ap"]], atol=1e-12)
        x, edge = 12.5 + i*28.85, 24.7
        for row, (desc, val) in enumerate([("AUROC", auc), ("AP", ap)]):
            top = 14.5+51*row
            p.label(x+edge/2, top-4.9, title, 7.85, INK, True, "center")
            ax = p.axes(x, top, edge, edge)
            if row == 0:
                ax.plot([0, 1], [0, 1], ls=(0, (3, 2)), c="#68737c", lw=.76)
                ax.plot(fpr, tpr, c=col, lw=1.05)
            else:
                numeric_axis(ax, "y", zero=True, baseline=truth.mean())
                # Recall is decreasing. 'post' draws the precision at the higher recall.
                ax.step(rec, prec, where="post", c=col, lw=1.05)
            ax.set(xticks=[0, .5, 1], yticks=[0, .5, 1], xlim=(-.023, 1.025), ylim=(-.023, 1.025))
            ax.set_xticklabels(["0", "0.5", "1"])
            if i:
                ax.tick_params(axis="y", labelleft=False)
            else:
                ax.set_yticklabels(["0", "0.5", "1"])
                ax.set_ylabel(["True-positive rate", "Precision"][row])
            p.label(x+edge/2, top+edge+10.2, f"{desc}  {val:.3f}", 7.8, col, True, "center")
    p.label(82.5, 46.32, "False-positive rate", 7.95, ha="center")
    p.label(82.5, 97.32, "Recall", 7.95, ha="center")
    p.save("Patient-level ROC and precision–recall curves",
           "The three-view elastic net, RNA elastic net and target score discriminate similarly. "
           "Each patient contributes one mean held-out score. The subtype-only baseline has the lowest "
           "pooled average precision of the five models.",
           d[["pooled_auc", "pooled_ap"]].to_dict("index"))


def recheck_interval(v, row):
    """Independent check of the paired corrected t interval, with the study's 1:4 ratio."""
    require(len(v) == row.n == 25 and row.ratio == .25 and np.isfinite(v).all(), "Invalid paired comparison")
    se = np.std(v, ddof=1)*np.sqrt(.25 + 1/len(v))
    margin = student.isf(.025, len(v)-1) * se
    np.testing.assert_allclose([v.mean(), se, v.mean()-margin, v.mean()+margin],
                               [row.difference, row.se, row.lo, row.hi], atol=2e-12)


def comparisons(book):
    fold = book.table("benchmark/fold_metrics.tsv")
    ct = book.table("benchmark/contrasts.tsv")
    p = book.start("comparisons", 120)
    meth, mir = "Elastic net (methylation)", "Elastic net (microRNA)"
    names = [EN, RNET, TARGET, meth, mir, MG, "GCN (RNA)", SUBTYPE]
    labs = ["Three-view EN", "RNA EN", "Target score", "Methylation EN", "miRNA EN", "MOGONET", "RNA GCN", "Subtype"]
    row_defs = [(EN, RNET, "Three-view EN"), (EN+" seeded", RNET+" seeded", "EN, seeded refit"),
                (TARGET, RNET, "Target score"), (meth, RNET, "Methylation EN"), (mir, RNET, "miRNA EN"),
                (MG, RNET, "MOGONET"), (MG+" single", RNET, "MOGONET, single"), (SUBTYPE, RNET, "Subtype")]
    colors = [GREEN, BLUE, VIOLET, GOLD, GOLD, CORAL, CORAL, SECOND]
    yy = np.arange(len(names))
    records = {}
    sides = []
    for k, (stat, title) in enumerate([("AUROC", "AUROC"), ("AP", "Average precision")]):
        x = 1+78*k
        p.head(x, 3.5, "ab"[k], title+" across 25 test folds")
        ax = p.axes(x+24, 10.5, 40.2, 41)
        wide = fold.pivot(index=["repeat", "outer_fold"], columns="model", values=stat)
        require(len(wide) == 25 and wide.notna().all().all(), "Incomplete repeated validation")
        p.label(x+74.2, 8, "Mean", 7.25, SECOND, True, "right")
        for i, (name, col) in enumerate(zip(names, colors)):
            vals = wide[name]
            ax.scatter(vals, i+spread(vals, .33, bins=10), s=7.1, c=col, alpha=.68, lw=0)
            for co, lw in [(WHITE, 2.95), (INK, 1.4)]:
                ax.plot([vals.mean()]*2, [i-.33, i+.33], c=co, lw=lw)
            p.label(x+74.1, 10.5+41*(i+.5)/8, fmt(vals.mean(), 3), 7.7, ha="right")
        lim, ticks = [((.68, 1.013), [.7, .8, .9, 1.]), ((.36, 1.024), [.4, .6, .8, 1.])][k]
        require(wide[names].min().min() > lim[0] and wide[names].max().max() < lim[1],
                "Test statistic outside plot")
        labels(ax, yy, labs)
        ax.set(ylim=(7.5, -.5), xticks=ticks, xlim=lim)
        ax.grid(axis="x")
        sides.append((wide, stat, x))
    for k, (wide, stat, x) in enumerate(sides):
        p.head(x, 62.5, "cd"[k], stat+" difference from RNA EN")
        ax = p.axes(x+24, 69, 40.2, 41)
        lo, hi, ticks = [(-.137, .055, [-.1, -.05, 0, .05]), (-.352, .118, [-.3, -.2, -.1, 0, .1])][k]
        numeric_axis(ax, zero=True)
        p.label(x+74.2, 67, "Difference", 7.25, SECOND, True, "right")
        records[stat] = {}
        for i, (name, ref, lab) in enumerate(row_defs):
            sel = ct[(ct.model == name) & (ct.reference == ref) & (ct.metric == stat)]
            require(len(sel) == 1, "Missing comparison for "+lab)
            t = sel.iloc[0]
            recheck_interval((wide[name]-wide[ref]).to_numpy(), t)
            require(t.lo > lo and t.hi < hi, "Contrast outside axis")
            cl = GREEN if i < 2 else INK
            points(ax, t.difference, i, t.lo, t.hi, cl, "D" if i < 2 else "o", 3.6, open_mark=i == 1)
            p.label(x+74.2, 69+41*(i+.5)/8, signed(t.difference, 3), 7.45, cl, i < 2, "right")
            records[stat][lab] = [float(t[c]) for c in ["difference", "lo", "hi"]]
        ax.set(ylim=(7.5, -.5), xticks=ticks, xlim=(lo, hi))
        ax.set_xticklabels(["0" if t == 0 else signed(t, 2-k) for t in ticks])
        labels(ax, yy, [a[2] for a in row_defs])
    p.label(77.5, 117.8, "Paired mean difference and corrected 95% confidence interval", 7.9, ha="center")
    p.save("Fold performance and paired contrasts",
           "The three-view elastic net exceeds its RNA counterpart by 0.009 in mean test AUROC "
           "and 0.021 in average precision. Both corrected intervals include zero. "
           "Each small point is one evaluation on the same set of 25 held-out folds.", records)


def checked_seeds(book, graph):
    """Match all 75 seed estimates and 25 ensemble AUROCs to the benchmark."""
    seeds = []
    require(len(graph) == 25 and not graph.duplicated(["repeat", "outer_fold"]).any(),
            "Invalid graph checks")
    for row in graph.itertuples():
        path = MG_RUN+f"fold_r{row.repeat}_f{row.outer_fold}.json"
        data = json.loads(book.source(path).read_text())
        require((data["repeat"], data["outer_fold"], data["n_test"], data["edges_per_node"]) ==
                (row.repeat, row.outer_fold, row.n, row.k), "Different test graph")
        require([v["seed"] for v in data["per_seed"]] == [1, 2, 3], "Missing graph seed")
        v = np.array([s["batch"]["auroc"] for s in data["per_seed"]])
        np.testing.assert_allclose([v.min(), v.max(), np.ptp(v), data["seed_ensemble"]["auroc"]],
                                   [row.seed_min, row.seed_max, row.seed_range, row.ensemble], atol=1e-12)
        seeds.append(v)
    return np.vstack(seeds)


def confidence(book):
    names = [EN, RNET, TARGET, MG, "GCN (RNA)"]
    s, truth = aligned_predictions(book, names+[MG+" single"])
    graphs = book.table("benchmark/graph_checks.tsv")
    summary = book.table("benchmark/summary.tsv", index_col="model")
    p = book.start("confidence", 118)
    p.head(1, 3.5, "a", "Held-out scores by DNA label")
    p.keyline(21, 10.1, "Reference", CONTROL, "o", ms=3.9)
    p.keyline(43, 10.1, "Positive", ALT, "^", ms=4.2)
    p.label(77.8, 8.6, "Extreme scores", 7.45, INK, True, "center")
    p.line(62, 11.15, 93.3, 11.15)
    for x, text in zip([66, 77.5, 89.2], ["<0.01", ">0.99", "Wrong"]):
        p.label(x, 13.85, text, 7.2, SECOND, ha="center")
    ax = p.axes(20.3, 16, 39.6, 42)
    tails = {}
    for i, name in enumerate(names):
        d = s[name]
        a, b = (d < .01), (d > .99)
        wrong = int(((a & (truth == 1)) | (b & (truth == 0))).sum())
        require((a | b).sum() == summary.loc[name, "extreme"] and wrong == summary.loc[name, "extreme_wrong"],
                "Inconsistent extreme score count")
        tails[name] = [int(a.sum()), int(b.sum()), wrong]
        for j, (col, mark) in enumerate([(CONTROL, "o"), (ALT, "^")]):
            v = d[truth == j]
            yy = i+(j-.5)*.4+spread(v, width=.165, bins=32)
            ax.scatter(v, yy, marker=mark, s=2.15 if not j else 3.2, color=col, alpha=.36, lw=0)
        if i:
            ax.axhline(i-.5, color="#e2e4e6", lw=.45, zorder=-1)
        for k, (x, count) in enumerate(zip([66, 77.5, 89.2], tails[name])):
            p.label(x, 16+42*(i+.5)/5, f"{count:,}", 7.6, INK, k == 2, "center")
    labels(ax, np.arange(5), SHORT[:4]+["RNA GCN"])
    ax.set(xlim=(-.035, 1.035), xticks=[0, .25, .5, .75, 1], ylim=(4.5, -.5),
           xlabel="Predicted probability")
    numeric_axis(ax, zero=True, baseline=.5)
    p.head(96, 3.5, "b", "MOGONET evaluation")
    batch, solo = s[MG], s[MG+" single"]
    flip = (batch >= .5) != (solo >= .5)
    changed = int(flip.groupby(level=0).any().sum())
    p.label(96, 10.1, f"{flip.sum()} calls change in {changed} patients", 7.7)
    ax = p.axes(108, 16, 42, 42)
    ax.plot([0, 1], [0, 1], c=LINE, lw=.8, zorder=0)
    for dim in ("x", "y"):
        numeric_axis(ax, dim, True, .5)
    for side, color, marker in [(~flip, BLUE, "o"), (flip, CORAL, "D")]:
        ax.scatter(batch[side], solo[side], c=color, marker=marker, s=6 if color == BLUE else 8.6,
                   alpha=.46 if color == BLUE else .93, lw=0)
    ax.set(xlabel="Batch", ylabel="Single patient", xticks=[0, .25, .5, .75, 1],
           yticks=[0, .25, .5, .75, 1], xlim=(-.035, 1.035), ylim=(-.035, 1.035))
    p.head(1, 73, "c", "MOGONET across initialisations")
    p.keyline(101, 73, "Individual seed", VIOLET, "o", ms=3.7)
    p.keyline(132, 73, "Ensemble", INK, "D", ms=3.9)
    g = graphs[graphs.model == MG].sort_values(["repeat", "outer_fold"])
    v = checked_seeds(book, g)
    ax = p.axes(12, 78.4, 141, 28)
    x = np.arange(len(g))
    for j in [1, 3]:
        ax.axvspan(j*5-.5, (j+1)*5-.5, color=FAINT, lw=0, zorder=-1)
    ax.vlines(x-.085, g.seed_min, g.seed_max, lw=1.03, color=VIOLET)
    ax.scatter(np.repeat(x-.085, 3), v.flatten(), color=VIOLET, s=11, lw=0, zorder=3)
    ax.scatter(x+.148, g.ensemble, color=INK, marker="D", s=14.75, lw=.45, edgecolors=WHITE, zorder=4)
    require(min(v.min(), g.ensemble.min()) > .61 and max(v.max(), g.ensemble.max()) < 1., "AUROC outside range")
    ax.set(ylim=(.605, 1), yticks=[.7, .8, .9, 1], ylabel="AUROC", xlim=(-.5, 24.5))
    ax.set_xticks(x, list("12345")*5)
    ax.grid(axis="y")
    for j in range(5):
        p.label(12+141*(j+.5)/5, 114.75, f"Repeat {j+1}", 7.85, ha="center")
    p.save("Extreme predictions and sensitivity to the graph",
           "Of 1,645 scores per model, MOGONET produces 1,061 below 0.01 or above 0.99. "
           "118 of these are wrong. Scoring one test case at a time changes 36 calls among 30 patients. "
           "Vertical segments connect the three seed AUROCs within each split. Diamonds show ensembles.",
           {"tails": tails, "changed": int(flip.sum()), "patients": changed, "n": len(batch),
            "max_change": float((batch-solo).abs().max()), "seed_ranges": g.seed_range.to_list(),
            "individual_seed_auc": v, "ensemble_above_all_seeds": int((g.ensemble > v.max(axis=1)).sum())})


def ranked_matrices(book):
    """Keep every tie at the display boundary. Preserve zeros distinct from screening."""
    e = book.table("bench_biomarkers/biomarkers_enet.tsv").query("view == 'rna'").sort_values("rank")
    m = book.table("bench_biomarkers/biomarkers_mogonet.tsv").query("view == 'rna'").sort_values("rank")
    ec = book.table("bench_enet/enet_rna+meth+mirna_coef.tsv")
    ec = ec[ec.feature.str.startswith("rna:")].copy()
    ec["feature"] = ec.feature.str.removeprefix("rna:")
    parts = []
    for r in range(1, 6):
        for f in range(1, 6):
            df = book.table(MG_RUN+f"importance_r{r}_f{f}.tsv").query("view == 'rna'")
            require(len(df) == 2000 and (df.repeat == r).all() and (df.outer_fold == f).all() and
                    df.importance.notna().all(), "Unexpected MOGONET ablation")
            parts.append(df)
    idx = pd.MultiIndex.from_product([range(1, 6), range(1, 6)], names=["repeat", "outer_fold"])
    coef = ec.pivot(index="feature", columns=idx.names, values="coef").loc[e.feature, idx]
    abl = pd.concat(parts).pivot(index="feature", columns=idx.names, values="importance").loc[m.feature, idx]
    require((ec.coef.ne(0) & ec.coef.notna()).all(), "Invalid sparse coefficient table")
    np.testing.assert_array_equal(coef.count(axis=1), e.n_nonzero)
    np.testing.assert_array_equal(abl.count(axis=1), m.n_selected)
    np.testing.assert_allclose(coef.mean(axis=1), e.mean_coef, atol=1e-12)
    np.testing.assert_allclose(abl.fillna(0).mean(axis=1), m.importance, atol=1e-12)
    e = e[e.n_nonzero >= 24]
    m = m[m.importance >= m.importance.iloc[9]]
    return ((e, coef.loc[e.feature]), (m, abl.loc[m.feature]))


def draw_ranking(p, k, ranked, values):
    x = 1+78*k
    p.head(x, 3.5, "ab"[k], ["Elastic-net coefficients", "MOGONET ablation"][k])
    p.label(x+2, 9.5, "Repeat", 7.35, SECOND)
    p.label(x+63.5, 9.5, "n", 7.45, INK, ha="center", fontstyle="italic")
    p.label(x+71.2, 9.5, "Mean", 7.35, INK, ha="center")
    left, top, w, step = x+14.25, 12.5, 46, 3.98
    for j in range(5):
        p.label(left+w*(j+.5)/5, 9.5, str(j+1), 7.4, ha="center")
    ax = p.axes(left, top, w, step*len(ranked))
    mat = values.to_numpy()
    lo, hi, cmap = [(.0, .18, SEQ), (-50, 50, DIV)][k]
    require(lo <= np.nanmin(mat) and np.nanmax(mat) <= hi, "Ranking outside colour scale")
    ax.pcolormesh(mat, cmap=cmap, vmin=lo, vmax=hi, lw=.24, edgecolors="#dde1e4", antialiased=True)
    miss = np.where(np.isnan(mat))
    ax.scatter(miss[1]+.5, miss[0]+.5, s=6, marker="x", c=SECOND, lw=.72)
    ax.vlines([5, 10, 15, 20], 0, len(ranked), colors="#626e77" if k else WHITE, lw=.9)
    ax.set(xlim=(0, 25), ylim=(len(ranked), 0))
    ax.set_axis_off()
    for i, t in enumerate(ranked.itertuples()):
        y = top+step*(i+.5)
        p.label(left-1.05, y, t.feature, 7.35, ha="right", fontstyle="italic")
        p.label(x+63.5, y, str(t.n_selected if k else t.n_nonzero), 7.35, ha="center")
        p.label(x+71.3, y, fmt(t.importance if k else t.mean_coef, 3), 7.3, ha="center")
    p.label(x+.6, 73.1, ["Coefficient", "2,000 × drop in macro-F1"][k], 7.65)
    p.ramp(x+37, 71.8, 24, lo, hi, cmap, [["0", "0.09", "0.18"], ["−50", "0", "50"]][k])
    p.keyline(x+2.6, 81, ["Zero coefficient", "Outside feature screen"][k], SECOND, "x", ms=3.4)
    if k:
        p.keyline(x+39, 81, "No change", DIV(.5), "s", ms=4.4, mec=LINE, mew=.62)


def features(book):
    rankings = ranked_matrices(book)
    groups = ["WikiPathways NRF2 pathway", "Factor 1, positive pole", "Factor 2, negative pole",
              "Factor 6, negative pole"]
    overlap = pd.concat([book.table(f"bench_biomarkers/biomarker_overlap{suffix}.tsv") for suffix in ["", "_all"]])
    np.testing.assert_allclose(overlap.expected, overlap.n_top*overlap.n_ref/overlap.universe_size, atol=1e-12)
    np.testing.assert_allclose(overlap.fold, overlap.overlap/overlap.expected, atol=1e-12)
    require((overlap.n_top == 100).all() and overlap.fold.max() < 21, "Unexpected comparison")
    p = book.start("features", 135)
    for k, (ranked, mat) in enumerate(rankings):
        draw_ranking(p, k, ranked, mat)
    for i, (method, col) in enumerate([("Elastic net", GREEN), ("MOGONET", CORAL)]):
        x = 1+78*i
        p.head(x, 88, "cd"[i], method+" overlap among 100 RNA features")
        p.keyline(x+16, 94, "2,227 genes", col, ms=4.2)
        p.keyline(x+43.5, 94, "17,449 genes", WHITE, ms=4.2, mec=col, mew=1)
        p.label(x+71.8, 94, "Hits", 7.55, ha="center")
        ax = p.axes(x+26, 97, 41.3, 26)
        sets = overlap[overlap.method == method]
        base, broad = [sets[sets.universe_size == u].set_index("reference").loc[groups]
                       for u in (2227, 17449)]
        require((base.genes == broad.genes).all() and (base.overlap == broad.overlap).all(),
                "Hit list changed with reference")
        numeric_axis(ax, zero=True, baseline=1)
        for j, count in enumerate(base.overlap):
            p.label(x+71.8, 97+(j+.5)*26/4, str(count), 7.65, ha="center")
        yy = np.arange(4)
        ax.hlines(yy, base.fold, broad.fold, colors=col, lw=1.1)
        ax.scatter(base.fold, yy, c=col, s=19, lw=.5, zorder=4)
        ax.scatter(broad.fold, yy, facecolor=WHITE, edgecolors=col, s=19, lw=1.03, zorder=4)
        labels(ax, yy, ["NRF2 pathway", "F1 positive", "F2 negative", "F6 negative"])
        ax.set(ylim=(3.5, -.5), xticks=[0, 5, 10, 15, 20], xlim=(0, 21.7), xlabel="Observed / expected")
    ablations = rankings[1][1]
    p.save("RNA features across folds and sensitivity to the reference set",
           "Thirteen RNA genes have non-zero coefficients in at least 24 fits. SLC7A11 and SRXN1 "
           "share the highest graph ablation score. Each changes the metric on the same three splits. "
           "The overlap ratio changes when eligibility expands to the wider gene universe.",
           {"n_displayed": [len(v[0]) for v in rankings],
            "nonzero_ablations": {g: [list(map(int, row)) for row in a[a.notna() & a.ne(0)].index]
                                  for g, a in ablations.iterrows()},
            "overlaps": overlap[["method", "reference", "universe_size", "n_ref",
                                 "overlap", "expected", "fold"]].to_dict("records")})


def example_data(book):
    """Selected views of the prediction set. No model fits or additional tests."""
    sites = ["cg01857475", "cg03817911", "cg26614816"]
    profiles = [book.table("bench_data/"+name+".tsv.gz", index_col="patient", usecols=["patient", *columns])
                for name, columns in [("rna_log2rsem", ["TXNRD1", "EID3"]), ("methylation_mvalues", sites),
                                      ("mirna_log2", ["hsa-mir-100"])]]
    status = book.table("bench_data/labels.tsv", index_col="patient")
    d = pd.concat([status, *profiles], axis=1)
    require(len(d) == 329 and d.index.is_unique and d.notna().all().all() and
            d.nrf2.value_counts().to_dict() == {0: 234, 1: 95}, "Missing examples")
    ann = book.table("cpg_annotation.tsv", index_col="cpg").loc[sites]
    require((ann.chr == "chr12").all() and ann.pos.is_monotonic_increasing and
            all(set(x.split(";")) == {"TXNRD1", "EID3"} for x in ann.UCSC_RefGene_Name),
            "Check genome build or gene annotation")
    t = book.table("omics/cis_filtered.tsv").query("gene == 'TXNRD1'").set_index("cpg").loc[sites]
    r = [a.corr(method="spearman").loc[["TXNRD1", "EID3"], sites]
         for a in (d, d[d.nrf2 == 0], d[d.nrf2 == 1])]
    # 'rho' uses the packaged prediction matrices. The restricted source contrast
    # precedes four-decimal export and can differ slightly through rank ties.
    np.testing.assert_allclose(r[0].loc["TXNRD1"], t.rho, atol=1e-12)
    np.testing.assert_array_equal(t.rho.round(3), t.rho_restricted.round(3))
    require(t.dmp.to_list() == ["ns", "ns", "gained"], "Tissue contrasts changed")
    co = book.table("bench_enet/enet_rna+meth+mirna_coef.tsv")
    co["id"] = co.feature.str.split(":", n=1).str[1]
    sel = [*sites, "hsa-mir-100"]
    c = co[co.id.isin(sel)].pivot(index=["repeat", "outer_fold"], columns="id", values="coef")
    c = c.reindex(index=pd.MultiIndex.from_product([range(1, 6), range(1, 6)]), columns=sel)
    m = book.table("bench_biomarkers/biomarkers_enet.tsv").set_index("feature").loc[sel]
    np.testing.assert_array_equal(c.count(), m.n_nonzero)
    np.testing.assert_allclose(c.mean(), m.mean_coef, atol=1e-12)
    return d, ann, r, c


def examples(book):
    d, ann, r, coeff = example_data(book)
    p = book.start("examples", 142)
    p.head(1, 3.5, "a", "CpGs annotated to both TXNRD1 and EID3")
    p.label(154, 3.5, f"Chromosome 12, hg19   ·   {ann.pos.max()-ann.pos.min()} bp", 7.7, ha="right")
    p.line(8, 14.2, 148, 14.2, SECOND, .9)
    for site, pos in ann.pos.items():
        x = 20+115*(pos-ann.pos.min())/(ann.pos.max()-ann.pos.min())
        p.label(x, 10.1, site, 7.8, INK, True, "center")
        p.board.plot(x, 14.2, color=CPG, marker="o", markersize=4.4, lw=0)
        p.label(x, 18.1, f"{pos:,}", 7.45, ha="center")
    p.head(1, 24.5, "b", "RNA abundance, log₂(RSEM + 1)")
    p.label(67, 24.5, "All (329)", 7.55, ha="center")
    p.keyline(85, 24.5, "Reference (234)", CONTROL, ms=3.9)
    p.keyline(119, 24.5, "Altered (95)", ALT, "^", ms=4.1)
    for j, site in enumerate(ann.index):
        x = 15.2+47.25*j
        p.label(x+19.5, 30, site, 7.7, INK, True, "center")
        for i, gene in enumerate(["TXNRD1", "EID3"]):
            top = 38.3+i*27.4
            ax = p.axes(x, top, 39, 20.75)
            for k, (col, mark) in enumerate([(CONTROL, "o"), (ALT, "^")]):
                t = d[d.nrf2 == k]
                ax.scatter(t[site], t[gene], marker=mark, s=5.6 if not k else 8.5, lw=0, c=col, alpha=.68)
            lo, hi, ticks = [(5, 16, [6, 9, 12, 15]), (1.45, 10.4, [2, 4, 6, 8, 10])][i]
            require(d[site].between(-6.5, 5).all() and d[gene].between(lo, hi).all(), "Examples outside axes")
            ax.set(ylim=(lo, hi), yticks=ticks, xlim=(-6.55, 5), xticks=[-6, -3, 0, 3])
            if not j:
                ax.set_ylabel(gene, fontstyle="italic")
            if not i:
                ax.tick_params(axis="x", labelbottom=False)
            for k, (col, left) in enumerate(zip([INK, CONTROL, ALT], [7, 21, 33.25])):
                value = fmt(r[k].loc[gene, site], 3)
                if k and p.book.profile == "nature":
                    p.board.plot(x+left-5.3, top-3.1, marker="o" if k == 1 else "^", c=col, ms=3.4, lw=0)
                p.label(x+left, top-3.1, ("ρ  " if not k else "")+value, 7.35, col, bool(k), "center")
    p.label(81, 93.9, "Methylation (M-value)", 7.85, ha="center")
    p.head(1, 101, "c", "mir-100 abundance")
    ax = p.axes(10.5, 106.3, 40, 27.1)
    for k, (col, mark) in enumerate([(CONTROL, "o"), (ALT, "^")]):
        v = d.loc[d.nrf2 == k, "hsa-mir-100"]
        raw(ax, v, k, col, width=.372, marker=mark)
        require(v.between(7, 16).all(), "Abundance outside axes")
    ax.set(ylim=(7, 16), xticks=[0, 1], xticklabels=["Reference", "Altered"], xlim=(-.55, 1.55),
           yticks=[8, 10, 12, 14, 16], ylabel="log₂(RPM + 1)")
    p.head(59, 101, "d", "Three-view elastic-net coefficients")
    ax = p.axes(77, 107, 53.75, 24.2)
    numeric_axis(ax, zero=True)
    for i, f in enumerate(coeff):
        col = CPG if i < 3 else MIR
        v = coeff[f].dropna()
        require(v.between(-.115, .075).all(), "Coefficient outside axes")
        ax.scatter(v, i+spread(v, .34, bins=8), c=col, alpha=.75, s=8.6, lw=0)
        ax.plot([v.mean()]*2, [i-.34, i+.34], color=INK, lw=1.35)
        for x, label in [(136, str(len(v))), (148, signed(v.mean(), 3))]:
            p.label(x, 107+24.2*(i+.5)/4, label, 7.5, ha="center")
    for x, label in [(136, "Fits"), (148, "Mean")]:
        p.label(x, 104.8, label, 7.45, INK, True, "center")
    ax.set(ylim=(3.5, -.5), xlim=(-.117, .077), xticks=[-.1, -.05, 0, .05],
           xlabel="Coefficient per training SD")
    labels(ax, np.arange(4), list(ann.index)+["mir-100"])
    delta = d.groupby("nrf2")["hsa-mir-100"].mean().diff().iloc[1]
    p.save("Methylation and two annotated transcripts in the prediction cohort",
           "Three nearby CpGs show inverse correlations with RNA abundance for both annotated genes. "
           "Associations differ within the two DNA groups. Mean mir-100 abundance is lower in altered "
           "tumours and its non-zero coefficients are positive in all 17 selected fits.",
           {"positions_hg19": ann.pos.to_dict(), "genes_by_site_rho": [v.to_dict("index") for v in r],
            "nonzero_means": coeff.mean().to_dict(), "nonzero_counts": coeff.count().to_dict(),
            "mir100_difference": delta})
