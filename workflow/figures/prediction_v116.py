"""Exposure, expression, paired validation and prediction diagnostics."""
import numpy as np
import pandas as pd
from matplotlib.patches import Rectangle
from sklearn import metrics
from artwork import (BLUE, RED, TEAL, VIOLET, GOLD, INK, GREY, LINE, PALE, SUB, SHAPE, POS, REF,
                     numeric_axis, raw, points, labels, fnum, qfmt)

EN = "Elastic net (3 views)"
RNA = "Elastic net (RNA)"
MG = "MOGONET (3 views)"
TARGET = "Target score (19 genes)"
SUBTYPE = "Subtype only"
CORE = [EN, RNA, TARGET, MG, SUBTYPE]
SHORT = ["Three-view EN", "RNA EN", "Target score", "MOGONET", "Subtype"]
COL = [TEAL, BLUE, VIOLET, RED, GREY]
STYLES = ["-", "--", "-.", (0, (5, 1, 1, 1)), ":"]


def oncoprint(book):
    lab = book.table("nrf2_labels.tsv", index_col="patient").query("profiled")
    t = lab[lab.nrf2_altered == 1].copy()
    anno = book.table("v113/patient_tracks.tsv", index_col="patient")
    genes = ["NFE2L2", "KEAP1", "CUL3"]
    t = t.join(anno.subtype)
    keys = [g+"_alt" for g in genes]
    for g in genes:
        t[g+"_variant"] = t[g+"_mut"].notna()
    t = t.sort_values(keys + [g+"_variant" for g in genes] + ["subtype"], ascending=False)
    obs = t.NFE2L2_prot.dropna().str.split(";").explode()
    pos = obs.str.extract(r"(\d+)")[0].astype(int).value_counts().sort_index()
    check = book.table("cohort/nfe2l2_positions.tsv").query("cohort == 'dna'").set_index("protein_start")
    if len(obs) != check.loc["all", "records"] or pos[pos.index <= 97].sum() != check.loc["1-97", "records"]:
        raise ValueError("Residue record mismatch")
    motifs = pos.index.isin([29, 30, 31, 79, 80, 81, 82])
    if pos[motifs].sum() != check.loc["DLG or ETGE", "records"]:
        raise ValueError("Motif count mismatch")
    p = book.start("oncoprint", 109)
    p.head(1, 4, "a", f"Qualifying events in {len(t)} of {len(lab)} tumours")
    ax = p.axes(16, 11, 120, 25)
    for i, g in enumerate(genes):
        for j, (field, col) in enumerate([("mut", VIOLET), ("cna", RED if g == "NFE2L2" else BLUE)]):
            ax.add_patch(Rectangle((0, i+j*.45), len(t), .43, facecolor=PALE, lw=0))
            for ix in np.flatnonzero(t[g+"_"+field].notna()):
                ax.add_patch(Rectangle((ix, i+j*.45), .96, .43, facecolor=col, lw=0))
        p.label(138, 14.1+6.84*i, f"{int(t[g+'_alt'].sum())} / {len(lab)}", 7.5, INK, True)
    for i, s in enumerate(t.subtype):
        ax.add_patch(Rectangle((i, 3.09), 1, .52, fc=SUB[s], lw=0))
    labels(ax, [.44, 1.44, 2.44, 3.35], genes+["Subtype"])
    ax.set(ylim=(3.66, 0), xlim=(0, len(t)), xticks=[])
    ax.spines["bottom"].set_visible(False)
    p.keyline(2.5, 41, "Mutation (upper strip)", VIOLET, "s")
    p.keyline(42, 41, "Amplification", RED, "s")
    p.keyline(73, 41, "Deep deletion", BLUE, "s")
    p.label(102, 41, "Copy calls in lower strip", 7.7, GREY)
    for j, (s, col) in enumerate(SUB.items()):
        p.keyline(2.5+30*j, 47, s, col, "s")
    p.head(1, 55, "b", "NFE2L2 protein changes")
    p.head(77, 55, "c", "N-terminal region")
    for j, (lo, hi, ticks) in enumerate([(0, 389, [1, 100, 200, 300, 370]), (19, 99, [20, 34, 50, 65, 79, 97])]):
        ax = p.axes(11+j*77, 64, 60 if j == 0 else 64, 32)
        d = pos[(pos.index >= lo) & (pos.index <= hi)]
        if j == 0:
            ax.axvspan(1, 97, color=PALE)
            p.label(11, 60.2, f"{len(obs)} records, {int(check.loc['all', 'patients'])} patients", 7.7, GREY)
        else:
            for a, b in [(24, 34), (75, 82)]:
                ax.axvspan(a-.5, b+.5, color="#f4e3d3")
            p.label(88, 60.2, "Windows 24–34 and 75–82", 7.7, GREY)
        ax.vlines(d.index, 0, d, lw=.9, color=VIOLET)
        ax.scatter(d.index, d, s=12, c=VIOLET, lw=0)
        ax.set(xlim=(lo, hi), ylim=(0, max(d)+2), xlabel="First named residue", ylabel="Records", xticks=ticks)
        ax.grid(axis="y")
    p.save("DNA alterations in the NRF2 regulatory complex",
           f"Each column is one of {len(t)} positive tumours. Mutation and copy events occupy separate strips. "
           f"The {len(obs)} NFE2L2 substitutions and deletions cluster near residues 29, 34 and 79.",
           {"records": len(obs), "by_start": {str(k): int(v) for k, v in pos.items()}, "altered": len(t)})


def expression(book):
    score = book.table("nrf2_target_score.tsv", index_col="patient")
    t = book.table("nrf2_target_score_stats.tsv", index_col="subtype").loc[["All", *SUB]]
    z = book.table("nrf2_target_z.tsv", index_col=0).loc[score.index]
    if not np.allclose(z.mean(axis=1), score.score, atol=1e-12):
        raise ValueError("Composite not reproduced from standardised expression")
    p = book.start("expression", 104)
    p.head(1, 4, "a", f"Target score · {len(score)} tumours")
    ax = p.axes(11, 14, 58, 34)
    for j, (key, col, marker) in enumerate([(0, REF, "o"), (1, POS, "^")]):
        d = score.loc[score.nrf2 == key, "score"]
        raw(ax, d, j, col, .32, 12+j, marker, 6)
    ax.set_xticks([0, 1], [f"Reference ({t.n_reference.All})", f"Altered ({t.n_altered.All})"])
    ax.set(xlim=(-.6, 1.6), ylabel="Mean RNA z-score")
    ax.grid(axis="y")
    p.head(78, 4, "b", "Discrimination within subtype")
    p.label(135, 10.1, "Alt. / Ref.", 7.5, GREY)
    ax = p.axes(95, 14, 35, 34)
    numeric_axis(ax, zero=True, baseline=.5)
    for j, r in enumerate(t.itertuples()):
        points(ax, r.AUROC, j, r.auc_lo, r.auc_hi, SUB.get(r.Index, INK), ["D", *SHAPE][j])
        p.label(142, 17.4+j*6.8, f"{r.n_altered} / {r.n_reference}", 7.9, INK, False, "center")
    labels(ax, range(len(t)), t.index)
    ax.set(ylim=(4.5, -.5), xticks=[.4, .6, .8, 1], xlim=(.30, 1.02), xlabel="AUROC and 95% CI")
    p.head(1, 63, "c", f"Gene-specific mean differences · {z.shape[1]} targets")
    diff = z[score.nrf2 == 1].mean() - z[score.nrf2 == 0].mean()
    diff = diff.sort_values(ascending=False)
    ax = p.axes(11, 69, 142, 17)
    ax.bar(range(len(diff)), diff.values, width=.63, color=np.where(diff >= 0, TEAL, RED))
    ax.set_xticks(range(len(diff)), diff.index, rotation=90, ha="right", rotation_mode="anchor")
    ax.set(xlim=(-.6, len(diff)-.4), ylabel="Δ z")
    ax.axhline(0, c=INK, lw=.6)
    ax.grid(axis="y")
    p.save("A fixed RNA panel and a DNA-defined outcome",
           "Scores overlap despite a large overall shift towards higher expression in altered tumours. "
           "Within-subtype estimates are uncertain, particularly for subtypes with few altered patients.",
           {"AUROC": t.AUROC.to_dict(), "genes": diff.to_dict()})


def adjusted(book):
    eff = book.table("latent/mofa_nrf2_sensitivities.tsv")
    p = book.start("adjusted", 111)
    order = [f"Factor{k}" for k in range(1, 14)]
    p.head(1, 4, "a", "Differences by DNA label")
    p.head(77, 4, "b", "Alternative adjustment sets")
    ax = p.axes(9, 15, 60, 75)
    for i, (name, title, col, marker) in enumerate([("unadjusted", "Marginal", GREY, "o"),
                                                   ("subtype_estimate", "Adjusted", BLUE, "D")]):
        t = eff[eff.model == name].set_index("factor").loc[order]
        points(ax, t.difference_sd, np.arange(len(order))+(i-.5)*.32, t.lo, t.hi, col, marker, 3.6, i == 0)
        p.keyline(10+i*27, 10, title, col, marker)
    numeric_axis(ax, zero=True)
    labels(ax, range(len(order)), [fnum(f) for f in order])
    ax.set(ylim=(12.5, -.5), xlim=(-1.1, 1.2), xlabel="Mean difference (SD)")
    p.label(1.3, 106, "Adjusted for subtype and ESTIMATE purity", 7.7, GREY)
    variants = [("unadjusted", "None"), ("subtype_only", "Subtype"), ("estimate_only", "Purity"),
                ("subtype_estimate", "Both"), ("matched_estimate", "Both, matched"),
                ("subtype_absolute", "Subtype + ABS.")]
    ax = p.axes(102, 15, 50.5, 75)
    numeric_axis(ax, zero=True)
    for j, (k, col, marker) in enumerate([(1, RED, "o"), (2, TEAL, "^"), (6, VIOLET, "s")]):
        t = eff[eff.factor == "Factor"+str(k)].set_index("model").loc[[a for a, b in variants]]
        points(ax, t.difference_sd, np.arange(len(t))+(j-1)*.22, t.lo, t.hi, col, marker, 3.8)
        p.keyline(102+j*17, 10, f"F{k}", col, marker)
    labels(ax, range(len(t)), [b for a, b in variants])
    ax.set(ylim=(len(t)-.5, -.5), xlim=(-1.2, 1.2), xlabel="Mean difference (SD)")
    if t.lo.min() <= -1.2 or t.hi.max() >= 1.2:
        raise ValueError("Sensitivity intervals outside axis")
    p.label(78, 106, f"First four models n = {t.n.iloc[0]}. Matched models n = {t.n.iloc[-1]}.", 7.7, GREY)
    p.save("Marginal and conditional factor contrasts",
           "F1 moves towards zero after including subtype. F2 and F6 remain negative under several adjustments. "
           "The last two rows compare RNA-derived and DNA-derived purity estimates in the same patients.")


def curves(book):
    pred = book.table("benchmark/predictions.tsv")
    d = book.table("benchmark/summary.tsv", index_col="model").loc[CORE]
    p = book.start("curves", 102)
    p.head(1, 4, "a", "Receiver operating characteristic")
    p.head(80, 4, "b", "Precision and recall")
    left = p.axes(11, 10, 59, 49)
    right = p.axes(90, 10, 61, 49)
    left.plot([0, 1], [0, 1], ls="--", c=GREY, lw=.7)
    for i, (name, title, col, style) in enumerate(zip(CORE, SHORT, COL, STYLES)):
        ps = pred[pred.model == name]
        sub = ps.groupby("patient").agg(p=("p", "mean"), y=("y", "first"))
        fpr, tpr, _ = metrics.roc_curve(sub.y, sub.p, drop_intermediate=False)
        prec, rec, _ = metrics.precision_recall_curve(sub.y, sub.p)
        auc, ap = metrics.auc(fpr, tpr), -np.dot(np.diff(rec), prec[:-1])
        np.testing.assert_allclose([auc, ap], [d.loc[name, "pooled_auc"], d.loc[name, "pooled_ap"]], atol=1e-12)
        # Diagonal interpolation credits tied ROC groups with half the pairs.
        left.plot(fpr, tpr, c=col, ls=style, lw=1.15)
        right.step(rec, prec, where="post", c=col, ls=style, lw=1.15)
        x = 25.5+25.8*i
        p.line(x-6, 74, x+6, 74, col, 1.4, ls=style)
        p.label(x, 79, title, 7.7, col, True, "center")
        p.label(x, 85, f"{auc:.3f}", 8.0, INK, False, "center")
        p.label(x, 90.5, f"{ap:.3f}", 8.0, INK, False, "center")
    p.label(1, 85, "AUROC", 7.5, GREY)
    p.label(1, 90.5, "AP", 7.5, GREY)
    right.axhline(sub.y.mean(), ls="--", c=GREY, lw=.75)
    for ax, x, y in [(left, "False-positive rate", "True-positive rate"), (right, "Recall", "Precision")]:
        ax.set(xlim=(-.01, 1.01), ylim=(-.01, 1.016), xlabel=x, ylabel=y)
        ax.grid(lw=.4)
    p.label(1.3, 98, f"One mean held-out score per patient. Altered prevalence = {int(sub.y.sum())}/{len(sub)} "
            f"({sub.y.mean():.1%}).", 8.2, GREY)
    p.save("Patient-level ROC and precision–recall curves",
           "Three-view and RNA elastic nets and the target panel have similar pooled discrimination. "
           "Numbers under both curves describe one mean held-out score per patient, without treating repeats as independent.",
           d[["pooled_auc", "pooled_ap"]].to_dict("index"))


def comparisons(book):
    fold = book.table("benchmark/fold_metrics.tsv")
    ct = book.table("benchmark/contrasts.tsv")
    p = book.start("comparisons", 104)
    names = [EN, RNA, TARGET, "Elastic net (methylation)", "Elastic net (microRNA)", MG, "GCN (RNA)", SUBTYPE]
    labs = ["Three-view EN", "RNA EN", "Target score", "Methylation EN", "miRNA EN", "MOGONET", "RNA GCN", "Subtype"]
    for k, (stat, title) in enumerate([("AUROC", "AUROC"), ("AP", "Average precision")]):
        x = 1+77*k
        p.head(x, 4, "ab"[k], f"{title} across folds")
        ax = p.axes(x+20.5, 9, 52.5, 31)
        for i, name in enumerate(names):
            vals = fold.loc[fold.model == name, stat]
            if len(vals) != 25:
                raise ValueError(f"{name} incomplete folds")
            pos = np.linspace(i-.24, i+.24, len(vals))
            ax.scatter(vals, pos, s=6, c=[TEAL, BLUE, VIOLET, GOLD, GOLD, RED, RED, GREY][i], alpha=.6, lw=0)
            ax.plot([vals.mean(), vals.mean()], [i-.36, i+.36], c=INK, lw=1.35)
        labels(ax, np.arange(len(names)), labs)
        numeric_axis(ax)
        ax.set(ylim=(len(names)-.5, -.5), xlim=(.5 if k == 0 else .2, 1.01))
        if ax.dataLim.x0 < ax.get_xlim()[0]:
            ax.set_xlim(left=np.floor(ax.dataLim.x0*10)/10)
    p.head(1, 51, "c", "Paired AUROC contrasts against the RNA elastic net")
    rows = [(EN, RNA, "Three-view EN"), (EN+" seeded", RNA+" seeded", "Three-view EN, repeat fit"),
            (TARGET, RNA, "Target score"), ("Elastic net (methylation)", RNA, "Methylation EN"),
            ("Elastic net (microRNA)", RNA, "miRNA EN"), (MG, RNA, "MOGONET"),
            (MG+" single", RNA, "MOGONET, single case"), (SUBTYPE, RNA, "Subtype")]
    ax = p.axes(34, 57, 72, 35)
    numeric_axis(ax, zero=True)
    records = {}
    for i, (name, ref, title) in enumerate(rows):
        sel = ct[(ct.model == name) & (ct.reference == ref) & (ct.metric == "AUROC")]
        if len(sel) != 1:
            raise ValueError(f"Missing comparison for {title}")
        t = sel.iloc[0]
        if t.lo <= -.145 or t.hi >= .06:
            raise ValueError("Contrast outside axis")
        points(ax, t.difference, i, t.lo, t.hi, TEAL if i < 2 else INK, "D" if i < 2 else "o")
        p.label(110, 59.19+i*4.375, f"{t.difference:+.3f}   [{t.lo:+.3f}, {t.hi:+.3f}]".replace("-", "−"),
                7.6, TEAL if i < 2 else INK, i < 2)
        records[title] = [float(t[c]) for c in ["difference", "lo", "hi"]]
    ax.set(ylim=(len(rows)-.5, -.5), xlim=(-.145, .06), xlabel="Difference in mean test-fold AUROC")
    labels(ax, np.arange(len(rows)), [a[2] for a in rows])
    p.label(110, 53, "Difference and 95% CI", 7.7, GREY, True)
    p.save("Fold performance and paired contrasts",
           "Small points show held-out estimates. Dark marks show fold means. Corrected intervals for the "
           "increment from adding methylation and microRNA include both positive and negative changes.",
           records)


def confidence(book):
    preds = book.table("benchmark/predictions.tsv")
    graphs = book.table("benchmark/graph_checks.tsv")
    summary = book.table("benchmark/summary.tsv", index_col="model")
    p = book.start("confidence", 105)
    p.head(1, 4, "a", "Predictions near 0 or 1")
    names = [RNA, EN, TARGET, MG, "GCN (RNA)"]
    labs = ["RNA EN", "Three-view EN", "Target score", "MOGONET", "RNA GCN"]
    ax = p.axes(21, 14, 52, 33)
    for i, name in enumerate(names):
        d = preds[preds.model == name].p
        a, b = (d < .01).sum(), (d > .99).sum()
        if a+b != int(summary.loc[name, "extreme"]):
            raise ValueError("Inconsistent probability tail count")
        for start, n, col in [(0, a, BLUE), (a, len(d)-a-b, LINE), (len(d)-b, b, RED)]:
            ax.barh(i, n/len(d)*100, left=start/len(d)*100, height=.59, color=col)
    labels(ax, range(len(names)), labs)
    ax.set(xlim=(0, 100), ylim=(4.5, -.5), xlabel="Test predictions (%)")
    for x, name, col in [(15, "<0.01", BLUE), (33, "0.01–0.99", LINE), (58, ">0.99", RED)]:
        p.keyline(x, 10, name, col, "s")
    p.head(78, 4, "b", "Changing the test graph")
    a = preds[preds.model.isin([MG, MG+" single"])].pivot(index=["patient", "repeat", "outer_fold"],
                                                        columns="model", values="p")
    flip = (a[MG] >= .5) != (a[MG+" single"] >= .5)
    ax = p.axes(90, 14, 60, 33)
    ax.plot([0, 1], [0, 1], c=LINE, lw=1)
    numeric_axis(ax, zero=True, baseline=.5)
    ax.axhline(.5, color=GREY, ls="--", lw=.65)
    for subset, col, marker in [(~flip, BLUE, "o"), (flip, RED, "D")]:
        ax.scatter(a.loc[subset, MG], a.loc[subset, MG+" single"], c=col, marker=marker, s=7,
                   alpha=.48 if col == BLUE else .9, lw=0)
    ax.set(xlabel="MOGONET, batch", ylabel="Single patient", xlim=(-.03, 1.03), ylim=(-.04, 1.04))
    p.label(78, 10, f"{flip.sum()} calls change across {flip.groupby(level=0).any().sum()} patients", 7.9, RED, True)
    p.head(1, 63, "c", "MOGONET seed variation on the same held-out folds")
    g = graphs[graphs.model == MG].sort_values(["repeat", "outer_fold"])
    ax = p.axes(11, 70, 141, 23)
    x = np.arange(len(g))
    for j in [1, 3]:
        ax.axvspan(j*5-.5, (j+1)*5-.5, color=PALE, zorder=-1)
    ax.vlines(x, g.seed_min, g.seed_max, lw=1.2, color=VIOLET)
    ax.scatter(x, g.ensemble, color=INK, marker="D", s=12, lw=0, zorder=4)
    ax.set_xticks(np.arange(2, 25, 5), [f"Repeat {j}" for j in range(1, 6)])
    ax.set_ylabel("AUROC")
    ax.set_xlim(-.5, len(g)-.5)
    ax.grid(axis="y")
    p.label(96, 63, "Range", 7.7, VIOLET, True)
    p.keyline(115, 63, "Ensemble", INK, "D")
    p.save("Graph sensitivity and extreme predicted scores",
           "Graph networks produce many scores close to zero or one. Several MOGONET classifications change "
           "when each test case is scored separately. A final panel compares individual seeds with the ensemble.",
           {"changed": int(flip.sum()), "n": len(a), "seed_ranges": g.seed_range.to_list()})


def features(book):
    coef = book.table("bench_biomarkers/biomarkers_enet.tsv").query("view == 'rna'").head(10)
    imp = book.table("bench_biomarkers/biomarkers_mogonet.tsv").query("view == 'rna'").head(10)
    d = book.table("bench_biomarkers/biomarker_overlap.tsv")
    p = book.start("features", 103)
    p.head(1, 4, "a", "Elastic-net RNA coefficients")
    p.head(79, 4, "b", "MOGONET RNA ablation")
    for j, (table, field, title, col, freq) in enumerate([
            (coef, "mean_coef", "Mean non-zero coefficient", TEAL, "n_nonzero"),
            (imp, "importance", "Scaled loss of macro-F1", VIOLET, "n_selected")]):
        x = 1+77*j
        p.label(x+62.5, 9, "Folds", 7.5, GREY, True)
        ax = p.axes(x+15, 11, 44, 37)
        y = np.arange(len(table))
        ax.hlines(y, 0, table[field], color=col, lw=1.25)
        ax.scatter(table[field], y, color=col, s=13)
        numeric_axis(ax, zero=True)
        labels(ax, y, table.feature)
        ax.set(ylim=(9.5, -.5), xlabel=title)
        for k, n in enumerate(table[freq]):
            p.label(x+66, 12.85+k*3.7, str(n), 7.4, GREY, False, "center")
    p.head(1, 64, "c", f"Overlap of the top 100 with reference sets · {int(d.universe_size.iloc[0]):,} eligible genes")
    names = ["WikiPathways NRF2", "F1 positive", "F2 negative", "F6 negative"]
    ax = p.axes(28, 72, 121, 19)
    for i, (method, col, mark) in enumerate([("Elastic net", TEAL, "o"), ("MOGONET", VIOLET, "D")]):
        a = d[d.method == method]
        ax.scatter(a.fold, np.arange(4)+(i-.5)*.35, color=col, marker=mark, s=16)
        p.keyline(30+27*i, 69, method, col, mark)
    numeric_axis(ax, zero=True, baseline=1)
    labels(ax, range(4), names)
    ax.set(ylim=(3.55, -.55), xlim=(0, max(20, d.fold.max()+.5)), xlabel="Observed overlap / expected overlap")
    p.save("Feature rankings and overlap with molecular reference sets",
           "The elastic net ranks RNA genes by frequency of non-zero coefficients. The graph ranking uses "
           "single-feature ablation. Both top lists overlap the negative F6 pole more than expected under uniform sampling.")
