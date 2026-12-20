"""Molecular comparisons. All numbers and observations come from analysis tables."""
import numpy as np
import pandas as pd
from artwork import (BLUE, RED, TEAL, VIOLET, GOLD, INK, GREY, LINE, SUB, SHAPE, UP, DOWN,
                     numeric_axis, raw, points, labels, grid_text, qfmt)


def paired(book):
    p = book.start("paired", 74)
    n = book.table("cohort/flow.tsv").set_index("key").n
    checks = {}
    for i, (name, pairs, table, xlab, effect, limit) in enumerate([
            ("RNA", n.paired_rna, "de_s18/paired_limma_trend_RNA.tsv", "Δ log₂(RSEM + 1)", "logFC", 1),
            ("Methylation", n.paired_methylation, "omics/dmp.csv", "Δβ", "delta_beta", .2),
            ("MicroRNA", n.paired_mirna, "de_s18/paired_limma_trend_miRNA.tsv", "Δ log₂(RPM + 1)", "logFC", 1)]):
        t = book.table(table, index_col=0)
        x, q = t[effect], t["adj.P.Val"]
        if not (q > 0).all():
            raise ValueError("Non-positive q on log axis")
        y = -np.log10(q)
        up, dn = (x >= limit) & (q < .05), (x <= -limit) & (q < .05)
        x0 = [1, 55.8, 106][i]
        p.head(x0, 4, "abc"[i], f"{name} · {pairs} pairs")
        p.label(x0+.3, 10.1, f"{len(x):,} tested", 7.8, GREY)
        ax = p.axes([11, 61.5, 111.5][i], 15, 41, 38)
        for mask, color, marker in [(~up & ~dn, "#a9b5bf", "o"), (dn, DOWN, "v"), (up, UP, "^")]:
            ax.scatter(x[mask], y[mask], s=3 if len(x) > 800 else 8, alpha=.56, marker=marker,
                       lw=0, c=color, rasterized=False)
        for cut in [-limit, limit]:
            ax.axvline(cut, lw=.6, ls=":", color=GREY)
        ax.axhline(-np.log10(.05), lw=.65, ls="--", color=GREY)
        ax.set_ylim(0, y.max()*1.08)
        if i == 0:
            ax.set_ylabel("−log₁₀ (BH-adjusted P)")
        if i == 1:
            ax.set_xticks([-.6, -.3, 0, .3, .6])
        ax.set_xlabel(xlab)
        p.keyline(x0+3, 69, f"{dn.sum():,} lower", DOWN, "v", 7.7)
        p.keyline(x0+25.8, 69, f"{up.sum():,} higher", UP, "^", 7.7)
        checks[name] = [int(pairs), len(t), int(up.sum()), int(dn.sum())]
    p.save("Paired molecular changes in tumour relative to adjacent tissue",
           "Volcano plots show paired differences and BH-adjusted evidence. The two expression panels use "
           "log abundance. For methylation the plotted effect is on the beta scale and the test uses M-values.",
           checks)


def markers(book):
    pair = book.table("cohort/markers_paired.tsv")
    panel = book.table("cohort/markers.tsv").set_index("gene")
    diag = book.table("v113/rna_limma_diagnostics.tsv")
    p = book.start("markers", 110)
    p.head(1, 4, "a", "Within-patient changes")
    p.head(79, 4, "b", "Marker differences and 95% CIs")
    ax = p.axes(12, 12, 56, 41)
    for k, gene in enumerate(["SFTPC", "KRT6A"]):
        d = pair[pair.gene == gene]
        x = np.array([3*k, 3*k+1.6])
        ax.plot(x, d[["normal", "tumour"]].values.T, c="#7c92a2", alpha=.55, lw=.55)
        for xx, col, field in zip(x, [BLUE, RED], ["normal", "tumour"]):
            ax.scatter(np.repeat(xx, len(d)), d[field], c=col, s=6, alpha=.6, lw=0, zorder=3)
        ax.text(x.mean(), 1.01, gene, color=INK, fontsize=8.1, weight="bold", ha="center",
                va="bottom", transform=ax.get_xaxis_transform())
    ax.set_xticks([0, 1.6, 3, 4.6], ["Adjacent", "Tumour"]*2)
    ax.set(xlim=(-.48, 5.08), ylabel="log₂(RSEM + 1)")
    ax.grid(axis="y")
    p.label(40, 63.5, f"{len(d)} pairs for each gene", 7.9, GREY, False, "center")
    keys = ["SFTPC", "AGER", "CLDN18", "SFTPA1", "ESAM", "KRT5", "KRT6A", "TP63", "SOX2"]
    dd = panel.loc[keys].sort_values("mean_delta")
    ax = p.axes(94, 10, 59, 43)
    numeric_axis(ax, zero=True)
    for j, r in enumerate(dd.itertuples()):
        points(ax, r.mean_delta, j, r.ci_low, r.ci_high, BLUE if r.mean_delta < 0 else RED)
    labels(ax, np.arange(len(dd)), dd.index)
    ax.set(ylim=(len(dd)-.5, -.5), xticks=[-10, -5, 0, 5, 10], xlabel="Mean paired difference")
    p.head(1, 72, "c", "Residual variability across the RNA abundance range")
    ax = p.axes(12, 78, 140, 21)
    ax.scatter(diag.Amean, diag.sigma, c="#8096a9", s=1.5, lw=0, alpha=.32)
    order = diag.sort_values("Amean")
    ax.plot(order.Amean, np.sqrt(order.s2_prior), c=RED, lw=1.55)
    ax.set(xlabel="Mean log₂(RSEM + 1) across paired specimens", ylabel="Residual SD", xlim=(0, 17.3))
    ax.text(.99, .94, "Fitted prior SD", va="top", ha="right", color=RED, weight="bold", size=8.1,
            transform=ax.transAxes)
    p.save("Pulmonary markers and the RNA variance trend",
           f"All {int(panel.loc['SFTPC', 'n_negative'])} SFTPC differences are negative. KRT6A differences "
           "are positive. A lower plot shows the abundance-dependent prior standard deviation used by limma.",
           {"pairs": len(d), "features": len(diag), "mean_change": dd.mean_delta.to_dict()})


def enrichment(book):
    d = book.table("enrichment_de.tsv").set_index("pathway")
    curves = book.table("v113/fgsea_curves.tsv")
    positions = book.table("v113/fgsea_ticks.tsv")
    total = int(d.ranked_genes.iloc[0])
    p = book.start("enrichment", 81)
    p.head(1, 4, "a", "KEGG pathways by direction")
    p.head(83, 4, "b", "Running enrichment scores")
    terms = d[d.collection == "KEGG"]
    rows = pd.concat([terms[terms.NES*s > 0].sort_values(["padj", "pathway"]).head(4) for s in (1, -1)])
    rename = {"CELL_CYCLE": "Cell cycle", "DNA_REPLICATION": "DNA replication",
              "SPLICEOSOME": "Spliceosome", "MISMATCH_REPAIR": "Mismatch repair",
              "COMPLEMENT_AND_COAGULATION_CASCADES": "Complement/coagulation",
              "CYTOKINE_CYTOKINE_RECEPTOR_INTERACTION": "Cytokine–receptor",
              "CELL_ADHESION_MOLECULES_CAMS": "Cell adhesion",
              "HEMATOPOIETIC_CELL_LINEAGE": "Haematopoietic lineage",
              "VASCULAR_SMOOTH_MUSCLE_CONTRACTION": "Vascular muscle"}
    ax = p.axes(33, 13, 44, 52)
    names = [rename[s[5:]] for s in rows.index]
    for i, v in enumerate(rows.NES):
        col = UP if v > 0 else DOWN
        ax.plot([0, v], [i, i], c=col, lw=1.5)
        ax.scatter(v, i, s=22, marker=">" if v > 0 else "<", c=col)
    numeric_axis(ax, zero=True)
    labels(ax, range(len(rows)), names)
    ax.set(ylim=(len(rows)-.6, -.4), xticks=[-3, -1.5, 0, 1.5, 3],
           xlim=(-3.5, 3.5), xlabel="Normalised enrichment score")
    ax = p.axes(93, 18, 59, 40)
    for i, (name, col, label) in enumerate([("KEGG_DNA_REPLICATION", UP, "DNA replication"),
                                           ("KEGG_COMPLEMENT_AND_COAGULATION_CASCADES", DOWN, "Complement/coagulation")]):
        curve = curves[curves.set == name]
        ticks = positions[positions.set == name]
        if len(ticks) != d.loc[name, "size"] or not np.isclose(curve.ES.abs().max(), abs(d.loc[name, "ES"])):
            raise ValueError("Inconsistent running sum")
        ax.plot(curve["rank"], curve.ES, c=col, lw=1.35, ls=["-", "--"][i])
        ax.vlines(ticks["rank"], -.94-.16*i, -.83-.16*i, lw=.5, color=col)
        p.label(93, 10+5*i, label, 7.9, col, True)
    ax.axhline(0, color=GREY, lw=.6)
    ax.set(xlim=(0, total), yticks=[-.5, 0, .5, 1], ylim=(-1.12, 1), ylabel="Running sum",
           xlabel="Rank by decreasing moderated t")
    p.label(83, 74, f"Higher in tumour", 7.6, UP, True)
    p.label(153, 74, "Lower in tumour", 7.6, DOWN, True, "right")
    p.save("Pathway enrichment along the paired RNA ranking",
           "DNA replication genes concentrate towards the tumour-high end, whereas complement and "
           "coagulation genes concentrate towards the tumour-low end. Short vertical marks show gene ranks.",
           {"ranked": total, "NES": rows.NES.to_dict()})


def footprints(book):
    d = book.table("latent/progeny_tumour_normal.tsv").sort_values("median_diff", ascending=False)
    m = book.table("latent/progeny_subtype_medians.tsv").set_index("pathway").loc[d.pathway]
    p = book.start("footprints", 104)
    p.head(1, 4, "a", f"Paired score differences · {int(d.n_pairs.iloc[0])} pairs")
    p.head(82, 4, "b", f"Tumour medians · {int(m.n.iloc[0])} patients")
    ax = p.axes(18, 15, 57, 69)
    numeric_axis(ax, zero=True)
    titles = {"Trail": "TRAIL", "NFkB": "NF-κB", "TNFa": "TNF-α", "TGFb": "TGF-β", "Estrogen": "Oestrogen"}
    for i, t in enumerate(d.itertuples()):
        points(ax, t.median_diff, i, t.lo, t.hi, UP if t.median_diff > 0 else DOWN, open_mark=t.q >= .05)
    labels(ax, np.arange(len(d)), [titles.get(k, k) for k in m.index])
    ax.set(ylim=(len(d)-.5, -.5), xticks=[-10, -5, 0, 5, 10], xlabel="Tumour minus adjacent score")
    ax = p.axes(82, 15, 71, 69)
    grid_text(ax, m[list(SUB)], list(SUB), [""]*len(d), np.ceil(m[list(SUB)].abs().max().max()), fmt=".1f")
    p.label(82, 90, "Rows follow the same pathway order.", 7.9, GREY)
    p.label(1, 100, "Filled points indicate q < 0.05. Intervals describe paired medians. Each panel uses its own scaling.", 7.9)
    p.save("PROGENy scores in matched tissues and expression subtypes",
           "MAPK and PI3K have the largest positive paired median shifts. JAK–STAT and p53 have the largest "
           "negative shifts. A separate heat map shows tumour-only medians by expression subtype.",
           {"paired_discoveries": int((d.q < .05).sum()), "pathways": len(d)})


def subtypes(book):
    d = book.table("v113/subtype_tracks.tsv").set_index("key")
    pat = book.table("v113/patient_tracks.tsv")
    p = book.start("subtypes", 119)
    p.head(1, 4, "a", "Proportions by expression subtype")
    p.label(131, 4, "BH q", 8.0, GREY, True)
    variables = ["SOX2_amp", "TP63_amp", "PIK3CA_amp", "nrf2_altered", "TP53_mut", "CDKN2A_loss",
                 "PTEN_loss", "stage34"]
    names = ["SOX2 amp. (+2)", "TP63 amp. (+2)", "PIK3CA amp. (+2)", "NRF2 label", "TP53 mutation",
             "CDKN2A event", "PTEN event", "Stage III or IV"]
    for j, (s, col, mark) in enumerate(zip(SUB, SUB.values(), SHAPE)):
        x = 33 + 23.8*j
        p.keyline(x+1.5, 11, s, col, mark)
        for i, key in enumerate(variables):
            y = 18.5+5.25*i
            n, yes = int(d.loc[key, s+"_n"]), int(d.loc[key, s+"_events"])
            v = d.loc[key, s]
            if abs(yes/n-v) > 1e-10 or n != pat.loc[pat.subtype == s, key].notna().sum():
                raise ValueError(f"{s} {key} denominators disagree")
            p.rect(x, y-2.25, 22.8, 4.5, col, alpha=.06+.32*v)
            p.label(x+11.4, y, f"{100*v:.1f}%", 8.1, INK, key == "SOX2_amp" and j == 0, "center")
            if j == 0:
                p.label(1, y, names[i], 7.9)
                p.label(131, y, qfmt(d.loc[key, "q"]), 7.9)
    p.label(1, 62, "Denominators", 7.8, GREY, True)
    for j, s in enumerate(SUB):
        p.label(44.4 + 23.8*j, 62, f"{int(d.loc['SOX2_amp', s+'_n'])} / {int(d.loc['PTEN_loss', s+'_n'])} / "
                f"{int(d.loc['stage34', s+'_n'])}", 7.6, INK, False, "center")
    p.label(1, 67, "Denominators follow rows 1–3, rows 4–7 and stage, respectively.", 7.8, GREY)
    for i, (var, title, unit) in enumerate([("ESTIMATE", "ESTIMATE purity", "Estimated fraction"),
                                             ("island_hyper", "Gained island sites", "Mean β")]):
        x = 1+78*i
        p.head(x, 75, "bc"[i], f"{title} · {int(d.loc[var, 'n'])} tumours")
        ax = p.axes(x+12, 81, 60, 26)
        for j, (s, col) in enumerate(SUB.items()):
            v = pat.loc[pat.subtype == s, var]
            raw(ax, v, j, col, .27, 38+j, SHAPE[j], 5.3)
            if not np.isclose(v.median(), d.loc[var, s]):
                raise ValueError(f"{var} median mismatch")
        ax.set_xticks(np.arange(4), list(SUB))
        ax.set_ylabel(unit)
        ax.grid(axis="y")
    p.save("Subtype variation in DNA events, stage and tissue composition",
           "Classical tumours show frequent high-level 3q amplifications and NRF2 DNA events. "
           "Individual purity and island methylation scores overlap across the four subtypes.",
           {"q": d.q.to_dict(), "SOX2_classical": float(d.loc["SOX2_amp", "Classical"])})


def methylation(book):
    counts = book.table("v113/beta_histogram.tsv")
    scores = book.table("v113/methylome_scores.tsv")
    odds = book.table("omics/methylation_context.tsv").query("axis == 'CpG-island context'")
    cis = book.table("omics/cis_filtered.tsv")
    n = book.table("cohort/flow.tsv").set_index("key").n
    p = book.start("methylation", 122)
    p.head(1, 4, "a", "Selected panel")
    ax = p.axes(11, 14, 57, 37)
    for j, (key, name, col, ls) in enumerate([("Normal", "Adjacent", BLUE, "--"), ("Tumour", "Tumour", RED, "-")]):
        z = counts[key]
        ax.stairs(z/z.sum()*100, np.r_[counts.lower, 1.], color=col, ls=ls, lw=1.3)
        p.keyline(10+30*j, 9.5, f"{name} ({(scores.tissue == key).sum()})", col, "s" if j else "o")
    ax.set(xlabel="β value", ylabel="Values per bin (%)", xlim=(0, 1), ylim=(0, None))
    ax.grid(axis="y")
    p.head(79, 4, "b", "Context among tested CpGs")
    keys = ["Island", "Shore", "Shelf", "OpenSea"]
    ax = p.axes(98, 14, 54, 37)
    numeric_axis(ax, zero=True, baseline=1)
    for j, (way, col, mark) in enumerate([("gained", RED, "^"), ("lost", BLUE, "v")]):
        o = odds[odds.direction == way].set_index("category").loc[keys]
        points(ax, o.OR, np.arange(len(keys))+(j-.5)*.34, o.lo, o.hi, col, mark)
        p.keyline(98+24*j, 9.5, way.capitalize(), col, mark)
    labels(ax, np.arange(4), keys[:3]+["Open sea"])
    ax.set_xscale("log")
    ax.set_xticks([.125, .25, .5, 1, 2, 4, 8], ["⅛", "¼", "½", "1", "2", "4", "8"])
    ax.minorticks_off()
    ax.set(xlim=(.095, 11), ylim=(3.55, -.55), xlabel="Odds ratio and 95% CI")
    p.head(1, 68, "c", "Within-sample mean β")
    ax = p.axes(11, 75, 57, 35)
    for i, var in enumerate(["island_hyper", "opensea_hypo"]):
        for j, (key, col) in enumerate([("Normal", BLUE), ("Tumour", RED)]):
            raw(ax, scores.loc[scores.tissue == key, var], i*2.7+j, col, .34, 30+j, ["o", "s"][j], 4)
    ax.set_xticks([.5, 3.2], ["Island gains", "Open-sea losses"])
    ax.set(ylabel="Mean β", ylim=(0, 1), xlim=(-.75, 4.45))
    ax.grid(axis="y")
    p.head(79, 68, "d", f"CpG–RNA pairs · {n.methylation} tumours")
    ax = p.axes(91, 79, 61, 31)
    for j, (test, desc, col, ls) in enumerate([(cis.promoter, "Promoter", VIOLET, "-"),
                                               (cis.region == "Body", "Body", TEAL, "--")]):
        rho = cis.loc[test, "rho_primary"].sort_values()
        ax.step(rho, np.arange(1, len(rho)+1)/len(rho), where="post", c=col, ls=ls, lw=1.4)
        p.label(90+j*34, 74, f"{desc} ({len(rho):,})", 7.7, col, True)
    numeric_axis(ax, zero=True)
    ax.set(xlim=(-1, 1), ylim=(0, 1.03), xlabel="Spearman ρ", ylabel="Cumulative fraction")
    p.save("Methylation context and nearby gene expression",
           "Island membership is enriched among gains and open-sea membership among losses. The distribution "
           "of promoter correlations is displaced towards negative values relative to body correlations.",
           {"cis_pairs": len(cis), "odds_ratios": odds.OR.to_list(), "assayed": int(len(scores))})


def mirna(book):
    ctrl = book.table("omics/mirna_target_control.tsv").set_index("mirna")
    markers = book.table("omics/mirna_zeb.tsv")
    levels = book.table("v113/mirna_marker_levels.tsv", index_col=0)
    pat = book.table("v113/patient_tracks.tsv", index_col=0).loc[levels.index]
    keys = ["200a", "200b", "200c", "141", "429"]
    hairpins = ["hsa-mir-" + tag for tag in keys]
    main = ctrl.loc[hairpins]
    p = book.start("mirna", 114)
    p.head(1, 4, "a", "Genes with ρ ≤ −0.30")
    p.head(80, 4, "b", "Mean correlation difference")
    ax = p.axes(11, 14, 48, 34)
    y = np.arange(len(keys))
    for j, (field, name, col, mark) in enumerate([("frac_target_rho_le_m03", "Targets", VIOLET, "o"),
                                                 ("frac_nontarget_rho_le_m03", "Other genes", GREY, "s")]):
        ax.scatter(main[field]*100, y+(j-.5)*.24, s=22, c=col, marker=mark)
        p.keyline(13+j*23, 9.5, name, col, mark)
    numeric_axis(ax)
    labels(ax, y, keys)
    ax.set(ylim=(4.5, -.5), xlim=(0, 17), xlabel="Fraction of transcripts (%)")
    p.label(67, 9.5, "q", 8.0, GREY, True)
    ax = p.axes(89, 14, 47, 34)
    for j, (field, name, col, mark) in enumerate([("mean_rho_difference", "Observed", TEAL, "D"),
                                                 ("null_mean_subtype", "Shuffle mean", GREY, "s")]):
        ax.scatter(main[field], y+(j-.5)*.24, s=18, c=col, marker=mark)
        p.keyline(90+j*23, 9.5, name, col, mark, 7.6)
    numeric_axis(ax, zero=True)
    labels(ax, y, keys)
    ax.set(ylim=(4.5, -.5), xlim=(min(-.095, main.mean_rho_difference.min()-.004), .005),
           xticks=[-.09, -.06, -.03, 0], xlabel="Mean ρ, targets minus others")
    p.label(146, 9.5, "q", 8.0, GREY, True)
    for i, t in enumerate(main.itertuples()):
        for x, q in [(68, t.q), (147, t.q_perm_subtype)]:
            p.label(x, 17.4+i*6.8, qfmt(q), 7.9, INK if q < .05 else GREY, q < .05, "center")
    p.head(1, 66, "c", f"ZEB correlations · {markers.n.iloc[0]} tumours")
    ax = p.axes(13, 77, 51, 30)
    matrix = markers.pivot(index="mirna", columns="gene", values="rho").loc[hairpins]
    grid_text(ax, matrix, matrix.columns, keys, .6, fmt=".2f")
    p.head(79, 66, "d", f"mir-429 · {len(pat)} tumours")
    ax = p.axes(91, 73, 60, 33)
    for j, (s, col) in enumerate(SUB.items()):
        raw(ax, levels.loc[pat.subtype == s, "hsa-mir-429"], j, col, .26, 3+j, SHAPE[j], 6)
    ax.set_xticks(np.arange(4), list(SUB))
    ax.set_ylabel("log₂(RPM + 1)")
    ax.grid(axis="y")
    p.save("The miR-200 family and predicted targets",
           "mir-429 and mir-200b show excess strong inverse correlations using a fixed cut-off. All five "
           "loci show a negative mean difference relative to a within-subtype permutation. All ten ZEB correlations are negative.",
           {"family": hairpins, "q_threshold": main.q.to_list(), "q_stratified": main.q_perm_subtype.to_list()})


def components(book):
    p = book.start("components", 116)
    counts = book.table("v113/pca_summary.tsv").set_index("input")
    pat = book.table("v113/patient_tracks.tsv", index_col="patient")
    for j, (key, name, x0, y0) in enumerate([("rna", "RNA", 1, 0), ("cpg_qc", "Methylation", 79, 0),
                                             ("tumours", "RNA by subtype", 1, 56),
                                             ("tumours", "RNA by purity", 79, 56)]):
        t = book.table("v113/pca_" + key + ".tsv")
        meta = counts.loc[key]
        if len(t) != int(meta.n):
            raise ValueError("PCA cohort mismatch")
        p.head(x0, y0+4, "abcd"[j], f"{name} · {len(t)} samples")
        ax = p.axes(x0+13, y0+14, 59, 31)
        if j < 2:
            for k, (tissue, col, mark) in enumerate([("Tumour", RED, "o"), ("Adjacent", BLUE, "^")]):
                d = t[t.tissue == tissue]
                ax.scatter(d.PC1, d.PC2, s=8+4*k, c=col, lw=0, marker=mark, alpha=.56+.2*k)
                p.keyline(x0+14+k*27, 9.6, f"{tissue} ({len(d)})", col, mark)
        elif j == 2:
            t = t.join(pat.subtype, on="patient")
            for k, (s, col) in enumerate(SUB.items()):
                d = t[t.subtype == s]
                ax.scatter(d.PC1, d.PC2, s=8.5, color=col, lw=0, alpha=.68, marker=SHAPE[k])
                p.keyline([2.5, 23, 37, 57][k], y0+9.6, s, col, SHAPE[k], 7.5)
        else:
            t = t.join(pat.ESTIMATE, on="patient")
            if t.ESTIMATE.isna().any():
                raise ValueError("Missing purity in plot")
            dots = ax.scatter(t.PC1, t.PC2, s=9, c=t.ESTIMATE, cmap="viridis", lw=0, vmin=.2, vmax=1)
            p.label(x0+.5, y0+10, "ESTIMATE", 7.6, GREY)
            bar = p.fig.colorbar(dots, cax=p.axes(x0+21, y0+10.2, 45, 1.65), orientation="horizontal",
                                 ticks=[.2, .4, .6, .8, 1])
            bar.outline.set_visible(False)
            bar.ax.xaxis.set_ticks_position("top")
            bar.ax.tick_params(length=0, pad=.5, labelsize=7)
        ax.set(xlabel=f"PC1 ({meta.PC1*100:.1f}%)", ylabel=f"PC2 ({meta.PC2*100:.1f}%)")
        ax.axhline(0, c=LINE, lw=.5, zorder=-1)
        ax.axvline(0, c=LINE, lw=.5, zorder=-1)
    p.save("Principal components of RNA and methylation",
           "The first component separates most tumours from adjacent samples in RNA and methylation. "
           "A tumour-only RNA projection shows overlapping subtype clusters and a purity gradient.",
           counts[["n", "features", "PC1", "PC2"]].to_dict("index"))
