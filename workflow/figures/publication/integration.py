"""MOFA2 reconstruction, stability, molecular interpretation and clinical endpoints."""
import numpy as np
import pandas as pd
from scipy import stats
from artwork import fnum
from .canvas import (require, INK, SECOND, WHITE, LINE, BLUE, GREEN, VIOLET, CORAL, RNA, MIR, CPG, ALT,
                     CONTROL, DIV, SEQ, labels, points, SUB, SHAPE, numeric_axis, raw, grid_text, text_on,
                     fmt, qfmt)

FACTORS = [f"Factor{k}" for k in range(1, 14)]
FN = [fnum(f) for f in FACTORS]
VIEW = ["mRNA", "methylation", "miRNA"]
VIEW_NAMES = ["RNA", "CpG", "miRNA"]
EMPHASIS = [f"Factor{k}" for k in (1, 2, 3, 4, 5, 6, 13)]


def seed_matches(pairs, runs, s):
    """Retain the actual correspondence in each Hungarian assignment."""
    seeds = runs.loc[~runs.retained, "seed"].sort_values()
    require(set(pairs.seed) == set(seeds) and not pairs.duplicated(["seed", "matched_factor"]).any(),
            "Invalid seed alignment")
    matrix = pairs.pivot(index="best_factor", columns="seed", values="abs_r").reindex(
        index=np.arange(1, len(s)+1), columns=seeds)
    require(np.array_equal(matrix.notna().sum(axis=1), s.matched) and
            np.array_equal(matrix.gt(.85).sum(axis=1), s.recovered) and
            np.array_equal(matrix.notna().sum(), runs.set_index("seed").loc[seeds, "factors"]),
            "Recovery counts differ from stored matches")
    np.testing.assert_allclose(matrix.median(axis=1), s.median_abs_r)
    return matrix


def stability(book):
    s = book.table("latent/mofa_stability.tsv", index_col="factor").loc[FACTORS]
    r = book.table("latent/mofa_reconstruction.tsv")
    c = book.table("latent/mofa_complete_matches.tsv", index_col="factor").loc[FACTORS]
    runs = book.table("latent/mofa_runs.tsv")
    pairs = book.table("frozen/mofa_stability_pairs_union.tsv")
    matrix = seed_matches(pairs, runs, s)
    ref = runs.loc[runs.retained, "seed"].item()
    m = r.pivot(index="factor", columns="view", values="marginal_pct").loc[FACTORS, VIEW]
    np.testing.assert_allclose(m.values, s[["pct_"+key for key in VIEW]].values, atol=1e-5)
    totals = r.groupby("view").total_pct.first().loc[VIEW]
    p = book.start("stability", 123)
    p.head(1, 3.2, "a", "Reconstruction by all factors")
    p.head(81, 3.2, "b", "Five largest absolute scores")
    ax = p.axes(14, 8.6, 50.8, 21.)
    ax.barh([0, 1, 2], totals, color=[RNA, CPG, MIR], height=.51)
    for j, v in enumerate(totals):
        ax.text(v+1.6, j, fmt(v)+"%", ha="left", va="center", size=p.size(7.5))
    labels(ax, [0, 1, 2], VIEW_NAMES)
    ax.set(ylim=(2.5, -.5), xlim=(0, 55), xticks=[0, 10, 20, 30, 40, 50], xlabel="Variation reconstructed (%)")
    ax = p.axes(91.4, 9.3, 61.2, 19.8)
    y = np.arange(len(s))
    ax.bar(y, s.max_leverage*100, width=.68, color=GREEN)
    ax.bar(y, (s.top5_leverage-s.max_leverage)*100, width=.68, bottom=s.max_leverage*100, color="#a6d4cc")
    ax.set(xticks=y, xticklabels=np.arange(1, len(y)+1), xlabel="Factor", ylabel="Share (%)", ylim=(0, 58),
           yticks=[0, 25, 50], xlim=(-.75, 12.75))
    p.keyline(94, 10.1, "Largest", GREEN, "s", 7.25)
    p.keyline(110, 10.1, "Next four", "#a6d4cc", "s", 7.25)
    p.head(1, 47.1, "c", "One factor (%)")
    p.head(52.4, 47.1, "d", "Recovery by seed")
    p.head(109.8, 47.1, "e", "Complete cases")
    top, height = 58, 52.
    ax = p.axes(8, top, 40.1, height)
    grid_text(ax, m, VIEW_NAMES, FN, 13, signed=False, size=7.25)
    for cell in ax.texts:
        if cell.get_text() == "0.0":
            cell.set_text("<0.1")
    ax = p.axes(52, top, 43.6, height)
    for i, j in np.ndindex(matrix.shape):
        v = matrix.iat[i, j]
        if np.isnan(v):
            ax.plot(j, i, marker="x", c=SECOND, ms=3.55, mew=.8)
        elif v <= .85:
            ax.plot(j, i, marker="o", mfc=WHITE, mec=SECOND, mew=.76, ms=4.2)
        else:
            ax.plot(j, i, marker="o", c=GREEN, ms=4.25, mew=.55)
    ax.set(xlim=(-.5, matrix.shape[1]-.5), ylim=(len(s)-.5, -.5), xticks=range(matrix.shape[1]),
           xticklabels=matrix.columns, yticks=[])
    ax.tick_params(length=0, labeltop=True, labelbottom=False, pad=3)
    for spine in ax.spines.values():
        spine.set_visible(False)
    p.label(102, 54, "Hits", 7.35, ha="center")
    for j, val in enumerate(s.recovered):
        p.label(102, top+(j+.5)*4, str(val), 7.6, bold=bool(val == len(matrix.columns)), ha="center")
    ax = p.axes(115.6, top, 37, height)
    numeric_axis(ax, zero=True, baseline=.85)
    ax.hlines(y, .5, c.abs_r, colors=LINE, lw=.8)
    ax.scatter(c.abs_r, y, marker="D", s=15, color=VIOLET, zorder=3)
    ax.set(xlim=(.5, 1.02), ylim=(len(s)-.5, -.5), xticks=[.5, .65, .85, 1],
           xticklabels=["0.5", "0.65", "0.85", "1"], xlabel="Absolute Pearson r")
    labels(ax, y, FN)
    p.label(132.5, 54, f"{int(c.n_common.iloc[0])} shared patients", 7.45, ha="center")
    p.ramp(8.3, 114, 28, 0, 13, SEQ, labels=["0", "6.5", "13"])
    p.keyline(49.5, 114.2, "|r| > 0.85", GREEN, size=7.35)
    p.keyline(72.5, 114.2, "|r| ≤ 0.85", WHITE, size=7.35, mec=SECOND, mew=.8)
    p.keyline(49.5, 119.5, "Unmatched", SECOND, "x", size=7.35)
    p.label(71, 119.5, f"Reference seed {ref}", 7.35)
    require(c.abs_r.min() > .5 and c.above_threshold.eq(c.abs_r.gt(.85)).all(), "Check complete-case matches")
    p.save("Joint and one-factor reconstruction, leverage and agreement across fits",
           "Joint reconstruction is greatest for RNA and methylation. Five observations dominate F11. "
           f"F1, F2, F5 and F13 recover in all {len(matrix.columns)} alternatives to seed {ref}. Crosses show "
           "unmatched factors. The last panel checks a separate fit limited to complete patients.",
           {"seed_order": matrix.columns.to_list(), "recovered": s.recovered.to_dict(),
            "top_five": s.top5_leverage.to_dict(), "joint_pct": totals.to_dict(), "complete": c.abs_r.to_dict()})



def loadings(book):
    d = book.table("latent/mofa_top_weights.tsv")
    p = book.start("loadings", 133)
    p.head(1, 3.2, "a", "Extreme signed weights and marginal correlations")
    p.keyline(89, 3.3, "Weight", SECOND)
    p.keyline(112.6, 3.3, "Pearson r", SECOND, "D")
    top, h = 18.4, 53.9
    for j, f in enumerate(EMPHASIS):
        y = top + (j+.5)*h/len(EMPHASIS)
        p.label(1.05, y, fnum(f), 7.7, bold=True)
        if j != 0:
            p.line(1, y-h/14, 153.5, y-h/14, "#dce0e2", .46)
    annotation = {}
    for j, (view, name) in enumerate(zip(VIEW, VIEW_NAMES)):
        group = d[d.view == view]
        require(group.groupby(["factor", "pole"]).size().eq(10).all() and len(group) == 20*len(FACTORS),
                "Check number of ranked weights")
        w = book.table(f"frozen/mofa_W_union_{view}.tsv.gz", index_col=0)
        ref = w.mul(group.drop_duplicates("factor").set_index("factor").orientation, axis=1)
        for f, block in group.groupby("factor"):
            np.testing.assert_allclose(ref.loc[block.feature, f], block.weight, atol=1e-10)
            np.testing.assert_allclose(np.sort(block.weight),
                                       np.r_[ref[f].nsmallest(10), ref[f].nlargest(10).sort_values()])
        u = 8.15+j*49.1
        p.label(u+22.9, 9.6, f"{name} (n = {group.n_observed_people.unique().item()})", 7.95,
                bold=True, ha="center")
        p.label(u, 14.7, "Feature", 7.45)
        for xx, text in [(u+25.22, "Weight"), (u+40.43, "r")]:
            p.label(xx, 14.7, text, 7.55, ha="center")
        for idx, (field, lim, at, width, marker) in enumerate([("weight", 1.5, 18.25, 13.95, "o"),
                                                               ("observed_pearson_r", 1., 35.0, 10.85, "D")]):
            ax = p.axes(u+at, top, width, h)
            ax.axvline(0, color=SECOND, lw=.58)
            ax.set(ylim=(2*len(EMPHASIS), 0), yticks=[], xlim=(-lim, lim), xticks=[-1, 0, 1])
            ax.spines["left"].set_visible(False)
            for i, f in enumerate(EMPHASIS):
                selected = group[(group.factor == f) & (group.pole_rank == 1)].set_index("pole")
                for k, pole in enumerate(["negative", "positive"]):
                    row = selected.loc[pole]
                    v = row[field]
                    y = 2*i+k+.5
                    c = BLUE if v < 0 else CORAL
                    if idx == 0:
                        p.label(u, top+y*h/14., row.feature.removeprefix("hsa-"), 7.3,
                                fontstyle="italic" if j == 0 else "normal")
                    ax.plot([0, v], [y, y], lw=.9, c=c)
                    ax.plot(v, y, color=c, marker=marker, ms=3.45, mew=.38)
        p.head(1.+51.3*j, 86.8, "bcd"[j], f"{name} weights")
        ax = p.axes(11.9+j*50.5, 92.1, 39.9, 28.7)
        ax.axhline(0, color=LINE, lw=.62)
        ax.axvline(0, color=LINE, lw=.62)
        for pos, col in [(False, BLUE), (True, CORAL)]:
            v = group[group.weight.gt(0) == pos]
            ax.scatter(v.weight, v.observed_pearson_r, s=6., lw=0., c=col, alpha=.56)
        ax.set(xlim=(-1.5, 1.5), ylim=(-1.05, 1.05), xticks=[-1, 0, 1], yticks=[-1, -.5, 0, .5, 1],
               xlabel="Signed weight")
        if j == 0:
            ax.set_ylabel("Pearson r")
        else:
            ax.tick_params(labelleft=False)
        annotation[view] = dict(rows=len(group), n=group.n_observed_people.iat[0],
                                sign_disagreements=int((group.weight*group.observed_pearson_r < 0).sum()))
    p.save("Signed factor weights and observed feature correlations",
           "Each pair of rows names the most negative and positive loadings of one factor. Circles show "
           "model weights and diamonds show Pearson correlations on separate scales. The three plots "
           "below compare these quantities for all twenty selected feature weights per factor and view.",
           annotation)


def leading_processes(d, factors):
    """Select independently by direction and preserve missing statistics after widening."""
    sub = d[(d.collection == "GOBP") & (d.padj < .05)]
    names = []
    for f in factors:
        for sign in [1, -1]:
            pick = sub[(sub.ranking == f) & (sign*sub.NES > 0)].sort_values(["padj", "pathway"])
            if len(pick) and pick.pathway.iloc[0] not in names:
                names.append(pick.pathway.iloc[0])
    nes, q = [d.pivot(index="pathway", columns="ranking", values=k).loc[names, factors] for k in ("NES", "padj")]
    require(nes.isna().equals(q.isna()), "Check missing enrichment estimates")
    return nes, q


def factor_sets(book):
    d = book.table("enrichment_factors.tsv")
    nes, q = leading_processes(d, EMPHASIS)
    renames = {"CHROMOSOME_SEGREGATION": "Chromosome segregation",
               "ADAPTIVE_IMMUNE_RESPONSE": "Adaptive immune response",
               "RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS": "Ribonucleoprotein complex biogenesis",
               "CHROMOSOME_ORGANIZATION": "Chromosome organisation",
               "RRNA_PROCESSING": "rRNA processing", "EPIDERMIS_DEVELOPMENT": "Epidermis development",
               "EXTERNAL_ENCAPSULATING_STRUCTURE_ORGANIZATION": "External encapsulating structure organisation",
               "CILIUM_MOVEMENT": "Cilium movement", "MITOTIC_NUCLEAR_DIVISION": "Mitotic nuclear division"}
    names = [renames[n[5:]] for n in nes.index]
    p = book.start("factor-sets", 86)
    p.label(1.7, 3.2, "Gene Ontology biological processes", 8.55, bold=True)
    p.label(66, 3.3, "Normalised enrichment score", 7.5)
    p.ramp(109, 1.3, 42, -4.5, 4.5, labels=["−4.5", "0", "4.5"])
    ax = p.axes(59., 15., 94., 52.2)
    require(nes.abs().max().max() < 4.5, "Adjust NES colour limits")
    for j in range(len(nes)):
        if j % 2 == 0:
            ax.axhspan(j-.5, j+.5, color="#f4f5f5", lw=0., zorder=-1)
    for (i, j), score in np.ndenumerate(nes.values):
        if pd.isna(score):
            ax.plot(j, i, ms=4.75, c=SECOND, marker="x", mew=.85)
        else:
            significant = q.iat[i, j] < .05
            face = DIV((score+4.5)/9.)
            # Marker area codes absolute magnitude. The filled centres identify BH discoveries.
            edge = BLUE if score < 0 else CORAL
            ax.scatter(j, i, s=abs(score)*30, lw=.85, edgecolor=edge, facecolor=face if significant else WHITE)
            if significant:
                ax.plot(j, i, marker="o", c=text_on(face), ms=1.65, mew=.22)
    ax.set(xlim=(-.5, len(EMPHASIS)-.5), ylim=(len(nes)-.5, -.5))
    labels(ax, np.arange(len(nes)), names)
    ax.set_xticks(np.arange(len(EMPHASIS)), [fnum(f) for f in EMPHASIS])
    ax.tick_params(length=0, labeltop=True, labelbottom=False, pad=3.)
    ax.spines["bottom"].set_visible(False)
    p.keyline(3., 74.2, "q < 0.05", CORAL, ms=6.)
    p.dot(3., 74.2, WHITE, .32, zorder=5.)
    p.keyline(24.6, 74.2, "q ≥ 0.05", WHITE, mec=BLUE, mew=.85, ms=6.)
    p.keyline(46., 74.2, "Unavailable", SECOND, "x")
    p.label(80, 74.2, "Absolute score", 7.65)
    for j in range(1, 5):
        x = 95+j*13
        p.board.scatter(x, 74.2, s=30*j, lw=.85, edgecolor=SECOND, facecolor=WHITE)
        p.label(x+2.9, 74.2, str(j), 7.5)
    p.label(2, 82.4, "Blue indicates enrichment at the negative end of a factor ranking and red at the positive end.",
            7.5, SECOND)
    p.save("Gene Ontology processes associated with signed factors",
           "F1 and F2 show inverse adaptive immune enrichment. Epidermis development is positive for F5 "
           "and cilium movement is positive for F13. Crosses mark unavailable scores, distinct from small "
           "or non-significant estimates.",
           {"terms": nes.index.to_list(), "factors": EMPHASIS, "unavailable": int(q.isna().sum().sum()),
            "significant": int(q.lt(.05).sum().sum())})



def composition(book):
    data = book.table("v113/patient_tracks.tsv")
    s = book.table("mofa_covariates.tsv").pivot(index="factor", columns="covariate", values="effect")
    miss = book.table("latent/mofa_missing_views.tsv", index_col="factor").loc[FACTORS]
    present = data.has_methy.astype(bool)
    require(present.equals(data.island_hyper.notna()), "Unknown island measure")
    z = (data[FACTORS]-data[FACTORS].mean())/data[FACTORS].std()
    ratio = data.loc[~present, FACTORS].std()/data.loc[present, FACTORS].std()
    np.testing.assert_allclose(ratio, miss.sd_missing/miss.sd_observed)
    p = book.start("composition", 132)
    for i, (name, c) in enumerate(SUB.items()):
        p.keyline(40+i*26, 3.6, name, c, SHAPE[i])
    p.label(1.05, 3.6, "Subtype in A–D" if p.book.profile == "science" else "Subtype in a–d", 7.6, bold=True)
    for j, f in enumerate(["Factor1", "Factor5"]):
        u, y = 1.+j*52., z[f]
        p.head(u, 11., "ab"[j], f"{fnum(f)} by subtype")
        ax = p.axes(u+11, 23.2, 38., 32.7)
        ss = 0.
        for k, (group, c) in enumerate(SUB.items()):
            v = y[data.subtype == group]
            raw(ax, v, k, c, .36, SHAPE[k], 5.5)
            ss += len(v)*v.mean()**2
        eta = ss/y.dot(y)
        require(np.isclose(eta, s.loc[f, "Subtype"]), "Subtype effect differs")
        ax.set_xticks(np.arange(4), ["Cl", "Ba", "Se", "Pr"])
        ax.set(xlim=(-.5, 3.5), ylim=(-4.4, 3.05), yticks=[-4, -2, 0, 2], ylabel=fnum(f)+" score (SD)",
               xlabel="Subtype")
        p.label(u+5.25, 17.1, f"η² = {fmt(eta, 3)}   (n = {len(y)})", 7.6)
    associations = {}
    for j, (f, key, title, unit, mask) in enumerate([
            ("Factor4", "ESTIMATE", "F4 and purity", "ESTIMATE purity", data.ESTIMATE.notna()),
            ("Factor3", "island_hyper", "F3 and island gains", "Mean β at island gains", present)]):
        u, top = [(105, 11.), (1., 75.6)][j]
        xx, yy = data.loc[mask, key], z.loc[mask, f]
        r = stats.spearmanr(xx, yy).statistic
        associations[key] = r
        if key == "ESTIMATE":
            require(np.isclose(r, s.loc[f, "ESTIMATE purity"]), "Purity correlation mismatch")
        p.head(u, top, "cd"[j], title)
        p.label(u+5.25, top+6.1, f"ρ = {fmt(r, 3)}   (n = {len(xx)})", 7.6)
        ax = p.axes(u+11, top+12.2, 38., 32.7)
        for k, (group, c) in enumerate(SUB.items()):
            g = data.loc[mask, "subtype"] == group
            ax.scatter(xx[g], yy[g], color=c, marker=SHAPE[k], alpha=.68, lw=0., s=6.9)
        ax.set(xlim=(.22, 1.02) if not j else (.04, .82), xlabel=unit, ylabel=fnum(f)+" score (SD)")
    p.head(53, 75.6, "e", "F3 by CpG availability")
    p.label(58.25, 81.7, f"SD ratio = {fmt(ratio.Factor3, 2)}", 7.65)
    ax = p.axes(64, 87.8, 38, 32.7)
    for j, (g, c) in enumerate([(present, "#4c6676"), (~present, "#b24525")]):
        raw(ax, z.loc[g, "Factor3"], j, c, .36, ["o", "v"][j], 5.2)
    ax.set_xticks([0, 1], [f"Observed\n({present.sum()})", f"Missing\n({(~present).sum()})"])
    ax.set(xlim=(-.5, 1.5), ylabel="F3 score (SD)")
    p.head(105, 75.6, "f", "Relative dispersion")
    p.label(110.2, 81.7, "Missing versus observed CpG", 7.55)
    ax = p.axes(116, 87.8, 37, 32.7)
    numeric_axis(ax, axis="y", zero=True, baseline=1)
    ax.vlines(np.arange(1, 14), 1, ratio, color=LINE, lw=1.1)
    for j, v in enumerate(ratio):
        ax.plot(j+1, v, marker="^" if v > 2 else "o", ms=4.0, c="#b24525" if v > 2 else SECOND)
    ax.set(ylim=(.6, 3.08), yticks=[1, 2, 3], xlim=(.2, 13.8), xticks=range(1, 14, 2), xlabel="Factor",
           ylabel="SD ratio")
    p.save("Tissue composition and assay availability in factor scores",
           "F1 and F5 differ by expression subtype. F4 is inversely related to RNA-derived purity. "
           f"F3 correlates with the island-gain mean among {present.sum()} tumours with a CpG profile. "
           "Scores for F3 and F11 are more dispersed when methylation is unobserved.",
           {**associations, "observed_methylation": present.sum(), "sd_ratio": ratio.to_dict()})



def risk_counts(curve, ticks):
    """Patients under observation immediately before t, including tied outcomes at t."""
    t = curve.months.to_numpy()
    exits = (curve.events + curve.censored).to_numpy()
    initial = int(curve.at_risk.iat[0])
    require(t[0] == 0 and np.all(np.diff(t) > 0) and np.sum(exits) == initial, "Incomplete KM curve")
    prior = np.r_[0, np.cumsum(exits)]
    np.testing.assert_array_equal(initial-prior[:-1], curve.at_risk)
    np.testing.assert_allclose(np.cumprod(1-curve.events/curve.at_risk), curve.survival, atol=1e-12)
    return initial-prior[np.searchsorted(t, ticks, side="left")]


def survival(book):
    km = book.table("endpoints/km_curve.tsv").query("endpoint == 'OS'")
    risk = book.table("endpoints/km_risk.tsv").query("endpoint == 'OS'")
    groups = book.table("endpoints/km_summary.tsv").query("endpoint == 'OS'").set_index("group")
    logrank = book.table("endpoints/logrank.tsv").query("endpoint == 'OS' and variable == 'dna'").iloc[0]
    aj = book.table("endpoints/aj_curve.tsv")
    incidence = book.table("endpoints/aj_5y.tsv").set_index("status")
    overall = groups.loc["all"]
    require(km.months.max() < 180 and aj.months.max() < 180, "Time axis excludes observations")
    p = book.start("survival", 139)
    p.head(1, 3.2, "a", f"Overall survival ({int(overall.n)} patients)")
    p.head(79, 3.2, "b", f"By DNA label ({int(logrank.n)} patients)")
    p.label(6.6, 9.9, f"{int(overall.events)} deaths, {int(overall.censored)} censored", 7.6)
    p.label(87.8, 9.9, f"Unadjusted log-rank P = {fmt(logrank.p, 3)}", 7.65)
    ticks = np.arange(0, 180, 30)
    checks = {}
    for j, sets in enumerate([["all"], ["dna_0", "dna_1"]]):
        x, width = 15.+j*77.6, 60.3
        ax = p.axes(x, 15, width, 35.8)
        ax.axvline(60, color="#93989c", lw=.65, ls=(0, (3, 2.5)), zorder=1)
        p.label(x, 64.7, "Number at risk", 7.5, bold=True)
        for k, key in enumerate(sets):
            d = km[km.group == key]
            at = risk_counts(d, ticks)
            validation = risk[risk.group == key]
            np.testing.assert_array_equal(risk_counts(d, validation.months), validation.at_risk)
            require(at[2] == groups.loc[key, "at_risk_5y"] and at[-1] > 0, "Incorrect tail or 5-year risk set")
            checks[key] = {"at_risk": at, "n": int(at[0]), "deaths": int(d.events.sum())}
            col = [CONTROL, ALT][k] if j else GREEN
            ls = "-" if not k else (0, (3, 1.65))
            if not j:
                # The final drop to zero has no pointwise log-log limits. Extend the
                # preceding step only up to the last observed time.
                require(d.lo.isna().equals(d.survival.eq(0)) and d.hi.isna().equals(d.survival.eq(0)),
                        "Missing interior KM confidence limits")
                ax.fill_between(d.months, d.lo.ffill(), d.hi.ffill(), step="post", color=col, alpha=.19, lw=0.)
            ax.step(d.months, d.survival, where="post", c=col, ls=ls, lw=1.12, zorder=3)
            sel = d.censored.gt(0)
            ax.scatter(d.loc[sel, "months"], d.loc[sel, "survival"], marker="|", c=col, lw=.58, s=12,
                       alpha=.83, zorder=4)
            row = 70.+k*4.85
            p.line(x-12, row, x-4.5, row, col, 1.4, ls=ls)
            for month, num in zip(ticks, at):
                p.label(x+width*month/180, row, str(num), 7.55, ha="center")
            if j:
                u, y = 124.3, 18.3+5.25*k
                p.line(u, y, u+5.8, y, col, 1.25, ls=ls)
                p.label(u+7.25, y, "Reference" if k == 0 else "Altered", 7.35)
        if not j:
            p.label(46., 19.3, "5-year OS", 7.55, bold=True)
            p.label(46., 24., f"{fmt(100*overall.surv_5y)}% (95% CI", 7.35)
            p.label(46., 28.5, f"{fmt(100*overall.lo_5y)}–{fmt(100*overall.hi_5y)}%)", 7.35)
        ax.set(xlim=(0, 180), xticks=ticks, xlabel="Months since diagnosis", ylim=(-.015, 1.03),
               yticks=[0, .25, .5, .75, 1])
        if j == 0:
            ax.set_ylabel("Survival probability")
    np.testing.assert_allclose(aj.survival+aj.with_tumour+aj.tumour_free+aj.unknown, 1., atol=1e-10)
    np.testing.assert_allclose(aj.survival, km.loc[km.group == "all", "survival"])
    p.head(1, 84.4, "c", "Tumour status at death")
    p.head(91, 84.4, "d", "Incidence at five years")
    ax = p.axes(14.8, 91., 60.5, 35.9)
    ax.axvline(60, color="#93989c", lw=.65, ls=(0, (3, 2.5)), zorder=1)
    right = p.axes(118.6, 91., 34.6, 35.9)
    groups_at_death = [("with_tumour", "With tumour", CORAL, "-"), ("tumour_free", "Tumour-free", BLUE, "--"),
                       ("unknown", "Unknown", SECOND, ":")]
    for j, (field, name, col, ls) in enumerate(groups_at_death):
        v = incidence.loc[field]
        require(np.isclose(aj.loc[aj.months <= 60, field].iat[-1], v.incidence) and v.n == overall.n,
                "Five-year incidence differs")
        ax.step(aj.months, aj[field], where="post", c=col, ls=ls, lw=1.23)
        ax.plot(60, v.incidence, marker=SHAPE[j], c=col, ms=3.65, zorder=4)
        yy = 91+(j+.5)*35.9/3
        p.line(80.7, yy-2, 87.6, yy-2, col, 1.32, ls=ls)
        p.label(89.1, yy-2, name, 7.55)
        p.label(89.1, yy+2.6, f"{int(aj[field+'_events'].sum())} deaths overall", 7.35, SECOND)
        points(right, v.incidence*100, j, v.lo*100, v.hi*100, col, SHAPE[j])
    ax.set(xlim=(0, 180), xticks=ticks, ylim=(0, .42), yticks=np.arange(0, .41, .1),
           xlabel="Months since diagnosis", ylabel="Cumulative incidence")
    right.set(xlim=(0, 30), xticks=[0, 10, 20, 30], xlabel="Incidence (%)", yticks=[], ylim=(2.5, -.5))
    right.spines["left"].set_visible(False)
    p.save("Overall survival and tumour status at death",
           "Censoring marks and time-aligned risk counts accompany Kaplan–Meier estimates, with uncertainty "
           "in the pooled curve. Deaths are partitioned by recorded tumour status. Estimates at 60 months "
           "reflect status at death, which does not establish cause.",
           {"months": ticks, "curves": checks, "logrank": logrank.p, "incidence_5y": incidence.incidence.to_dict()})


def hazards(book):
    tab = book.table("endpoints/cox_models.tsv").query("model == 'factor' and term == 'score'")
    p = book.start("hazards", 102)
    require(len(tab) == 3*len(FN) and tab.lo.min() > .5 and tab.hi.max() < 2., "Cox results outside axes")
    for k, (endpoint, name, col) in enumerate([("OS", "Overall survival", GREEN),
                                              ("DSS", "Disease-specific survival", BLUE),
                                              ("PFI", "Progression-free interval", VIOLET)]):
        t = tab[tab.endpoint == endpoint].set_index("predictor").loc[FN]
        x = 1+51*k
        p.head(x, 3.4, "abc"[k], name)
        p.label(x+4.9, 9.6, f"{t.n.unique().item()} patients, {t.events.unique().item()} events", 7.5)
        p.label(x+4.9, 14.8, "Stratified by stage" if t.stage_stratified.all() else "Stage as a covariate", 7.5)
        ax = p.axes(x+7.4, 21.3, 29.8, 59.8)
        numeric_axis(ax, zero=True, baseline=1)
        p.label(x+44., 18.8, "BH q", 7.2, ha="center")
        np.testing.assert_allclose(np.exp(t.log_hr), t.HR, rtol=1e-8)
        np.testing.assert_allclose(stats.false_discovery_control(t.p), t.fdr_factors, atol=1.e-10)
        for i, v in enumerate(t.itertuples()):
            hit = v.fdr_factors < .05
            points(ax, v.HR, i, v.lo, v.hi, col, "D" if hit else "o", size=3.55, open_mark=not hit,
                   capsize=1.28)
            p.label(x+44., 21.3+(i+.5)*4.6, qfmt(v.fdr_factors), 7.25, bold=hit, ha="center")
        ax.set_xscale("log")
        ax.set_xticks([.5, 1, 1.5, 2], ["0.5", "1", "1.5", "2"])
        ax.minorticks_off()
        labels(ax, np.arange(len(t)), FN)
        ax.set(xlim=(.5, 2), ylim=(12.5, -.5), xlabel="Hazard ratio per SD")
    sec = tab.loc[tab.endpoint.isin(["PFI", "DSS"])]
    np.testing.assert_allclose(stats.false_discovery_control(sec.p), sec.q_secondary_26, atol=1e-10)
    require(tab.fdr_factors.lt(.05).sum() == 1 and sec.q_secondary_26.min() > .05, "Review discoveries")
    p.keyline(2.1, 97.7, "q < 0.05 within one endpoint", VIOLET, "D")
    p.label(56.5, 97.7, f"Minimum q across {len(sec)} secondary tests = {qfmt(sec.q_secondary_26.min())}.", 7.7)
    p.save("Adjusted hazard ratios per standard deviation of each factor",
           "Thirteen separate estimates per endpoint have pointwise intervals and adjusted probabilities. "
           "F7 passes the within-endpoint threshold for progression-free interval alone. All adjusted "
           "probabilities exceed 0.05 when both secondary endpoints form one family.",
           {"tests": len(tab), "min_q": tab.groupby("endpoint").fdr_factors.min().to_dict(),
            "min_secondary": sec.q_secondary_26.min()})



def batch(book):
    tests = book.table("batch/axis_tests.tsv").query("adjustment == 'residual'")
    sens = book.table("batch/plate_centred.tsv")
    matrix = book.table("batch/matrix_tests.tsv")
    cols = ["site", "mRNA", "methylation", "miRNA", "era"]
    mat = tests.pivot(index="factor", columns="batch", values="excess").loc[FACTORS, cols]
    q = tests.pivot(index="factor", columns="batch", values="q").loc[FACTORS, cols]
    np.testing.assert_allclose(tests.eta2-tests.null_mean, tests.excess, rtol=0, atol=1e-10)
    np.testing.assert_allclose(stats.false_discovery_control(tests.p), tests.q, atol=1e-10)
    p = book.start("batch", 137)
    p.head(1, 3.2, "a", "Excess variation by technical group")
    p.head(83, 3.2, "b", "RNA plate centring")
    ax = p.axes(11.9, 15.8, 64., 56.55)
    grid_text(ax, mat*100, ["Site", "RNA", "CpG", "miRNA", "Era"], FN, 15, fmt=".1f")
    for (i, j), v in np.ndenumerate(q.values):
        if v < .05:
            col = text_on(DIV((mat.iat[i, j]*100+15)/30))
            ax.scatter(j+.86, i+.28, s=5.5, lw=0., c=col)
    for j, b in enumerate(cols):
        group = tests[tests.batch == b]
        for k, field in enumerate(["n", "groups"]):
            p.label(18.3+j*12.8, 76+4.4*k, str(group[field].unique().item()), 7.4, ha="center")
    p.label(1, 76, "n", 7.4)
    p.label(1, 80.4, "Groups", 7.4)
    p.keyline(2.4, 87.6, "q < 0.05", INK, ms=3.35)
    p.label(20.3, 87.6, "Excess η² (pp)", 7.3)
    p.ramp(42.4, 86.1, 30, -15, 15)
    ax = p.axes(92.1, 15.8, 59.4, 56.55)
    numeric_axis(ax, zero=True)
    for j, (key, name, col, mark) in enumerate([("original", "Original", BLUE, "o"),
                                               ("plate_centred", "Centred", CORAL, "D")]):
        s = sens[sens.version == key].set_index("factor").loc[FACTORS]
        points(ax, s.effect, np.arange(len(s))+(j-.5)*.37, s.lo, s.hi, col, mark, 3.2, j == 0, capsize=1.28)
        p.keyline(92+25*j, 10.1, name, WHITE if not j else col, mark, mec=col, mew=.8)
    labels(ax, np.arange(len(s)), FN)
    ax.set(ylim=(12.5, -.5), xlim=(-.88, .53), xticks=[-.8, -.4, 0, .4], xlabel="Adjusted DNA contrast (SD)")
    p.label(121.6, 88., f"HC3 intervals, {sens.n_complete.unique().item()} labelled tumours", 7.45,
            ha="center")
    p.head(1, 98.4, "c", "Structure in the input matrices")
    p.keyline(78.8, 98.6, "Raw", SECOND, "o")
    p.keyline(96.8, 98.6, "Residual", GREEN, "D")
    p.line(116.7, 98.6, 121.7, 98.6, SECOND, .73, ls="--")
    p.label(123.4, 98.6, "q = 0.05", 7.5)
    for j, (stat, title) in enumerate([("gPCA", "Guided PCA"), ("DSC", "Dispersion")]):
        c = matrix[stat+"_q"]
        np.testing.assert_allclose(stats.false_discovery_control(matrix[stat+"_p"]), c, atol=1.e-10)
        require(c.between(.003, 1).all(), "Adjust matrix diagnostic axis")
        p.label(2.3, 108.8+10.7*j, title, 7.3)
    panel = matrix.set_index(["view", "batch", "adjustment"])
    for j, (view, nm) in enumerate(zip(VIEW, VIEW_NAMES)):
        ax = p.axes(31.4+j*41.7, 104., 37.8, 21.3)
        ax.axvline(.05, lw=.7, ls=(0, (3, 2)), color=SECOND)
        for i, method in enumerate(["gPCA_q", "DSC_q"]):
            for h, b in enumerate([view, "site"]):
                for k, (adj, marker, colour) in enumerate([("raw", "o", SECOND), ("residual", "D", GREEN)]):
                    v = panel.at[(view, b, adj), method]
                    ax.plot(v, i*2+h+(k-.5)*.38, marker=marker, c=colour, ms=3.42, lw=0)
        ax.axhline(1.5, c=LINE, lw=.55)
        ax.set_xscale("log")
        ax.set_xlim(.003, 1.24)
        ax.set_xticks([.005, .05, 1], ["0.005", "0.05", "1"])
        ax.minorticks_off()
        ax.set(ylim=(3.5, -.5), xlabel=nm+" matrix, BH q", yticks=[])
        ax.spines["left"].set_visible(False)
        if j == 0:
            for i, label in enumerate(["Plate", "Site", "Plate", "Site"]):
                p.label(29.3, 104.+(i+.5)*21.3/4, label, 7.25, SECOND, ha="right")
    p.save("Technical grouping and the DNA contrast after RNA plate centring",
           "Residual associations are particularly large for F8 across the assay plates. F2 and F6 retain "
           "negative DNA contrasts after centring. Matrix-level permutation checks separate guided PCA "
           "from group dispersion, each tested across twelve comparisons.",
           {"residual_hits": int((tests.q < .05).sum()), "tests": len(tests), "gPCA": int((matrix.gPCA_q < .05).sum()),
            "dispersion": int((matrix.DSC_q < .05).sum())})


def assumptions(book):
    x = book.table("endpoints/schoenfeld_examples.tsv")
    smooth = book.table("private/ph_smooth.tsv")
    p = book.start("assumptions", 127)
    examples = [("OS", "clinical", "Smoking per 20 pack-years"),
                ("PFI", "factor_stage_covariate", "Stage III–IV versus I"),
                ("DSS", "factor", "Factor 12 per SD"),
                ("PFI", "factor", "Factor 12 per SD")]
    check = {}
    for j, (ep, model, name) in enumerate(examples):
        t = x[(x.endpoint == ep) & (x.model == model)]
        z = smooth[(smooth.endpoint == ep) & (smooth.model == model)]
        row = t.iloc[0]
        require(t.events_on_day.sum() == row.events and len(z) == 40 and z.term.eq(row.term).all() and
                z.estimate.between(z.lower, z.upper).all(), "Inconsistent PH diagnostic")
        np.testing.assert_allclose([t.km_x.min(), t.km_x.max()], [z.km_x.min(), z.km_x.max()], atol=1e-10)
        x0, y0 = (1, 78)[j % 2], 58.2*(j//2)
        p.head(x0, y0+3.2, "abcd"[j], f"{ep}, {name}")
        p.label(x0+5., y0+9.5, f"{row.n} patients, {row.events} events, P = {fmt(row.p_coefficient, 4)}", 7.65)
        ax = p.axes(x0+10.85, y0+15., 61.5, 29.6)
        ax.fill_between(z.km_x, z.lower, z.upper, color="#edd8c7", lw=0., zorder=1)
        ax.axhline(row.beta, ls=(0, (4, 2.5)), c=INK, lw=.8, zorder=3)
        ax.scatter(t.km_x, t.beta_t, s=6.9*t.events_on_day, c=BLUE, alpha=.62, lw=0., zorder=4)
        ax.plot(z.km_x, z.estimate, lw=1.28, c=CORAL, zorder=5)
        ax.set(xlabel="KM-transformed event time", ylabel="Scaled value")
        check[ep+"_"+row.term] = {"n": row.n, "events": row.events, "P": row.p_coefficient}
    p.keyline(4, 122.8, "Event day", BLUE)
    p.line(29.1, 122.8, 37, 122.8, INK, .82, ls=(0, (4, 2)))
    p.label(39, 122.8, "Constant coefficient", 7.6)
    p.line(79.8, 122.8, 87.7, 122.8, CORAL, 1.35)
    p.label(89.7, 122.8, "Spline fit", 7.6)
    p.rect(111., 121.4, 7.9, 2.8, "#edd8c7", lw=0.)
    p.label(121., 122.8, "±2 standard errors", 7.55)
    p.save("Time dependence in fitted Cox models",
           "Scaled Schoenfeld coefficients by event day are shown with the constant coefficient. The survival "
           "package provides the natural spline with a two-standard-error envelope. Day marks are sized "
           "by tied events. The four tests are selected diagnostic examples.", check)
