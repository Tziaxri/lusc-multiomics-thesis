"""Observed factor contributions, annotation, survival and sensitivity checks."""
import numpy as np
import pandas as pd
from scipy import stats
from artwork import (BLUE, RED, TEAL, VIOLET, GOLD, INK, GREY, LINE, SUB, SHAPE, UP, DOWN,
                     numeric_axis, raw, points, labels, grid_text, fnum, qfmt)

FACTORS = [f"Factor{k}" for k in range(1, 14)]
FN = [fnum(f) for f in FACTORS]
VIEW = ["mRNA", "methylation", "miRNA"]


def stability(book):
    s = book.table("latent/mofa_stability.tsv", index_col="factor").loc[FACTORS]
    r = book.table("latent/mofa_reconstruction.tsv")
    c = book.table("latent/mofa_complete_matches.tsv", index_col="factor").loc[FACTORS]
    runs = book.table("latent/mofa_runs.tsv")
    p = book.start("stability", 106)
    p.head(1, 4, "a", "One-factor reconstruction (%)")
    p.head(65, 4, "b", "Seed recovery")
    p.head(109, 4, "c", "Complete cases")
    m = r.pivot(index="factor", columns="view", values="marginal_pct").loc[FACTORS, VIEW]
    if not np.allclose(m.values, s[["pct_"+key for key in VIEW]].values, atol=1e-5):
        raise ValueError("Archived and reconstructed variance differ")
    ax = p.axes(10, 15, 50, 67)
    grid_text(ax, m, ["RNA", "CpG", "miRNA"], FN, 13, signed=False)
    for cell in ax.texts:
        if cell.get_text() == "0.0":
            cell.set_text("<0.1")
    y = np.arange(len(s))
    ax = p.axes(68, 15, 32, 67)
    ax.set(xlim=(-.5, 9.55), ylim=(12.5, -.5))
    for j in range(len(s)):
        for k in range(9):
            ok = k < int(s.recovered.iloc[j])
            matched = k < int(s.matched.iloc[j])
            ax.scatter(k, j, s=14, marker="o" if matched else "x",
                       facecolor=TEAL if ok else "white" if matched else GREY,
                       edgecolor=(TEAL if ok else GREY) if matched else None, lw=.7)
        ax.text(9.5, j, str(int(s.recovered.iloc[j])), size=7.6, ha="right", va="center", color=INK)
    ax.axis("off")
    ax.set_xticks([])
    ax.set_yticks([])
    p.label(67, 11, f"|r| > 0.85 in {len(runs)-1} starts", 7.7)
    ax = p.axes(115, 15, 36, 67)
    numeric_axis(ax, zero=True, baseline=.85)
    ax.scatter(c.abs_r, y, marker="D", s=16, color=VIOLET)
    ax.set(xlim=(.5, 1.015), ylim=(12.5, -.5), xticks=[.5, .65, .85, 1], xlabel="Absolute Pearson r")
    labels(ax, y, FN)
    p.label(115, 11, f"{int(c.n_common.iloc[0])} shared patients", 7.7)
    p.label(1, 87.5, "Joint fit", 8.0, INK, True)
    vals = r.groupby("view").total_pct.first().loc[VIEW]
    for j, v in enumerate(vals):
        p.label(18.5+16.65*j, 93, f"{v:.1f}%", 8.0, TEAL, True, "center")
    p.keyline(1.9, 101, "Recovered", TEAL)
    p.dot(32, 101, "white", .8, ec=GREY)
    p.label(34.4, 101, "Below threshold", 7.8)
    p.keyline(64, 101, "Unmatched", GREY, "x")
    p.keyline(93, 101, "Complete-case correlation", VIOLET, "D")
    p.save("View reconstruction and reproducibility of the fitted factors",
           "F1, F2, F5 and F13 meet the correlation criterion across all alternative starts. F3 has a large "
           "methylation contribution. F7 and F12 never reach the recovery threshold.",
           {"recovered": s.recovered.to_dict(), "joint_pct": vals.to_dict(), "complete": c.abs_r.to_dict()})


def loadings(book):
    d = book.table("latent/mofa_top_weights.tsv")
    p = book.start("loadings", 113)
    p.head(1, 4, "a", "Largest signed weights within each view")
    for x, name in [(12, "RNA"), (54, "CpG identifier"), (110, "miRNA locus")]:
        p.label(x, 11, name, 8.2, INK, True)
    for x in [12, 54, 110]:
        p.label(x, 16, "Negative", 7.7, BLUE, True)
        p.label(x+(28 if x == 54 else 20), 16, "Positive", 7.7, RED, True)
    for j, f in enumerate(["Factor1", "Factor2", "Factor3", "Factor4", "Factor5", "Factor6", "Factor13"]):
        y = 22+5.25*j
        p.line(1, y-2.7, 154, y-2.7, LINE, .4)
        p.label(1, y, fnum(f), 7.9, INK, True)
        for k, view in enumerate(VIEW):
            pair = d[(d.factor == f) & (d.view == view) & (d.pole_rank == 1)].set_index("pole")
            for sign, pole in enumerate(["negative", "positive"]):
                name = pair.loc[pole, "feature"].removeprefix("hsa-")
                p.label([12, 54, 110][k] + sign*[20, 28, 20][k], y, name, 7.7)
    p.head(1, 62, "b", "Loadings and observed correlations for the ten leading features at each pole")
    for i, (view, col, mark) in enumerate(zip(VIEW, [BLUE, GOLD, VIOLET], ["o", "s", "^"])):
        sel = d[d.view == view]
        ax = p.axes(12+i*50, 73, 39, 27)
        ax.axhline(0, color=LINE, lw=.6)
        ax.axvline(0, color=LINE, lw=.6)
        ax.scatter(sel.weight, sel.observed_pearson_r, s=7, marker=mark, c=col, alpha=.62, lw=0)
        ax.set(ylim=(-1.05, 1.05), xlabel="Loading")
        if i == 0:
            ax.set_ylabel("Pearson r")
        p.label(12+i*50, 68.2, f"{['RNA', 'Methylation', 'miRNA'][i]} · n = {sel.n_observed_people.iloc[0]}", 7.8, col, True)
    p.save("Signed weights and observed feature correlations",
           "A table pairs the highest positive and most negative feature weights within each view. "
           "Scatter plots compare weights with correlations among patients observed in each view.")


def factor_sets(book):
    d = book.table("enrichment_factors.tsv")
    factors = ["Factor"+str(k) for k in (1, 2, 3, 4, 5, 6, 13)]
    sub = d[(d.collection == "GOBP") & (d.padj < .05)]
    names = []
    for f in factors:
        for sign in [1, -1]:
            pick = sub[(sub.ranking == f) & (sign*sub.NES > 0)].sort_values(["padj", "pathway"])
            if len(pick) and pick.pathway.iloc[0] not in names:
                names.append(pick.pathway.iloc[0])
    nes = d.pivot(index="pathway", columns="ranking", values="NES").loc[names, factors]
    q = d.pivot(index="pathway", columns="ranking", values="padj").loc[names, factors]
    renames = {"CHROMOSOME_SEGREGATION": "Chromosome segregation",
               "ADAPTIVE_IMMUNE_RESPONSE": "Adaptive immune response",
               "RIBONUCLEOPROTEIN_COMPLEX_BIOGENESIS": "Ribonucleoprotein complex biogenesis",
               "CHROMOSOME_ORGANIZATION": "Chromosome organisation",
               "RRNA_PROCESSING": "rRNA processing", "EPIDERMIS_DEVELOPMENT": "Epidermis development",
               "EXTERNAL_ENCAPSULATING_STRUCTURE_ORGANIZATION": "External encapsulating structure organisation",
               "CILIUM_MOVEMENT": "Cilium movement", "MITOTIC_NUCLEAR_DIVISION": "Mitotic nuclear division"}
    labels_ = [renames[n[5:]] for n in names]
    p = book.start("factor-sets", 18 + 6*len(names))
    p.label(1, 4, "Biological process", 8.2, INK, True)
    p.label(57, 4, "Normalised enrichment score", 8.2, INK, True)
    ax = p.axes(57, 13, 96, 6*len(names))
    grid_text(ax, nes, [fnum(f) for f in factors], labels_, 5, fmt=".1f")
    for (i, j), v in np.ndenumerate(q.values):
        if v < .05:
            ax.scatter(j+.87, i+.24, marker="o", s=5, color=INK if abs(nes.iloc[i, j]) < 3.35 else "white", lw=0)
    p.save("Biological processes associated with signed factor scores",
           "Genes are ranked by their correlation with each factor. F1 and F2 have inverse immune "
           "associations, F5 has a positive epidermal signal and F13 has a positive ciliary signal.",
           {"terms": names, "factors": factors})


def composition(book):
    data = book.table("v113/patient_tracks.tsv")
    s = book.table("mofa_covariates.tsv").pivot(index="factor", columns="covariate", values="effect")
    p = book.start("composition", 108)
    for j, (f, name, letter) in enumerate([("Factor1", "F1 by subtype", "a"), ("Factor5", "F5 by subtype", "b"),
                                          ("Factor4", "F4 and estimated purity", "c"), ("Factor3", "F3 by assay coverage", "d")]):
        x0, y0 = (1, 78)[j%2], 52*(j//2)
        p.head(x0, y0+4, letter, name)
        ax = p.axes(x0+10, y0+13, 60, 30)
        t = (data[f]-data[f].mean())/data[f].std()
        if j < 2:
            for k, (group, color) in enumerate(SUB.items()):
                raw(ax, t[data.subtype == group], k, color, .3, 90+k, SHAPE[k], 6)
            ax.set_xticks(np.arange(4), list(SUB))
            p.label(x0+.6, y0+9.3, f"Subtype η² = {s.loc[f, 'Subtype']:.3f}", 7.8, GREY)
        if j == 2:
            for k, (group, color) in enumerate(SUB.items()):
                mask = data.subtype == group
                ax.scatter(data.ESTIMATE[mask], t[mask], color=color, marker=SHAPE[k], alpha=.62, lw=0, s=7)
            ax.set_xlabel("ESTIMATE purity")
            p.label(x0+.6, y0+9.3, f"Spearman ρ = {s.loc[f, 'ESTIMATE purity']:.3f}", 7.8, GREY)
        if j == 3:
            present = data.has_methy.astype(bool)
            for k, mask in enumerate([present, ~present]):
                raw(ax, t[mask], k, [TEAL, VIOLET][k], .32, 10+k, ["o", "D"][k], 5)
            ax.set_xticks([0, 1], [f"Observed ({present.sum()})", f"Missing ({(~present).sum()})"])
            ax.set_xlabel("Methylation view")
            p.label(x0+.6, y0+9.3, f"SD ratio, missing to observed = {t[~present].std()/t[present].std():.2f}", 7.8, GREY)
        ax.grid(axis="y")
        ax.set_ylabel(fnum(f)+" score (SD)")
    p.save("Subtype, purity and missing views in the factor scores",
           "F1 is high in classical tumours. F4 is inversely related to RNA-derived purity. F3 varies more "
           "widely when methylation is unobserved, which complicates individual interpretation.")


def survival(book):
    km = book.table("endpoints/km_curve.tsv").query("endpoint == 'OS'")
    risk = book.table("endpoints/km_risk.tsv").query("endpoint == 'OS'")
    groups = book.table("endpoints/km_summary.tsv").query("endpoint == 'OS'").set_index("group")
    logrank = book.table("endpoints/logrank.tsv").query("endpoint == 'OS' and variable == 'dna'").iloc[0]
    aj = book.table("endpoints/aj_curve.tsv")
    p = book.start("survival", 113)
    p.head(1, 4, "a", f"Overall survival · {groups.loc['all', 'n']} patients")
    p.head(78, 4, "b", f"By DNA label · {int(logrank.n)} patients")
    p.label(1.2, 10.1, f"{groups.loc['all', 'events']} deaths, pointwise 95% CI", 7.9, GREY)
    p.keyline(89, 10.1, "Reference", BLUE, "s")
    p.keyline(113, 10.1, "Altered", RED, "^")
    p.label(154, 10.1, f"P = {logrank.p:.3f}", 7.5, GREY, False, "right")
    for j, sets in enumerate([["all"], ["dna_0", "dna_1"]]):
        ax = p.axes(11+j*77, 15, 62, 33)
        for k, key in enumerate(sets):
            d = km[km.group == key]
            col = [BLUE, RED][k] if j else TEAL
            ax.step(d.months, d.survival, where="post", c=col, ls=["-", "--"][k], lw=1.2)
            sel = d.censored > 0
            ax.scatter(d.loc[sel, "months"], d.loc[sel, "survival"], marker="|", c=col, lw=.5, s=9, alpha=.7)
            if not j:
                ax.fill_between(d.months, d.lo, d.hi, step="post", color=col, alpha=.16, lw=0)
            for month in [0, 36, 72, 108, 144, 180]:
                at_risk = int(groups.loc[key, "n"]-d.loc[d.months < month, ["events", "censored"]].sum().sum())
                check = risk[(risk.group == key) & (risk.months == month)]
                if len(check) and int(check.at_risk.iloc[0]) != at_risk:
                    raise ValueError("Inconsistent risk set")
                p.label(11+j*77+62*month/180, 59+4.4*k, f"{at_risk}", 7.5, col, True, "center")
        ax.set(xlim=(0, 180), ylim=(-.015, 1.02), xticks=[0, 36, 72, 108, 144, 180],
               yticks=[0, .25, .5, .75, 1])
        ax.grid(axis="y")
        if not j:
            ax.set_ylabel("Survival")
    p.label(1.2, 65, "Patients at risk by month since diagnosis", 7.8, GREY)
    p.head(1, 72, "c", "Cumulative incidence by recorded tumour status at death")
    ax = p.axes(11, 78, 91, 24)
    if not np.allclose(aj.survival+aj.with_tumour+aj.tumour_free+aj.unknown, 1):
        raise ValueError("Incomplete status-specific decomposition")
    for j, (field, name, col, ls) in enumerate([("with_tumour", "With tumour", RED, "-"),
                                               ("tumour_free", "Tumour-free", BLUE, "--"),
                                               ("unknown", "Unknown", GREY, ":")]):
        ax.step(aj.months, aj[field], where="post", c=col, ls=ls, lw=1.3)
        p.line(108, 82+7*j, 115, 82+7*j, col, 1.3, ls=ls)
        p.label(117, 82+7*j, f"{name} ({int(aj[field+'_events'].sum())})", 7.8)
    ax.set(xlim=(0, 180), xticks=[0, 36, 72, 108, 144, 180], ylim=(0, None),
           xlabel="Months since diagnosis", ylabel="Incidence")
    ax.grid(axis="y")
    p.save("Survival, DNA label and status recorded at death",
           "Kaplan–Meier curves for all eligible patients with valid survival times and by DNA label include "
           "risk counts. A competing-event plot partitions deaths according to recorded tumour status.",
           {"overall": int(groups.loc["all", "n"]), "deaths": int(groups.loc["all", "events"]),
            "logrank": float(logrank.p)})


def hazards(book):
    tab = book.table("endpoints/cox_models.tsv").query("model == 'factor' and term == 'score'")
    p = book.start("hazards", 102)
    for k, (endpoint, name, col) in enumerate([("OS", "Overall survival", TEAL),
                                              ("DSS", "Disease-specific survival", BLUE),
                                              ("PFI", "Progression-free interval", VIOLET)]):
        t = tab[tab.endpoint == endpoint].set_index("predictor").loc[FN]
        x = 1+51*k
        p.head(x, 4, "abc"[k], name)
        p.label(x+.5, 10, f"{t.n.iloc[0]} patients, {t.events.iloc[0]} events", 7.9, GREY)
        p.label(x+.5, 15, "Stage-stratified" if t.stage_stratified.all() else "Stage as a covariate", 7.8, GREY)
        ax = p.axes(x+8, 20, 40, 62)
        numeric_axis(ax, zero=True, baseline=1)
        for i, r in enumerate(t.itertuples()):
            points(ax, r.HR, i, r.lo, r.hi, col, "D" if r.fdr_factors < .05 else "o",
                   size=4.2, open_mark=r.fdr_factors >= .05)
        if t.lo.min() <= .5 or t.hi.max() >= 1.95:
            raise ValueError("Hazard-ratio limits need revision")
        ax.set_xscale("log")
        ax.set_xticks([.5, .75, 1, 1.5, 2], ["0.5", "0.75", "1", "1.5", "2"])
        ax.minorticks_off()
        labels(ax, np.arange(len(t)), FN)
        ax.set(xlim=(.5, 2), ylim=(12.5, -.5), xlabel="Hazard ratio per SD")
    p.keyline(2, 98, "q < 0.05 within one endpoint", VIOLET, "D")
    p.label(57, 98, "No factor meets q < 0.05 across the 26 secondary tests.", 7.9, GREY)
    p.save("Adjusted factor associations with three endpoints",
           "The 95% intervals are pointwise. Only F7 for progression-free interval meets the within-endpoint "
           "threshold. No secondary result survives adjustment over both secondary endpoints.",
           {"tests": len(tab), "min_q": tab.groupby("endpoint").fdr_factors.min().to_dict()})


def batch(book):
    tests = book.table("batch/axis_tests.tsv").query("adjustment == 'residual'")
    sens = book.table("batch/plate_centred.tsv")
    matrix = book.table("batch/matrix_tests.tsv")
    p = book.start("batch", 109)
    p.head(1, 4, "a", "Residual factor variation by technical group")
    p.head(88, 4, "b", "RNA plate centring")
    cols = ["site", "mRNA", "methylation", "miRNA", "era"]
    mat = tests.pivot(index="factor", columns="batch", values="excess").loc[FACTORS, cols]
    q = tests.pivot(index="factor", columns="batch", values="q").loc[FACTORS, cols]
    ax = p.axes(10, 16, 72, 63)
    grid_text(ax, mat*100, ["Site", "RNA", "CpG", "miRNA", "Era"], FN, 16, fmt=".1f")
    for (i, j), v in np.ndenumerate(q.values):
        if v < .05:
            ax.scatter(j+.86, i+.22, s=5, lw=0, c="white" if mat.iloc[i, j] > .107 else INK)
    for j, batch_name in enumerate(cols):
        group = tests[tests.batch == batch_name]
        p.label(17.2+j*14.4, 83, str(int(group.n.iloc[0])), 7.7, GREY, True, "center")
        p.label(17.2+j*14.4, 88, str(int(group.groups.iloc[0])), 7.7, GREY, True, "center")
    p.label(1, 83, "n", 7.8, GREY)
    p.label(1, 88, "Sets", 7.8, GREY)
    ax = p.axes(98, 16, 54, 63)
    numeric_axis(ax, zero=True)
    for j, (key, name, col, marker) in enumerate([("original", "Original", BLUE, "o"),
                                                 ("plate_centred", "Centred", RED, "D")]):
        s = sens[sens.version == key].set_index("factor").loc[FACTORS]
        points(ax, s.effect, np.arange(len(s))+(j-.5)*.33, s.lo, s.hi, col, marker, 3.2, j == 0)
        p.keyline(98+24*j, 11, name, col, marker)
    labels(ax, np.arange(len(s)), FN)
    ax.set(ylim=(12.5, -.5), xlabel="Adjusted DNA contrast (SD)")
    p.label(1, 97, f"Dots indicate q < 0.05 in {int((tests.q < .05).sum())} of {len(tests)} tests. Values are excess η² in percentage points.", 8.0)
    p.label(1, 103, f"Matrix checks across {len(matrix)} comparisons each at q < 0.05", 7.9, GREY)
    p.label(82, 103, f"Guided PCA   {int((matrix.gPCA_q < .05).sum())}       Dispersion   {int((matrix.DSC_q < .05).sum())}", 8.0, INK, True)
    p.save("Technical grouping and the DNA contrast after RNA plate centring",
           "Residual associations are frequent across plates and hospitals. The F2 and F6 contrasts "
           "remain negative after subtracting the mean factor score of each RNA plate.")


def assumptions(book):
    x = book.table("endpoints/schoenfeld_examples.tsv")
    p = book.start("assumptions", 101)
    examples = [("OS", "clinical", "Smoking per 20 pack-years"),
                ("PFI", "factor_stage_covariate", "Stage III–IV versus I"),
                ("DSS", "factor", "Factor 12 per SD"),
                ("PFI", "factor", "Factor 12 per SD")]
    for j, (ep, model, name) in enumerate(examples):
        t = x[(x.endpoint == ep) & (x.model == model)]
        row = t.iloc[0]
        x0, y0 = (1, 78)[j%2], 50*(j//2)
        p.head(x0, y0+4, "abcd"[j], f"{ep} · {name}")
        p.label(x0+.4, y0+9.4, f"{row.n} patients, {row.events} events, P = {row.p_coefficient:.4f}", 7.8, GREY)
        ax = p.axes(x0+10, y0+14, 61, 25)
        ax.scatter(t.km_x, t.beta_t, s=7*t.events_on_day, c=BLUE, alpha=.62, lw=0)
        ax.axhline(row.beta, ls="--", c=GREY, lw=.9)
        # Descriptive, event-weighted local averages. No inference from a fitted smooth.
        chunks = np.array_split(np.arange(len(t)), 6)
        bins = [np.average(t.iloc[i][["km_x", "beta_t"]], weights=t.iloc[i].events_on_day, axis=0)
                for i in chunks]
        ax.plot(*np.array(bins).T, c=RED, marker="D", lw=.9, ms=3)
        ax.set(xlabel="KM-transformed event time", ylabel="Scaled value")
        ax.grid(axis="y")
    p.save("Time dependence in fitted Cox models",
           "Event-day values of scaled Schoenfeld residuals are shown with the fitted coefficient and "
           "means across six successive groups. These illustrate selected proportional-hazards checks.")
