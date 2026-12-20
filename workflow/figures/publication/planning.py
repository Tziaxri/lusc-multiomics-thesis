"""Cohort, provenance and validation schematics bound to observed counts."""
import numpy as np
from .canvas import (require, INK, SECOND, WHITE, LINE, VOID, BLUE, GREEN, VIOLET,
                     CORAL, RNA, MIR, CPG, ALT, CONTROL, NORMAL, TUMOUR, DIV, labels, asinh_scale,
                     colour_asinh, block_mesh, state_strip)


def populations(book):
    """Match the two molecular and DNA registries and reconstruct design populations."""
    n = book.table("cohort/flow.tsv").set_index("key").n
    x = book.table("00_cohort/canonical_cohort.tsv", index_col="patient")
    require(len(x) == n.union and x.neoadjuvant.sum() == n.neoadjuvant, "Intake mismatch")
    x = x.loc[x.eligible].copy()
    dna = book.table("nrf2_labels.tsv", index_col="patient")
    cov = book.table("v113/patient_tracks.tsv", index_col="patient")
    for frame in (x, dna, cov):
        require(frame.index.is_unique and set(frame.index) == set(x.index), "Patient set differs")
    x["dna"] = dna.profiled
    x["altered"] = dna.nrf2_altered
    x["os_factors"] = x.os_valid & cov[["age", "sex", "stage", "ESTIMATE"]].notna().all(axis=1)
    x["prediction"] = x.complete & x.dna
    require((x.complete == (x.has_methylation.astype(bool) & x.has_mirna.astype(bool) &
                            x.has_rna.astype(bool))).all(), "Complete-case mismatch")
    require((x.dna == x.altered.notna()).all(), "An unknown outcome was coded as a reference")
    for col, field in [("has_rna", "rna"), ("complete", "three_view"), ("dna", "dna"),
                       ("os_valid", "os"), ("os_factors", "os_factors"), ("prediction", "prediction")]:
        require(x[col].sum() == n[field], f"Wrong population for {field}")
    return x, n


def design(book):
    x, n = populations(book)
    pairs = book.table("cohort/tissues.tsv").set_index("view")
    p = book.start("design", 88)
    p.head(1, 3.4, "a", "Within-patient contrasts")
    p.keyline(85, 3.6, "Adjacent lung", NORMAL)
    p.keyline(114, 3.6, "Tumour", TUMOUR)
    p.label(152, 3.6, "Pairs", 7.6, ha="right")
    for j, (field, name) in enumerate([("rna", "RNA"), ("methylation", "CpG sites"), ("mirna", "miRNA")]):
        count = pairs.loc[field, "eligible_pairs"]
        require(count == n["paired_"+field], "Tumour and adjacent pairs differ")
        y = 11+7*j
        p.label(2.5, y, name, 7.95)
        for k in range(count):
            u = 32+k*2.02
            p.line(u, y-1.28, u, y+1.28, "#51565a", .5)
            p.dot(u, y-1.28, NORMAL, .66, zorder=3)
            p.dot(u, y+1.28, TUMOUR, .66, zorder=3)
        p.label(152, y, str(count), 8.25, bold=True, ha="right")
    p.head(1, 34.3, "b", "Across-patient comparisons")
    p.keyline(86, 34.4, "Included", GREEN, "s")
    p.keyline(109, 34.4, "Excluded", VOID, "s")
    p.label(152, 34.4, "Patients", 7.6, ha="right")
    x = x.sort_values(["complete", "dna", "os_valid", "os_factors"], ascending=False, kind="stable")
    uses = ["eligible", "complete", "os_valid", "os_factors", "dna", "prediction"]
    names = ["MOFA2 fit", "All three assays", "Overall survival", "Adjusted OS", "DNA association", "Prediction"]
    # One patient per column, using the observation matrix convention in MOFA2.
    for j, (col, title) in enumerate(zip(uses, names)):
        y = 42.6+j*6.05+1.5*(j//2)
        p.label(2.5, y, title, 7.75)
        mask = x[col].to_numpy(bool)
        ax = p.axes(31.3, y-2.17, 103.5, 4.34)
        state_strip(ax, mask, [], (VOID, GREEN))
        ax.set_axis_off()
        p.label(152, y, str(mask.sum()), 8.25, bold=True, ha="right")
    p.label(31.3, 83.8, f"Same {len(x)} patients across rows, ordered by assay and follow-up availability", 7.6, SECOND)
    p.save("Within-patient contrasts and tumour cohorts",
           f"Pairs are counted separately for each assay. Six aligned rows show which of {n.eligible} "
           f"tumours enter factor analysis, survival models and the DNA comparisons. The {n.prediction} "
           "classification patients form a subset of the DNA-labelled cohort.",
           {col: int(x[col].sum()) for col in uses})


def intersections(x):
    """The UpSetR incidence matrix, with disjoint categories for DNA completeness."""
    cols = ["has_rna", "has_methylation", "has_mirna", "dna"]
    out = (x.groupby(cols, sort=False, observed=True).agg(people=("eligible", "size"),
                                                         positives=("altered", "sum")).reset_index())
    out = out.sort_values(["people"]+cols, ascending=False, kind="stable")
    require(out.people.sum() == len(x) and out.positives.sum() == x.altered.sum(),
            "Incidence matrix counts do not reconcile")
    return out


def cohort(book):
    x, n = populations(book)
    m = intersections(x)
    old = book.table("cohort/overlap.tsv").query("eligible > 0")
    for row in old.itertuples():
        g = m[(m.has_rna == row.rna) & (m.has_methylation == row.methylation) & (m.has_mirna == row.mirna)]
        require((g.people.sum(), g.loc[g.dna, "people"].sum(), g.positives.sum()) ==
                (row.eligible, row.dna, row.altered), "Overlap table disagrees")
    p = book.start("cohort", 111)
    p.head(1, 3, "a", "Selection of the prediction cohort")
    p.label(3, 13, f"{n.union} primary tumours", 8.15, bold=True)
    p.arrow(33.8, 13, 54.4, 13)
    p.line(42, 13, 42, 19.2, SECOND, .7)
    p.label(42, 22.4, f"{n.neoadjuvant} prior treatment", 7.4, ha="center")
    p.label(56.3, 13, f"{n.eligible} eligible", 8.15, bold=True)
    p.line(73.5, 13, 78.5, 13, SECOND, .85)
    p.line(78.5, 8.8, 78.5, 20.2, SECOND, .85)
    for y, t in [(8.8, f"{n.three_view} with all three views"), (20.2, f"{n.dna} with both DNA profiles")]:
        p.arrow(78.5, y, 83, y)
        p.label(85, y, t, 7.55)
    p.line(119, 8.8, 123, 8.8, SECOND, .85)
    p.line(119, 20.2, 123, 20.2, SECOND, .85)
    p.line(123, 8.8, 123, 20.2, SECOND, .85)
    p.arrow(123, 14.5, 129, 14.5)
    p.label(141.5, 11.6, f"{n.prediction} in both", 8.3, bold=True, ha="center")
    p.label(141.5, 17.1, f"{int(x.loc[x.prediction, 'altered'].sum())} altered", 7.55, ha="center")
    p.head(1, 31.7, "b", "Exact intersections")
    p.keyline(50, 31.8, "DNA altered", ALT, "s")
    p.keyline(78, 31.8, "Reference", CONTROL, "s")
    p.keyline(104, 31.8, "DNA label unavailable", VOID, "s")
    group = ["RNA", "CpG", "miRNA", "DNA"]
    xs = np.array([6.7, 18.5, 30.7, 43.4])
    for u, t in zip(xs, group):
        p.label(u, 40.3, t, 7.45, ha="center")
    p.label(132.5, 40.3, "Total", 7.45, ha="right")
    p.label(153.5, 40.3, "Altered", 7.45, ha="right")
    p.label(51, 40.3, "Patients", 7.45)
    step = 49/len(m)
    for j, r in enumerate(m.itertuples()):
        y = 45.3 + step*(j+.5)
        track = np.array([r.has_rna, r.has_methylation, r.has_mirna, r.dna], dtype=bool)
        if j % 2 == 0:
            p.rect(1, y-step*.5, 47, step, "#f1f3f4", lw=0)
        p.line(xs[track][0], y, xs[track][-1], y, INK, 1.15)
        for u, present in zip(xs, track):
            p.dot(u, y, INK if present else WHITE, 1.29, ec=INK if present else "#9ca4aa", lw=.65, zorder=3)
        for u, num in [(132.5, str(r.people)), (153.5, str(int(r.positives)) if r.dna else "–")]:
            p.label(u, y, num, 7.9, bold=(j == 0), ha="right")
    ax = p.axes(51, 45.3, 68.5, 49)
    pos = np.arange(len(m))
    for j, r in enumerate(m.itertuples()):
        ax.barh(j, r.positives, color=ALT, height=.59)
        ax.barh(j, r.people-r.positives, left=r.positives, height=.59, color=CONTROL if r.dna else VOID)
    ax.set(xlim=(0, max(m.people)*1.02), yticks=[], ylim=(len(pos)-.5, -.5), xticks=[0, 100, 200, 300])
    ax.spines["left"].set_visible(False)
    p.keyline(3.2, 107, "Assay available", INK)
    p.keyline(30.6, 107, "Unavailable", WHITE, mec=SECOND, mew=.7)
    p.label(57, 107, "DNA requires both mutation and copy-number profiles.", 7.5, SECOND)
    p.save("Eligibility, assay intersection and DNA coverage",
           f"{n.union} primary tumours yield {n.eligible} eligible patients. The overlap of {n.three_view} "
           f"complete views and {n.dna} DNA profiles gives {n.prediction} patients. The matrix lists "
           f"all {len(m)} non-empty disjoint combinations and counts unlabelled patients separately.",
           {"membership_totals": m.people.tolist(), "positives": int(x.altered.sum()), "prediction": n.prediction})



def workflow(book):
    """Draw dependencies, keeping the separate questions on different branches."""
    x, n = populations(book)
    assay = book.table("cohort/assays.tsv").set_index("view")
    t = book.table("cohort/tissues.tsv").set_index("view")
    f = book.table("bench_data/folds.tsv")
    nf = f.groupby(["repeat", "outer_fold"]).ngroups
    cov = book.table("latent/mofa_runs.tsv").query("retained").iloc[0]
    require((t["columns"] == assay.samples).all(), "Source dimensions disagree")
    p = book.start("workflow", 131)
    p.head(1, 3.1, "a", "TCGA–LUSC profiles")
    p.label(57, 3.25, "Features", 7.3, ha="right")
    p.label(78, 3.25, "Profiles", 7.3, ha="right")
    for j, (field, title, col) in enumerate(zip(["rna", "methylation", "mirna"],
                                                ["RNA abundance", "Methylation panel", "miRNA abundance"],
                                                [RNA, CPG, MIR])):
        u, y = 6.7, 9.7+6.6*j
        for i in range(3):
            p.line(u+1.5*i, y-1.6, u+1.5*i, y+1.6, col, 2.45)
        p.label(12.5, y, title, 7.75)
        p.label(57, y, f"{assay.loc[field, 'features']:,}", 7.75, ha="right")
        p.label(78, y, f"{t.loc[field, 'columns']:,}", 7.75, ha="right")
    p.line(84.5, 1, 84.5, 26, LINE)
    p.label(90, 3.1, "Genomic and clinical records", 8.55, bold=True)
    for j, name in enumerate([f"Eligible MC3 ({n.mc3}), copy number ({n.cna})",
                              "Reference subtypes and purity estimates", "Treatment, stage and follow-up"]):
        p.dot(90.8, 9.7+j*6.6, SECOND, .73)
        p.label(94.2, 9.7+j*6.6, name, 7.8)
    for u in [43, 116]:
        p.arrow(u, 26.3, u, 30)
    p.label(77.5, 33.25, "Match participants and tissue codes, check assay coverage and exclude prior therapy",
            8.2, bold=True, ha="center")
    p.label(77.5, 38.8, f"{n.eligible} eligible tumours      /      {n.dna} with both DNA assays"
            f"      /      {n.os} with overall survival data", 7.85, ha="center")
    p.line(77.5, 41.5, 77.5, 44, SECOND, .85)
    lefts = np.array([1., 40.2, 79.6, 118.8])
    p.line(lefts[0]+17, 44, lefts[-1]+17, 44, SECOND, .85)
    lanes = [
        ("Paired tissues", [("in", f"Matched pairs\n{n.paired_rna} RNA, {n.paired_methylation} CpG, {n.paired_mirna} miRNA"),
                           ("fit", "Filter, transform and\nfit paired limma models"),
                           ("test", "Control the false\ndiscovery rate"),
                           ("test", "Test gene sets and\nscore footprints")]),
        ("Joint variation", [("in", f"{n.eligible} tumours with\nat least one assay"),
                             ("fit", "Rebuild scaled inputs\nand missingness masks"),
                             ("old", f"MOFA2 fit, seed {cov.seed}\n{cov.factors} factors"),
                             ("test", "Check reconstruction,\nstability and DNA links")]),
        ("Overall survival", [("in", f"Clinical covariates\nand {n.os} survival times"),
                             ("old", "Patient scores from\nthe retained MOFA2 fit"),
                             ("fit", f"Cox models with\n{n.os_factors} complete records"),
                             ("test", "Check time trends,\ninfluence and precision")]),
        ("DNA prediction", [("in", f"{n.prediction} labelled tumours\nwith three assays"),
                            ("old", "Nested splits and\nheld-out predictions"),
                            ("fit", "Refit elastic nets\nwith a fixed seed"),
                            ("test", f"Pair {nf} fold results\nand check graph scores")])]
    key = dict(old=("s", VIOLET), fit=("o", GREEN), test=("D", BLUE), **{"in": ("^", SECOND)})
    for j, (title, items) in enumerate(lanes):
        l = lefts[j]
        p.arrow(l+17, 44, l+17, 48)
        p.head(l, 52.3, "bcde"[j], title, offset=4.75)
        for k, (kind, words) in enumerate(items):
            y = 62.4+13.8*k
            if k < 3:
                p.line(l+1.8, y+1.6, l+1.8, y+12.15, LINE, .7)
            sym, col = key[kind]
            p.board.plot(l+1.8, y, c=col, marker=sym, ms=4.7, lw=0)
            p.label(l+4.9, y, words, 7.35, linespacing=1.28)
    p.line(1, 112.6, 154, 112.6)
    for u, k, title in zip([2.4, 33.2, 80.4, 126.3], ["in", "old", "fit", "test"],
                           ["Source data", "Archived fit or predictions", "Reconstruction or refit", "Tests and checks"]):
        sym, col = key[k]
        p.keyline(u, 117.1, title, col, sym)
    p.label(77.5, 126, "Interpret tissue differences, associations, prognosis and discrimination separately",
            8.2, bold=True, ha="center")
    p.save("From source profiles to four biological questions",
           "Quality checks link molecular, genomic and clinical records by patient. Paired tissue comparisons, "
           "latent factors, survival and classification follow different branches. Survival reuses factor scores. "
           "Classification starts with measured profiles and a separate DNA label.",
           {"outer_splits": nf, "seed": cov.seed, "features": assay.features.tolist(),
            "observations": t["columns"].tolist()})


def factor_design(book):
    x, n = populations(book)
    r = book.table("latent/mofa_reconstruction.tsv")
    runs = book.table("latent/mofa_runs.tsv")
    ref = runs.query("retained")
    require(len(ref) == 1 and ref.elbo.item() == runs.elbo.max(), "Incorrect reference model")
    k = ref.factors.item()
    z = book.table("v113/patient_tracks.tsv", index_col="patient")[[f"Factor{j+1}" for j in range(k)]]
    ref_scores = book.table("frozen/mofa_Z_union.tsv", index_col=0)
    signs = book.table("frozen/factor_orientation.tsv", index_col=0).sign
    np.testing.assert_allclose(z, ref_scores.loc[z.index, z.columns].mul(signs, axis=1)[z.columns], atol=1e-10)
    x = x.join(z).sort_values(["has_methylation", "has_mirna", "Factor1"], ascending=False)
    require(not x[z.columns].isna().any().any(), "Incomplete score matrix")
    views = ["mRNA", "methylation", "miRNA"]
    cols, names = [RNA, CPG, MIR], ["RNA", "CpG", "miRNA"]
    dims = r.set_index(["factor", "view"]).loc["Factor1"].loc[views]
    obs = x[["has_rna", "has_methylation", "has_mirna"]].values.astype(int).T
    require(np.array_equal(obs.sum(axis=1), dims.n_people) and
            np.array_equal(dims.n_features*dims.n_people, dims.n_observed), "Observation mask mismatch")
    breaks = (np.flatnonzero((np.diff(obs, axis=1) != 0).any(axis=0))+1).tolist()
    group_sizes = np.diff([0, *breaks, len(x)])
    require(len(group_sizes) == 4 and group_sizes.min() == 1, "Review assay coverage groups")
    p = book.start("factor-design", 125)
    p.head(1, 3, "a", f"Observed assays in {len(x)} tumours")
    p.keyline(85, 3.1, "Missing assay", VOID, "s")
    p.label(132, 3.1, "Patients", 7.45, ha="right")
    p.label(153.7, 3.1, "Features", 7.45, ha="right")
    for j, nm in enumerate(names):
        y = 10.1+5*j
        ax = p.axes(16, y-2.25, 100, 4.5)
        state_strip(ax, obs[j], breaks, (VOID, cols[j]))
        ax.set_axis_off()
        p.label(1.7, y, nm, 7.75)
        p.label(132, y, str(dims.n_people.iloc[j]), 7.75, ha="right")
        p.label(153.7, y, f"{dims.n_features.iloc[j]:,}", 7.75, ha="right")
    p.head(1, 29.5, "b", "Patient scores in the retained model")
    p.label(116, 29.6, "One column per tumour", 7.45, ha="right")
    ax = p.axes(16, 35, 100, 46)
    zv = x[z.columns].values.T
    zmax = np.ceil(np.max(np.abs(zv)))
    # Use an asinh mapping so all extreme scores keep their relative positions in the tail.
    zn = colour_asinh(zv, zmax, 2)
    block_mesh(ax, zn, breaks, vmin=-1, vmax=1, cmap=DIV)
    ax.set(ylim=(k, 0), xticks=[])
    labels(ax, np.arange(k)+.5, ["F"+str(j+1) for j in range(k)])
    ax.spines["bottom"].set_visible(False)
    p.label(136.7, 36, "Score (asinh scale)", 7.75, ha="center")
    asinh_scale(p, 123, 40, 27, zmax, 2)
    p.label(136.7, 52, "Shared scores", 7.75, bold=True, ha="center")
    p.label(136.7, 57, f"Z    {len(x)} × {k}", 7.95, ha="center")
    p.label(136.7, 63.5, "View weights", 7.75, bold=True, ha="center")
    for j, nm in enumerate(names):
        p.line(120.5, 67+j*5.25, 120.5, 70.7+j*5.25, cols[j], 2.2)
        p.label(123, 69+j*5.25, f"{nm}", 7.45)
        p.label(153.1, 69+j*5.25, f"{dims.n_features.iloc[j]:,} × {k}", 7.45, ha="right")
    p.head(1, 87.6, "c", "Model selection across initialisations")
    p.keyline(87.8, 87.8, f"{k-1} factors", SECOND)
    p.keyline(111, 87.8, f"{k} factors", BLUE, "s")
    p.keyline(134.3, 87.8, "Retained", CORAL, "*", ms=6.2)
    ax = p.axes(25.2, 94.7, 126.5, 17.8)
    delta = (runs.elbo-runs.elbo.max())/1000
    require(set(runs.factors) == {k-1, k}, "New rank in initialisations")
    for i, row in runs.iterrows():
        shape, col = ("s", BLUE) if row.factors == k else ("o", SECOND)
        if row.retained:
            shape, col = "*", CORAL
        ax.vlines(row.seed, 0, delta.loc[i], color=LINE, lw=1.05)
        ax.plot(row.seed, delta.loc[i], marker=shape, c=col, ms=7.6 if row.retained else 4)
    ax.set(xlim=(.5, len(runs)+.5), xticks=runs.seed, xlabel="Initialisation seed",
           yticks=[-20, -10, 0], ylim=(-28, 4))
    p.label(1, 103.5, "ELBO gap\n(×1,000)", 7.7, linespacing=1.22)
    p.save("Observed assays, factor scores and model selection",
           f"Assays and {k} factors share one ordered axis of {len(x)} patients. Each missing assay leaves "
           "a gap in the input, but the model estimates patient scores using all available measurements. "
           f"Initialisation {ref.seed.item()} gives the highest variational bound among {len(runs)} starts.",
           {"mask_totals": obs.sum(axis=1), "group_sizes": group_sizes,
            "scores": list(zv.shape), "range": [zv.min(), zv.max()],
            "seed": ref.seed.item(), "observed_entries": dims.n_observed.tolist()})



def cross_edges(data, tr, te, cap, k):
    """CPU reconstruction of MOGONET's training threshold and test cross-block.

    See the upstream gen_test_adj_mat_tensor and this project's prepare_fold.
    Report support before adding loops and row-normalising. No labels are used.
    """
    require(data.index.is_unique and len(set(tr)) == len(tr) and len(set(te)) == len(te)
            and len(te) > 0 and not set(tr).intersection(te), "Split is not disjoint")
    a = data.loc[tr].to_numpy(dtype=np.float32)
    b = data.loc[te].to_numpy(dtype=np.float32)
    require(cap > 0 and 0 < k < len(a) and np.isfinite(a).all() and np.isfinite(b).all(),
            "Invalid graph inputs")
    var = np.var(a, axis=0)
    cols = np.argsort(-var, kind="stable")[:cap]
    cols = cols[var[cols] > 0]
    require(len(cols) > 0, "Invalid training data")
    centre, scale = a[:, cols].mean(axis=0), a[:, cols].std(axis=0)
    def unit(matrix):
        standard = (matrix[:, cols]-centre) / scale
        return standard / np.maximum(np.linalg.norm(standard, axis=1, keepdims=True), 1e-12)
    ta, tb = unit(a), unit(b)
    cut_index = k * len(a)
    cut = np.partition((1. - ta @ ta.T).ravel(), cut_index)[cut_index]
    dist = 1. - tb @ ta.T
    require(np.isfinite(dist).all() and cut < 1., "Expected positive cosine similarities")
    return dist <= cut, float(cut), len(cols)


def split_counts(f, y):
    require(y.index.is_unique and not y.index.hasnans and y.isin([0, 1]).all()
            and f[["patient", "repeat", "outer_fold", "set", "inner_fold"]].notna().all().all()
            and f.inner_fold.isin([0, 1, 2, 3]).all(),
            "Invalid labels or inner assignments")
    require(f[["patient", "repeat", "outer_fold"]].duplicated().sum() == 0, "Duplicate split row")
    test = f[f.set == "test"]
    pred = test.groupby(["repeat", "patient"]).size().unstack()
    require(set(f.set) == {"train", "test"} and set(f.patient) == set(y.index) == set(pred.columns)
            and (pred == 1).all().all(), "Incomplete out-of-fold schedule")
    require((f.groupby(["repeat", "outer_fold"]).size() == len(y)).all(), "Missing patients")
    require(((f.inner_fold == 0) == (f.set == "test")).all(), "Test patient appears in inner folds")
    require(set(f.repeat) == set(f.outer_fold) == set(range(1, 6)) and
            f.groupby(["repeat", "outer_fold"]).ngroups == 25 and
            (f.groupby(["repeat", "outer_fold"]).inner_fold.nunique() == 4).all(),
            "Invalid five-by-five outer or three-fold inner schedule")
    records = test.assign(positive=y.reindex(test.patient).to_numpy())
    return records.groupby(["repeat", "outer_fold"]).positive.agg(["sum", "size"])


def validation_design(book):
    f = book.table("bench_data/folds.tsv")
    y = book.table("bench_data/labels.tsv", index_col="patient").nrf2
    checks = book.table("benchmark/graph_checks.tsv")
    assay = book.table("cohort/assays.tsv").set_index("view")
    groups = split_counts(f, y)
    r, o = groups.index[0]
    current = f[(f.repeat == r) & (f.outer_fold == o)]
    tr = current[current.set == "train"]
    te = current[current.set == "test"]
    k = int(checks.query("model == 'MOGONET (3 views)' and repeat == @r and outer_fold == @o").k.item())
    train, val, test = "#477b95", "#dcaa41", "#70448a"
    p = book.start("validation-design", 126)
    p.head(1, 3.2, "a", f"One of {len(groups)} outer splits")
    for x, label, c in [(63, "Training", train), (85.6, "Inner validation", val), (120, "Held-out test", test)]:
        p.keyline(x, 3.3, label, c, "s")
    p.label(2, 11, f"Repeat {r}, fold {o}", 7.65)
    left, span, top = 29, 124., 8.6
    width = span*len(tr)/len(y)
    p.rect(left, top, width-.4, 5.2, train, lw=0)
    p.rect(left+width, top, span-width, 5.2, test, lw=0)
    p.label(left+width/2, 11.2, f"{len(tr)} training patients", 7.65, WHITE, True, "center")
    p.label(left+(width+span)/2, 11.2, f"{len(te)} test", 7.65, WHITE, True, "center")
    inner = tr.groupby("inner_fold").size()
    require(len(inner) == 3, "Inner schedule has changed")
    for j in range(len(inner)):
        yy = 15.6+4.8*j
        p.label(2, yy+1.9, f"Inner fold {j+1}", 7.55)
        start = left
        for i, size in enumerate(inner):
            w = span*size/len(y)
            p.rect(start, yy, w-.4, 4, val if i == j else train, lw=0)
            if i == j:
                p.label(start+.5*w, yy+2, f"{size}", 7.6, INK, True, "center")
            start += w
    p.label(left+(width+span)/2, 22.6, "Test only\nafter refit", 7.55, ha="center", linespacing=1.28)
    p.head(1, 36, "b", "Fitting within each training split")
    p.label(1.9, 43.1, "Rank by variance and standardise", 7.85, bold=True)
    p.label(1.9, 48, "RNA, CpG and miRNA separately", 7.7)
    p.line(48.7, 45.4, 52.3, 45.4, SECOND, .8)
    p.line(52.3, 42, 52.3, 50.1, SECOND, .8)
    for yy, name, txt in [(42, "Elastic net", "Select penalties by AUROC"),
                          (50.1, "MOGONET", "Select density by balanced accuracy")]:
        p.arrow(52.3, yy, 57, yy)
        p.label(59, yy, name, 7.8, bold=True)
        p.label(80.6, yy, txt, 7.75)
    p.head(1, 59, "c", f"Test-to-training links in the outer split (k = {k})")
    p.label(153.1, 59, "Each mark indicates an edge", 7.5, ha="right")
    out = {}
    files = ("rna_log2rsem", "methylation_mvalues", "mirna_log2")
    for j, (field, label, cap, color) in enumerate(zip(["rna", "methylation", "mirna"], ["RNA", "CpG", "miRNA"],
                                                        [2000, 2000, 300], [RNA, CPG, MIR])):
        d = book.table("bench_data/"+files[j]+".tsv.gz", index_col="patient")
        require(d.shape[1] == assay.loc[field, "prediction_features"], "Feature base changed")
        edges, threshold, m = cross_edges(d, tr.patient, te.patient, cap, k)
        nt = (edges.sum(axis=1) > 0).sum()
        out[field] = dict(threshold=threshold, n_features=m, connected=nt, edges=edges.sum())
        u = 13.1+j*47.7
        p.label(u+21.4, 66, f"{label} ({m:,} features)", 7.85, INK, True, "center")
        ax = p.axes(u, 70.7, 42.8, 15.1)
        row, col = np.where(edges)
        # Reorder only the display, after computing the graph in its original order.
        positions = tr.inner_fold.to_numpy().argsort(kind="stable").argsort()
        ax.scatter(positions[col], row, s=2.9, c=color, edgecolors="none", alpha=.85)
        ax.set(xlim=(-2, len(tr)+1), ylim=(len(te)+1, -2), xticks=[], yticks=[])
        for spine in ax.spines.values():
            spine.set_visible(True)
            spine.set_color("#95a1a7")
        p.label(u+21.4, 90, f"{nt}/{len(te)} linked to training", 7.45, ha="center")
    p.label(5.5, 78.25, f"{len(te)} test", 7.6, ha="center", rotation=90)
    p.label(82.2, 95.7, f"Columns follow the same {len(tr)} training patients in each view", 7.55, SECOND, ha="center")
    p.head(1, 103.4, "d", "Graph score for one patient")
    for j, (name, c) in enumerate(zip(["RNA", "CpG", "miRNA"], [RNA, CPG, MIR])):
        yy = 110+j*5.45
        p.label(2.2, yy, name, 7.55)
        for i in [0, 1]:
            p.dot(17.3+4*i, yy, c if i else WHITE, 1.38, ec=c, lw=.9)
    p.label(25, 115.3, "Two sigmoid outputs\nper view", 7.65, linespacing=1.2)
    p.arrow(53, 115.3, 58, 115.3)
    # Order of the flattened tensor in VCDN.forward is RNA, CpG, miRNA.
    for i, triple in enumerate(np.ndindex(2, 2, 2)):
        for j, (flag, c) in enumerate(zip(triple, [RNA, CPG, MIR])):
            xx, yy = 61.5+4.15*i, 110+j*3.65
            p.dot(xx, yy, c if flag else WHITE, 1.27, ec=c, lw=.85)
    p.label(76.2, 122, "8 products", 7.5, ha="center")
    p.arrow(93.7, 115.3, 98, 115.3)
    p.label(101, 115.3, "Fusion\nnetwork", 7.75, ha="left", linespacing=1.22)
    p.arrow(114.9, 115.3, 119.5, 115.3)
    p.label(122.5, 115.3, "DNA alteration\nscore", 7.85, bold=True, linespacing=1.22)
    p.keyline(85.3, 103.6, "Output 0", WHITE, mec=SECOND, mew=.8)
    p.keyline(112, 103.6, "Output 1", SECOND)
    p.save("Nested model selection and MOGONET inference",
           f"Repeat {r}, split {o} reserves {len(te)} of {len(y)} patients. Inner validation selects parameters "
           "within the outer training set. The test-by-training matrices show view-specific links in the "
           "reconstructed evaluation graphs. Combining two branch outputs in each view gives eight products.",
           {"outer_splits": len(groups), "training": len(tr), "test": len(te), "validation": inner.to_list(),
            "density": k, "views": out})
