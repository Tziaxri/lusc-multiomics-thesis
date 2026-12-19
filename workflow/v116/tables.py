"""Traceable typeset summaries. Every table is rebuilt from the checked release."""
from pathlib import Path
import json
import sys
import pandas as pd

if __package__:
    from .manifest import digest, EN, RNA, MG, TARGET, SUB, STRICT
else:
    from manifest import digest, EN, RNA, MG, TARGET, SUB, STRICT

LABELS = {
    EN: "EN, all", RNA: "EN, RNA", "Elastic net (methylation)": "EN, methylation",
    "Elastic net (microRNA)": "EN, miRNA", TARGET: "Target score", SUB: "Subtype",
    MG: "MOGONET", "GCN (RNA)": "GCN, RNA", "GCN (methylation)": "GCN, methylation",
    "GCN (microRNA)": "GCN, miRNA", MG+" single": "MOGONET, single",
    STRICT: "Subtype, restricted", EN+" seeded": "Refit, all", RNA+" seeded": "Refit, RNA",
}


def fmt(x, digits=2):
    if pd.isna(x):
        return r"\textemdash"
    # Rounding a small negative contrast to zero should not imply a direction.
    rounded = f"{x:.{digits}f}"
    return "$" + (rounded.lstrip("-") if float(rounded) == 0 else rounded) + "$"


def prob(p):
    if pd.isna(p):
        return r"\textemdash"
    return "$<0.001$" if p < .001 else fmt(p, 3)


def ci(record, measure, digits=2, low="lo", high="hi"):
    return fmt(record[measure], digits) + r" \,[" + fmt(record[low], digits) + ", " + fmt(record[high], digits) + "]"


def short(factor):
    return factor.replace("Factor", "F")


class Book:
    def __init__(self, base):
        self.base = Path(base)
        self.files = {}
        self.inputs = {}
        self.index = {}
        self.manifest = json.loads((self.base / "manifest.json").read_text())

    def read(self, source):
        rel = source+".tsv"
        h = digest(self.base / rel)
        if self.manifest["inputs_sha256"][rel] != h:
            raise ValueError(f"{rel} changed")
        self.inputs[rel] = h
        return pd.read_table(self.base / rel, float_precision="round_trip")

    def add(self, name, headers, rows, align=None):
        rows = list(rows)
        if not rows or name in self.files or not self.inputs:
            raise ValueError(name)
        headers = headers.split("|")
        align = align or "l" + "r" * (len(headers) - 1)
        if any(len(row) != len(headers) for row in rows) or len(align) != len(headers):
            raise ValueError(f"Incorrect number of columns in {name}")
        lines = [r"\begin{tabular*}{\linewidth}{@{\extracolsep{\fill}}" + align + r"@{}}",
                 r"\toprule", " & ".join(headers) + r" \\", r"\midrule"]
        for row in rows:
            lines.append(" & ".join(map(str, row)) + r" \\")
        self.files[name] = "\n".join(lines + [r"\bottomrule", r"\end{tabular*}", ""])
        self.index[name] = dict(rows=len(rows), columns=headers, inputs=self.inputs)
        self.inputs = {}

    def write(self):
        out = self.base / "tables"
        out.mkdir(exist_ok=True)
        for k, body in self.files.items():
            f = out / (k+".tex")
            f.write_text(body)
            self.index[k]["sha256"] = digest(f)
        (out / "table_index.json").write_text(json.dumps(self.index, indent=2) + "\n")


def cohort(book):
    get = book.read
    dt = get("cohort/tissues")
    labels = {"rna": "RNA", "mirna": "miRNA", "methylation": "Methylation"}
    book.add("tissues", "View|Profiles|Tumour|Adjacent|Eligible tumours|Pairs|Unpaired adjacent",
             [(labels[z.view], z.columns, z.tumour, z.normal, z.eligible_tumour,
               z.eligible_pairs, z.unmatched_normal) for z in dt.itertuples()])
    dt = get("cohort/overlap")
    labels = {(0, 0): "RNA only", (0, 1): "RNA and miRNA", (1, 0): "RNA and methylation", (1, 1): "All three"}
    rows = [(labels[z.methylation, z.mirna], z.raw, z.eligible, z.dna, z.altered, z.os, z.events)
            for z in dt.itertuples() if z.raw > 0]
    rows.append(["Total", *dt[["raw", "eligible", "dna", "altered", "os", "events"]].sum().tolist()])
    book.add("overlap", "Tumour views|Initial|Eligible|Both DNA|Altered|OS|Deaths", rows)
    d = get("cohort/characteristics").set_index("group")
    d = d.loc[["eligible", "three_view", "incomplete", "prediction"]]

    def quartiles(key):
        return [f"{z[key+'_median']:g} [{z[key+'_q1']:g}, {z[key+'_q3']:g}]" for _, z in d.iterrows()]

    rows = [["Patients", *d.n], ["Age (years)", *quartiles("age")], ["Age missing", *d.age_missing],
            ["Recorded male", *d.male], ["Stage I / II", *[f"{a} / {b}" for a, b in zip(d.stage_I, d.stage_II)]],
            ["Stage III / IV", *[f"{a} / {b}" for a, b in zip(d.stage_III, d.stage_IV)]],
            ["Stage missing", *d.stage_missing], ["Current / former / never",
            *[f"{z.current} / {z.former} / {z.never}" for z in d.itertuples()]],
            ["Smoking status missing", *d.smoking_missing], ["Pack-years", *quartiles("pack_years")],
            ["Pack-years missing", *d.pack_years_missing], ["Diagnosis year (median)", *d.year_dx_median.astype(int)],
            ["Diagnosis year missing", *d.year_dx_missing], ["Sites", *d.sites], ["ABSOLUTE available", *d.absolute]]
    book.add("clinical", "Characteristic|Eligible|All three|Incomplete|Prediction", rows)
    d = get("cohort/centroid_summary")
    s = get("benchmark/summary").set_index("model")
    effects = get("benchmark/assignment_sensitivity").pivot(index="assignment", columns="factor", values="effect")
    rows = []
    for z in d.itertuples():
        label = {"original": "Published overlap", "minus_genes": "Genes removed",
                 "disjoint": "Disjoint", "disjoint_minus_genes": "Both restrictions"}[z.model]
        code = SUB if z.model == "original" else "Subtype "+z.model
        rows.append([label, z.reference_n, z.changed_benchmark, fmt(s.at[code, "AUROC"], 4),
                     *[fmt(effects.at[z.model, fac], 3) for fac in (1, 2, 6)]])
    book.add("centroid", "Reference|Training labels|Changed|AUROC|F1|F2|F6", rows)


def molecular(book):
    d = book.read("de_s18/summary")
    rows = [(z.view, z.pairs, z.genes, z.df_residual, z.q05, z.up, z.down)
            for z in d.itertuples() if z.screen == "eligible"]
    c = book.read("omics/dmp_summary").iloc[0]
    rows.append(("CpG", c.pairs, c.tested, c.pairs-1, c.q05, c.gained, c.lost))
    book.add("paired", r"View|Pairs|Tested|Residual df|$q<0.05$|Higher|Lower", rows)
    d = book.read("cohort/markers")
    d = d.loc[d.gene.isin(["SFTPC", "AGER", "CLDN18", "SFTPA1", "SFTPA2", "ESAM", "KRT5",
                           "KRT6A", "TP63", "SOX2", "KIF23", "PLK1", "ZEB1", "ZEB2"])]
    rows = [(z.gene, int(z.n_negative), int(z.n_positive), fmt(z.normal_median), fmt(z.tumour_median),
             ci(z, "mean_delta", 2, "ci_low", "ci_high")) for _, z in d.iterrows()]
    book.add("markers", "Gene|Lower|Higher|Adjacent|Tumour|Mean change [95\\% CI]", rows)
    d = book.read("latent/progeny_tumour_normal").set_index("pathway")
    s = book.read("latent/progeny_subtype_medians").set_index("pathway")
    rows = [(path, int(z.n_up), ci(z, "median_diff", 1), prob(z.q), fmt(s.at[path, "rank_eta2"], 3),
             prob(s.at[path, "q"])) for path, z in d.iterrows()]
    book.add("footprints", r"Pathway|Higher|Paired median [CI]|Paired $q$|Rank $\eta^2$|Subtype $q$", rows)
    d = book.read("v113/subtype_tracks")
    rows = []
    for z in d.loc[d.kind == "bin"].itertuples():
        label = {"nrf2_altered": "Composite", "stage34": "Stage III--IV"}.get(z.key, z.track)
        rows.append([label, *[f"{int(getattr(z, k+'_events'))}/{getattr(z, k+'_n')}"
                              for k in ("Classical", "Basal", "Secretory", "Primitive")], prob(z.q)])
    book.add("subtypes", "Feature|Classical|Basal|Secretory|Primitive|$q$", rows)
    d = book.read("omics/methylation_context")
    up, down = [d.loc[d.direction == k].set_index("category") for k in ("gained", "lost")]
    rows = [(label.replace("OpenSea", "Open sea"), int(z.n_tested), int(z.n_dmp),
             ci(z, "OR"), int(down.at[label, "n_dmp"]), ci(down.loc[label], "OR"))
            for label, z in up.iterrows()]
    book.add("contexts", r"Context|Tested|Gains|OR [95\% CI]|Losses|OR [95\% CI]", rows)
    d = book.read("omics/cis_summary")
    names = {"primary": "Filtered", "restricted": "Complete", "partial": "Partial ranks", "unfiltered": "Wider panel"}
    rows = [[names[z.sample], z.patients, z.family, z.region.capitalize(), z.pairs, fmt(z.median, 3),
             fmt(100*z.fraction, 1), fmt(z.negative_q, 0)] for z in d.itertuples()]
    book.add("cis", r"Analysis|Patients|Family|Region|Pairs|Median|Neg. (\%)|Neg. $q$", rows, "lrrlrrrr")
    d = book.read("omics/mirna_target_control").set_index("mirna")
    zeb = book.read("omics/mirna_zeb").pivot(index="mirna", columns="gene", values="rho")
    rows = []
    for key in ["200a", "200b", "200c", "141", "429"]:
        mid = "hsa-mir-"+key
        z = d.loc[mid]
        rows.append(["mir-"+key, f"{int(z.anticorrelated_targets)}/{int(z.n_targets_expressed)}",
                     fmt(z.OR), prob(z.q), fmt(z.mean_rho_difference, 3), prob(z.q_perm_subtype),
                     fmt(zeb.at[mid, "ZEB1"]), fmt(zeb.at[mid, "ZEB2"])])
    book.add("mirna", r"Precursor|Tail|OR|$q_{\rm F}$|$\Delta\rho$|$q_{\rm perm}$|ZEB1|ZEB2", rows)
    d = book.read("v113/pca_summary")
    labels = {"rna": "RNA, both tissues", "tumours": "RNA, tumours",
              "cpg": "Autosomal CpGs", "cpg_qc": "Filtered CpGs"}
    book.add("pca", r"Input|Profiles|Features|PC1 (\%)|PC2 (\%)",
             [(labels[z.input], z.n, z.features, fmt(z.PC1*100, 1), fmt(z.PC2*100, 1)) for z in d.itertuples()])


def latent(book):
    d = book.read("latent/mofa_runs")
    book.add("seeds", "Seed|Iterations|Factors|Final ELBO|Below best",
             [(z.seed, z.iterations, z.factors, fmt(z.elbo, 1), fmt(d.elbo.max()-z.elbo, 1)) for z in d.itertuples()])
    d = book.read("latent/mofa_stability")
    c = book.read("latent/mofa_complete_matches").set_index("factor")
    rows = [(short(z.factor), fmt(z.pct_mRNA, 2), fmt(z.pct_methylation, 2), fmt(z.pct_miRNA, 2),
             z.recovered, fmt(z.min_abs_r, 3), fmt(z.median_abs_r, 3), fmt(c.at[z.factor, "abs_r"], 3))
            for z in d.itertuples()]
    book.add("stability", r"Factor|RNA|CpG|miRNA|Hits|Min.\ $\lvert r\rvert$|Median $\lvert r\rvert$|Complete $\lvert r\rvert$", rows)
    d = book.read("latent/mofa_top_weights")
    d = d[(d.view == "mRNA") & (d.pole_rank <= 3)]
    rows = []
    for fac in d.factor.unique():
        row = [short(fac)]
        for pole in ("negative", "positive"):
            row.append(", ".join(d.loc[(d.factor == fac) & (d.pole == pole), "feature"]).replace("_", r"\_"))
        rows.append(row)
    book.add("poles", "Factor|Negative weights|Positive weights", rows, "lll")
    d = book.read("batch/axis_tests")
    rows = []
    for k, v in d.loc[d.adjustment == "residual"].groupby("batch", sort=False):
        a = v.loc[v.excess.idxmax()]
        rows.append([k.replace("_", " "), int(a.n), int(a.groups), int((v.q < .05).sum()), short(a.factor),
                     fmt(a.eta2, 3), fmt(a.null_mean, 3), prob(a.q)])
    book.add("batches", r"Grouping|$n$|Groups|Hits|Largest|$\eta^2$|Null|$q$", rows)
    d = book.read("mofa_covariates").set_index(["factor", "covariate"])
    rows = []
    for i in range(1, 14):
        values = [f"F{i}"]
        for name in ("Age", "Stage", "Pack-years", "Sex (male vs female)"):
            r = d.loc[(f"Factor{i}", name)]
            values.extend((fmt(r.effect, 3), prob(r.q)))
        rows.append(values)
    book.add("clinical-factors", "Factor|Age|$q$|Stage|$q$|Pack-years|$q$|Sex|$q$", rows)
    d = book.read("endpoints/endpoint_flow")
    c = book.read("endpoints/cox_models")
    c = c.loc[(c.model == "factor") & (c.predictor == "F1") & (c.term == "score")].set_index("endpoint")
    rows = []
    for z in d.itertuples():
        fields = [int(c.at[z.endpoint, x]) for x in ["n", "events"]] if z.endpoint in c.index else ["---"]*2
        rows.append([z.endpoint, z.missing_event, z.missing_time, z.nonpositive_time, z.eligible_time,
                     int(z.events), *fields])
    book.add("endpoints", r"Endpoint|No status|No time|$t\leq0$|Valid|Events|Adjusted|Events", rows)
    d = book.read("endpoints/cox_models")
    d = d.loc[(d.model == "factor") & (d.term == "score")].set_index(["endpoint", "predictor"])
    rows = []
    for i in range(1, 14):
        rows.append([f"F{i}", *[item for k in ["OS", "DSS", "PFI"]
                              for item in (ci(d.loc[(k, f"F{i}")], "HR"), prob(d.at[(k, f"F{i}"), "fdr_factors"]))]])
    book.add("hazards", "Factor|OS [CI]|$q$|DSS [CI]|$q$|PFI [CI]|$q$", rows)
    d = book.read("endpoints/stage_sensitivity")
    keep = d.predictor.isin(["F3", "F4", "F5", "F7"]) & (d.endpoint != "OS")
    deletions = book.read("endpoints/deletion_ranges").set_index(["endpoint", "predictor"])
    rows = [[z.endpoint, z.predictor, fmt(z.HR_covariate), prob(z.q_covariate), fmt(z.HR_stratified),
             prob(z.q_stratified), f"{deletions.at[(z.endpoint, z.predictor), 'q_below_05']}/{z.n}"]
            for z in d.loc[keep].itertuples()]
    book.add("stage", "Endpoint|Factor|Common HR|$q$|Stratified HR|$q$|Deletions", rows, "llrrrrr")
    d = book.read("endpoints/dna_models")
    rows = [[z.endpoint, z.n, z.events, ci(z, "HR"), prob(z.p)] for _, z in d.iterrows()
            if z.model == "dna_full" and z.term == "dna"]
    book.add("dna-survival", r"Endpoint|$n$|Events|Adjusted HR [95\% CI]|$p$", rows)


def prediction(book):
    d = book.read("cohort/dna_genes")
    rows = [["Full" if z.cohort == "dna" else "Prediction", z.gene, z.n, z.qualifying_mutations,
             z.qualifying_cna, z.both, z.gene_positive] for z in d.itertuples()]
    book.add("lesions", "Subset|Gene|Profiled|Mutation|Copy number|Both|Either", rows, "llrrrrr")
    d = book.read("nrf2_target_score_stats")
    rows = [[z.subtype, int(z.n_altered), int(z.n_reference), ci(z, "median_diff", 3, "diff_lo", "diff_hi"),
             ci(z, "AUROC", 3, "auc_lo", "auc_hi"), int(z.high_reference)] for _, z in d.iterrows()]
    book.add("score", r"Group|$D=1$|$D=0$|Difference [CI]|AUROC [CI]|High", rows)
    d = book.read("latent/mofa_nrf2_sensitivities")
    raw = d.loc[d.model == "unadjusted"].set_index("factor")
    a = d.loc[d.model == "subtype_estimate"].set_index("factor")
    rows = [[short(k), ci(raw.loc[k], "difference_sd", 3), ci(v, "difference_sd", 3),
             prob(v.p), prob(v.q)] for k, v in a.iterrows()]
    book.add("adjusted", "Factor|Unadjusted [CI]|Adjusted [CI]|Adjusted $p$|$q$", rows)
    d = book.read("latent/mofa_nrf2_sensitivities")
    plate = book.read("batch/plate_adjusted")
    names = {"subtype_only": "Subtype only", "estimate_only": "Purity only", "subtype_estimate": "Both",
             "subtype_absolute": "ABSOLUTE", "matched_estimate": "Matched ESTIMATE",
             "within_classical": "Classical only", "methylation_observed": "Measured CpGs",
             "benchmark": "Prediction set", "mutation_only": "Mutations only",
             "NFE2L2_only": "NFE2L2 alone", "KEAP1_only": "KEAP1 alone", "CUL3_only": "CUL3 alone",
             "matched": "Matched on plate availability", "fixed": "RNA plate fixed effects"}
    rows = []
    for key, name in names.items():
        tab = plate if key in ("matched", "fixed") else d
        sub = tab.loc[tab.model == key].set_index("factor")
        rows.append([name, sub.n.iloc[0], sub.n_altered.iloc[0],
                     *[fmt(sub.at["Factor"+str(k), "difference_sd"], 3) for k in (1, 2, 5, 6)]])
    book.add("sensitivity", "Specification|Patients|Positive|F1|F2|F5|F6", rows)
    d = book.read("benchmark/summary").set_index("model")
    rows = [[label, *[fmt(d.at[name, x], 3) for x in ["AUROC", "AUROC_sd", "AP", "trapezoidal_pr", "Brier", "BalAcc",
                                                        "F1", "pooled_auc"]]] for name, label in LABELS.items()]
    book.add("performance", r"Model|AUC|SD|AP|PR area|Brier|BA|$F_1$|Pooled", rows)
    comparisons = [(EN, RNA, "All EN vs RNA"), (EN+" seeded", RNA+" seeded", "Refit, all vs RNA"),
                   (TARGET, RNA, "Score vs RNA"), (MG, RNA, "MOGONET vs RNA"),
                   (MG, EN, "MOGONET vs all EN"), (MG, TARGET, "MOGONET vs score"),
                   (MG+" single", MG, "Single vs batch"), (EN, TARGET, "All EN vs score")]
    d = book.read("benchmark/contrasts").set_index(["metric", "model", "reference"])
    rows = []
    for a, b, label in comparisons:
        val = d.loc[("AUROC", a, b)]
        rows.append([label, int(val.wins), ci(val, "difference", 3), prob(val.p),
                     ci(d.loc[("AP", a, b)], "difference", 3)])
    book.add("contrasts", r"Comparison|Wins|$\Delta$AUROC [CI]|$p$|$\Delta$AP [CI]", rows)
    d = book.read("benchmark/summary").set_index("model")
    rows = []
    for k in ["GCN (RNA)", "GCN (methylation)", "GCN (microRNA)", MG]:
        r = d.loc[k]
        rows.append([LABELS[k], int(r.extreme), int(r.extreme_wrong), int(r.endpoints), int(r.tied_pairs), int(r.changed),
                     int(r.people_changed), fmt(r.AUROC, 3), fmt(d.at[k+" single", "AUROC"], 3)])
    book.add("graph", "Model|Extreme|Wrong|Exact|Ties|Flips|People|Batch|Single", rows)
    rows = []
    for suffix in ["", "_all"]:
        data = book.read("bench_biomarkers/biomarker_ora"+suffix)
        ov = book.read("bench_biomarkers/biomarker_overlap"+suffix)
        for k in ("Elastic net", "MOGONET"):
            z = ov.loc[(ov.method == k) & ov.reference.str.startswith("Wiki")].iloc[0]
            vals = []
            for coll in ("GOBP", "KEGG"):
                part = data[(data.method == k) & (data.collection == coll)]
                vals.append(f"{(part.q < .05).sum()}/{len(part)}")
            rows.append([k, z.universe_size, z.n_ref, z.overlap, fmt(z.fold), prob(z.q), *vals])
    book.add("features", "Method|Universe|Set|Hits|Fold|$q$|GO BP|KEGG", rows)

    strata = book.read("benchmark/strata")
    rows = []
    for assignment, ref in [("original", "Original"), ("disjoint_minus_genes", "Restricted")]:
        for z in strata.loc[strata.assignment == assignment].itertuples():
            rows.append([ref, "Subtype" if z.model in (SUB, STRICT) else LABELS[z.model],
                         fmt(z.within_fraction, 3), fmt(z.within, 3), fmt(z.between, 3), fmt(z.overall, 3)])
    book.add("strata", "Assignment|Model|Same fraction|Within|Between|Overall", rows, "llrrrr")


def render(out):
    b = Book(out)
    for create in (cohort, molecular, latent, prediction):
        create(b)
    return b


if __name__ == "__main__":
    result = render(Path(sys.argv[1]))
    result.write()
    print(len(result.files), "tables with", sum(d["rows"] for d in result.index.values()), "data rows")
