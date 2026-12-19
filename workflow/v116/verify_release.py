"""Verify aggregate expectations, macro text, table contents and figure provenance."""
import csv
import json
import math
from pathlib import Path
import sys
import numpy as np
import pandas as pd

if __package__:
    from . import manifest, tables
else:
    import manifest
    import tables

CONFIG = Path(__file__).resolve().parents[2] / "config/v116_expectations.tsv"


def require(ok, label):
    if not ok:
        raise ValueError(label)


def compare(records, config=CONFIG):
    with open(config) as f:
        rows = list(csv.DictReader(f, delimiter="\t"))
    require(len(rows) == len(records) and {r["key"] for r in rows} == set(records),
            "Missing, duplicate or unreviewed metric")
    for row in rows:
        rec = records[row["key"]]
        tol = float(row["tolerance"])
        v = float(row["expected"])
        require(math.isclose(rec["value"], v, rel_tol=0, abs_tol=tol) and rec["printed"] == row["printed"],
                f"Expectation failed for {row['key']}")
        require(rec["source"] == row["source"] and rec["field"] == row["field"],
                f"Wrong source for {row['key']}")
        selector = {k: rec[k] for k in ("where", "operation", "multiplier", "matched_rows", "places")}
        require("selector" in row and json.loads(row["selector"]) == selector,
                f"Unreviewed source selection for {row['key']}")


def crosscheck(base, records):
    """Test the same claims against different representations of the results."""
    val = {k: v["value"] for k, v in records.items()}
    require(val["union"] - val["neoadjuvant"] == val["eligible"] ==
            val["dna"] + val["dna_missing"] == val["rna"], "Eligibility mismatch")
    require(val["three_view"] - val["three_view_unlabelled"] == val["prediction"] ==
            val["dna"] - val["labelled_incomplete"], "Complete case mismatch")
    y = pd.read_table(base / "v113/patient_tracks.tsv")
    classical = y.loc[y.subtype == "Classical", "SOX2_cna"].dropna()
    require((len(classical), (classical == 2).sum()) == (val["soxn"], val["soxhits"]), "SOX2 counts")
    actual = pd.read_table(base / "benchmark/predictions.tsv")
    panel = actual.loc[actual.model == manifest.MG]
    require(len(panel) == val["preds"] and ((panel.p-panel.y).abs() > .99).sum() == val["wrong"],
            "Confident errors")
    sm = pd.read_table(base / "benchmark/summary.tsv").set_index("model")
    for name in sm.index:
        each = actual.loc[actual.model == name]
        errors = (each.p - each.y)**2
        folds = errors.groupby([each.repeat, each.outer_fold]).mean()
        require(np.isclose(folds.mean(), sm.at[name, "Brier"], rtol=0, atol=1e-12), name+" Brier")
    for suffix, key in [("", "diff"), (" seeded", "repeatdiff")]:
        d = sm.at[manifest.EN+suffix, "AUROC"] - sm.at[manifest.RNA+suffix, "AUROC"]
        require(abs(d-val[key]) < 1e-12, "Unrounded AUROC contrast")
    runs = pd.read_table(base / "latent/mofa_runs.tsv")
    require(runs.loc[runs.elbo.idxmax(), "seed"] == val["seed"], "Incorrect reference seed")
    gsea = pd.read_table(base / "enrichment_factors.tsv")
    require(gsea.padj.isna().sum() == val["unavailable"], "Unestimable rank tests")
    cpg = pd.read_csv(base / "omics/dmp.csv", index_col=0)
    require(len(cpg) == val["cpgtested"] and cpg.index.str.startswith("cg").all(), "CpG family")
    require(((cpg["adj.P.Val"] < .05) & (cpg.delta_beta >= .2)).sum() == val["gains"], "Gain count")


def verify(base):
    base = Path(base)
    release = json.loads((base / "manifest.json").read_text())
    require(manifest.build(base) == release, "Manifest inputs or contents changed")
    metrics = release["metrics"]
    compare(metrics)
    crosscheck(base, metrics)
    want = manifest.macros(metrics)
    require(want == (base / "tables/numbers.tex").read_text(), "Stale macros")
    regenerated = tables.render(base)
    index = json.loads((base / "tables/table_index.json").read_text())
    require(set(index) == set(regenerated.files), "Table inventory")
    expected_tables = json.loads(CONFIG.with_name("v116_table_digests.json").read_text())
    require({k: r["sha256"] for k, r in index.items()} == expected_tables,
            "At least one displayed table changed relative to the reviewed results")
    for key, body in regenerated.files.items():
        path = base / "tables" / (key+".tex")
        require(path.read_text() == body, f"Table {key} has changed")
        require(dict(regenerated.index[key], sha256=manifest.digest(path)) == index[key], key+" integrity")
    plots = json.loads((base / "figures/figure_index.json").read_text())
    require(len(plots) == 30, "Incomplete artwork")
    for key, rec in plots.items():
        require(rec["title"] and rec["description"] and not rec["layout_flags"], f"{key} layout or alt text")
        require(rec["width_mm"] == 155 and rec["dpi"] == 600, key+" profile")
        require(set(rec["files"]) == {key+"."+f for f in ("pdf", "svg", "png")}, key+" formats")
        for file, digest in rec["files"].items():
            require(manifest.digest(base / "figures" / file) == digest, file+" changed")
        for file, digest in rec["inputs"].items():
            require(release["inputs_sha256"][file] == digest, key+" input "+file)
    val = {k: v["value"] for k, v in metrics.items()}
    c = plots["cohort"]["checks"]
    counts = pd.read_table(base / "cohort/overlap.tsv").query("eligible > 0").sort_values("eligible", ascending=False)
    require(c["eligible"] == counts.eligible.tolist() and c["dna"] == counts.dna.tolist()
            and c["altered"] == counts.altered.tolist()
            and c.get("reference") == (counts.dna - counts.altered).tolist()
            and c.get("unlabelled") == (counts.eligible - counts.dna).tolist(),
            "Cohort bars must partition labelled patients and missing DNA status")
    require(abs(100*plots["subtypes"]["checks"]["SOX2_classical"]-val["soxpct"]) < 1e-10, "SOX2 plot")
    np.testing.assert_allclose(plots["comparisons"]["checks"]["Three-view EN"],
                               [val["diff"], val["difflo"], val["diffhi"]], rtol=0, atol=1e-12)
    require(plots["confidence"]["checks"]["changed"] == val["flips"], "Graph comparison plot")
    print(f"Verified {len(metrics)} quantities, {len(index)} tables and {len(plots)} figures")


if __name__ == "__main__":
    verify(Path(sys.argv[1]))
