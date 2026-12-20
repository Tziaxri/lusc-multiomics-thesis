"""Reconstruct selected, private figure inputs alongside a completed v11.6 run.

These tables must remain outside the distributable graphics and repository.
"""
from argparse import ArgumentParser, Namespace
from tempfile import TemporaryDirectory
import subprocess
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
from scipy.stats import spearmanr
sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "v116"))
from survival import assemble  # noqa: E402
from cohort import current_symbols, require, unit_rows  # noqa: E402
from landscape import read_source, tumours  # noqa: E402
from latent_inputs import Inputs, sha256  # noqa: E402


def centred_features(rna, symbols, panel, subtypes):
    """Repeat the main molecular filter and verify assignment for every tumour."""
    symbols = pd.Index(symbols)
    keep = symbols.notna() & rna.ge(1).mean(axis=1).ge(.2).to_numpy() & rna.std(axis=1).gt(0).to_numpy()
    a = np.log2(1. + rna.loc[keep])
    a.index = symbols[keep]
    means = a.mean(axis=1)
    a = a[means.eq(means.groupby(level=0).transform("max"))]
    require(a.index.is_unique and panel.index.is_unique, "Ambiguous centroid feature")
    expr = a.loc[panel.index]
    centred = expr.sub(expr.median(axis=1), axis=0)
    cor = unit_rows(centred.to_numpy().T) @ unit_rows(panel.to_numpy().T).T
    assignments = panel.columns.to_numpy()[cor.argmax(axis=1)]
    require(np.array_equal(assignments, subtypes.loc[rna.columns].to_numpy()),
            "Centroid scores do not reproduce the original subtypes")
    return centred


def mean_levels(source, tracks, dimensions):
    """Mean of the centred, view-scaled inputs, following MOFA2 R/QC.R.

    All columns in a missing sample-view must be absent. Preserve that missing
    value; evaluating a view-specific association on imputed zeroes is incorrect.
    """
    with np.load(source, allow_pickle=False) as arrays:
        ids = pd.Index(arrays["samples"], name="patient")
        require(ids.is_unique and tracks.index.is_unique and set(ids) == set(tracks.index),
                "Incorrect MOFA2 sample coverage")
        levels = pd.DataFrame(index=ids)
        for key in ("mRNA", "methylation", "miRNA"):
            a = arrays[key]
            ndim = dimensions.loc[key]
            observed = np.isfinite(a).all(axis=1)
            require(a.shape == (len(ids), ndim.n_features)
                    and np.isnan(a[~observed]).all() and observed.sum() == ndim.n_people,
                    "Unexpected coverage for " + key)
            np.testing.assert_allclose(a[observed].mean(axis=0), 0, atol=1e-10)
            np.testing.assert_allclose(np.square(a[observed]).mean(), 1, atol=1e-10)
            levels[key] = a.mean(axis=1)
        return levels.loc[tracks.index]


def clinical_curves(results, build, lung, cdr, rscript):
    repo = Path(__file__).resolve().parents[2]
    opts = Namespace(verification=build / "verification",
                     patients=repo / "data/frozen/project/tcga_nrf2_scores_cnv.tsv",
                     labels=results / "nrf2_labels.tsv", clinical=lung / "lung", cdr=cdr,
                     targets=results / "nrf2_target_score.tsv", history=None)
    records, used = assemble(opts)
    analysis = repo / "workflow/v116/survival.R"
    script = repo / "workflow/R/publication_diagnostics.R"
    check = results / "endpoints/schoenfeld_examples.tsv"
    with TemporaryDirectory() as work:
        source, smooth = Path(work)/"clinical.tsv", Path(work)/"curves.tsv"
        records.to_csv(source, sep="\t", index=False, na_rep="NA")
        subprocess.run([rscript, "--vanilla", script, analysis, source, check, smooth], check=True)
        return smooth.read_text(), [*used.values(), analysis, check, script]


def make(results, build, lung, orgdb, out, cdr, rscript):
    out = out.resolve()
    require(not out.exists() or (out.is_dir() and not any(out.iterdir())),
            "Choose an empty private output directory")
    for folder in (results, lung):
        protected = folder.resolve()
        require(out != protected and protected not in out.parents,
                "Store private inputs separately from source files and results")
    audit = Inputs()
    root = results / "v113/patient_tracks.tsv"
    tracks = pd.read_table(root, index_col="patient")
    cent = results / "cohort/centroid_genes.tsv"
    genes = pd.read_table(cent).query("model == 'original'").set_index("gene")
    panel = genes[["basal", "classical", "primitive", "secretory"]]
    e = tumours(read_source(audit.original(lung / "exp"), tracks.index)).loc[:, tracks.index]
    symbols, version = current_symbols(e.index, orgdb)
    centred = centred_features(e, symbols, panel, tracks.subtype.str.lower())
    m = tumours(read_source(audit.original(lung / "methy"), tracks.index))
    e.index = e.index.str.split("|", regex=False).str[0]
    gene, site = "DDX43", "cg06797068"
    detail = pd.DataFrame({"beta": m.loc[site], "expression": np.log2(1+e.loc[gene, m.columns])})
    pairs = results / "omics/cis_filtered.tsv"
    row = pd.read_table(pairs, index_col="cpg").loc[site]
    require(row.gene == gene and row.n_all == len(detail) and detail.notna().all().all(), "Wrong cis pair")
    np.testing.assert_allclose(spearmanr(detail.beta, detail.expression).statistic, row.rho_primary, atol=1e-12)
    products = {"centred_rna.tsv": centred.T, "ddx43.tsv": detail}
    scaled = build / "latent-private/mofa_scaled.npz"
    reconstruction = results / "latent/mofa_reconstruction.tsv"
    dims = pd.read_table(reconstruction).query("factor == 'Factor1'").set_index("view")
    products["mofa_means.tsv"] = mean_levels(scaled, tracks, dims)
    files = [cent, root, pairs, orgdb, scaled, reconstruction]
    for name in ("progeny_pair_differences.tsv", "progeny_tumour_scores.tsv"):
        path = build / "latent-private" / name
        products[name] = pd.read_table(path, index_col="patient")
        files.append(path)
    curves, checked = clinical_curves(results, build, lung, cdr, rscript)
    files.extend(checked)
    out.mkdir(mode=0o700, parents=True, exist_ok=True)
    out.chmod(0o700)
    metadata = dict(inputs={**audit.used, **{p.name: sha256(p) for p in files}},
                    annotation_version=version, patients=len(centred.columns), genes=len(centred), files={})
    for name, frame in products.items():
        dest = out / name
        frame.to_csv(dest, index=True, index_label="patient", sep="\t", float_format="%.12g")
        dest.chmod(0o600)
        metadata["files"]["private/"+name] = sha256(dest)
    dest = out / "ph_smooth.tsv"
    dest.write_text(curves)
    dest.chmod(0o600)
    metadata["files"]["private/ph_smooth.tsv"] = sha256(dest)
    (out / "source.json").write_text(json.dumps(metadata, indent=2)+"\n")
    (out / "source.json").chmod(0o600)
    print(f"Verified {len(centred.columns)} assignments using {len(centred)} genes and {len(detail)} cis profiles")


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("results", type=Path)
    cli.add_argument("--rscript", default="Rscript")
    for name in ("build", "lung", "orgdb", "cdr", "out"):
        cli.add_argument("--"+name, type=Path, required=True)
    make(**vars(cli.parse_args()))
