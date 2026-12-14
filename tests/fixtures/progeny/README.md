# PROGENy regression fixtures

Source: saezlab/progeny, commit `cad6be0514c3248b9465e48f1cfd2f6a4c3dfb6f`.
The upstream data and source are Apache-2.0 licensed; LICENSE is copied here.
The CSV files are byte-for-byte upstream files, not regenerated expectations.
`provenance.json` records their hashes and the corresponding historical Git blobs.

The expected Human CSV was generated with **top=10**, scale=TRUE, organism=Human,
perm=1, as shown in upstream `tests/testthat/test-progeny_pipeline.R`.

`human_top101_long.tsv` is a derived, test-only subset of `model_human_full.rda`.
Keep all rows at or below the 101st smallest p-value within each pathway,
including ties, retaining source row order. Export gene/pathway/weight/p.value
as tab-separated text with 17 significant digits. The extra rank preserves an
unselected boundary row for top=100 tests. Never use this subset for top>100.
The production scorer always reads the installed full model.

Rebuild with Python/pandas/rdata from the pinned RDA (verify its SHA-256 first):

```python
full = rdata.read_rda("model_human_full.rda")["model_human_full"]
cut = full.groupby("pathway", observed=True)["p.value"].transform(
    lambda p: p.nsmallest(101).max())
full[full["p.value"] <= cut].to_csv(
    "human_top101_long.tsv", sep="\t", index=False, float_format="%.17g")
```

Run from the repository root:

```sh
python tests/verify_progeny_provenance.py
Rscript tests/test_progeny.R
Rscript tests/test_progeny.R --package
```

The first R command requires only base R. The second requires an installed
`progeny` package and compares full-model selection and raw/scaled scores with
the native functions at top=10 and top=100. It fails if the package is unavailable.
Add `--write-audit` to generate new diagnostic outputs under `progeny_validation/`;
this does not overwrite the released cohort scores or historical fixture check.
