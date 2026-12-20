"""Exploratory plate fixed effects on both sides of the DNA contrast."""
from pathlib import Path
import sys
import pandas as pd

if __package__:
    from .latent_dna import hc3
else:
    from latent_dna import hc3


def unique_plates(gdc):
    rows = gdc.loc[gdc.assay.eq("rna") & gdc.sample_type.astype(str).str.zfill(2).eq("01")]
    distinct = rows[["patient", "plate"]].dropna().drop_duplicates()
    return distinct.drop_duplicates("patient", keep=False).set_index("patient").plate


def analyse(tracks, plate, minimum=5):
    rows = tracks.loc[tracks.nrf2_altered.notna()].copy()
    if not rows.index.is_unique or not plate.index.is_unique:
        raise ValueError("Duplicate patient")
    factors = rows.filter(regex=r"^Factor[0-9]+$")
    y = (factors - factors.mean()) / factors.std(ddof=1)
    g = plate.reindex(rows.index)
    g = g.loc[g.map(g.value_counts()) >= minimum]
    x = rows.loc[g.index, ["nrf2_altered", "subtype", "ESTIMATE"]].rename(
        columns={"nrf2_altered": "altered"})
    if x.isna().any().any():
        raise ValueError("Missing covariate")
    x = pd.get_dummies(x, columns=["subtype"], drop_first=True, dtype=float)
    x["intercept"] = 1.
    block = pd.get_dummies(g, prefix="plate", drop_first=True, dtype=float)
    results = []
    for model, design in [("matched", x), ("fixed", x.join(block))]:
        contrasts = hc3(y.loc[g.index], design).reset_index()
        results.append(contrasts.assign(model=model, plates=g.nunique(), n=len(g),
                                         n_altered=int(x.altered.sum()), unique=int(plate.index.isin(rows.index).sum())))
    return pd.concat(results, ignore_index=True)


if __name__ == "__main__":
    base = Path(sys.argv[1])
    tracks = pd.read_table(base / "v113/patient_tracks.tsv", index_col="patient")
    mapping = unique_plates(pd.read_table(sys.argv[2], dtype={"plate": str}))
    results = analyse(tracks, mapping)
    results.to_csv(base / "batch/plate_adjusted.tsv", index=False, sep="\t")
