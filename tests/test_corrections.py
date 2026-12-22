"""Corrected quantities of thesis v11.8 (stage s49)."""
import pathlib
import pandas as pd

O = pathlib.Path(__file__).resolve().parents[1] / "results/v12/robustness/corrections"


def test_only_cpgs_are_tested():
    s = pd.read_csv(O / "summary.tsv", sep="\t").set_index("quantity").value
    assert s.probes_tested_v7 - s.snp_probes_removed == s.cpgs_tested == 4564 and (s.cpgs_gained, s.cpgs_lost) == (2658, 1061)


def test_island_odds_ratio():
    c = pd.read_csv(O / "methylation_context.tsv", sep="\t").set_index(["direction", "category"]).loc[("gained", "Island")]
    assert (round(c.OR, 2), round(c.lo, 2), round(c.hi, 2)) == (3.96, 3.49, 4.50)


def test_mirna_pairs():
    p = pd.read_csv(O / "mirna_target_pairs.tsv", sep="\t")
    assert len(p) == 642 and p.mirna.nunique() == 58 and p.gene.nunique() == 358 and (p.rho <= -0.3).all()
