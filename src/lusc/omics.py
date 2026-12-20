"""Statistical primitives shared by the revised thesis analyses."""
from functools import lru_cache
import re

import numpy as np
import pandas as pd
from scipy import stats
from statsmodels.stats.multitest import multipletests


def standardised_ranks(x):
    """Average ties, then use sample SD on both sides of each correlation."""
    ranks = stats.rankdata(x, axis=0, method="average", nan_policy="raise")
    sd = ranks.std(axis=0, ddof=1)
    if not np.all(np.isfinite(sd) & (sd > 0)):
        raise ValueError("A ranked profile has no variation")
    return (ranks - ranks.mean(axis=0)) / sd


@lru_cache(maxsize=16384)
def _tokens(name):
    """Map named mature arms or shared prediction sets to precursor tokens."""
    out = []
    for token in re.split(r"_(?=MIR|LET_)", name):
        m = re.fullmatch(r"(MIR|LET_)([0-9]+[A-Z]?)(?:_(\d+))?(?:_(3P|5P))?", token)
        if m:
            out.append(("let" if m[1] == "LET_" else "mir", m[2].lower(), m[3]))
    return out


def matched_targets(precursor, sets):
    """Union of matching arms, requiring agreement for locus-specific names."""
    m = re.fullmatch(r"hsa-(mir|let)-([0-9]+[a-z]?)(?:-(\d+))?", precursor)
    if not m:
        return set(), []
    chosen = sorted(name for name in sets if any(
        p == m[1] and root == m[2] and (locus is None or locus == m[3])
        for p, root, locus in _tokens(name)))
    return set().union(*(sets[name] for name in chosen)), chosen


def combined_event(mutation, copy):
    """Non-silent mutation or deep deletion among dual-assayed tumours."""
    if not mutation.index.equals(copy.index):
        raise ValueError("Profile order mismatch")
    event = mutation.eq(1) | copy.eq(-2)
    return event.astype(float).where(mutation.notna() & copy.notna())


def subtype_statistics(annotation, scores):
    """Ten planned comparisons using the available data for each track."""
    a = annotation.copy()
    a["island_hyper"] = scores.loc[scores.tissue == "Tumour"].set_index("patient").island_hyper
    for g in ("CDKN2A", "PTEN"):
        a[g + "_loss"] = combined_event(a[g + "_mut"], a[g + "_cna"])
    for g in ("SOX2", "TP63", "PIK3CA"):
        cna = a[g + "_cna"]
        a[g + "_amp"] = cna.eq(2).astype(float).where(cna.notna())
    a["stage34"] = a.stage.isin(["III", "IV"]).astype(float).where(a.stage.notna())
    tracks = {
        "nrf2_altered": "NRF2 pathway altered", "TP53_mut": "TP53 mutation",
        "CDKN2A_loss": "CDKN2A loss", "PTEN_loss": "PTEN loss",
        "SOX2_amp": "SOX2 amplification", "TP63_amp": "TP63 amplification",
        "PIK3CA_amp": "PIK3CA amplification", "ESTIMATE": "Tumour purity (ESTIMATE)",
        "island_hyper": "CpG-island hypermethylation", "stage34": "Stage III–IV",
    }
    names = ["Classical", "Basal", "Secretory", "Primitive"]
    rows = []
    for col, label in tracks.items():
        d = a[[col, "subtype"]].dropna()
        groups = {name: d.loc[d.subtype == name, col] for name in names}
        if sum(map(len, groups.values())) != len(d) or not all(map(len, groups.values())):
            raise ValueError("Unexpected or empty subtype")
        continuous = col in ("ESTIMATE", "island_hyper")
        if continuous:
            stat, p = stats.kruskal(*groups.values())
            sm = {s: v.median() for s, v in groups.items()}
        else:
            tab = pd.crosstab(d.subtype, d[col])
            test = stats.chi2_contingency(tab)
            stat, p = test.statistic, test.pvalue
            sm = {s: v.mean() for s, v in groups.items()}
            sm.update({s + "_events": int(v.sum()) for s, v in groups.items()})
            sm["min_expected"] = test.expected_freq.min()
        sm.update({s + "_n": len(v) for s, v in groups.items()})
        rows.append(dict(track=label, key=col, kind="cont" if continuous else "bin",
                         n=len(d), statistic=stat, p=p, **sm))
    df = pd.DataFrame(rows)
    df["q"] = multipletests(df.p, method="fdr_bh")[1]
    return a, df


def overrepresentation(sets, universe, lists):
    """Test every eligible term, including terms with zero or one hit."""
    terms = {name: members & universe for name, members in sets.items()}
    terms = {name: s for name, s in terms.items() if 15 <= len(s) <= 500}
    summaries = []
    for model, top in lists.items():
        genes = set(top)
        if not genes or not genes <= universe:
            raise ValueError("A top list is empty or outside its reference population")
        rows = []
        for name, members in terms.items():
            overlap = genes & members
            rows.append(dict(method=model, set=name,
                             collection="KEGG" if name.startswith("KEGG") else "GOBP",
                             universe_size=len(universe), n_top=len(genes), size=len(members),
                             overlap=len(overlap), genes=";".join(map(str, sorted(overlap)))))
        frame = pd.DataFrame(rows)
        if frame.empty:
            raise ValueError("No eligible terms")
        frame["p"] = stats.hypergeom.sf(frame.overlap - 1, len(universe), frame["size"], len(genes))
        frame["q"] = frame.groupby("collection").p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
        summaries.append(frame)
    return pd.concat(summaries, ignore_index=True).sort_values(["method", "collection", "p", "set"])
