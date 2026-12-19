"""Technical structure in the observed molecular matrices and fitted axes.

Use GDC plate candidates only for patients actually profiled by that assay.
All tests are descriptive diagnostics. Conditional factor residuals are not
exchangeable under every form of heteroscedasticity or site confounding.
"""
from argparse import ArgumentParser
from itertools import combinations
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

from lusc.robustness import FACTORS


def plate_codes(gdc, visits, availability):
    codes = pd.DataFrame(index=visits)
    codes["site"] = codes.index.str[5:7]
    for view, assay, priority in [("mRNA", "rna", "RHT"), ("methylation", "methylation", "DGW"),
                                  ("miRNA", "mirna", "RTH")]:
        d = gdc[(gdc.assay == assay) & gdc.sample_type.astype(str).str.zfill(2).eq("01")].copy()
        d["priority"] = d.analyte.map({a: j for j, a in enumerate(priority)}).fillna(9)
        d = d.sort_values(["patient", "priority", "plate"], ascending=[True, True, False])
        chosen = d.drop_duplicates("patient").set_index("patient").plate.astype("string").str.zfill(4)
        codes[view] = chosen.reindex(visits).where(availability[view])
    return codes


def grouped(codes, minimum=5):
    """Filter then factorise. Avoid keeping empty categories in the design."""
    keep = codes.map(codes.value_counts()).ge(minimum) & codes.notna()
    group, levels = pd.factorize(codes.loc[keep], sort=True)
    if len(levels) < 2:
        raise ValueError("Too few groups for technical audit")
    return keep, group


def ratios(x, group):
    """Fraction of sums of squares between groups for all columns."""
    centres = x - x.mean(axis=0)
    design = np.eye(group.max() + 1)[group]
    between = ((design.T @ centres) ** 2 / design.sum(axis=0)[:, None]).sum(axis=0)
    return between / (centres ** 2).sum(axis=0)


def axis_test(x, labels, rng, permutations, kind):
    result = []
    for name in labels:
        keep, group = grouped(labels[name])
        y = x.loc[keep].to_numpy(dtype=float)
        if not np.isfinite(y).all():
            raise ValueError("Non-finite axis")
        obs = ratios(y, group)
        null = np.vstack([ratios(y, rng.permutation(group)) for _ in range(permutations)])
        p = (1 + (null >= obs).sum(axis=0)) / (1 + permutations)
        for j, key in enumerate(x):
            result.append(dict(batch=name, factor=key, adjustment=kind, n=len(y),
                               groups=len(np.unique(group)), eta2=obs[j], null_mean=null[:, j].mean(),
                               excess=obs[j] - null[:, j].mean(), p=p[j]))
    d = pd.DataFrame(result)
    d["q"] = multipletests(d.p, method="fdr_bh")[1]
    d["q_per_batch"] = d.groupby("batch").p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
    return d


def gpca(kernel, largest, group):
    """gPCA via the small group Gram matrix instead of repeated p-column SVD.

    If Y'X = U S V' then X v1 = X X' Y u1 / s1. K = X X'.
    Dividing squared lengths of centred scores cancels their variance divisor.
    """
    design = np.eye(group.max() + 1)[group]
    prod = kernel @ design
    lambdas, vectors = np.linalg.eigh(design.T @ prod)
    scores = prod @ vectors[:, -1]
    return np.dot(scores, scores) / (lambdas[-1] * largest)


def dsc(pc, group):
    design = np.eye(group.max() + 1)[group]
    between = ((design.T @ pc) ** 2 / design.sum(axis=0)[:, None]).sum()
    return np.sqrt(between / ((pc ** 2).sum() - between))


def matrix_test(x, labels, rng, permutations=300):
    keep, group = grouped(labels)
    x = x[keep.to_numpy()]
    x = x - x.mean(axis=0)
    kernel = x @ x.T
    vals, vecs = np.linalg.eigh(kernel)
    pc = vecs[:, -10:] * np.sqrt(vals[-10:])
    def estimate(g):
        return [gpca(kernel, vals[-1], g), dsc(pc, g)]
    obs = np.array(estimate(group))
    null = np.array([estimate(rng.permutation(group)) for _ in range(permutations)])
    p = (1 + (null >= obs).sum(axis=0)) / (1 + permutations)
    return dict(n=len(x), groups=len(np.unique(group)), gPCA=obs[0], gPCA_p=p[0], DSC=obs[1], DSC_p=p[1])


def centred_check(axes, codes, patients):
    rows = []
    for key in ("original", "plate_centred"):
        x = axes if key == "original" else axes - axes.groupby(codes.mRNA).transform("mean")
        for f in x:
            d = patients[["subtype", "ESTIMATE", "nrf2_altered"]].assign(value=x[f])
            if d.value.isna().any():
                raise ValueError("Missing RNA plate")
            eta = smf.ols("value ~ C(subtype)", data=d).fit().rsquared
            r = stats.spearmanr(d.value, d.ESTIMATE).statistic
            z = d.loc[d.nrf2_altered.notna()].copy()
            z["y"] = (z.value - z.value.mean()) / z.value.std()
            fit = smf.ols("y ~ nrf2_altered + ESTIMATE + C(subtype)", data=z).fit(cov_type="HC3")
            term = "nrf2_altered"
            rows.append(dict(factor=f, version=key, subtype_eta2=eta, rho_purity=r, n_complete=int(fit.nobs),
                             effect=fit.params[term], lo=fit.conf_int().loc[term, 0],
                             hi=fit.conf_int().loc[term, 1], p=fit.pvalues[term]))
    d = pd.DataFrame(rows)
    d["q"] = d.groupby("version").p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
    return d


def run(results, source, gdc, clinical, seed=2026):
    rng = np.random.default_rng(seed)
    out = results / "batch"
    out.mkdir(exist_ok=True, parents=True)
    views = ("mRNA", "methylation", "miRNA")
    with np.load(source, allow_pickle=False) as data:
        patients = pd.Index(data["samples"], name="patient")
        matrices = {key: data[key] for key in views}
    t = pd.read_table(results / "v113/tumour_annotation.tsv", index_col=0)
    if not patients.is_unique or not t.index.is_unique or set(t.index) != set(patients):
        raise ValueError("MOFA and clinical rosters disagree")
    t = t.loc[patients]
    available = {view: np.isfinite(x).all(axis=1) for view, x in matrices.items()}
    codes = plate_codes(pd.read_table(gdc, dtype={"plate": str}), patients, available)
    for view in views:
        if not np.array_equal(codes[view].notna(), available[view]):
            raise ValueError(f"{view} missing or extra plates")
    cdr = pd.read_excel(clinical, sheet_name=0)
    y = cdr[cdr.type == "LUSC"].set_index("bcr_patient_barcode")
    if not y.index.is_unique:
        raise ValueError("Unexpected duplicate CDR patients")
    year = pd.to_numeric(y.reindex(t.index)["initial_pathologic_dx_year"], errors="coerce")
    linkage = []
    for a, b in combinations(codes, 2):
        tab = pd.crosstab(codes[a], codes[b]).values
        v = stats.contingency.association(tab, method="cramer")
        linkage.append(dict(first=a, second=b, statistic="V", n=tab.sum(), value=v))
    for a in codes:
        keep = year.notna() & codes[a].notna()
        labels = pd.factorize(codes[a][keep])[0]
        eta = ratios(year[keep].to_numpy()[:, None], labels)[0]
        linkage.append(dict(first=a, second="year", statistic="eta2", n=keep.sum(), value=eta))
    pd.DataFrame(linkage).to_csv(out / "linkage.tsv", sep="\t", index=False)
    codes["era"] = pd.cut(year, [-np.inf, 2005, 2008, 2010, 2012, np.inf], labels=False)
    codes.to_csv(out / "plate_groups.tsv", sep="\t")
    axes = t[FACTORS]
    design = pd.get_dummies(t.subtype, drop_first=True, dtype=float).assign(
        purity=t.ESTIMATE, square=t.ESTIMATE ** 2, constant=1.)
    def resid(matrix, sel):
        x = design.loc[sel].values
        return matrix - x @ np.linalg.lstsq(x, matrix, rcond=None)[0]
    adjusted = pd.DataFrame(resid(axes.values, patients), columns=axes.columns, index=patients)
    tests = []
    for kind, x in (("raw", axes), ("residual", adjusted)):
        frame = axis_test(x, codes, rng, 1000, kind)
        print(kind, len(frame), int((frame.q < .05).sum()), "q < .05 across all 65 tests")
        tests.append(frame)
    pd.concat(tests).to_csv(out / "axis_tests.tsv", sep="\t", index=False)
    centered = centred_check(axes, codes, t)
    centered.to_csv(out / "plate_centred.tsv", sep="\t", index=False)
    mat = []
    for view, x in matrices.items():
        sel = patients[available[view]]
        x = x[available[view]]
        for kind, values in (("raw", x), ("residual", resid(x, sel))):
            for batch in (view, "site"):
                mat.append(dict(view=view, batch=batch, adjustment=kind,
                                **matrix_test(values, codes.loc[sel, batch], rng)))
    matrix = pd.DataFrame(mat)
    for stat in ("gPCA", "DSC"):
        matrix[stat + "_q"] = multipletests(matrix[stat + "_p"], method="fdr_bh")[1]
    matrix.to_csv(out / "matrix_tests.tsv", sep="\t", index=False)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("matrices", type=Path)
    parser.add_argument("gdc", type=Path)
    parser.add_argument("cdr", type=Path)
    args = parser.parse_args()
    run(args.results, args.matrices, args.gdc, args.cdr)
