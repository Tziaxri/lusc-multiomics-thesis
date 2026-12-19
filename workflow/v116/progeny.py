"""Harmonised top-500 PROGENy analysis, compatible with the archived decoupleR MLM.

Without --lung, summarise the frozen tumour scores by subtype. With --lung,
reconstruct the signed network, verify every archived tumour score and apply
the same weighting and regression to the 51 pairs. Gene-wise standardisation
uses each analysis cohort separately. Only --private-dir writes individual data.
"""
from __future__ import annotations

import argparse
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats

if __package__:
    from . import latent_inputs as data
else:
    import latent_inputs as data


def footprints(network: pd.DataFrame, genes: pd.Index,
               aliases: dict[str, str]) -> tuple[pd.DataFrame, dict]:
    """Resolve unambiguous aliases, average duplicate edges and retain all genes."""
    data.require(genes.is_unique and not genes.hasnans, "Invalid gene keys")
    data.require(np.isfinite(network.mor).all(), "Nonfinite pathway weight")
    targets = pd.Index(network.target.unique())
    direct = targets.intersection(genes)
    data.require(set(aliases).issubset(set(targets) - set(genes)) and set(aliases.values()) <= set(genes),
                 "Invalid alias or attempted override of a direct target")
    raw = network.loc[network.mor.ne(0), ["source", "target", "mor"]].copy()
    raw["target"] = raw.target.replace(aliases)
    matched = raw.loc[raw.target.isin(genes)]
    edges = matched.groupby(["target", "source"], sort=True).mor.mean()
    w = edges.unstack("source", fill_value=0.).reindex(genes, fill_value=0.)
    data.require(set(w.columns) == set(network.source), "Empty pathway after identifier matching")
    coverage = {
        "input_targets": len(targets),
        "direct": len(direct),
        "aliases": len(aliases),
        "matched_targets": int(matched.target.nunique()),
        "edges": len(edges),
        "pathways": len(w.columns),
        "expression_rows": len(genes),
        "residual_df": len(genes) - len(w.columns) - 1,
    }
    return w, coverage


def mlm(expression: pd.DataFrame, weights: pd.DataFrame) -> pd.DataFrame:
    """Return one t-statistic per sample and pathway from an intercept plus all columns.

    Expression has genes on rows and samples on columns. Weights have genes
    on rows and pathways on columns. Rows with zero weight enter the fit.
    """
    data.require(expression.columns.is_unique and weights.columns.is_unique, "Duplicate sample or pathway")
    weights = data.align(weights, expression.index, "gene")
    design = np.column_stack((np.ones(len(weights)), weights.to_numpy(float)))
    df = design.shape[0] - design.shape[1]
    data.require(df > 0 and np.isfinite(design).all(), "Invalid pathway design")
    data.require(np.linalg.matrix_rank(design) == design.shape[1], "Pathway design lacks full rank")
    q, r = np.linalg.qr(design, mode="reduced")
    # diag((D' D)^-1) from R^-1 R^-T, avoiding the normal equations.
    rinv = np.linalg.solve(r, np.eye(r.shape[0]))
    variance_multiplier = np.sum(rinv**2, axis=1)
    y = expression.to_numpy(float, copy=True)
    data.require(y.shape[1] > 1 and np.isfinite(y).all(), "Invalid expression for pathway fit")
    y -= y.mean(axis=1, keepdims=True)
    sd = np.sqrt(np.einsum("ij,ij->i", y, y) / (y.shape[1] - 1))
    # A constant row in the paired sample matrix contributed zero upstream.
    y[sd == 0] = 0
    y /= np.where(sd > 0, sd, 1.)[:, None]
    beta = np.linalg.solve(r, q.T @ y)
    rss = np.empty(y.shape[1])
    for start in range(0, y.shape[1], 48):
        part = slice(start, start + 48)
        residual = y[:, part] - design @ beta[:, part]
        rss[part] = np.einsum("ij,ij->j", residual, residual)
    data.require(np.all(rss > 0), "Degenerate pathway residual variance")
    score = beta[1:] / np.sqrt(np.outer(variance_multiplier[1:], rss / df))
    data.require(np.isfinite(score).all(), "Nonfinite MLM score")
    return pd.DataFrame(score.T, index=expression.columns, columns=weights.columns)


def median_interval(values, alpha: float = .05) -> tuple[float, float, float]:
    """Conservative central sign interval treating the score transformation as fixed."""
    x = np.sort(np.asarray(values, float))
    n = len(x)
    data.require(0 < alpha < 1 and n > 0 and np.isfinite(x).all(), "Invalid interval sample")
    # Use the narrowest central interval meeting the nominal binomial coverage.
    ranks = np.arange(1, n // 2 + 1)
    confidence = 1 - 2*stats.binom.cdf(ranks - 1, n, .5)
    valid = ranks[confidence >= 1 - alpha]
    data.require(len(valid) > 0, "Too few observations for a finite distribution-free interval")
    k = valid[-1]
    return float(x[k-1]), float(x[-k]), float(confidence[k-1])


def paired_difference(tumour: pd.DataFrame, normal: pd.DataFrame) -> pd.DataFrame:
    """Subtract matched adjacent tissue within the same patient and pathway."""
    normal = data.align(normal, tumour.index, "pair")
    normal = data.align(normal.T, tumour.columns, "pathway").T
    return tumour - normal


def paired_stats(differences: pd.DataFrame) -> pd.DataFrame:
    rows = []
    for pathway, series in differences.items():
        d = series.to_numpy(float)
        data.require(np.isfinite(d).all() and np.any(d != 0), "Invalid paired differences")
        lo, hi, coverage = median_interval(d)
        # Match the archived R signed-rank analysis for 51 pairs.
        p = stats.wilcoxon(d, correction=True, alternative="two-sided",
                           zero_method="wilcox", method="asymptotic").pvalue
        ranks = stats.rankdata(abs(d[d != 0]))
        rb = np.dot(ranks, np.sign(d[d != 0])) / ranks.sum()
        rows.append(dict(pathway=pathway, n_pairs=len(d), median_diff=np.median(d),
                         lo=lo, hi=hi, ci_coverage=coverage, mean_diff=d.mean(),
                         n_up=int((d > 0).sum()), frac_up=np.mean(d > 0),
                         rank_biserial=rb, p=p))
    out = pd.DataFrame(rows)
    out["q"] = stats.false_discovery_control(out.p, method="bh")
    return out.sort_values("median_diff", kind="stable").reset_index(drop=True)


def subtype_stats(scores: pd.DataFrame, subtype: pd.Series) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Compare four subtypes per pathway, keeping one family of omnibus tests."""
    subtype = data.align(subtype, scores.index, "subtype participant")
    data.require(set(subtype) == set(data.SUBTYPES), "Missing or unexpected expression subtype")
    rows, details = [], []
    for pathway, y in scores.items():
        groups = {name: y[subtype.eq(name)].values for name in data.SUBTYPES}
        h, p = stats.kruskal(*groups.values())
        medians = {}
        for name, x in groups.items():
            medians[name] = np.median(x)
            lo, hi, coverage = median_interval(x)
            details.append(dict(pathway=pathway, subtype=name, n=len(x), median=medians[name],
                                lo=lo, hi=hi, ci_coverage=coverage))
        # Kruskal-Wallis H/(n-1) is the proportion of rank SS between groups.
        rows.append(dict(pathway=pathway, **medians, n=len(y), H=h, rank_eta2=h/(len(y)-1), p=p))
    overall = pd.DataFrame(rows)
    overall["q"] = stats.false_discovery_control(overall.p, method="bh")
    return overall, pd.DataFrame(details)


def reconstruct(lung: Path, clinical: pd.DataFrame, frozen: pd.DataFrame,
                audit: data.Inputs) -> tuple[pd.DataFrame, pd.DataFrame, pd.DataFrame, dict]:
    tumour, normal = data.rna(lung, clinical, audit)
    cfg = audit.original(data.ROOT / "config/progeny_human_top500.csv")
    net = pd.read_csv(cfg, keep_default_na=False)
    data.require(len(net) == 7000 and net.groupby("source").size().eq(500).all(),
                 "The expected top-500 model has changed")
    aliases = data.read_key("progeny_aliases.tsv", audit).set_index("target").symbol.to_dict()
    w, coverage = footprints(net, tumour.index, aliases)
    data.require((coverage["direct"], coverage["aliases"], coverage["matched_targets"], coverage["edges"])
                 == (5000, 197, 5197, 6391), "PROGENy network coverage differs from archived design")
    by_pathway = pd.DataFrame({
        "pathway": w.columns,
        "retained_edges": w.ne(0).sum(axis=0).values,
        "expression_rows": len(w),
        "residual_df": coverage["residual_df"],
    })
    scores = mlm(tumour, w)
    frozen = data.align(frozen, scores.index, "participant")
    frozen = data.align(frozen.T, scores.columns, "pathway").T
    error = float(np.max(np.abs(scores.values - frozen.values)))
    data.require(error < 1e-8, f"Archived PROGENy mismatch, max deviation {error:.6g}")
    # Re-standardise across the two tissues jointly, independently of the 494-tumour scores.
    pid = tumour.columns.intersection(normal.columns)
    data.require(len(pid) == 51, "Unexpected number of RNA pairs")
    expr = pd.concat({"tumour": tumour[pid], "normal": normal[pid]}, axis=1)
    joint = mlm(expr, w)
    diff = paired_difference(joint.loc["tumour"], joint.loc["normal"])
    facts = dict(coverage=coverage, n_pairs=len(pid), max_abs_tumour_score_error=error,
                 paired_test="Two-sided asymptotic Wilcoxon signed rank with continuity correction",
                 paired_bh_tests=len(w.columns))
    return scores, diff, by_pathway, facts


def run(out: Path, *, lung: Path | None = None, private_dir: Path | None = None) -> None:
    audit = data.Inputs()
    clinical, source = data.cohort(audit)
    scores = source.filter(regex=r"^PROGENy_").rename(columns=lambda s: s.removeprefix("PROGENy_"))
    data.require(scores.shape == (494, 14) and np.isfinite(scores.values).all(),
                 "Incomplete archived tumour scores")
    mode = "frozen_tumour_scores"
    products, private, facts = {}, {}, {}
    if private_dir is not None:
        data.require(private_dir.resolve() != out.resolve() and out.resolve() not in private_dir.resolve().parents,
                     "Use a separate private output directory outside the aggregate folder")
    if lung is not None:
        mode = "raw_reconstruction"
        scores, diff, coverage, facts = reconstruct(lung, clinical, scores, audit)
        products["progeny_tumour_normal.tsv"] = paired_stats(diff)
        products["progeny_network.tsv"] = coverage
        if private_dir is not None:
            private["progeny_pair_differences.tsv"] = diff.rename_axis("patient").reset_index()
    overall, details = subtype_stats(scores, source.subtype)
    products.update({
        "progeny_subtype_medians.tsv": overall,
        "progeny_subtype_intervals.tsv": details,
        "progeny_audit.json": audit.report(
            mode=mode, n_tumours=len(scores), subtype_bh_tests=len(overall),
            subtype_test="Kruskal-Wallis across four expression subtypes",
            intervals="Pointwise 95% or wider binomial order-statistic intervals for medians, conditional on scores",
            **facts),
    })
    if private_dir is not None:
        private["progeny_tumour_scores.tsv"] = scores.rename_axis("patient").reset_index()
        data.write_outputs(private_dir, private)
    data.write_outputs(out, products)
    print(f"PROGENy {mode}, {len(overall)} pathways, {len(scores)} tumours, {facts.get('n_pairs', 0)} pairs processed")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--out", type=Path, required=True, help="Fresh directory for aggregate products")
    parser.add_argument("--lung", type=Path, help="Original benchmark directory containing exp")
    parser.add_argument("--private-dir", type=Path, help="Optional separate location for individual scores")
    args = parser.parse_args()
    run(args.out, lung=args.lung, private_dir=args.private_dir)


if __name__ == "__main__":
    main()
