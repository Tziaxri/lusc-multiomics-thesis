"""Verify out-of-fold identity, compare matched models and score sensitivities."""
from argparse import ArgumentParser
import json
from pathlib import Path

import numpy as np
import pandas as pd
from scipy import stats
from sklearn import metrics
import statsmodels.formula.api as smf
from statsmodels.stats.multitest import multipletests

SPLIT = ["repeat", "outer_fold"]
KEY = SPLIT + ["patient"]
RNA = "Elastic net (RNA)"
MULTI = "Elastic net (3 views)"
MG = "MOGONET (3 views)"
SCORE = "Target score (19 genes)"
NETS = {"rna": RNA, "rna+meth+mirna": MULTI, "meth": "Elastic net (methylation)",
        "mirna": "Elastic net (microRNA)"}
GRAPHS = {"rna": "GCN (RNA)", "rna+meth+mirna": MG, "meth": "GCN (methylation)",
          "mirna": "GCN (microRNA)"}


def check_design(folds, labels):
    if (not labels.index.is_unique or folds.duplicated(KEY).any() or
            set(folds.set) != {"train", "test"} or set(labels.unique()) != {0, 1}):
        raise ValueError("Invalid labels or repeated patient within partition")
    if set(folds["repeat"].unique()) != set(range(1, 6)):
        raise ValueError("Expected five repeats")
    for _, rep in folds.groupby("repeat"):
        if sorted(rep.loc[rep.set == "test", "patient"]) != sorted(labels.index):
            raise ValueError("Expected one held-out prediction per patient in a repeat")
        if set(rep.outer_fold.unique()) != set(range(1, 6)):
            raise ValueError("Expected five test folds per repeat")
        for _, split in rep.groupby("outer_fold"):
            test = split[split.set == "test"]
            train = split[split.set == "train"]
            if set(split.patient) != set(labels.index) or test.inner_fold.ne(0).any():
                raise ValueError("Test leakage or misaligned sample roster")
            if set(train.inner_fold) != {1, 2, 3} or labels[test.patient].nunique() != 2:
                raise ValueError("Invalid inner-fold structure")
            for _, inner in train.groupby("inner_fold"):
                if labels[inner.patient].nunique() != 2:
                    raise ValueError("Single-class inner fold")


def verify_predictions(pred, folds, labels):
    expected = folds.loc[folds.set == "test", KEY].sort_values(KEY).reset_index(drop=True)
    for model, p in pred.groupby("model"):
        p = p.sort_values(KEY).reset_index(drop=True)
        if not p[KEY].equals(expected) or not np.array_equal(p.y, labels.loc[p.patient]):
            raise ValueError(f"{model} has misaligned or missing predictions")
        if not p.p.between(0, 1).all():
            raise ValueError(f"{model} has invalid probabilities")


def per_fold(values):
    y, p = values.y.to_numpy(), values.p.to_numpy()
    pos, neg = p[y == 1], p[y == 0]
    differences = pos[:, None] - neg
    ties = np.sum(differences == 0)
    auc = (np.sum(differences > 0) + ties / 2) / differences.size
    precision, recall, _ = metrics.precision_recall_curve(y, p)
    harmonic = (1 / np.arange(1, len(y) + 1)).sum()
    random_ap = (harmonic + (len(y) - harmonic) * (len(pos) - 1) / (len(y) - 1)) / len(y)
    return dict(n=len(y), events=len(pos), AUROC=auc, AP=metrics.average_precision_score(y, p),
                trapezoidal_pr=metrics.auc(recall, precision), random_ap=random_ap,
                BalAcc=metrics.balanced_accuracy_score(y, p >= .5),
                F1=metrics.f1_score(y, p >= .5, zero_division=0), pairs=differences.size, ties=int(ties),
                Brier=np.mean((p-y)**2),
                extreme_wrong=int((((p < .01) & (y == 1)) | ((p > .99) & (y == 0))).sum()),
                extreme=int(((p < .01) | (p > .99)).sum()), endpoints=int(((p == 0) | (p == 1)).sum()))


def corrected(d, ratio):
    """Approximate corrected repeated-split t interval, paired on outer split."""
    d = np.asarray(d, float)
    if d.ndim != 1 or len(d) < 2 or not np.isfinite(d).all() or ratio <= 0:
        raise ValueError("Invalid paired differences or sample ratio")
    mean = d.mean()
    se = np.sqrt((1 / len(d) + ratio) * d.var(ddof=1))
    half = stats.t.ppf(.975, len(d) - 1) * se
    return dict(difference=mean, se=se, lo=mean - half, hi=mean + half,
                p=2 * stats.t.sf(abs(mean / se), len(d) - 1) if se else np.nan,
                wins=int((d > 0).sum()), n=len(d))


def relabel(folds, labels, centroids, patients, out):
    if not centroids.original.str.capitalize().equals(patients.subtype):
        raise ValueError("Reconstructed assignment does not match frozen subtypes")
    rows, models = [], []
    for version, sub in centroids.items():
        d = patients[patients.nrf2_altered.notna()].copy()
        d["label"] = sub.loc[d.index]
        for k in range(1, 14):
            z = d[f"Factor{k}"]
            d["z"] = (z - z.mean()) / z.std()
            fit = smf.ols("z ~ nrf2_altered + C(label) + ESTIMATE", data=d).fit(cov_type="HC3")
            if fit.nobs != len(d):
                raise ValueError("Incomplete subtype sensitivity")
            term = "nrf2_altered"
            models.append(dict(assignment=version, factor=k, n=int(fit.nobs), effect=fit.params[term],
                               lo=fit.conf_int().loc[term, 0], hi=fit.conf_int().loc[term, 1], p=fit.pvalues[term]))
        for (r, k), ff in folds.groupby(SPLIT):
            train = ff.loc[ff.set == "train", "patient"]
            test = ff.loc[ff.set == "test", "patient"]
            rate = labels[train].groupby(sub[train]).mean()
            p = sub[test].map(rate).fillna(labels[train].mean())
            rows.append(pd.DataFrame(dict(model="Subtype " + version, repeat=r, outer_fold=k,
                                          patient=test.values, y=labels[test].values, p=p.values)))
    model = pd.DataFrame(models)
    model["q"] = model.groupby("assignment").p.transform(lambda p: multipletests(p, method="fdr_bh")[1])
    model.to_csv(out / "assignment_sensitivity.tsv", sep="\t", index=False)
    return pd.concat(rows, ignore_index=True)


def check_graphs(path, pred, output):
    result = []
    for tag, name in GRAPHS.items():
        run, = (path / "bench_mogonet").glob(tag + "_*")
        info = json.loads((run / "run_info.json").read_text())
        batch = pred[pred.model == name].set_index(KEY).sort_index()
        single = pred[pred.model == name + " single"].set_index(KEY).sort_index()
        changed = (batch.p >= .5) != (single.p >= .5)
        for (rep, k), values in batch.groupby(level=SPLIT):
            js = json.loads((run / f"fold_r{rep}_f{k}.json").read_text())
            if js["run_hash"] != info["run_hash"]:
                raise ValueError("Mixed model configurations")
            scores = {int(key): val for key, val in js["edge_scores"].items()}
            chosen = max(scores, key=scores.get)
            if chosen != js["edges_per_node"] or [j["seed"] for j in js["per_seed"]] != info["config"]["seeds"]:
                raise ValueError("Graph parameter selection or seed mismatch")
            single_metrics = [s["batch"]["auroc"] for s in js["per_seed"]]
            result.append(dict(model=name, repeat=rep, outer_fold=k, k=chosen, seconds=js["seconds"],
                               n=len(values), seed_min=min(single_metrics), seed_max=max(single_metrics),
                               seed_range=np.ptp(single_metrics),
                               ensemble=metrics.roc_auc_score(values.y, values.p)))
        print(name, "changed predictions", changed.sum(), "people",
              changed.groupby(level="patient").any().sum(), "max change", (batch.p - single.p).abs().max())
    pd.DataFrame(result).to_csv(output / "graph_checks.tsv", sep="\t", index=False)


def main(results, seeded=None, centroids=None):
    out = results / "benchmark"
    out.mkdir(exist_ok=True, parents=True)
    data = results / "bench_data"
    labels = pd.read_table(data / "labels.tsv", index_col=0).nrf2.astype(int)
    folds = pd.read_table(data / "folds.tsv")
    check_design(folds, labels)
    patients = pd.read_table(results / "v113/tumour_annotation.tsv", index_col=0)
    if not labels.equals(patients.loc[labels.index, "nrf2_altered"].astype(int)):
        raise ValueError("NRF2 labels differ between clinical and classification inputs")
    path = results / "bench_eval"
    old = pd.read_table(path / "benchmark_predictions.tsv")
    expected = {*NETS.values(), *GRAPHS.values(), *(m + " single" for m in GRAPHS.values()), SCORE, "Subtype only"}
    if set(old.model) != expected:
        raise ValueError("Incomplete set of archived predictions or reference models")
    verify_predictions(old, folds, labels)
    check_graphs(results, old, out)
    preds = [old]
    if seeded:
        for code, title in NETS.items():
            f = pd.read_table(seeded / f"enet_{code}_pred.tsv").rename(columns={"y_true": "y", "prob_1": "p"})
            preds.append(f.assign(model=title + " seeded"))
        convergence = []
        for phase in ("grid", "hyperparameters"):
            frame = pd.read_table(seeded / f"enet_{phase}.tsv")
            if len(frame) != (8100 if phase == "grid" else 100):
                raise ValueError("Incomplete seeded fit")
            for name, group in frame.groupby("set"):
                convergence.append(dict(phase=phase, model=name, n=len(group), max_iter=group.n_iter.max(),
                                        capped=int(group.hit_limit.sum())))
        pd.DataFrame(convergence).to_csv(out / "convergence.tsv", sep="\t", index=False)
    if centroids:
        sub = pd.read_table(centroids, index_col="patient").loc[patients.index]
        controls = relabel(folds, labels, sub, patients, out)
        archived = old[old.model == "Subtype only"].set_index(KEY).p.sort_index()
        current = controls[controls.model == "Subtype original"].set_index(KEY).p.sort_index()
        np.testing.assert_allclose(archived, current, atol=1e-14)
        preds.append(controls[controls.model != "Subtype original"])
    pred = pd.concat(preds, ignore_index=True)
    verify_predictions(pred, folds, labels)
    pred.to_csv(out / "predictions.tsv", sep="\t", index=False)
    rows = []
    summaries = []
    for model, p in pred.groupby("model"):
        for (r, k), values in p.groupby(SPLIT):
            rows.append(dict(model=model, repeat=r, outer_fold=k, **per_fold(values)))
        pooled = p.groupby("patient").agg(y=("y", "first"), p=("p", "mean"))
        sub = pooled[patients.loc[pooled.index].subtype == "Classical"]
        vals = pd.DataFrame([row for row in rows if row["model"] == model])
        summary = dict(model=model, pooled_auc=metrics.roc_auc_score(pooled.y, pooled.p),
                       pooled_ap=metrics.average_precision_score(pooled.y, pooled.p),
                       classical_auc=metrics.roc_auc_score(sub.y, sub.p) if model != "Subtype only" else np.nan,
                       classical_n=len(sub), classical_pos=int(sub.y.sum()), patients=len(pooled), predictions=len(p),
                       pairs=vals.pairs.sum(), tied_pairs=vals.ties.sum(), extreme=vals.extreme.sum(),
                       extreme_wrong=vals.extreme_wrong.sum(),
                       endpoints=vals.endpoints.sum(), random_ap=vals.random_ap.mean())
        for col in ["AUROC", "AP", "trapezoidal_pr", "F1", "BalAcc", "Brier"]:
            summary[col] = vals[col].mean()
            summary[col + "_sd"] = vals[col].std()
        if model in GRAPHS.values():
            singles = pred[pred.model == model + " single"].set_index(KEY).p
            dif = p.set_index(KEY).p
            flip = (dif >= .5) != (singles.reindex(dif.index) >= .5)
            summary["changed"] = int(flip.sum())
            summary["people_changed"] = int(flip.groupby(level="patient").any().sum())
            summary["max_change"] = float(abs(dif - singles).max())
        summaries.append(summary)
    folds_metrics = pd.DataFrame(rows)
    folds_metrics.to_csv(out / "fold_metrics.tsv", sep="\t", index=False)
    results_table = pd.DataFrame(summaries).set_index("model")
    legacy = pd.read_table(path / "benchmark_metrics.tsv", index_col=0)
    for col, field in [("AUROC", "AUROC_mean"), ("AP", "AUPRC_mean"), ("F1", "F1_mean"),
                       ("BalAcc", "BalAcc_mean"), ("pooled_auc", "AUROC_pooled")]:
        np.testing.assert_allclose(results_table.loc[legacy.index, col], legacy[field], atol=1e-13, rtol=0)
    results_table.to_csv(out / "summary.tsv", sep="\t")
    ratio = (folds.set == "test").sum() / (folds.set == "train").sum()
    delta = []
    for metric in ("AUROC", "AP", "BalAcc", "F1", "trapezoidal_pr"):
        wide = folds_metrics.pivot(index=SPLIT, columns="model", values=metric)
        for ref in [RNA, MULTI, MG, SCORE, RNA + " seeded"]:
            if ref not in wide:
                continue
            for other in wide:
                if ref == other:
                    continue
                delta.append(dict(metric=metric, model=other, reference=ref, ratio=ratio,
                                  **corrected(wide[other] - wide[ref], ratio)))
    diff = pd.DataFrame(delta)
    diff.to_csv(out / "contrasts.tsv", sep="\t", index=False)
    print(results_table[["AUROC", "AP", "pooled_auc", "classical_auc"]].round(5).to_string())
    print(diff[(diff.metric == "AUROC") & diff.model.isin([MULTI, MULTI + " seeded"]) &
               diff.reference.isin([RNA, RNA + " seeded"])].round(6).to_string(index=False))


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--seeded", type=Path)
    parser.add_argument("--centroids", type=Path)
    args = parser.parse_args()
    main(args.results, args.seeded, args.centroids)
