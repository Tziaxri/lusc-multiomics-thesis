"""Repeat the v7 elastic-net grid with a fixed seed and per-fit convergence records.

Usage: Python seeded_enet.py DATA OUTPUT [--jobs N]
One checkpoint per task and outer fold. Input and software hashes must agree to resume.
No model optimisation uses the held-out portion of an outer split.
"""
from argparse import ArgumentParser
from contextlib import contextmanager
from concurrent.futures import ThreadPoolExecutor, as_completed
from hashlib import sha256
from itertools import product
import gzip
import json
from pathlib import Path
import tempfile
import time

import numpy as np
import pandas as pd
import sklearn
from sklearn.linear_model import LogisticRegression
from sklearn.metrics import roc_auc_score
from threadpoolctl import threadpool_limits

SEED = 20261203
SIZES = {"rna": 2000, "meth": 2000, "mirna": 300}
VIEWFILES = {"rna": "rna_log2rsem.tsv.gz", "meth": "methylation_mvalues.tsv.gz", "mirna": "mirna_log2.tsv.gz"}
SETS = ["rna", "rna+meth+mirna", "meth", "mirna"]
GRID = list(product([.2, .5, 1.], np.logspace(-3, 1, 9)))


def prepare(data, views, train, test):
    xs, ys, names = [], [], []
    for view in views.split("+"):
        frame = data[view]
        a, b = frame.loc[train].values, frame.loc[test].values
        var = a.var(axis=0)
        keep = np.argsort(-var, kind="stable")[:SIZES[view]]
        keep = keep[var[keep] > 0]
        mu, sd = a[:, keep].mean(axis=0), a[:, keep].std(axis=0)
        sd[sd == 0] = 1
        xs.append((a[:, keep] - mu) / sd)
        ys.append((b[:, keep] - mu) / sd)
        names.extend(f"{view}:{key}" for key in frame.columns[keep])
    return np.hstack(xs), np.hstack(ys), names


def fit(train, response, alpha, cost):
    # scikit-learn 1.9 infers the mixed penalty from l1_ratio.
    estimator = LogisticRegression(solver="saga", l1_ratio=alpha,
                                   C=cost, class_weight="balanced", max_iter=3000,
                                   tol=1e-3, random_state=SEED)
    return estimator.fit(train, response)


@contextmanager
def writer(directory):
    """Use a POSIX advisory lock. Process exit also releases the lock."""
    import fcntl
    with (directory / ".writer.lock").open("a") as stream:
        try:
            fcntl.flock(stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except BlockingIOError as exc:
            raise RuntimeError("Checkpoint directory in use by another process") from exc
        yield


def checkpoint_digest(directory):
    digest = sha256()
    for name in ("coef", "pred", "grid", "hyperparameters"):
        digest.update(sha256((directory / (name + ".tsv")).read_bytes()).digest())
    return digest.hexdigest()


def validate_checkpoint(directory):
    if checkpoint_digest(directory) != (directory / "sha256").read_text():
        raise ValueError(f"Bad checkpoint checksum in {directory.name}")


def one(views, rep, outer, ff, data, y, work):
    directory = work / f"{views}_r{rep:02d}_f{outer:02d}"
    if directory.exists():
        validate_checkpoint(directory)
        return directory
    train = ff.loc[ff.set == "train", "patient"].values
    test = ff.loc[ff.set == "test", "patient"].values
    inner = ff[ff.set == "train"].set_index("patient").inner_fold
    if len(set(train) | set(test)) != len(y) or len(train) + len(test) != len(y):
        raise ValueError("Invalid patient split")
    if set(inner.unique()) != {1, 2, 3} or set(y.index) != set(ff.patient):
        raise ValueError("Unexpected fold or patient")
    scores = np.zeros(len(GRID))
    history = []
    identifiers = dict(set=views, repeat=rep, outer_fold=outer)
    for k in sorted(inner.unique()):
        it, iv = inner[inner != k].index, inner[inner == k].index
        a, b, _ = prepare(data, views, it, iv)
        for i, (alpha, cost) in enumerate(GRID):
            m = fit(a, y.loc[it].values, alpha, cost)
            auc = roc_auc_score(y.loc[iv].values, m.predict_proba(b)[:, 1])
            scores[i] += auc / inner.nunique()
            history.append(dict(**identifiers, inner=k, l1_ratio=alpha, C=cost,
                                n_iter=m.n_iter_[0], hit_limit=m.n_iter_[0] >= m.max_iter, auc=auc))
    winner = np.argmax(scores)
    alpha, cost = GRID[winner]
    a, b, names = prepare(data, views, train, test)
    m = fit(a, y.loc[train].values, alpha, cost)
    pred = pd.DataFrame(dict(patient=test, y_true=y.loc[test].values, prob_1=m.predict_proba(b)[:, 1],
                             repeat=rep, outer_fold=outer))
    coef = pd.DataFrame(dict(feature=names, coef=m.coef_[0], repeat=rep, outer_fold=outer))
    summary = dict(**identifiers, l1_ratio=alpha, C=cost, inner_auc=scores[winner],
                   n_nonzero=int((m.coef_ != 0).sum()), n_iter=m.n_iter_[0],
                   hit_limit=m.n_iter_[0] >= m.max_iter, intercept=m.intercept_[0])
    scratch = Path(tempfile.mkdtemp(dir=work))
    for stem, frame in {"pred": pred, "coef": coef[coef.coef != 0], "grid": pd.DataFrame(history),
                        "hyperparameters": pd.DataFrame([summary])}.items():
        frame.to_csv(scratch / (stem + ".tsv"), sep="\t", index=False)
    (scratch / "sha256").write_text(checkpoint_digest(scratch))
    scratch.rename(directory)
    return directory


def combine(files, output):
    with open(output, "w") as out:
        for i, file in enumerate(files):
            lines = file.read_text().splitlines(keepends=True)
            out.writelines(lines[1:] if i else lines)


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("data", type=Path)
    parser.add_argument("output", type=Path)
    parser.add_argument("--jobs", type=int, default=4)
    args = parser.parse_args()
    if tuple(map(int, sklearn.__version__.split(".")[:2])) < (1, 8):
        raise RuntimeError("The seeded rerun uses the scikit-learn 1.8+ penalty API")
    args.output.mkdir(parents=True, exist_ok=True)
    with writer(args.output):
        fit_grid(args)


def fit_grid(args):
    files = [args.data / name for name in [*VIEWFILES.values(), "labels.tsv", "folds.tsv"]]
    # Gzip metadata can change while the matrix stays identical.
    def digest(path):
        reader = gzip.open if path.suffix == ".gz" else open
        checksum = sha256()
        with reader(path, "rb") as stream:
            for chunk in iter(lambda: stream.read(1024 * 1024), b""):
                checksum.update(chunk)
        return checksum.hexdigest()
    provenance = {f.name: digest(f) for f in [*files, Path(__file__)]}
    provenance.update(seed=SEED, sklearn=sklearn.__version__, pandas=pd.__version__, numpy=np.__version__)
    manifest = args.output / "input_hashes.json"
    if manifest.exists() and json.loads(manifest.read_text()) != provenance:
        raise ValueError("Inputs, software or script changed. Supply a new output directory.")
    manifest.write_text(json.dumps(provenance, indent=2) + "\n")
    work = args.output / "folds"
    work.mkdir(exist_ok=True)
    y = pd.read_csv(args.data / "labels.tsv", sep="\t", index_col=0).nrf2.astype(int)
    data = {v: pd.read_csv(args.data / fn, sep="\t", index_col=0).loc[y.index] for v, fn in VIEWFILES.items()}
    ff = pd.read_csv(args.data / "folds.tsv", sep="\t")
    groups = list(ff.groupby(["repeat", "outer_fold"]))
    if not y.index.is_unique or len(groups) != 25:
        raise ValueError("Expected five repeats of five folds for unique patients")
    for _, rep in ff[ff.set == "test"].groupby("repeat"):
        if sorted(rep.patient) != sorted(y.index):
            raise ValueError("Test rows require each patient exactly once per repeat")
    start = time.monotonic()
    with threadpool_limits(limits=1), ThreadPoolExecutor(max_workers=args.jobs) as pool:
        futures = [pool.submit(one, view, r, k, f, data, y, work) for (r, k), f in groups for view in SETS]
        for j, fut in enumerate(as_completed(futures), 1):
            print(f"{j}/{len(futures)} {fut.result().name} {time.monotonic() - start:.1f} s", flush=True)
        paths = [f.result() for f in futures]
    for view in SETS:
        for stem in ("pred", "coef"):
            combine([p / (stem + ".tsv") for p in paths if p.name.startswith(view + "_")],
                    args.output / f"enet_{view}_{stem}.tsv")
    for stem in ("grid", "hyperparameters"):
        combine([p / (stem + ".tsv") for p in paths], args.output / f"enet_{stem}.tsv")


if __name__ == "__main__":
    main()
