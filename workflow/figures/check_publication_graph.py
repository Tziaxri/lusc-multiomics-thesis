"""Optional independent check of the displayed MOGONET edge masks with PyTorch."""
from argparse import ArgumentParser
import json
from pathlib import Path
import sys
import numpy as np
import pandas as pd
import torch

sys.path.insert(0, str(Path(__file__).resolve().parents[1] / "benchmark"))
from mogonet_nrf2 import load_inputs, prepare_fold, adj_parameter, test_adj  # noqa: E402
from publication.planning import cross_edges  # noqa: E402


def verify_graph(results):
    model = "MOGONET (3 views)"
    checks = pd.read_table(results / "benchmark/graph_checks.tsv")
    k = checks.loc[checks.model.eq(model) & checks.repeat.eq(1) & checks.outer_fold.eq(1), "k"].item()
    meta = list((results / "bench_mogonet").glob("rna+meth+mirna_*/run_info.json"))
    if len(meta) != 1:
        raise ValueError("Check the archived three-view run")
    cap = json.loads(meta[0].read_text())["config"]["n_features"]
    views, _, patients, folds, _ = load_inputs(results / "bench_data", ("rna", "meth", "mirna"))
    first = folds[(folds.repeat == 1) & (folds.outer_fold == 1)]
    tr, te = [first.loc[first.set.eq(g), "patient"].to_list() for g in ("train", "test")]
    loc = pd.Index(patients)
    a, b, kept = prepare_fold(views, loc.get_indexer(tr), loc.get_indexer(te), cap)
    for (name, data), train, test in zip(views.items(), a, b):
        support, cut, count = cross_edges(data, tr, te, cap[name], k)
        threshold = adj_parameter(torch.tensor(train), k)
        adj = test_adj(torch.tensor(train), torch.tensor(test), threshold).numpy()
        off = adj - np.diag(np.diagonal(adj))
        n = len(train)
        if count != len(kept[name]) or not np.isclose(threshold, cut, rtol=2e-6):
            raise ValueError(f"{name}: preprocessing or threshold differs")
        if np.any(off[:n, :n]) or np.any(off[n:, n:]):
            raise ValueError(f"{name}: within-block edge detected")
        np.testing.assert_array_equal(off[n:, :n] != 0, support)
        np.testing.assert_array_equal(off[:n, n:].T != 0, support)
        print(name, "threshold", threshold, "links", support.sum(), "connected", support.any(axis=1).sum())


if __name__ == "__main__":
    cli = ArgumentParser(description=__doc__)
    cli.add_argument("results", type=Path)
    verify_graph(cli.parse_args().results)
