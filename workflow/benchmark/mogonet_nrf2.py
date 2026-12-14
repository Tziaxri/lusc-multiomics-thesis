"""MOGONET (Wang et al. 2021) for NRF2-pathway alteration status in TCGA-LUSC (thesis v11, Chapter 5).
Adapted from the thesis GPU package v4.1 runner: same architecture, schedule, train-only feature selection, inner-CV edge
tuning, three-seed ensemble and feature-ablation importance; data directory and view subset are arguments.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import os
import platform
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd
import torch
import torch.nn as nn
import torch.nn.functional as F
import yaml
from sklearn.metrics import balanced_accuracy_score, f1_score, roc_auc_score, accuracy_score

VIEW_FILES = {"rna": "rna_log2rsem.tsv.gz", "meth": "methylation_mvalues.tsv.gz", "mirna": "mirna_log2.tsv.gz"}
CLASSES = [0, 1]


# ------------------------------------------------------------------ reproducibility
def set_seed(seed: int, deterministic: bool = True):
    os.environ.setdefault("CUBLAS_WORKSPACE_CONFIG", ":4096:8")
    np.random.seed(seed)
    torch.manual_seed(seed)
    if torch.cuda.is_available():
        torch.cuda.manual_seed_all(seed)
    if deterministic:
        torch.backends.cudnn.deterministic = True
        torch.backends.cudnn.benchmark = False
        torch.use_deterministic_algorithms(True, warn_only=True)


# ------------------------------------------------------------------ data
def load_inputs(data: Path, vnames):
    lab = pd.read_csv(data / "labels.tsv", sep="\t", index_col=0)["nrf2"].dropna().astype(int)
    views = {v: pd.read_csv(data / VIEW_FILES[v], sep="\t", index_col=0).loc[lab.index].astype(np.float32) for v in vnames}
    folds = pd.read_csv(data / "folds.tsv", sep="\t")
    return views, lab.values, lab.index.to_numpy(), folds, CLASSES


def prepare_fold(views: dict, tr_idx, te_idx, n_feat: dict):
    """Train-only top-variance selection and standardisation (identical for every model)."""
    out_tr, out_te, feats = [], [], {}
    for v, X in views.items():
        Xtr, Xte = X.values[tr_idx], X.values[te_idx]
        var = Xtr.var(axis=0)
        keep = np.argsort(-var, kind="stable")[: n_feat[v]]
        keep = keep[var[keep] > 0]
        mu, sd = Xtr[:, keep].mean(axis=0), Xtr[:, keep].std(axis=0)
        sd[sd == 0] = 1.0
        out_tr.append(((Xtr[:, keep] - mu) / sd).astype(np.float32))
        out_te.append(((Xte[:, keep] - mu) / sd).astype(np.float32))
        feats[v] = X.columns[keep].tolist()
    return out_tr, out_te, feats


# ------------------------------------------------------------------ graphs (as in the reference code)
def cosine_distance(a: torch.Tensor, b: torch.Tensor) -> torch.Tensor:
    an = a / a.norm(dim=1, keepdim=True).clamp_min(1e-12)
    bn = b / b.norm(dim=1, keepdim=True).clamp_min(1e-12)
    return 1.0 - an @ bn.T


def adj_parameter(x_tr: torch.Tensor, edge_per_node: int) -> float:
    d = cosine_distance(x_tr, x_tr)
    return float(torch.sort(d.reshape(-1)).values[edge_per_node * x_tr.shape[0]])


def _symmetrise_normalise(adj: torch.Tensor) -> torch.Tensor:
    adj_t = adj.T
    mask = (adj_t > adj).float()
    adj = adj + adj_t * mask - adj * mask
    adj = adj + torch.eye(adj.shape[0], device=adj.device)
    return F.normalize(adj, p=1, dim=1)


def train_adj(x_tr: torch.Tensor, thr: float) -> torch.Tensor:
    d = cosine_distance(x_tr, x_tr)
    g = (d <= thr).float()
    g.fill_diagonal_(0)
    return _symmetrise_normalise((1.0 - d) * g)


def test_adj(x_tr: torch.Tensor, x_te: torch.Tensor, thr: float) -> torch.Tensor:
    """Train-test edges only (no test-test edges), as in the reference implementation."""
    n_tr, n_te = x_tr.shape[0], x_te.shape[0]
    adj = torch.zeros(n_tr + n_te, n_tr + n_te, device=x_tr.device)
    d = cosine_distance(x_tr, x_te)
    adj[:n_tr, n_tr:] = (1.0 - d) * (d <= thr).float()
    d2 = d.T
    adj[n_tr:, :n_tr] = (1.0 - d2) * (d2 <= thr).float()
    return _symmetrise_normalise(adj)


# ------------------------------------------------------------------ model
class GraphConvolution(nn.Module):
    def __init__(self, in_f, out_f):
        super().__init__()
        self.weight = nn.Parameter(torch.empty(in_f, out_f))
        self.bias = nn.Parameter(torch.zeros(out_f))
        nn.init.xavier_normal_(self.weight)

    def forward(self, x, adj):
        return adj @ (x @ self.weight) + self.bias


class GCNEncoder(nn.Module):
    def __init__(self, in_dim, hidden, dropout):
        super().__init__()
        self.gc1 = GraphConvolution(in_dim, hidden[0])
        self.gc2 = GraphConvolution(hidden[0], hidden[1])
        self.gc3 = GraphConvolution(hidden[1], hidden[2])
        self.dropout = dropout

    def forward(self, x, adj):
        x = F.dropout(F.leaky_relu(self.gc1(x, adj), 0.25), self.dropout, self.training)
        x = F.dropout(F.leaky_relu(self.gc2(x, adj), 0.25), self.dropout, self.training)
        return F.leaky_relu(self.gc3(x, adj), 0.25)


class LinearClassifier(nn.Module):
    def __init__(self, in_dim, n_class):
        super().__init__()
        self.fc = nn.Linear(in_dim, n_class)
        nn.init.xavier_normal_(self.fc.weight)
        nn.init.zeros_(self.fc.bias)

    def forward(self, x):
        return self.fc(x)


class VCDN(nn.Module):
    def __init__(self, n_view, n_class, hidden):
        super().__init__()
        self.n_view, self.n_class = n_view, n_class
        self.model = nn.Sequential(nn.Linear(n_class ** n_view, hidden), nn.LeakyReLU(0.25), nn.Linear(hidden, n_class))
        for m in self.model:
            if isinstance(m, nn.Linear):
                nn.init.xavier_normal_(m.weight)
                nn.init.zeros_(m.bias)

    def forward(self, logits_list):
        p = [torch.sigmoid(l) for l in logits_list]
        x = torch.matmul(p[0].unsqueeze(-1), p[1].unsqueeze(1)).reshape(-1, self.n_class ** 2, 1)
        for i in range(2, self.n_view):
            x = torch.matmul(x, p[i].unsqueeze(1)).reshape(-1, self.n_class ** (i + 1), 1)
        return self.model(x.reshape(-1, self.n_class ** self.n_view))


def sample_weights(y: np.ndarray, n_class: int, mode: str) -> np.ndarray:
    counts = np.bincount(y, minlength=n_class).astype(float)
    counts[counts == 0] = 1.0
    if mode == "none":
        w = np.ones(len(y))
    elif mode == "official":            # reference code: weight proportional to class frequency
        w = counts[y] / counts.sum()
    else:                               # "balanced": inverse class frequency (default here)
        w = (counts.sum() / (n_class * counts))[y]
    return w / w.mean()


def train_mogonet(x_tr, y_tr, cfg, device, k_edges):
    n_view, n_class = len(x_tr), cfg["_n_class"]
    xt = [torch.tensor(x, device=device) for x in x_tr]
    thr = [adj_parameter(x, k_edges) for x in xt]
    adj = [train_adj(x, t) for x, t in zip(xt, thr)]
    y = torch.tensor(y_tr, device=device, dtype=torch.long)
    w = torch.tensor(sample_weights(y_tr, n_class, cfg["sample_weight"]), device=device, dtype=torch.float32)
    enc = [GCNEncoder(x.shape[1], cfg["hidden"], cfg["dropout"]).to(device) for x in xt]
    clf = [LinearClassifier(cfg["hidden"][2], n_class).to(device) for _ in xt]
    vcdn = VCDN(n_view, n_class, n_class ** n_view).to(device) if n_view >= 2 else None
    ce = nn.CrossEntropyLoss(reduction="none")

    def branch_opts(lr):
        return [torch.optim.Adam(list(e.parameters()) + list(c.parameters()), lr=lr) for e, c in zip(enc, clf)]

    def epoch(opts, opt_c, use_vcdn):
        for m in enc + clf:
            m.train()
        for i in range(n_view):
            opts[i].zero_grad()
            loss = (ce(clf[i](enc[i](xt[i], adj[i])), y) * w).mean()
            loss.backward()
            opts[i].step()
        if use_vcdn and vcdn is not None:
            vcdn.train()
            opt_c.zero_grad()
            out = vcdn([clf[i](enc[i](xt[i], adj[i])) for i in range(n_view)])
            loss = (ce(out, y) * w).mean()
            loss.backward()
            opt_c.step()

    opts = branch_opts(cfg["lr_e_pretrain"])
    for _ in range(cfg["epochs_pretrain"]):
        epoch(opts, None, False)
    opts = branch_opts(cfg["lr_e"])
    opt_c = torch.optim.Adam(vcdn.parameters(), lr=cfg["lr_c"]) if vcdn is not None else None
    for _ in range(cfg["epochs"]):
        epoch(opts, opt_c, True)
    with torch.no_grad():                                   # convergence record: final weighted training losses
        for m in enc + clf + ([vcdn] if vcdn is not None else []):
            m.eval()
        lg = [clf[i](enc[i](xt[i], adj[i])) for i in range(n_view)]
        losses = {f"view{i}": float((ce(lg[i], y) * w).mean()) for i in range(n_view)}
        if vcdn is not None:
            losses["vcdn"] = float((ce(vcdn(lg), y) * w).mean())
    return {"enc": enc, "clf": clf, "vcdn": vcdn, "thr": thr, "n_class": n_class, "final_train_loss": losses}


@torch.no_grad()
def predict(model, x_tr, x_te, device):
    enc, clf, vcdn, thr = model["enc"], model["clf"], model["vcdn"], model["thr"]
    for m in enc + clf + ([vcdn] if vcdn is not None else []):
        m.eval()
    n_tr = x_tr[0].shape[0]
    logits = []
    for i in range(len(x_tr)):
        a, b = torch.tensor(x_tr[i], device=device), torch.tensor(x_te[i], device=device)
        adj = test_adj(a, b, thr[i])
        logits.append(clf[i](enc[i](torch.cat([a, b]), adj)))
    out = vcdn(logits) if vcdn is not None else logits[0]
    return F.softmax(out, dim=1)[n_tr:].cpu().numpy()


@torch.no_grad()
def predict_single(model, x_tr, x_te, device):
    """Strict new-patient prediction: each test patient is attached to the training graph on its own."""
    n_te = x_te[0].shape[0]
    return np.vstack([predict(model, x_tr, [x[j:j + 1] for x in x_te], device) for j in range(n_te)])


def metrics(y_true, prob, n_class):
    pred = prob.argmax(axis=1)
    m = {"balanced_accuracy": balanced_accuracy_score(y_true, pred), "accuracy": accuracy_score(y_true, pred),
         "f1_macro": f1_score(y_true, pred, average="macro")}
    try:
        m["auroc"] = roc_auc_score(y_true, prob[:, 1]) if n_class == 2 else \
            roc_auc_score(y_true, prob, multi_class="ovr", average="macro", labels=list(range(n_class)))
    except ValueError:
        m["auroc"] = float("nan")
    return {k: float(v) for k, v in m.items()}


def ablation_importance(model, x_tr, x_te, y_te, feats, views, device, max_features=None):
    """MOGONET feature-ablation importance: drop in macro-F1 when a test-set feature is set to the
    training mean (0 after standardisation), scaled by the number of features (reference code)."""
    base = f1_score(y_te, predict(model, x_tr, x_te, device).argmax(1), average="macro")
    rows = []
    for i, v in enumerate(views):
        nf = x_te[i].shape[1] if max_features is None else min(max_features, x_te[i].shape[1])
        for j in range(nf):
            saved = x_te[i][:, j].copy()
            x_te[i][:, j] = 0.0
            f1j = f1_score(y_te, predict(model, x_tr, x_te, device).argmax(1), average="macro")
            x_te[i][:, j] = saved
            rows.append({"view": v, "feature": feats[v][j], "importance": (base - f1j) * x_te[i].shape[1]})
    return rows


# ------------------------------------------------------------------ main loop
def run(config: str, data: str, vnames, out: str, device=None, smoke=False, importance=True):
    cfg = yaml.safe_load(open(config, encoding="utf-8"))
    if smoke:
        cfg.update({"epochs_pretrain": 10, "epochs": 20, "edge_grid": [cfg["edge_grid"][0]], "seeds": [cfg["seeds"][0]],
                    "repeats": [1], "importance_repeats": [1], "importance_max_features": 10, "folds": [1]})
    device = torch.device(device or ("cuda" if torch.cuda.is_available() else "cpu"))
    if device.type == "cpu" and cfg.get("cpu_threads"):
        torch.set_num_threads(int(cfg["cpu_threads"]))
    data = Path(data); views, y, patients, folds, classes = load_inputs(data, vnames)
    task = "+".join(vnames)
    if not importance: cfg["importance_repeats"] = []
    vnames = list(views)
    cfg["_n_class"] = len(classes)
    run_hash = hashlib.sha256(Path(config).read_bytes() + Path(__file__).read_bytes() + (data / "labels.tsv").read_bytes()
                              + (data / "folds.tsv").read_bytes() + task.encode() + (b"smoke" if smoke else b"")
                              + (b"" if importance else b"noimp")).hexdigest()[:12]
    out = Path(out) / f"{task}_{run_hash}"
    out.mkdir(parents=True, exist_ok=True)
    prev = out / "run_info.json"
    if prev.exists():
        pj = json.loads(prev.read_text())
        if pj.get("task") != task or pj.get("run_hash") != run_hash:
            raise SystemExit(f"{out} holds results of another task or configuration (run_hash {pj.get('run_hash')} "
                             f"!= {run_hash}); refusing to mix them")
    info = {"task": task, "description": "NRF2-pathway alteration (binary) from " + task, "config": cfg, "device": str(device),
            "gpu": torch.cuda.get_device_name(0) if device.type == "cuda" else None, "torch": torch.__version__,
            "cuda": torch.version.cuda, "python": sys.version.split()[0], "platform": platform.platform(),
            "n_samples": int(len(y)), "class_counts": np.bincount(y).tolist(), "started": time.strftime("%Y-%m-%d %H:%M:%S"),
            "code_md5": hashlib.md5(Path(__file__).read_bytes()).hexdigest(), "run_hash": run_hash,
            "numpy": np.__version__, "pandas": pd.__version__}
    (out / "run_info.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    pid = {p: i for i, p in enumerate(patients)}
    reps = cfg.get("repeats") or sorted(folds["repeat"].unique())
    fold_ids = cfg.get("folds") or sorted(folds["outer_fold"].unique())
    for rep in reps:
        for f in fold_ids:
            done = out / f"fold_r{rep}_f{f}.json"
            if done.exists():
                if json.loads(done.read_text()).get("run_hash") != run_hash:
                    raise SystemExit(f"{done} was produced by a different configuration; refusing to resume")
                continue
            t0 = time.time()
            ff = folds[(folds["repeat"] == rep) & (folds.outer_fold == f)]
            tr = np.array([pid[p] for p in ff[ff.set == "train"].patient])
            te = np.array([pid[p] for p in ff[ff.set == "test"].patient])
            inner = ff[ff.set == "train"].set_index("patient").inner_fold
            scores = {}
            for k in cfg["edge_grid"]:
                if len(cfg["edge_grid"]) == 1:
                    scores[k] = float("nan")
                    break
                ba = []
                for g in sorted(inner.unique()):
                    itr = np.array([pid[p] for p in inner.index[inner != g]])
                    iva = np.array([pid[p] for p in inner.index[inner == g]])
                    xtr, xva, _ = prepare_fold(views, itr, iva, cfg["n_features"])
                    set_seed(cfg["seeds"][0])
                    mdl = train_mogonet(xtr, y[itr], cfg, device, k)
                    ba.append(balanced_accuracy_score(y[iva], predict(mdl, xtr, xva, device).argmax(1)))
                scores[k] = float(np.mean(ba))
            k_best = cfg["edge_grid"][0] if len(cfg["edge_grid"]) == 1 else max(scores, key=scores.get)
            xtr, xte, feats = prepare_fold(views, tr, te, cfg["n_features"])
            probs, probs_single, per_seed = [], [], []
            for s in cfg["seeds"]:
                set_seed(s)
                mdl = train_mogonet(xtr, y[tr], cfg, device, k_best)
                p = predict(mdl, xtr, xte, device)
                ps = predict_single(mdl, xtr, xte, device)
                probs.append(p); probs_single.append(ps)
                per_seed.append({"seed": s, "batch": metrics(y[te], p, len(classes)),
                                 "single": metrics(y[te], ps, len(classes)),
                                 "max_abs_prob_diff_batch_vs_single": float(np.max(np.abs(p - ps))),
                                 "final_train_loss": mdl["final_train_loss"]})
                if s == cfg["seeds"][0] and rep in cfg.get("importance_repeats", []):
                    imp = ablation_importance(mdl, xtr, [x.copy() for x in xte], y[te], feats, vnames, device,
                                              cfg.get("importance_max_features"))
                    pd.DataFrame(imp).assign(repeat=rep, outer_fold=f).to_csv(out / f"importance_r{rep}_f{f}.tsv",
                                                                             sep="\t", index=False)
            pm = np.mean(probs, axis=0); pms = np.mean(probs_single, axis=0)
            for tag_, P in (("", pm), ("_single", pms)):
                pred = pd.DataFrame(P, columns=[f"prob_{c}" for c in classes])
                pred.insert(0, "patient", patients[te])
                pred.insert(1, "y_true", [classes[i] for i in y[te]])
                pred.insert(2, "y_pred", [classes[i] for i in P.argmax(1)])
                pred.to_csv(out / f"pred{tag_}_r{rep}_f{f}.tsv", sep="\t", index=False)
            rec = {"repeat": int(rep), "outer_fold": int(f), "n_train": int(len(tr)), "n_test": int(len(te)),
                   "edge_scores": {str(k): v for k, v in scores.items()}, "edges_per_node": int(k_best),
                   "seed_ensemble": metrics(y[te], pm, len(classes)), "per_seed": per_seed,
                   "seed_ensemble_single": metrics(y[te], pms, len(classes)),
                   "max_abs_prob_diff_batch_vs_single": float(np.max(np.abs(pm - pms))),
                   "pred_changed_batch_vs_single": int((pm.argmax(1) != pms.argmax(1)).sum()), "run_hash": run_hash,
                   "n_features": {v: len(feats[v]) for v in vnames}, "seconds": round(time.time() - t0, 1)}
            done.write_text(json.dumps(rec, indent=1), encoding="utf-8")
            print(f"task {task} repeat {rep} fold {f}: BA {rec['seed_ensemble']['balanced_accuracy']:.3f} "
                  f"(k={k_best}, {rec['seconds']} s)", flush=True)
    recs = [json.loads(p.read_text()) for p in sorted(out.glob("fold_r*_f*.json"))]
    summ = pd.DataFrame([{"repeat": r["repeat"], "outer_fold": r["outer_fold"], "edges_per_node": r["edges_per_node"],
                          "seconds": r["seconds"], **r["seed_ensemble"],
                          **{f"single_{k}": v for k, v in r["seed_ensemble_single"].items()},
                          "max_abs_prob_diff_batch_vs_single": r["max_abs_prob_diff_batch_vs_single"],
                          "pred_changed_batch_vs_single": r["pred_changed_batch_vs_single"]} for r in recs])
    summ.to_csv(out / "fold_metrics.tsv", sep="\t", index=False)
    info["finished"] = time.strftime("%Y-%m-%d %H:%M:%S")
    (out / "run_info.json").write_text(json.dumps(info, indent=1), encoding="utf-8")
    print(summ[["balanced_accuracy", "f1_macro", "auroc"]].agg(["mean", "std"]).round(3).to_string())
    return summ


if __name__ == "__main__":
    ap = argparse.ArgumentParser(description="MOGONET for NRF2-pathway alteration (thesis v11)")
    ap.add_argument("--config", required=True)
    ap.add_argument("--data", required=True, help="directory with labels.tsv, folds.tsv and the view matrices (stage s26)")
    ap.add_argument("--views", default="rna,meth,mirna", help="comma-separated subset of rna, meth, mirna")
    ap.add_argument("--out", required=True)
    ap.add_argument("--device", default=None)
    ap.add_argument("--no-importance", action="store_true", help="skip feature-ablation importance")
    ap.add_argument("--smoke", action="store_true")
    a = ap.parse_args()
    run(a.config, a.data, a.views.split(","), a.out, a.device, a.smoke, not a.no_importance)
