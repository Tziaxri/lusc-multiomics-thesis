"""Shared infrastructure for the LUSC multi-omics project.

Provides: YAML config access, structured logging, deterministic seeding,
atomic writes, and a restartable step-cache decorator so any stage can be
re-run or skipped independently.
"""
from __future__ import annotations

import functools
import hashlib
import json
import logging
import os
import random
import subprocess
import sys
import time
from pathlib import Path
from typing import Any, Callable, Iterable

import numpy as np
import pandas as pd
from sklearn.base import BaseEstimator, TransformerMixin
import yaml

# --------------------------------------------------------------------------- #
# Config
# --------------------------------------------------------------------------- #
ROOT = Path(__file__).resolve().parents[2]
CONFIG_PATH = ROOT / "config" / "config.yaml"


class Config(dict):
    """dict with dotted access: cfg["stats.fdr_alpha"] or cfg.get_path("tables")."""

    def __getitem__(self, key: str) -> Any:
        if "." not in key:
            return super().__getitem__(key)
        node: Any = self
        for part in key.split("."):
            node = dict.__getitem__(node, part) if isinstance(node, Config) else node[part]
        return node

    def get_path(self, key: str) -> Path:
        """Resolve a path from cfg['paths'] (or a literal relative path) under ROOT."""
        rel = self["paths"].get(key, key)
        p = Path(rel)
        return p if p.is_absolute() else ROOT / p


def load_config(path: Path | str | None = None) -> Config:
    with open(path or CONFIG_PATH) as fh:
        return Config(yaml.safe_load(fh))


CFG = load_config()

for _k in ("data_raw", "data_interim", "data_processed", "tables", "figures",
           "models", "logs", "reports", "external"):
    CFG.get_path(_k).mkdir(parents=True, exist_ok=True)


# --------------------------------------------------------------------------- #
# Logging
# --------------------------------------------------------------------------- #
_LOG_FMT = "%(asctime)s | %(levelname)-7s | %(name)-22s | %(message)s"


def get_logger(name: str, logfile: str | Path | None = None) -> logging.Logger:
    logger = logging.getLogger(name)
    if logger.handlers:
        return logger
    logger.setLevel(getattr(logging, CFG["logging"]["level"]))
    fmt = logging.Formatter(_LOG_FMT, datefmt="%Y-%m-%d %H:%M:%S")

    sh = logging.StreamHandler(sys.stdout)
    sh.setFormatter(fmt)
    logger.addHandler(sh)

    lf = Path(logfile) if logfile else ROOT / CFG["logging"]["file"]
    lf.parent.mkdir(parents=True, exist_ok=True)
    fh = logging.FileHandler(lf)
    fh.setFormatter(fmt)
    logger.addHandler(fh)
    logger.propagate = False
    return logger


# --------------------------------------------------------------------------- #
# Reproducibility
# --------------------------------------------------------------------------- #
def set_seed(seed: int | None = None) -> int:
    seed = int(seed if seed is not None else CFG["project"]["seed"])
    random.seed(seed)
    np.random.seed(seed)
    os.environ["PYTHONHASHSEED"] = str(seed)
    try:
        import torch
        torch.manual_seed(seed)
        torch.cuda.manual_seed_all(seed)
        torch.use_deterministic_algorithms(False)
    except ImportError:
        pass
    return seed


def provenance() -> dict:
    """Environment fingerprint stamped into every result manifest."""
    import platform
    try:
        pkgs = subprocess.run([sys.executable, "-m", "pip", "freeze"],
                              capture_output=True, text=True, timeout=120).stdout
        pkg_hash = hashlib.sha256(pkgs.encode()).hexdigest()[:16]
    except Exception:
        pkg_hash = "unavailable"
    return {
        "timestamp": time.strftime("%Y-%m-%dT%H:%M:%S"),
        "python": platform.python_version(),
        "platform": platform.platform(),
        "numpy": np.__version__,
        "pandas": pd.__version__,
        "seed": CFG["project"]["seed"],
        "pip_freeze_sha256_16": pkg_hash,
    }


# --------------------------------------------------------------------------- #
# Atomic IO
# --------------------------------------------------------------------------- #
def atomic_write_text(path: Path | str, text: str) -> Path:
    path = Path(path)
    path.parent.mkdir(parents=True, exist_ok=True)
    tmp = path.with_suffix(path.suffix + ".tmp")
    tmp.write_text(text)
    os.replace(tmp, path)
    return path


def save_table(df: pd.DataFrame, name: str, index: bool = False,
               subdir: str = "tables") -> Path:
    """Write a results table atomically as CSV; returns final path."""
    out = CFG.get_path(subdir) / (name if name.endswith(".csv") else f"{name}.csv")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".csv.tmp")
    df.to_csv(tmp, index=index)
    os.replace(tmp, out)
    return out


# --------------------------------------------------------------------------- #
# Fold-safe preprocessing (shared by every supervised stage)
# --------------------------------------------------------------------------- #
class FoldSafePreprocessor(BaseEstimator, TransformerMixin):
    """Variance selection + median imputation + z-scoring, fitted on train only.

    Every statistic used (median, mean, sd, the selected feature set) is learned
    in `fit` from training rows exclusively and reused unchanged at transform
    time. Stages 06 and 07 place this inside the CV loop so that no test patient
    influences the representation of any training patient.

    `protect` names columns that must never be dropped by the variance screen.
    That screen ranks raw standard deviations, so it is only meaningful within a
    single measurement scale: binary clinical dummies have SD around 0.4 and
    lose to log-expression features with SD above 1.7, which silently turns a
    "clinical + molecular" model into a molecular-only model. Any column whose
    presence is part of the model's definition - clinical covariates in a
    baseline-adjusted block, for instance - belongs in `protect`.
    """

    def __init__(self, top_k: int | None = 2000, scale: bool = True,
                 protect: tuple[str, ...] = ()):
        self.top_k = top_k
        self.scale = scale
        self.protect = protect

    def fit(self, X: pd.DataFrame, y=None):
        self.median_ = X.median(axis=0)
        Xf = X.fillna(self.median_)
        sd = Xf.std(axis=0, ddof=1)
        sd = sd[sd > 0]
        prot = [c for c in self.protect if c in sd.index]
        if self.top_k is not None and len(sd) > self.top_k:
            screened = sd.drop(index=prot).sort_values(
                ascending=False).index[:self.top_k]
            # protected columns are prepended, not counted against top_k: the
            # budget governs how many molecular features compete, and shrinking
            # it by the handful of covariates would confound the comparison
            # dtype comes from `screened` explicitly: appending to an empty
            # object-dtype Index is deprecated and changes the result dtype
            self.features_ = pd.Index(prot, dtype=screened.dtype).append(screened)
        else:
            self.features_ = sd.index
        self.n_protected_ = len(prot)
        Xs = Xf[self.features_]
        self.mean_ = Xs.mean(axis=0)
        self.sd_ = Xs.std(axis=0, ddof=1).replace(0, 1.0)
        return self

    def transform(self, X: pd.DataFrame) -> pd.DataFrame:
        Xf = X.reindex(columns=self.median_.index).fillna(self.median_)
        Xs = Xf[self.features_]
        if self.scale:
            Xs = (Xs - self.mean_) / self.sd_
        return Xs


# --------------------------------------------------------------------------- #
# Single-covariate Cox regression
# --------------------------------------------------------------------------- #
def cox_single(x, time, event) -> tuple[float, float, float]:
    """Newton-Raphson Cox fit for one covariate. Returns (beta, se, p).

    Implemented directly rather than through a DataFrame-based fitter because
    discovery runs this ~23,000 times per view; the closed-form gradient and
    Hessian on the Breslow partial likelihood are far faster and numerically
    identical to a general fitter for the one-covariate case.

    The covariate is z-scored internally, so beta is a log hazard ratio per
    standard deviation and is comparable across features, views and cohorts.
    Standardising here (rather than relying on the caller) is what lets the
    discovery and replication stages share one routine and therefore produce
    estimates on one scale - stage 08 compares its estimates directly against
    stage 06's, and two near-identical implementations would eventually drift.
    """
    x = np.asarray(x, dtype=float)
    time = np.asarray(time, dtype=float)
    event = np.asarray(event, dtype=float)
    ok = np.isfinite(x) & np.isfinite(time) & np.isfinite(event)
    if ok.sum() < 20:
        return np.nan, np.nan, np.nan
    x, time, event = x[ok], time[ok], event[ok]
    sd = x.std(ddof=1)
    if not np.isfinite(sd) or sd == 0:
        return np.nan, np.nan, np.nan
    x = (x - x.mean()) / sd

    order = np.argsort(-time)          # descending time -> cumsum is the risk set
    x, event = x[order], event[order]
    ev = event == 1
    if not ev.any():
        return np.nan, np.nan, np.nan

    beta, hess = 0.0, np.nan
    for _ in range(50):
        w = np.exp(np.clip(beta * x, -30, 30))
        cw, cwx, cwx2 = np.cumsum(w), np.cumsum(w * x), np.cumsum(w * x * x)
        if np.any(cw[ev] <= 0):
            return np.nan, np.nan, np.nan
        mu = cwx[ev] / cw[ev]
        grad = np.sum(x[ev] - mu)
        hess = -np.sum(cwx2[ev] / cw[ev] - mu ** 2)
        if not np.isfinite(hess) or abs(hess) < 1e-12:
            return np.nan, np.nan, np.nan
        beta_new = beta - grad / hess
        if abs(beta_new - beta) < 1e-8:
            beta = beta_new
            break
        beta = beta_new
        if abs(beta) > 20:
            return np.nan, np.nan, np.nan
    se = float(np.sqrt(-1.0 / hess)) if hess < 0 else np.nan
    if not np.isfinite(se) or se == 0:
        return float(beta), np.nan, np.nan
    from scipy import stats as _st
    return float(beta), se, float(2 * _st.norm.sf(abs(beta / se)))


def load_processed(name: str) -> pd.DataFrame:
    """Load a stage-04 output from data/processed by base name.

    Clinical tables are returned indexed by patient_id so that every matrix and
    every clinical table in the pipeline share one row key; molecular matrices
    are already patients x features from stage 02.
    """
    f = CFG.get_path("data_processed") / f"{name}.parquet"
    if not f.exists():
        raise FileNotFoundError(f"{f} missing - run the stage that produces it")
    df = pd.read_parquet(f)
    # Cohorts arrived with different id column names; normalise to a single
    # patient_id index so molecular matrices and clinical tables always join.
    for key in ("patient_id", "index", "sample_id", "case_id"):
        if key in df.columns and df[key].dtype == object:
            df = df.set_index(key)
            df.index.name = "patient_id"
            break
    return df


def save_parquet(df: pd.DataFrame, name: str, subdir: str = "data_processed") -> Path:
    out = CFG.get_path(subdir) / (name if name.endswith(".parquet") else f"{name}.parquet")
    out.parent.mkdir(parents=True, exist_ok=True)
    tmp = out.with_suffix(".parquet.tmp")
    df.to_parquet(tmp)
    os.replace(tmp, out)
    return out


def save_figure(fig, name: str, subdir: str = "figures") -> list[Path]:
    """Save a matplotlib Figure in every configured format at configured dpi."""
    outdir = CFG.get_path(subdir)
    outdir.mkdir(parents=True, exist_ok=True)
    stem = name.rsplit(".", 1)[0]
    written = []
    for ext in CFG["figures"]["formats"]:
        p = outdir / f"{stem}.{ext}"
        fig.savefig(p, dpi=CFG["figures"]["dpi"], bbox_inches="tight")
        written.append(p)
    return written


def mm(x: float) -> float:
    """millimetres -> inches, for journal-width figures."""
    return x / 25.4


# --------------------------------------------------------------------------- #
# Restartable steps
# --------------------------------------------------------------------------- #
def step(name: str, outputs: Iterable[str] = (), force_env: str = "FORCE_RERUN"):
    """Decorator making a pipeline stage idempotent and restartable.

    Skips the body when the done-marker exists and all declared outputs are
    present, unless FORCE_RERUN=1 (or FORCE_RERUN=<name>) is set.
    """
    outputs = tuple(outputs)

    def decorator(fn: Callable):
        @functools.wraps(fn)
        def wrapper(*args, **kwargs):
            log = get_logger(f"step.{name}")
            marker = CFG.get_path("data_interim") / f".done_{name}"
            force = os.environ.get(force_env, "")
            forced = force in ("1", "all", name)
            missing = [o for o in outputs if not (ROOT / o).exists()]
            if marker.exists() and not missing and not forced:
                log.info("SKIP %s (done-marker present, %d outputs verified)",
                         name, len(outputs))
                return None
            if missing and marker.exists():
                log.warning("Re-running %s: %d declared outputs missing (%s)",
                            name, len(missing), missing[:3])
            log.info("START %s", name)
            t0 = time.time()
            result = fn(*args, **kwargs)
            dt = time.time() - t0
            still_missing = [o for o in outputs if not (ROOT / o).exists()]
            if still_missing:
                raise RuntimeError(
                    f"step '{name}' finished but declared outputs missing: {still_missing}")
            atomic_write_text(marker, json.dumps(
                {"step": name, "seconds": round(dt, 2), "outputs": list(outputs),
                 **provenance()}, indent=2))
            log.info("DONE %s in %.1fs", name, dt)
            return result
        return wrapper
    return decorator


# --------------------------------------------------------------------------- #
# TCGA barcode handling
# --------------------------------------------------------------------------- #
def parse_tcga_barcode(bc: str) -> dict:
    """TCGA.18.3406.01 / TCGA-18-3406-01A-11R -> patient + sample-type fields."""
    s = str(bc).strip().upper().replace("-", ".")
    parts = s.split(".")
    patient = ".".join(parts[:3]) if len(parts) >= 3 else s
    sample_code = None
    if len(parts) >= 4:
        sample_code = "".join(ch for ch in parts[3] if ch.isdigit())[:2] or None
    return {"barcode": bc, "patient_id": patient, "sample_code": sample_code,
            "is_tumor": sample_code == "01", "is_normal": sample_code == "11"}


def tcga_patient(bc: str) -> str:
    return parse_tcga_barcode(bc)["patient_id"]


# --------------------------------------------------------------------------- #
# Leakage guards
# --------------------------------------------------------------------------- #
def assert_no_patient_overlap(a: Iterable[str], b: Iterable[str],
                              name_a: str = "A", name_b: str = "B") -> None:
    ov = set(a) & set(b)
    if ov:
        raise AssertionError(
            f"patient overlap between {name_a} and {name_b}: n={len(ov)} "
            f"e.g. {sorted(ov)[:5]}")


def assert_disjoint_folds(splits, groups) -> None:
    """Every train/test split must be disjoint at the group (patient) level."""
    groups = np.asarray(groups)
    for i, (tr, te) in enumerate(splits):
        ov = set(groups[tr]) & set(groups[te])
        if ov:
            raise AssertionError(
                f"fold {i}: {len(ov)} patients in both train and test")


__all__ = [
    "ROOT", "CFG", "Config", "load_config", "get_logger", "set_seed",
    "provenance", "atomic_write_text", "save_table", "save_parquet",
    "save_figure", "mm", "step", "load_processed", "parse_tcga_barcode", "tcga_patient",
    "assert_no_patient_overlap", "assert_disjoint_folds",
    "FoldSafePreprocessor", "cox_single",
]
