#!/usr/bin/env python3
"""Node 3A: view-balanced MOFA2 (mofapy2) fits over 10 seeds, Hungarian stability, leverage gate.

Inputs : workflow_state/01_export/*.tsv.gz (Node 1 export of 01_processed_omics.rds),
         workflow_state/00_cohort_manifest_tables/patients.tsv
Outputs: workflow_state/03_tmp/<design>_seed<s>.hdf5   (one model per seed; git-ignored)
         workflow_state/03_mofa2_fitted.hdf5            (best-ELBO model, primary design)
         outputs/node03/*.tsv, outputs/node03/node03a_summary.json

Designs
  union    : all N_union tumours (primary, as specified); missing views are NaN, which MOFA2
             handles by dropping the corresponding terms from the likelihood.
  complete : the three-omics complete cases (sensitivity; compared factor-by-factor with union).

Feature selection (per design, on the tumours of that design that carry the view)
  mRNA        : top 4,000 genes by MAD of log2(RSEM+1) among symbol-annotated genes.
  methylation : top 4,000 CpGs by MAD of M among gene-associated (promoter / gene body /
                UTR / first exon) or enhancer-annotated probes; only 3,371 of the 4,622 Node 1
                CpGs qualify, so all of them enter the model.
  miRNA       : all expressed precursors retained by Node 1 (324; fewer than the 350-500 asked
                for because only 324 pass the expression filter on the legacy platforms).

Leverage gate (Evaluator Gate 3, applied inside the optimiser loop)
  sample leverage  h_nk = z_nk^2 / sum_n z_nk^2; a factor fails if max_n h_nk > 0.90.
  batch leverage   eta^2 of z_k on a technical batch (tissue source site, 450k methylation plate
                   among methylated tumours, missing-view pattern); a factor fails if eta^2 > 0.90.
  If any factor fails, the offending sample's values are winsorised at the 0.5/99.5 % feature
  quantiles (sample leverage) and all seeds are refitted; at most three rounds.
"""
import json
import os
import shutil
import sys
import time
from concurrent.futures import ProcessPoolExecutor

os.environ.setdefault("OMP_NUM_THREADS", "1")
os.environ.setdefault("OPENBLAS_NUM_THREADS", "1")
os.environ.setdefault("MKL_NUM_THREADS", "1")

import h5py
import numpy as np
import pandas as pd
from scipy.optimize import linear_sum_assignment

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
EXP = os.path.join(ROOT, "workflow_state", "01_export")
TMP = os.path.join(ROOT, "workflow_state", "03_tmp")
OUT = os.path.join(ROOT, "outputs", "node03")
STATE = os.path.join(ROOT, "workflow_state", "03_mofa2_fitted.hdf5")
os.makedirs(TMP, exist_ok=True)
os.makedirs(OUT, exist_ok=True)

SEEDS = list(range(1, 11))
N_FACTORS = 15
DROP_R2 = 0.01
MAXITER = 5000
N_MRNA, N_METHY = 4000, 4000
STABLE_R = 0.85
LEVERAGE_MAX = 0.90
VIEWS = ["mRNA", "methylation", "miRNA"]


def read(name):
    return pd.read_csv(os.path.join(EXP, name + ".tsv.gz"), sep="\t", index_col=0)


def mad(df):
    med = df.median(axis=1)
    return (df.sub(med, axis=0)).abs().median(axis=1)


def load_inputs():
    pts = pd.read_csv(os.path.join(ROOT, "workflow_state", "00_cohort_manifest_tables", "patients.tsv"),
                      sep="\t", low_memory=False)
    pts = pts[pts["eligible"].astype(str) == "True"].set_index("participant")
    mrna = read("mrna_log2")
    ann_g = read("mrna_annotation")
    meth = read("methy_M")
    ann_m = read("methy_annotation")
    mir = read("mirna_log2")
    keep = set(ann_g.loc[ann_g["keep_sym"].astype(str) == "True", "symbol"])
    mrna = mrna.loc[[g for g in mrna.index if g in keep]]
    mrna = mrna[~mrna.index.duplicated()]
    gene_assoc = ann_m["genes"].notna() | (ann_m["Enhancer"].astype(str) == "True") | \
        (ann_m["promoter"].astype(str) == "True")
    meth = meth.loc[meth.index.intersection(ann_m.index[gene_assoc])]
    return pts, mrna, meth, mir, int(gene_assoc.sum())


def build_design(design, pts, mrna, meth, mir):
    samples = [s for s in pts.index if s in mrna.columns]
    if design == "complete":
        samples = [s for s in samples if s in meth.columns and s in mir.columns]
    views = {}
    g = mrna[samples]
    views["mRNA"] = g.loc[mad(g).sort_values(ascending=False).index[:N_MRNA]]
    m_cols = [s for s in samples if s in meth.columns]
    m = meth[m_cols]
    views["methylation"] = m.loc[mad(m).sort_values(ascending=False).index[:N_METHY]]
    r_cols = [s for s in samples if s in mir.columns]
    views["miRNA"] = mir[r_cols]
    mats = []
    for v in VIEWS:
        X = views[v].T.reindex(samples)            # samples x features, NaN for a missing view
        X = X - X.mean(axis=0)                     # feature centring (Gaussian likelihood)
        mats.append(X)
    return samples, mats


def winsorise(mats, sample_ids, flagged):
    out = []
    for X in mats:
        X = X.copy()
        lo, hi = X.quantile(0.005), X.quantile(0.995)
        for s in flagged:
            if s in X.index and X.loc[s].notna().any():
                X.loc[s] = X.loc[s].clip(lo, hi)
        out.append(X - X.mean(axis=0))
    return out


def model_stats(outfile):
    with h5py.File(outfile, "r") as f:
        elbo = f["training_stats/elbo"][()]
        n_iter = int(np.sum(~np.isnan(elbo)))
        elbo_final = float(elbo[~np.isnan(elbo)][-1])
        k = f["expectations/Z/tumours"].shape[0]
    return n_iter, elbo_final, k


def fit_one(args):
    design, seed, mats_np, sample_ids, feature_ids, outfile = args
    # Resumable: a seed whose model file is complete is not refitted (the container may restart).
    if os.path.exists(outfile):
        try:
            n_iter, elbo_final, k = model_stats(outfile)
            return dict(design=design, seed=seed, file=outfile, elbo=elbo_final, iterations=n_iter, factors=k,
                        seconds=float("nan"), converged=bool(n_iter < MAXITER))
        except (OSError, KeyError):
            os.remove(outfile)
    from mofapy2.run.entry_point import entry_point
    import io
    import contextlib
    buf = io.StringIO()
    t0 = time.time()
    tmpfile = outfile + ".partial"
    with contextlib.redirect_stdout(buf):
        ent = entry_point()
        ent.set_data_options(scale_views=True, center_groups=True, use_float32=False)
        ent.set_data_matrix([[m] for m in mats_np], likelihoods=["gaussian"] * 3, views_names=VIEWS,
                            groups_names=["tumours"], samples_names=[sample_ids],
                            features_names=feature_ids)
        ent.set_model_options(factors=N_FACTORS, spikeslab_weights=True, ard_weights=True,
                              spikeslab_factors=False, ard_factors=False)
        ent.set_train_options(iter=MAXITER, convergence_mode="slow", startELBO=1, freqELBO=1,
                              dropR2=DROP_R2, gpu_mode=False, seed=seed, verbose=False, quiet=True)
        ent.build()
        ent.run()
        ent.save(tmpfile, save_data=True, expectations=None)
    os.replace(tmpfile, outfile)
    n_iter, elbo_final, k = model_stats(outfile)
    return dict(design=design, seed=seed, file=outfile, elbo=elbo_final, iterations=n_iter,
                factors=k, seconds=round(time.time() - t0, 1),
                converged=bool(n_iter < MAXITER))


def read_model(path):
    with h5py.File(path, "r") as f:
        Z = f["expectations/Z/tumours"][()].T                       # samples x K
        W = {v: f["expectations/W/" + v][()].T for v in VIEWS}       # features x K
        r2 = np.vstack([f["variance_explained/r2_per_factor/tumours"][()]])  # views x K (percent)
        samples = [s.decode() for s in f["samples/tumours"][()]]
        feats = {v: [s.decode() for s in f["features/" + v][()]] for v in VIEWS}
    return Z, W, r2, samples, feats


def match(Za, Zb):
    """Hungarian matching of factors by |Pearson r| of scores; returns pairs and |r|."""
    ka, kb = Za.shape[1], Zb.shape[1]
    C = np.abs(np.corrcoef(Za.T, Zb.T)[:ka, ka:])
    C = np.nan_to_num(C)
    ia, ib = linear_sum_assignment(-C)
    signs = np.sign(np.corrcoef(Za.T, Zb.T)[:ka, ka:][ia, ib])
    return ia, ib, C[ia, ib], signs, C


def eta2(z, g):
    ok = pd.notna(g)
    z, g = np.asarray(z)[ok], np.asarray(g)[ok].astype(str)
    if len(np.unique(g)) < 2:
        return np.nan
    grand = z.mean()
    ssb = sum(((z[g == lv].mean() - grand) ** 2) * (g == lv).sum() for lv in np.unique(g))
    return float(ssb / ((z - grand) ** 2).sum())


def leverage_audit(Z, samples, pts):
    meta = pts.reindex(samples)
    missing = (meta["has_methy"].astype(int).astype(str) + meta["has_mirna"].astype(int).astype(str))
    # Platform equals the missing-view pattern here (methylation view all 450k; miRNA view all HiSeq or
    # unrecorded), so the batches are site, 450k plate (among methylated tumours) and missing pattern.
    plate = meta["methy450_plate"].where(meta["has_methy"].astype(int) == 1)
    batches = {"tissue_source_site": meta["tss"].astype(str),
               "methylation_450k_plate": plate,
               "missing_view_pattern": missing}
    rows = []
    for k in range(Z.shape[1]):
        z = Z[:, k]
        h = z ** 2 / np.sum(z ** 2)
        row = dict(factor=k + 1, max_sample_leverage=float(h.max()), top_sample=samples[int(h.argmax())],
                   top5_leverage=float(np.sort(h)[-5:].sum()))
        for b, g in batches.items():
            row["eta2_" + b] = eta2(z, g.values)
        rows.append(row)
    lev = pd.DataFrame(rows)
    eta_cols = [c for c in lev.columns if c.startswith("eta2_")]
    lev["max_batch_eta2"] = lev[eta_cols].max(axis=1)
    lev["fails"] = (lev["max_sample_leverage"] > LEVERAGE_MAX) | (lev["max_batch_eta2"] > LEVERAGE_MAX)
    return lev


def run_design(design, pts, mrna, meth, mir, workers):
    samples, mats = build_design(design, pts, mrna, meth, mir)
    feats = [list(m.columns) for m in mats]
    rounds, flagged = [], []
    for rnd in range(1, 4):
        if flagged:
            mats = winsorise(mats, samples, flagged)
        jobs = [(design, s, [m.values.astype(float) for m in mats], samples, feats,
                 os.path.join(TMP, f"{design}_r{rnd}_seed{s}.hdf5")) for s in SEEDS]
        with ProcessPoolExecutor(max_workers=workers) as ex:
            runs = list(ex.map(fit_one, jobs))
        runs = pd.DataFrame(runs)
        runs["round"] = rnd
        best = runs.loc[runs["elbo"].idxmax()]
        Z, W, r2, smp, _ = read_model(best["file"])
        lev = leverage_audit(Z, smp, pts)
        lev["round"] = rnd
        rounds.append((runs, lev))
        new_flags = sorted(set(lev.loc[lev["max_sample_leverage"] > LEVERAGE_MAX, "top_sample"]) - set(flagged))
        print(f"[{design}] round {rnd}: best seed {best['seed']} ELBO {best['elbo']:.1f}, "
              f"K={best['factors']}, failing factors={int(lev['fails'].sum())}", flush=True)
        if not lev["fails"].any() or not new_flags:
            break
        flagged += new_flags
    runs = pd.concat([r for r, _ in rounds])
    levs = pd.concat([l for _, l in rounds])
    return samples, mats, runs, levs, flagged


def stability(runs_final, design):
    best = runs_final.loc[runs_final["elbo"].idxmax()]
    Zb, *_ = read_model(best["file"])
    rows, mats = [], {}
    for _, r in runs_final.iterrows():
        Zs, *_ = read_model(r["file"])
        ia, ib, rr, sg, C = match(Zb, Zs)
        for a, b, v, s in zip(ia, ib, rr, sg):
            rows.append(dict(design=design, seed=int(r["seed"]), best_factor=a + 1, matched_factor=b + 1,
                             abs_r=float(v), sign=int(s)))
    st = pd.DataFrame(rows)
    st = st[st["seed"] != int(best["seed"])]
    K = Zb.shape[1]
    summ = []
    for k in range(1, K + 1):
        s = st[st["best_factor"] == k]
        n_found = len(s)
        summ.append(dict(design=design, factor=k, seeds_compared=len(SEEDS) - 1, seeds_matched=n_found,
                         min_abs_r=float(s["abs_r"].min()) if n_found else 0.0,
                         median_abs_r=float(s["abs_r"].median()) if n_found else 0.0,
                         n_above=int((s["abs_r"] > STABLE_R).sum())))
    summ = pd.DataFrame(summ)
    summ["reproducible"] = summ["n_above"] == summ["seeds_compared"]
    summ["partially_reproducible"] = (~summ["reproducible"]) & (summ["n_above"] >= 7)
    # Pairwise seed-by-seed mean matched |r| (all pairs, for the heatmap).
    files = list(runs_final.sort_values("seed")["file"])
    Zs = [read_model(f)[0] for f in files]
    P = np.zeros((len(files), len(files)))
    for i in range(len(files)):
        for j in range(len(files)):
            _, _, rr, _, _ = match(Zs[i], Zs[j])
            P[i, j] = rr.mean()
    pair = pd.DataFrame(P, index=sorted(runs_final["seed"]), columns=sorted(runs_final["seed"]))
    return best, st, summ, pair


def main():
    workers = int(sys.argv[1]) if len(sys.argv) > 1 else 4
    pts, mrna, meth, mir, n_meth_candidates = load_inputs()
    summary = {"seeds": SEEDS, "num_factors": N_FACTORS, "drop_factor_threshold": DROP_R2,
               "convergence_mode": "slow", "maxiter": MAXITER, "scale_views": True,
               "likelihoods": "gaussian x3", "methylation_gene_associated_candidates": n_meth_candidates,
               "designs": {}}
    results = {}
    for design in ["union", "complete"]:
        samples, mats, runs, levs, flagged = run_design(design, pts, mrna, meth, mir, workers)
        final_round = runs["round"].max()
        rf = runs[runs["round"] == final_round].copy()
        best, st, summ, pair = stability(rf, design)
        runs.to_csv(os.path.join(OUT, f"mofa_runs_{design}.tsv"), sep="\t", index=False)
        levs.to_csv(os.path.join(OUT, f"mofa_leverage_{design}.tsv"), sep="\t", index=False)
        st.to_csv(os.path.join(OUT, f"mofa_stability_pairs_{design}.tsv"), sep="\t", index=False)
        summ.to_csv(os.path.join(OUT, f"mofa_stability_{design}.tsv"), sep="\t", index=False)
        pair.to_csv(os.path.join(OUT, f"mofa_seed_similarity_{design}.tsv"), sep="\t")
        Z, W, r2, smp, fts = read_model(best["file"])
        K = Z.shape[1]
        cols = [f"Factor{k}" for k in range(1, K + 1)]
        pd.DataFrame(Z, index=smp, columns=cols).to_csv(os.path.join(OUT, f"mofa_Z_{design}.tsv"), sep="\t")
        for v in VIEWS:
            pd.DataFrame(W[v], index=fts[v], columns=cols).to_csv(
                os.path.join(OUT, f"mofa_W_{design}_{v}.tsv.gz"), sep="\t", compression="gzip")
        pd.DataFrame(r2, index=VIEWS, columns=cols).to_csv(os.path.join(OUT, f"mofa_r2_{design}.tsv"), sep="\t")
        with h5py.File(best["file"], "r") as f:
            r2tot = {v: float(x) for v, x in zip(VIEWS, f["variance_explained/r2_total/tumours"][()])}
        n_view = {v: int(m.notna().any(axis=1).sum()) for v, m in zip(VIEWS, mats)}
        summary["designs"][design] = {
            "n_samples": len(samples), "n_samples_per_view": n_view,
            "n_features": {v: int(m.shape[1]) for v, m in zip(VIEWS, mats)},
            "best_seed": int(best["seed"]), "best_elbo": float(best["elbo"]), "factors": int(K),
            "factors_per_seed": {int(s): int(k) for s, k in zip(rf["seed"], rf["factors"])},
            "elbo_per_seed": {int(s): float(e) for s, e in zip(rf["seed"], rf["elbo"])},
            "iterations_per_seed": {int(s): int(i) for s, i in zip(rf["seed"], rf["iterations"])},
            "all_converged": bool(rf["converged"].all()),
            "r2_total": r2tot, "optimiser_rounds": int(final_round), "winsorised_samples": flagged,
            "n_reproducible": int(summ["reproducible"].sum()),
            "n_partially_reproducible": int(summ["partially_reproducible"].sum()),
            "leverage_fail_final": int(levs[levs["round"] == final_round]["fails"].sum()),
        }
        results[design] = best
    shutil.copyfile(results["union"]["file"], STATE)
    shutil.copyfile(results["complete"]["file"], os.path.join(TMP, "complete_best.hdf5"))
    # Union versus complete-case factors (Hungarian on the shared samples).
    Zu, _, _, su, _ = read_model(STATE)
    Zc, _, _, sc, _ = read_model(os.path.join(TMP, "complete_best.hdf5"))
    shared = [s for s in su if s in set(sc)]
    iu = [su.index(s) for s in shared]
    ic = [sc.index(s) for s in shared]
    ia, ib, rr, sg, C = match(Zu[iu], Zc[ic])
    uc = pd.DataFrame(dict(union_factor=ia + 1, complete_factor=ib + 1, abs_r=rr, sign=sg))
    uc.to_csv(os.path.join(OUT, "mofa_union_vs_complete.tsv"), sep="\t", index=False)
    pd.DataFrame(C, index=[f"U{k}" for k in range(1, Zu.shape[1] + 1)],
                 columns=[f"C{k}" for k in range(1, Zc.shape[1] + 1)]).to_csv(
        os.path.join(OUT, "mofa_union_vs_complete_matrix.tsv"), sep="\t")
    summary["union_vs_complete_shared_samples"] = len(shared)
    with open(os.path.join(OUT, "node03a_summary.json"), "w") as f:
        json.dump(summary, f, indent=2)
    print(json.dumps(summary, indent=2))


if __name__ == "__main__":
    main()
