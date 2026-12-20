"""Historical six-panel NRF2-status benchmark.
a, AUROC, and b, average precision across 25 outer folds with mean and SD.
c and d, ROC and precision–recall for each person's mean out-of-fold score.
e, paired AUROC differences against RNA elastic net with corrected 95% CIs.
f, probabilities below 0.01, between 0.01 and 0.99 inclusive and above 0.99.
Inputs: bench_eval/benchmark_fold_metrics.tsv, benchmark_metrics.tsv, benchmark_predictions.tsv.
Usage: python fig_nrf2_benchmark.py <bench_eval_dir> <out_dir>"""
import re, sys, os
import numpy as np, pandas as pd, matplotlib as mpl
mpl.use("Agg")
import matplotlib.pyplot as plt
from sklearn.metrics import roc_curve, precision_recall_curve, average_precision_score
from lusc.figstyle import apply_style, OI, GREY, LIGHT

E, OD = sys.argv[1:3]
apply_style(sizes=(8, 7, 6))
F = pd.read_csv(os.path.join(E, "benchmark_fold_metrics.tsv"), sep="\t")
S = pd.read_csv(os.path.join(E, "benchmark_metrics.tsv"), sep="\t", index_col=0)
TSN = next(m for m in S.index if m.startswith("Target score"))   # v7: gene count comes from s27
P = pd.read_csv(os.path.join(E, "benchmark_predictions.tsv"), sep="\t")
P = P[~P.model.str.endswith(" single")]; F = F[~F.model.str.endswith(" single")]
ORDER = ["Elastic net (3 views)", "Elastic net (RNA)", "Elastic net (methylation)", "Elastic net (microRNA)",
         "MOGONET (3 views)", "GCN (RNA)", "GCN (methylation)", "GCN (microRNA)", TSN, "Subtype only"]
ORDER = [m for m in ORDER if m in S.index]
COL = {m: (OI["blue"] if m.startswith("Elastic") else OI["vermillion"] if m.startswith(("MOGONET", "GCN")) else OI["green"] if m.startswith("Target") else GREY) for m in ORDER}
prev = P.groupby("patient").y.first().mean()
fig = plt.figure(figsize=(7.2, 8.6))
gs0 = fig.add_gridspec(3, 1, height_ratios=[1, 0.78, 0.82], hspace=0.48)
gt = gs0[0].subgridspec(1, 2, wspace=0.12); gm = gs0[1].subgridspec(1, 2, wspace=0.45); gb = gs0[2].subgridspec(1, 2, width_ratios=[1.0, 0.8], wspace=0.75)
rng = np.random.default_rng(1)
def strip(ax, metric, ref=None, labels=True):
    for i, m in enumerate(ORDER):
        v = F.loc[F.model == m, metric].values; y = i + rng.uniform(-0.17, 0.17, len(v))
        ax.scatter(v, y, s=5, color=COL[m], alpha=0.45, lw=0)
        mu, sd = v.mean(), v.std(ddof=1)
        ax.plot([mu - sd, mu + sd], [i, i], color="k", lw=0.9); ax.plot([mu, mu], [i - 0.3, i + 0.3], color="k", lw=1.4)
        ax.text(1.005, i, f"{mu:.3f}", transform=ax.get_yaxis_transform(), va="center", fontsize=5.8)
    ax.set_yticks(range(len(ORDER))); ax.set_ylim(len(ORDER) - 0.5, -0.5)
    ax.set_yticklabels(ORDER if labels else [])
    if labels:
        for t in ax.get_yticklabels():
            if "3 views" in t.get_text(): t.set_fontweight("bold")
    for k in (3.5, 7.5): ax.axhline(k, color=LIGHT, lw=0.6)
    if ref is not None: ax.axvline(ref, color=GREY, lw=0.7, ls="--")
    ax.set_xlabel(f"{metric} per test set (25)")
ax = fig.add_subplot(gt[0, 0]); strip(ax, "AUROC", 0.5); ax.set_xlim(0.45, 1.0); ax.set_title("a", loc="left", fontweight="bold", x=-0.62)
ax.text(0.5, 1.02, "Discrimination", transform=ax.transAxes, ha="center", fontsize=7)
ax = fig.add_subplot(gt[0, 1]); strip(ax, "AUPRC", prev, labels=False); ax.set_xlim(0.2, 1.0)
ax.text(prev + 0.01, -0.35, f"prevalence {prev:.2f}", fontsize=5.5, color=GREY, va="center")
ax.set_title("b", loc="left", fontweight="bold", x=-0.06); ax.text(0.5, 1.02, "Precision-recall", transform=ax.transAxes, ha="center", fontsize=7)
# c ROC and d precision-recall of mean OOF probability
CURVES = (("Elastic net (3 views)", "-"), ("Elastic net (RNA)", "--"), ("MOGONET (3 views)", "-"), ("GCN (RNA)", "--"), (TSN, "-"), ("Subtype only", "-"))
axc = fig.add_subplot(gm[0]); axd = fig.add_subplot(gm[1])
for m, ls in CURVES:
    if m not in ORDER: continue
    q = P[P.model == m].groupby("patient").agg(y=("y", "first"), p=("p", "mean"))
    fpr, tpr, _ = roc_curve(q.y, q.p); axc.plot(fpr, tpr, color=COL[m], ls=ls, lw=1.1, label=f"{m} ({S.loc[m, 'AUROC_pooled']:.3f})")
    pr, rc, _ = precision_recall_curve(q.y, q.p); axd.plot(rc, pr, color=COL[m], ls=ls, lw=1.1, label=f"{m} ({average_precision_score(q.y, q.p):.3f})")
axc.plot([0, 1], [0, 1], color=LIGHT, lw=0.6); axd.axhline(prev, color=LIGHT, lw=0.6)
axc.set_xlabel("False-positive rate"); axc.set_ylabel("True-positive rate"); axd.set_xlabel("Recall"); axd.set_ylabel("Precision"); axd.set_ylim(0, 1.02)
axc.legend(frameon=False, fontsize=5.2, loc="lower right", handlelength=1.8)
axc.set_title("c", loc="left", fontweight="bold", x=-0.2); axc.text(0.5, 1.02, "ROC, mean out-of-fold probability", transform=axc.transAxes, ha="center", fontsize=7)
axd.set_title("d", loc="left", fontweight="bold", x=-0.2); axd.text(0.5, 1.02, "Precision-recall, mean out-of-fold probability", transform=axd.transAxes, ha="center", fontsize=7)
# e paired difference vs EN RNA
ax = fig.add_subplot(gb[0, 0]); M = [m for m in ORDER if m != "Elastic net (RNA)" and pd.notna(S.loc[m].get("dAUROC_vs_ENrna"))]
for i, m in enumerate(M):
    d, lo, hi, p = S.loc[m, ["dAUROC_vs_ENrna", "dAUROC_lo", "dAUROC_hi", "pAUROC_vs_ENrna"]]
    ax.errorbar(d, i, xerr=[[d - lo], [hi - d]], fmt="o", ms=3.5, color=COL[m], lw=0.9)
    ax.text(1.005, i, f"p={p:.2g}" if p >= 1e-3 else "p<0.001", transform=ax.get_yaxis_transform(), va="center", fontsize=5.8)
ax.axvline(0, color=GREY, lw=0.7, ls="--"); ax.set_yticks(range(len(M))); ax.set_yticklabels(M); ax.set_ylim(len(M) - 0.5, -0.5)
for t in ax.get_yticklabels():
    if "3 views" in t.get_text(): t.set_fontweight("bold")
ax.set_xlabel("AUROC difference to RNA elastic net\n(corrected 95% CI)")
ax.set_title("e", loc="left", fontweight="bold", x=-0.75)
# f saturation of test-set probabilities
ax = fig.add_subplot(gb[0, 1])
MS = [m for m in ("Elastic net (3 views)", "Elastic net (RNA)", TSN, "MOGONET (3 views)", "GCN (RNA)", "GCN (methylation)", "GCN (microRNA)") if m in ORDER]
for i, m in enumerate(MS):
    pm = P[P.model == m].p; lo, hi = 100 * (pm < 0.01).mean(), 100 * (pm > 0.99).mean(); mid = 100 - lo - hi
    ax.barh(i, lo, color=GREY, height=0.7); ax.barh(i, mid, left=lo, color=LIGHT, height=0.7); ax.barh(i, hi, left=lo + mid, color="k", height=0.7)
    ax.text(101, i, f"{lo + hi:.0f}%", va="center", fontsize=5.8)
ax.set_yticks(range(len(MS))); ax.set_yticklabels([re.sub(r" \(\d+ genes\)", "", m) for m in MS], fontsize=6); ax.set_ylim(len(MS) - 0.5, -0.5)
for t in ax.get_yticklabels():
    t.set_color(COL[[m for m in MS if m.startswith(t.get_text())][0]])
ax.set_xlim(0, 100); ax.set_xlabel("Test-set predictions (%)")
from matplotlib.patches import Patch
ax.legend(handles=[Patch(color=GREY, label="p < 0.01"), Patch(color=LIGHT, label="0.01-0.99"), Patch(color="k", label="p > 0.99")],
          frameon=False, fontsize=5.4, ncol=3, loc="lower center", bbox_to_anchor=(0.45, 1.0), handlelength=1.0, columnspacing=0.8)
ax.set_title("f", loc="left", fontweight="bold", x=-0.62, y=1.06)
for a in fig.axes:
    for s_ in ("top", "right"): a.spines[s_].set_visible(False)
for ext in ("pdf", "png"): fig.savefig(os.path.join(OD, f"fig_nrf2_benchmark.{ext}"), dpi=600, bbox_inches="tight")
print("saved")
