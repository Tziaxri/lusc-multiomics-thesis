# Historical v7 replay only. For new analyses use workflow/v116/survival.R for matched diagnostics.
"""Stage 42 (code v7) - proportional-hazards diagnostics of the thesis Cox models (robustness analysis; appendix figure).

Builds the aligned input table (tcga.tsv + participant barcode + NRF2 alteration + 19-gene target score), runs the
statistics in workflow/R/s42_ph_tests.R (survival::cox.zph, Grambsch & Therneau 1994) and draws figA_ph_diagnostics.
Usage: python s42_ph_diagnostics.py <verification_dir> <patients_tsv> <nrf2_labels.tsv> <nrf2_target_score.tsv> <out_dir> <fig_dir> [Rscript]
"""
import sys, os, json, subprocess
import numpy as np, pandas as pd
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../src"))
from lusc.robustness import thesis_table

V, PTS, LAB, TS, O, FD = sys.argv[1:7]; RSCRIPT = sys.argv[7] if len(sys.argv) > 7 else "Rscript"
os.makedirs(O, exist_ok=True); os.makedirs(FD, exist_ok=True)
T = thesis_table(V, PTS, LAB, TS).rename(columns={"nrf2": "nrf2_altered", "nrf2_score": "nrf2score"})
aligned = os.path.join(O, "tcga_aligned.tsv"); T.reset_index().to_csv(aligned, sep="\t", index=False)
R = os.path.join(os.path.dirname(os.path.abspath(__file__)), "../R/s42_ph_tests.R")
subprocess.run([RSCRIPT, R, aligned, O], check=True)
ph = pd.read_csv(os.path.join(O, "ph_factor_tests.tsv"), sep="\t"); st = pd.read_csv(os.path.join(O, "ph_stage_stratified.tsv"), sep="\t")
cl = pd.read_csv(os.path.join(O, "ph_clinical_nrf2.tsv"), sep="\t"); ts = pd.read_csv(os.path.join(O, "ph_timesplit_F12_PFI.tsv"), sep="\t")
sch = pd.read_csv(os.path.join(O, "schoenfeld_examples.tsv"), sep="\t"); hr = pd.read_csv(os.path.join(O, "cox_clinical_nrf2_hr.tsv"), sep="\t")
os_ = ph[ph.endpoint == "OS"]; pf = ph[ph.endpoint == "PFI"]
KEY = {"os_n": int(os_.n.iloc[0]), "os_events": int(os_.events.iloc[0]), "pfi_n": int(pf.n.iloc[0]), "pfi_events": int(pf.events.iloc[0]),
       "os_zph_score_min": float(os_.zph_score_km.min()), "os_zph_global_min": float(os_.zph_global_km.min()),
       "os_nonlin_p_min": float(os_.nonlin_p.min()), "os_max_dfbetas": float(os_.max_abs_dfbetas.max()),
       "pfi_zph_stage_min": float(pf.zph_stage.min()), "pfi_zph_stage_max": float(pf.zph_stage.max()),
       "pfi_stagestrat_zph_global_min": float(st[st.endpoint == "PFI"].zph_global_strat.min()),
       "pfi_F7_hr_stagestrat": float(st[(st.endpoint == "PFI") & (st.factor == "Factor7")].hr_stagestrat.iloc[0]),
       "pfi_F7_fdr_stagestrat": float(st[(st.endpoint == "PFI") & (st.factor == "Factor7")].fdr_stagestrat.iloc[0]),
       "pfi_F12_hr_early": float(ts.hr.iloc[0]), "pfi_F12_hr_late": float(ts.hr.iloc[1]),
       "clin_os_n": int(cl[(cl.endpoint == "OS") & (cl.model == "clinical")].n.iloc[0]),
       "clin_os_events": int(cl[(cl.endpoint == "OS") & (cl.model == "clinical")].events.iloc[0]),
       "clin_os_zph_pack20": float(cl[(cl.endpoint == "OS") & (cl.model == "clinical") & (cl.term == "pack20")].zph_p.iloc[0]),
       "nrf2_term_zph_min": float(cl[cl.model.str.startswith("nrf2") & (cl.term == "v")].zph_p.min()),
       "nrf2_models_stage_term_zph_min_PFI": float(cl[cl.model.str.startswith("nrf2") & (cl.term == "stage3") & (cl.endpoint == "PFI")].zph_p.min())}
json.dump(KEY, open(os.path.join(O, "key_numbers.json"), "w"), indent=1)

import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from matplotlib.ticker import NullFormatter, FixedLocator
from lusc.figstyle import apply_style, OI, GREY, LIGHT, W2, MM, TICK
apply_style()
fig = plt.figure(figsize=(W2, 120 * MM))
gs = GridSpec(2, 3, figure=fig, width_ratios=[1.25, 1, 1], hspace=0.6, wspace=0.55, left=0.08, right=0.97, top=0.93, bottom=0.09)
def letter(ax, s, dx=0.06):
    b = ax.get_position(); fig.text(b.x0 - dx, b.y1 + 0.03, s, fontsize=10, fontweight="bold", va="bottom", ha="left")
# a  heatmap of Schoenfeld p-values (-log10) per term, OS and PFI
ax = fig.add_subplot(gs[:, 0])
cols = [("zph_score_km", "Factor"), ("zph_age", "Age"), ("zph_male", "Sex"), ("zph_stage", "Stage"), ("zph_purity", "Purity"), ("zph_global_km", "Global")]
F = [f"Factor{i}" for i in range(1, 14)]
M = np.vstack([np.hstack([-np.log10(ph[(ph.endpoint == ep) & (ph.factor == f)][[c for c, _ in cols]].values[0]) for ep in ["OS", "PFI"]]) for f in F])
im = ax.imshow(M, cmap="Greys", vmin=0, vmax=2.5, aspect="auto")
raw = np.vstack([np.hstack([ph[(ph.endpoint == ep) & (ph.factor == f)][[c for c, _ in cols]].values[0] for ep in ["OS", "PFI"]]) for f in F])
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        if raw[i, j] < 0.05: ax.text(j, i, "\u2022", ha="center", va="center", color="white" if M[i, j] > 1.6 else OI["vermillion"], fontsize=8)
ax.axvline(len(cols) - 0.5, color="white", lw=2.5)
ax.set_xticks(range(2 * len(cols))); ax.set_xticklabels([l for _ in range(2) for _, l in cols], rotation=90, fontsize=TICK)
ax.set_yticks(range(13)); ax.set_yticklabels([f"F{i}" for i in range(1, 14)], fontsize=TICK); ax.tick_params(length=0)
ax.text(2.5, -0.85, f"OS ({KEY['os_events']}/{KEY['os_n']})", ha="center", fontsize=TICK + 0.5)
ax.text(8.5, -0.85, f"PFI ({KEY['pfi_events']}/{KEY['pfi_n']})", ha="center", fontsize=TICK + 0.5)
cb = fig.colorbar(im, ax=ax, fraction=0.04, pad=0.03, ticks=[0, 1, 2]); cb.set_label("\u2212log\u2081\u2080 Schoenfeld p (\u2022 p < 0.05)", fontsize=TICK, rotation=270, labelpad=9); cb.ax.tick_params(labelsize=TICK)
ax.set_title("PH tests per model term", loc="left", pad=22); letter(ax, "a", 0.065)
# b  PFI: unstratified vs stage-stratified HR per factor
ax = fig.add_subplot(gs[0, 1:])
sp = st[st.endpoint == "PFI"].set_index("factor").loc[F]
x = np.arange(13)
ax.axhline(1, color=GREY, lw=0.6, ls=":")
ax.plot(x - 0.15, sp.hr_adj, "o", color=GREY, ms=3.6, label="stage as covariate")
ax.plot(x + 0.15, sp.hr_stagestrat, "o", color=OI["blue"], ms=3.6, label="stage-stratified")
for i in range(13):
    ax.plot([i - 0.15, i + 0.15], [sp.hr_adj.iloc[i], sp.hr_stagestrat.iloc[i]], color=LIGHT, lw=0.8, zorder=0)
    if sp.fdr_stagestrat.iloc[i] < 0.05: ax.text(i + 0.15, sp.hr_stagestrat.iloc[i] * 1.03, "*", ha="center", va="bottom", fontsize=9, color=OI["blue"])
ax.set_yscale("log"); ax.yaxis.set_major_locator(FixedLocator([0.7, 0.85, 1, 1.2, 1.4])); ax.set_yticklabels(["0.7", "0.85", "1", "1.2", "1.4"]); ax.yaxis.set_minor_formatter(NullFormatter())
ax.set_xticks(x); ax.set_xticklabels([f"F{i}" for i in range(1, 14)], fontsize=TICK); ax.set_ylabel("PFI hazard ratio per SD")
ax.legend(loc="upper left", frameon=False, fontsize=TICK, ncol=2)
for s_ in ["top", "right"]: ax.spines[s_].set_visible(False)
ax.set_title(f"PFI: stage violates PH; stratifying leaves HRs unchanged (* FDR < 0.05)", loc="left"); letter(ax, "b", 0.06)
# c, d  scaled Schoenfeld residuals
for k, (pn, colr) in enumerate([("pack-years (clinical OS)", OI["vermillion"]), ("stage III-IV (PFI, F1 model)", OI["blue"])]):
    ax = fig.add_subplot(gs[1, 1 + k]); s_ = sch[sch.panel == pn].sort_values("time")
    ax.scatter(s_.time, s_.beta_t, s=4, color=LIGHT, edgecolors="none")
    lo = pd.Series(s_.beta_t.values, index=s_.time.values).rolling(max(9, len(s_) // 6), center=True, min_periods=5).mean()
    ax.plot(lo.index, lo.values, color=colr, lw=1.4); ax.axhline(s_.beta.iloc[0], color=GREY, lw=0.7, ls="--")
    ax.set_ylim(np.nanpercentile(s_.beta_t, 2), np.nanpercentile(s_.beta_t, 98)); ax.set_xlabel("Months"); ax.set_ylabel("\u03b2(t)")
    pz = KEY["clin_os_zph_pack20"] if k == 0 else KEY["pfi_zph_stage_min"]
    ax.set_title(("Pack-years, clinical OS model" if k == 0 else "Stage III\u2013IV, PFI model") + f"\nSchoenfeld p = {pz:.3f}" + ("" if k == 0 else " (lowest of 13)"), loc="left")
    for sp_ in ["top", "right"]: ax.spines[sp_].set_visible(False)
    letter(ax, "cd"[k], 0.06)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FD, f"figA_ph_diagnostics.{ext}"), dpi=600)
print(json.dumps({k: (round(v, 4) if isinstance(v, float) else v) for k, v in KEY.items()}, indent=0))
