# Historical v7 replay only. For new analyses use workflow/v116/survival.py for harmonised endpoints.
"""Stage 41 (code v7) - survival endpoints and causes of death (robustness / sensitivity analysis).

Thesis v11.x analysed overall survival (OS) only. The TCGA Pan-Cancer Clinical Data Resource (CDR; Liu et al., Cell 2018)
recommends PFI, DSS and DFI as well as OS for LUSC because many deaths in this older, smoking cohort are not from cancer.
This stage re-asks the thesis survival questions on the CDR endpoints. It is a sensitivity analysis, not a new primary test.
  1. Endpoint summary (n, events, Kaplan-Meier median, 3- and 5-year survival; reverse-KM median follow-up).
  2. Deaths by cause: cancer (OS = 1, DSS = 1), other cause (OS = 1, DSS = 0), unknown (OS = 1, DSS missing),
     overall and by period (<= 24 vs > 24 months).
  3. Cause-specific Cox models (cancer vs other-cause death; unknown-cause deaths excluded): age/10, sex, stage, pack-years/20.
  4. Factor (per SD), NRF2 alteration, NRF2 19-gene target score (per SD) and subtype (vs basal) on OS, DSS and PFI,
     adjusted for age/10, sex, stage and ESTIMATE purity; PFI stratified by stage (stage violates PH for PFI, see s42).
     BH-FDR across the 13 factors within each endpoint.
  5. Confounding checks: F5, F6, F7, F9 additionally adjusted for subtype and/or sample era (diagnosis year, prospective collection).
Outputs: tables in <out>/, figure fig_survival_endpoints.{pdf,png} in <figdir>/.
Usage: python s41_survival_endpoints.py <verification_dir> <patients_tsv> <nrf2_labels.tsv> <nrf2_target_score.tsv>
                                        <TCGA-CDR.xlsx> <clinical_matrix> <out_dir> <fig_dir>
"""
import sys, os, json
import numpy as np, pandas as pd
import statsmodels.api as sm
from lifelines import CoxPHFitter, KaplanMeierFitter, AalenJohansenFitter
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../src"))
from lusc.robustness import thesis_table, cox_covariates, zscore, cdr_endpoints, clinical_matrix, curated_clinical, FACTORS

V, PTS, LAB, TS, CDR, CLIN, O, FD = sys.argv[1:9]
os.makedirs(O, exist_ok=True); os.makedirs(FD, exist_ok=True)
T = thesis_table(V, PTS, LAB, TS); B = cox_covariates(T); E = cdr_endpoints(CDR, T.index)
K = curated_clinical(clinical_matrix(CLIN, T.index), T)

# 1. endpoint summary
kmr = KaplanMeierFitter().fit(E.OS_m.dropna(), 1 - E.OS[E.OS_m.notna()])
rows = []
for e in ["OS", "DSS", "DFI", "PFI"]:
    m = E[e].notna() & E[e + "_m"].notna() & (E[e + "_m"] > 0)
    km = KaplanMeierFitter().fit(E.loc[m, e + "_m"], E.loc[m, e])
    rows.append(dict(endpoint=e, n=int(m.sum()), events=int(E.loc[m, e].sum()), event_rate=E.loc[m, e].mean(),
                     median_months=km.median_survival_time_, surv_3y=float(km.predict(36)), surv_5y=float(km.predict(60))))
EP = pd.DataFrame(rows); EP.to_csv(os.path.join(O, "endpoint_summary.tsv"), sep="\t", index=False)

# 2. deaths by cause
D = E[E.OS == 1].copy(); D["period"] = np.where(D.OS_m > 24, ">24 mo", "<=24 mo")
CT = pd.crosstab(D.period, D.cause).reindex(columns=["cancer", "other", "unknown"], fill_value=0)
CT.loc["all"] = CT.sum(); CT["share_other_of_known"] = CT.other / (CT.other + CT.cancer)
CT.to_csv(os.path.join(O, "deaths_by_cause.tsv"), sep="\t")

# 3. cause-specific hazards
cs = E[(E.OS_m > 0) & ~((E.OS == 1) & E.DSS.isna())].copy()
cs["cancer"] = ((cs.OS == 1) & (cs.DSS == 1)).astype(int); cs["other"] = ((cs.OS == 1) & (cs.DSS == 0)).astype(int)
csr = []
for outc in ["cancer", "other"]:
    d = cs[["OS_m", outc]].join(B[["age10", "male", "st2", "st34", "pack20"]]).dropna()
    c = CoxPHFitter().fit(d, "OS_m", outc)
    for v in ["age10", "male", "st2", "st34", "pack20"]:
        ci = np.exp(c.confidence_intervals_.loc[v])
        csr.append(dict(outcome=f"{outc} death", term=v, n=len(d), events=int(d[outc].sum()), HR=c.hazard_ratios_[v],
                        lo=ci.iloc[0], hi=ci.iloc[1], p=c.summary.loc[v, "p"]))
CSR = pd.DataFrame(csr); CSR.to_csv(os.path.join(O, "cause_specific_hazards.tsv"), sep="\t", index=False)

# 4. factors, NRF2 and subtype across endpoints
ENDS = {"OS": ("OS_m", "OS", False), "DSS": ("DSS_m", "DSS", False), "PFI": ("PFI_m", "PFI", True)}
preds = {f"F{i}": zscore(T[f"Factor{i}"]) for i in range(1, 14)}
preds["NRF2 altered"] = T.nrf2; preds["NRF2 target score"] = zscore(T.nrf2_score)
sub = pd.get_dummies(T.subtype, prefix="sub").astype(float)
for s_ in ["primitive", "secretory", "classical"]:
    preds[f"Subtype {s_} vs basal"] = None

def fit(ep, x, extra=None, term="x"):
    tc, ec, strat = ENDS[ep]
    d = E[[tc, ec]].join(B[["age10", "male", "st2", "st34", "pur", "stage3"]])
    if x is not None: d["x"] = x
    if extra is not None: d = d.join(extra)
    d = d[d[tc] > 0].dropna()
    if strat: c = CoxPHFitter().fit(d.drop(columns=["st2", "st34"]), tc, ec, strata=["stage3"])
    else: c = CoxPHFitter().fit(d.drop(columns=["stage3"]), tc, ec)
    ci = np.exp(c.confidence_intervals_.loc[term])
    return dict(n=len(d), events=int(d[ec].sum()), HR=c.hazard_ratios_[term], lo=ci.iloc[0], hi=ci.iloc[1], p=c.summary.loc[term, "p"])

alt = []
for ep in ENDS:
    for pn, pv in preds.items():
        if pn.startswith("Subtype"):
            r = fit(ep, None, sub[["sub_classical", "sub_primitive", "sub_secretory"]], term="sub_" + pn.split()[1])
        else:
            r = fit(ep, pv)
        alt.append(dict(endpoint=ep, predictor=pn, **r))
ALT = pd.DataFrame(alt); ALT["fdr_factors"] = np.nan
for ep in ENDS:
    m = (ALT.endpoint == ep) & ALT.predictor.str.match(r"^F\d+$")
    ALT.loc[m, "fdr_factors"] = sm.stats.multipletests(ALT.loc[m, "p"], method="fdr_bh")[1]
ALT.to_csv(os.path.join(O, "survival_by_endpoint.tsv"), sep="\t", index=False)

# 5. confounding checks
era = pd.DataFrame({"dxyear": (K["Diagnosis year"] - 2009) / 5, "prosp": K["Prospective collection"]}, index=T.index)
sd = sub[["sub_classical", "sub_primitive", "sub_secretory"]]
chk = []
for ep in ENDS:
    for f in ["F5", "F6", "F7", "F9"]:
        for adj, extra in [("base", None), ("+ subtype", sd), ("+ era", era), ("+ subtype + era", sd.join(era))]:
            chk.append(dict(endpoint=ep, factor=f, adjustment=adj, **fit(ep, preds[f], extra)))
CHK = pd.DataFrame(chk); CHK.to_csv(os.path.join(O, "survival_confounding_checks.tsv"), sep="\t", index=False)

# key numbers for the metrics manifest
g = lambda ep, pr, k: float(ALT[(ALT.endpoint == ep) & (ALT.predictor == pr)][k].iloc[0])
ct = CT.loc["all"]
KEY = {"cdr_os_n": int(EP.set_index("endpoint").loc["OS", "n"]), "cdr_os_events": int(EP.set_index("endpoint").loc["OS", "events"]),
       "cdr_dss_n": int(EP.set_index("endpoint").loc["DSS", "n"]), "cdr_dss_events": int(EP.set_index("endpoint").loc["DSS", "events"]),
       "cdr_pfi_n": int(EP.set_index("endpoint").loc["PFI", "n"]), "cdr_pfi_events": int(EP.set_index("endpoint").loc["PFI", "events"]),
       "deaths_cancer": int(ct.cancer), "deaths_other": int(ct.other), "deaths_unknown": int(ct.unknown),
       "share_other_of_known": float(ct.share_other_of_known), "median_followup_months": float(kmr.median_survival_time_),
       "os_5y": float(EP.set_index("endpoint").loc["OS", "surv_5y"]), "dss_5y": float(EP.set_index("endpoint").loc["DSS", "surv_5y"]),
       "pfi_5y": float(EP.set_index("endpoint").loc["PFI", "surv_5y"])}
for ep in ENDS:
    for s_ in ["primitive", "secretory", "classical"]:
        for k in ["HR", "lo", "hi", "p"]: KEY[f"{ep.lower()}_{s_}_vs_basal_{k}"] = g(ep, f"Subtype {s_} vs basal", k)
    KEY[f"{ep.lower()}_n_models"] = int(ALT[(ALT.endpoint == ep) & (ALT.predictor == "F1")].n.iloc[0])
    KEY[f"{ep.lower()}_events_models"] = int(ALT[(ALT.endpoint == ep) & (ALT.predictor == "F1")].events.iloc[0])
    f_ = ALT[(ALT.endpoint == ep) & ALT.predictor.str.match(r"^F\d+$")]
    KEY[f"{ep.lower()}_factors_fdr_lt_0.05"] = ";".join(f_[f_.fdr_factors < 0.05].predictor)
    KEY[f"{ep.lower()}_nrf2_altered_HR"] = g(ep, "NRF2 altered", "HR"); KEY[f"{ep.lower()}_nrf2_altered_p"] = g(ep, "NRF2 altered", "p")
for o_, t_ in [("cancer death", "st34"), ("other death", "st34"), ("cancer death", "age10"), ("other death", "age10")]:
    r = CSR[(CSR.outcome == o_) & (CSR.term == t_)].iloc[0]
    KEY[f"csh_{o_.split()[0]}_{t_}_HR"] = float(r.HR); KEY[f"csh_{o_.split()[0]}_{t_}_p"] = float(r.p)
for ep in ["DSS", "PFI"]:
    for f in ["F5", "F7"]:
        for adj in ["base", "+ subtype", "+ subtype + era"]:
            r = CHK[(CHK.endpoint == ep) & (CHK.factor == f) & (CHK.adjustment == adj)].iloc[0]
            tag = {"base": "base", "+ subtype": "adj_subtype", "+ subtype + era": "adj_subtype_era"}[adj]
            KEY[f"{ep.lower()}_{f}_{tag}_HR"] = float(r.HR); KEY[f"{ep.lower()}_{f}_{tag}_p"] = float(r.p)
json.dump(KEY, open(os.path.join(O, "key_numbers.json"), "w"), indent=1)

# ---------------------------------------------------------------- figure (main text)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from lusc.figstyle import apply_style, OI, GREY, LIGHT, LUSC, W2, MM, TICK, SMALL, panel_letter
apply_style()
from matplotlib.ticker import NullFormatter, FixedLocator
def letter(ax, s, dx=0.055):
    b = ax.get_position(); fig.text(b.x0 - dx, b.y1 + 0.035, s, fontsize=10, fontweight="bold", va="bottom", ha="left")
def logx(ax, ticks):
    ax.set_xscale("log"); ax.xaxis.set_major_locator(FixedLocator(ticks)); ax.set_xticklabels([f"{v:g}" for v in ticks])
    ax.xaxis.set_minor_formatter(NullFormatter())
EPC = {"OS": GREY, "DSS": OI["vermillion"], "PFI": OI["blue"]}
CAUSE = {"cancer": OI["vermillion"], "other": OI["blue"], "unknown": LIGHT}
fig = plt.figure(figsize=(W2, 118 * MM))
gs = GridSpec(2, 6, figure=fig, height_ratios=[1, 1.1], hspace=0.55, wspace=1.3, left=0.085, right=0.985, top=0.93, bottom=0.085)

# a  cumulative incidence by cause (Aalen-Johansen; event codes 1 cancer, 2 other, 3 unknown; ties jittered with a fixed seed)
ax = fig.add_subplot(gs[0, 0:2])
d = E[(E.OS_m > 0) & E.OS.notna()].copy()
d["code"] = d.cause.map({"alive": 0, "cancer": 1, "other": 2, "unknown": 3}).astype(int)
ends = []
for code, name in [(1, "cancer"), (2, "other"), (3, "unknown")]:
    aj = AalenJohansenFitter(calculate_variance=False, seed=20261214).fit(d.OS_m, d.code, event_of_interest=code)
    cif = aj.cumulative_density_.iloc[:, 0]; cif = cif[cif.index <= 120]
    ax.step(cif.index, cif.values, where="post", color=CAUSE[name], lw=1.3, ls="--" if name == "unknown" else "-")
    ends.append([cif.values[-1], name])
from matplotlib.lines import Line2D
hd = [Line2D([], [], color=CAUSE[n], lw=1.3, ls="--" if n == "unknown" else "-") for n in ["cancer", "other", "unknown"]]
ax.legend(hd, [f"Cancer ({int(ct.cancer)})", f"Other cause ({int(ct.other)})", f"Unknown ({int(ct.unknown)})"],
          loc="upper left", frameon=False, fontsize=TICK, handlelength=1.6)
ax.set_xlim(0, 120); ax.set_xticks([0, 24, 60, 120]); ax.set_ylim(0, None)
for s_ in ['top', 'right']: ax.spines[s_].set_visible(False)
ax.set_xlabel("Months from diagnosis"); ax.set_ylabel("Cumulative incidence of death")
ax.set_title(f"Deaths by cause (n = {int(ct[['cancer','other','unknown']].sum())})", loc="left")


# b  share of other-cause deaths by period
ax = fig.add_subplot(gs[0, 2:4])
per = ["<=24 mo", ">24 mo"]; lab_ = {"<=24 mo": "\u226424 months", ">24 mo": ">24 months"}
left = np.zeros(2)
for c_ in ["cancer", "other", "unknown"]:
    v = CT.loc[per, c_].values; ax.barh(range(2), v, left=left, color=CAUSE[c_], height=0.6, edgecolor="white", lw=0.5)
    for i, (l_, w_) in enumerate(zip(left, v)):
        if w_ >= 12: ax.text(l_ + w_ / 2, i, str(int(w_)), ha="center", va="center", fontsize=TICK, color="white" if c_ != "unknown" else GREY)
    left += v
ax.set_yticks(range(2)); ax.set_yticklabels([lab_[p] for p in per]); ax.invert_yaxis()
ax.set_xlabel("Deaths"); ax.set_title(f"{100*ct.share_other_of_known:.0f}% of known-cause deaths not cancer", loc="left")
for s_ in ["top", "right"]: ax.spines[s_].set_visible(False)


# c  cause-specific hazards
ax = fig.add_subplot(gs[0, 4:6])
terms = [("st34", "Stage III\u2013IV vs I"), ("age10", "Age (per 10 y)")]
for j, (t_, tl) in enumerate(terms):
    for k, (o_, col) in enumerate([("cancer death", CAUSE["cancer"]), ("other death", CAUSE["other"])]):
        r = CSR[(CSR.outcome == o_) & (CSR.term == t_)].iloc[0]; y = j * 1.0 + (k - 0.5) * 0.32
        ax.plot([r.lo, r.hi], [y, y], color=col, lw=1.1); ax.plot(r.HR, y, "o", color=col, ms=3.6)
ax.axvline(1, color=GREY, lw=0.6, ls=":"); logx(ax, [0.25, 0.5, 1, 2, 4])
ax.set_yticks([0, 1]); ax.set_yticklabels([t[1] for t in terms]); ax.set_ylim(1.6, -0.6)
ax.set_xlabel("Cause-specific hazard ratio")
ax.plot([], [], "o-", color=CAUSE["cancer"], ms=3, lw=1, label="Cancer death"); ax.plot([], [], "o-", color=CAUSE["other"], ms=3, lw=1, label="Other-cause death")
ax.legend(loc="lower left", frameon=False, fontsize=TICK, handlelength=1.2)
ax.set_title("Different drivers of the two causes", loc="left")


# d  subtype HRs vs basal across endpoints
ax = fig.add_subplot(gs[1, 0:3])
subs = ["primitive", "secretory", "classical"]
for j, s_ in enumerate(subs):
    for k, ep in enumerate(ENDS):
        r = ALT[(ALT.endpoint == ep) & (ALT.predictor == f"Subtype {s_} vs basal")].iloc[0]; y = j + (k - 1) * 0.24
        ax.plot([r.lo, r.hi], [y, y], color=EPC[ep], lw=1.1); ax.plot(r.HR, y, "o", color=EPC[ep], ms=3.6)
ax.axvline(1, color=GREY, lw=0.6, ls=":"); logx(ax, [0.5, 1, 2, 4, 8])
ax.set_yticks(range(3)); ax.set_yticklabels([f"{s_.capitalize()} vs basal" for s_ in subs]); ax.set_ylim(2.6, -0.6)
for t_ in ax.get_yticklabels(): t_.set_color(LUSC[t_.get_text().split()[0]])
for ep in ENDS:
    n_, e_ = KEY[f"{ep.lower()}_n_models"], KEY[f"{ep.lower()}_events_models"]
    ax.plot([], [], "o-", color=EPC[ep], ms=3, lw=1, label=f"{ep} ({e_} events / {n_})")
ax.legend(loc="lower right", frameon=False, fontsize=TICK, handlelength=1.2)
ax.set_xlabel("Hazard ratio (adjusted; PFI stage-stratified)"); ax.set_title("Expression subtype", loc="left")


# e  factor HR per SD across endpoints (dot matrix)
ax = fig.add_subplot(gs[1, 3:6])
F = [f"F{i}" for i in range(1, 14)]; eps = list(ENDS)
H = ALT[ALT.predictor.isin(F)].pivot(index="endpoint", columns="predictor", values="HR").loc[eps, F]
Q = ALT[ALT.predictor.isin(F)].pivot(index="endpoint", columns="predictor", values="fdr_factors").loc[eps, F]
P = ALT[ALT.predictor.isin(F)].pivot(index="endpoint", columns="predictor", values="p").loc[eps, F]
lh = np.log2(H.values); vmax = 0.6
sc = None
for i in range(len(eps)):
    for j in range(len(F)):
        size = 18 + 160 * min(-np.log10(P.values[i, j]), 4) / 4
        sc = ax.scatter(j, i, s=size, c=[lh[i, j]], cmap="RdBu_r", vmin=-vmax, vmax=vmax, edgecolors="black" if Q.values[i, j] < 0.05 else "none", linewidths=0.9)
ax.set_xticks(range(len(F))); ax.set_xticklabels(F, rotation=0, fontsize=TICK); ax.set_yticks(range(len(eps))); ax.set_yticklabels(eps)
ax.set_xlim(-0.6, len(F) - 0.4); ax.set_ylim(len(eps) - 0.5, -0.5)
for s_ in ["top", "right", "left", "bottom"]: ax.spines[s_].set_visible(False)
ax.tick_params(length=0)
cb = fig.colorbar(sc, ax=ax, fraction=0.035, pad=0.02, ticks=[-0.5, 0, 0.5]); cb.ax.set_yticklabels(["0.71", "1", "1.41"]); cb.set_label("HR per SD", fontsize=TICK); cb.ax.tick_params(labelsize=TICK)
ax.set_title("MOFA2 factors (dot size: \u2212log\u2081\u2080 p; outline: FDR < 0.05)", loc="left")

AX = fig.axes
for a_, s_, dx in [(AX[0], "a", 0.065), (AX[1], "b", 0.075), (AX[2], "c", 0.105), (AX[3], "d", 0.085), (AX[4], "e", 0.04)]:
    letter(a_, s_, dx)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FD, f"fig_survival_endpoints.{ext}"), dpi=600)
print(EP.round(3).to_string(index=False)); print(CT.round(3).to_string())
print({k: (round(v, 3) if isinstance(v, float) else v) for k, v in KEY.items() if not k.endswith("_lo") and not k.endswith("_hi")})
