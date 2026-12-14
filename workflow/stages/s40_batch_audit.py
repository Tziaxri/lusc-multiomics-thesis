"""Stage 40 (code v7) - technical-structure (batch) audit of the MOFA2 factors (robustness analysis).

Question: do processing plate, tissue source site (TSS) or sample era explain the MOFA2 factors or PROGENy scores beyond
expression subtype and tumour purity, and do the thesis conclusions survive removal of plate means?
Batch variables per tumour: TSS (barcode chars 6-7); processing plate of the RNA, methylation and miRNA aliquots
(barcode chars 22-25, GDC aliquots frozen by s39; analyte preference RNA R>H>T, DNA D>G>W, miRNA R>T>H); diagnosis-year era.
Groups with < 5 tumours are set to missing.
  1. eta^2 of each target (13 factors, 14 PROGENy pathways, ESTIMATE purity) on each batch variable, raw and after regressing
     out subtype + purity + purity^2; permutation null (1,000 permutations), excess eta^2 = observed - null mean, BH-FDR within
     batch variable x type.
  2. Linkage between batch variables (Cramer's V) and plate/TSS vs diagnosis year (eta^2).
  3. Whole-matrix tests on the MOFA2 input views (RNA 4,000 genes; 3,371 CpGs; from workflow/robustness/prep_mofa.py):
     guided-PCA delta (Reese et al. 2013) and DSC (dispersion separability criterion) on the first 10 PCs; 300 permutations.
  4. Plate-centred sensitivity: each factor centred within RNA plate; subtype eta^2, purity rho, NRF2 OR per SD (logistic,
     subtype + purity adjusted) and OS HR per SD (Cox, thesis covariates) recomputed.
Random numbers: one numpy Generator (seed 2026) consumed in this order, so permutation p-values are reproducible.
Usage: python s40_batch_audit.py <verification_dir> <patients_tsv> <nrf2_labels.tsv> <gdc_aliquots.tsv> <clinical_matrix>
                                 <views_npz> <out_dir> <fig_dir>
"""
import sys, os, json
import numpy as np, pandas as pd
import statsmodels.api as sm
from scipy import stats
from lifelines import CoxPHFitter
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), "../../src"))
from lusc.robustness import thesis_table, clinical_matrix, FACTORS

V, PTS, LAB, GDC, CLIN, NPZ, O, FD = sys.argv[1:9]
FIG_ONLY = '--figure-only' in sys.argv
os.makedirs(O, exist_ok=True); os.makedirs(FD, exist_ok=True)
T = thesis_table(V, PTS, LAB); elig = T.index
C = clinical_matrix(CLIN, elig)
A = pd.read_csv(GDC, sep="\t")

def per_tumour(d, prefer):
    d = d[d.sample_type.astype(str).str.zfill(2) == "01"].copy()
    d["pref"] = d.analyte.map({a: i for i, a in enumerate(prefer)}).fillna(9)
    d = d.sort_values(["patient", "pref", "plate"], ascending=[True, True, False]).drop_duplicates("patient")
    return d.set_index("patient")
bt = pd.DataFrame(index=elig)
bt["tss"] = [p[5:7] for p in elig]
for k, assay, pref in [("rna", "rna", "RHT"), ("meth", "methylation", "DGW"), ("mir", "mirna", "RTH")]:
    bt[f"plate_{k}"] = per_tumour(A[A.assay == assay], pref).plate.astype(str).str.zfill(4).reindex(elig)
bt["year"] = pd.to_numeric(C.year_of_initial_pathologic_diagnosis, errors="coerce")
bt.to_csv(os.path.join(O, "batch_variables.tsv"), sep="\t")

rng = np.random.default_rng(2026)
prog = [c for c in T.columns if c.startswith("PROGENy_")]
if FIG_ONLY:
    BE = pd.read_csv(os.path.join(O, 'batch_eta2.tsv'), sep='\t'); CV = pd.read_csv(os.path.join(O, 'batch_linkage.tsv'), sep='\t')
    GD = pd.read_csv(os.path.join(O, 'batch_gpca_dsc.tsv'), sep='\t'); PS = pd.read_csv(os.path.join(O, 'plate_centred_sensitivity.tsv'), sep='\t')
prog = [c for c in T.columns if c.startswith("PROGENy_")]
targets = FACTORS + prog + ["ESTIMATE"]
cov = pd.get_dummies(T.subtype, drop_first=True).astype(float); cov["purity"] = T.ESTIMATE; cov["purity2"] = T.ESTIMATE ** 2
def eta2(y, g):
    m = pd.notna(y) & pd.notna(g); y = np.asarray(y[m], float); g = np.asarray(g[m])
    gm = pd.Series(y).groupby(g).transform("mean").values
    return ((gm - y.mean()) ** 2).sum() / ((y - y.mean()) ** 2).sum(), len(np.unique(g)), len(y)
if not FIG_ONLY:
    targets = FACTORS + prog + ["ESTIMATE"]
    cov = pd.get_dummies(T.subtype, drop_first=True).astype(float); cov["purity"] = T.ESTIMATE; cov["purity2"] = T.ESTIMATE ** 2

    def eta2(y, g):
        m = pd.notna(y) & pd.notna(g); y = np.asarray(y[m], float); g = np.asarray(g[m])
        gm = pd.Series(y).groupby(g).transform("mean").values
        return ((gm - y.mean()) ** 2).sum() / ((y - y.mean()) ** 2).sum(), len(np.unique(g)), len(y)

    def resid(y):
        X = sm.add_constant(cov); m = y.notna() & X.notna().all(axis=1)
        r = pd.Series(np.nan, index=y.index); r[m] = sm.OLS(y[m], X[m]).fit().resid; return r

    def collapse(g, minn=5):
        vc = g.value_counts(); return g.where(g.map(vc) >= minn)

    era = pd.cut(bt.year, [1990, 2005, 2008, 2010, 2012, 2014], labels=["<=2005", "2006-08", "2009-10", "2011-12", "2013-14"]).astype(object)
    bvars = {"TSS": collapse(bt.tss), "RNA plate": collapse(bt.plate_rna), "Methylation plate": collapse(bt.plate_meth),
             "miRNA plate": collapse(bt.plate_mir), "Diagnosis year": collapse(era)}
    rows = []; NP = 1000
    for bn, g in bvars.items():
        for tname in targets:
            y = T[tname].astype(float)
            if bn == "Methylation plate": y = y.where(T.has_methy == 1)
            for kind, yy in [("raw", y), ("adjusted", resid(y))]:
                e, k, n = eta2(yy, g)
                m = pd.notna(yy) & pd.notna(g); yv = yy[m].values; gv = g[m].values
                null = np.array([eta2(pd.Series(yv), pd.Series(rng.permutation(gv)))[0] for _ in range(NP)])
                rows.append(dict(batch=bn, target=tname, type=kind, eta2=e, eta2_null_mean=null.mean(), excess_eta2=e - null.mean(),
                                 perm_p=(1 + (null >= e).sum()) / (NP + 1),
                                 kw_p=stats.kruskal(*[yv[gv == u] for u in np.unique(gv)]).pvalue, groups=k, n=n))
    BE = pd.DataFrame(rows)
    BE["perm_fdr"] = BE.groupby(["batch", "type"]).perm_p.transform(lambda p: sm.stats.multipletests(p, method="fdr_bh")[1])
    BE.to_csv(os.path.join(O, "batch_eta2.tsv"), sep="\t", index=False)

    def cramers_v(a, b):
        m = pd.notna(a) & pd.notna(b); ct = pd.crosstab(a[m], b[m]); chi2 = stats.chi2_contingency(ct)[0]; n = ct.values.sum()
        return np.sqrt(chi2 / (n * (min(ct.shape) - 1))), int(n)
    lv = ["plate_rna", "plate_meth", "plate_mir", "tss"]
    CV = []
    for i, a in enumerate(lv):
        for b in lv[i + 1:]:
            v, n = cramers_v(bt[a], bt[b]); CV.append(dict(var1=a, var2=b, cramers_v=v, n=n))
    for a in lv:
        e, k, n = eta2(bt.year, bt[a]); CV.append(dict(var1=a, var2="year (eta2)", cramers_v=e, n=n))
    CV = pd.DataFrame(CV); CV.to_csv(os.path.join(O, "batch_linkage.tsv"), sep="\t", index=False)

    D = np.load(NPZ, allow_pickle=True); views = {v: pd.DataFrame(D[f"X_{v}"], index=D["samples"]) for v in D["views"]}
    if not np.array_equal(D["samples"], np.asarray(elig)): raise ValueError("view sample order differs from the thesis order")

    def gpca_delta(X, g):
        X = X - X.mean(0); Y = pd.get_dummies(pd.Series(g)).values.astype(float)
        vu = np.linalg.svd(X, full_matrices=False)[2][0]; vg = np.linalg.svd(Y.T @ X, full_matrices=False)[2][0]
        return np.var(X @ vg) / np.var(X @ vu)

    def dsc(P, g):
        g = np.asarray(g); mu = P.mean(0); Db = Dw = 0.0
        for u in np.unique(g):
            Pk = P[g == u]; pk = len(Pk) / len(P); Db += pk * ((Pk.mean(0) - mu) ** 2).sum(); Dw += pk * Pk.var(0).sum()
        return np.sqrt(Db) / np.sqrt(Dw)

    def batch_tests(X, g, nperm=300, npc=10):
        m = pd.notna(g); X = X[m.values]; g = np.asarray(g[m])
        keep = pd.Series(g).map(pd.Series(g).value_counts()) >= 5; X = X[keep.values]; g = g[keep.values]
        X = X - X.mean(0); U, S, Vt = np.linalg.svd(X, full_matrices=False); P = U[:, :npc] * S[:npc]
        d = gpca_delta(X, g); s = dsc(P, g); nd = []; ns = []
        for _ in range(nperm):
            gp = rng.permutation(g); nd.append(gpca_delta(X, gp)); ns.append(dsc(P, gp))
        nd, ns = np.array(nd), np.array(ns)
        return dict(n=len(g), groups=len(np.unique(g)), gPCA_delta=d, gPCA_p=(1 + (nd >= d).sum()) / (nperm + 1), gPCA_null_mean=nd.mean(),
                    DSC=s, DSC_p=(1 + (ns >= s).sum()) / (nperm + 1), DSC_null_mean=ns.mean())
    Cm = sm.add_constant(cov.fillna(cov.mean())).values
    resid_mat = lambda X, Cx: X - Cx @ np.linalg.lstsq(Cx, X, rcond=None)[0]
    Xr = views["RNA"].values; mrow = views["Methylation"].notna().all(axis=1).values; Xm = views["Methylation"].values[mrow]
    res = []
    for lab_, X, idx in [("RNA", Xr, np.arange(len(elig))), ("Methylation", Xm, np.where(mrow)[0])]:
        for adj in ["raw", "adjusted"]:
            XX = X if adj == "raw" else resid_mat(X, Cm[idx])
            for bn, col in [("Processing plate", "plate_rna" if lab_ == "RNA" else "plate_meth"), ("TSS", "tss")]:
                r_ = batch_tests(XX, bt[col].iloc[idx].reset_index(drop=True)); r_.update(matrix=lab_, batch=bn, type=adj); res.append(r_)
    GD = pd.DataFrame(res); GD.to_csv(os.path.join(O, "batch_gpca_dsc.tsv"), sep="\t", index=False)

    plate = bt.plate_rna; out = []
    for f in FACTORS:
        for ver in ["original", "plate-centred"]:
            y = T[f] if ver == "original" else T[f] - T[f].groupby(plate).transform("mean")
            d_ = pd.DataFrame({"y": T.nrf2, "z": (y - y.mean()) / y.std(), "pur": T.ESTIMATE}).join(pd.get_dummies(T.subtype, drop_first=True).astype(float)).dropna()
            lr = sm.Logit(d_.y.astype(float), sm.add_constant(d_.drop(columns="y"))).fit(disp=0)
            s_ = T[(T.os_valid == True) & (T.os_months > 0)].copy(); s_["z"] = ((y - y.mean()) / y.std()).reindex(s_.index)
            s_["age10"] = s_.age / 10; s_["male"] = (s_.sex == "Male").astype(int); s_["st2"] = (s_.stage == "II").astype(int)
            s_["st34"] = s_.stage.isin(["III", "IV"]).astype(int); s_["pur"] = (s_.ESTIMATE - s_.ESTIMATE.mean()) / s_.ESTIMATE.std()
            s_ = s_[s_.stage.notna()][["os_months", "os_event", "z", "age10", "male", "st2", "st34", "pur"]].dropna()
            cph = CoxPHFitter().fit(s_, "os_months", "os_event")
            out.append(dict(factor=f, version=ver, subtype_eta2=eta2(y, T.subtype)[0], purity_rho=stats.spearmanr(y, T.ESTIMATE, nan_policy="omit")[0],
                            nrf2_OR_perSD=np.exp(lr.params["z"]), nrf2_p=lr.pvalues["z"], OS_HR=cph.hazard_ratios_["z"], OS_p=cph.summary.loc["z", "p"]))
    PS = pd.DataFrame(out); PS.to_csv(os.path.join(O, "plate_centred_sensitivity.tsv"), sep="\t", index=False)

# key numbers
adj = BE[BE.type == "adjusted"]; fac = adj[adj.target.isin(FACTORS)]
KEY = {"cramers_v_plate_rna_meth": float(CV[(CV.var1 == "plate_rna") & (CV.var2 == "plate_meth")].cramers_v.iloc[0]),
       "cramers_v_plate_rna_mir": float(CV[(CV.var1 == "plate_rna") & (CV.var2 == "plate_mir")].cramers_v.iloc[0]),
       "cramers_v_plate_rna_tss": float(CV[(CV.var1 == "plate_rna") & (CV.var2 == "tss")].cramers_v.iloc[0]),
       "eta2_year_on_plate_rna": float(CV[(CV.var1 == "plate_rna") & (CV.var2 == "year (eta2)")].cramers_v.iloc[0]),
       "gpca_p_min": float(GD.gPCA_p.min()), "dsc_min": float(GD.DSC.min()), "dsc_max": float(GD.DSC.max()),
       "n_factor_batch_tests_adjusted": int(len(fac)), "n_factor_batch_fdr_lt_0.05_adjusted": int((fac.perm_fdr < 0.05).sum())}
for f in FACTORS:
    KEY[f"max_excess_eta2_adjusted_{f}"] = float(fac[fac.target == f].excess_eta2.max())
for p_ in prog:
    KEY[f"max_excess_eta2_adjusted_{p_}"] = float(adj[adj.target == p_].excess_eta2.max())
w = PS.set_index(["factor", "version"])
for f, col in [("Factor1", "subtype_eta2"), ("Factor5", "subtype_eta2"), ("Factor4", "purity_rho"), ("Factor2", "nrf2_OR_perSD"),
               ("Factor6", "nrf2_OR_perSD"), ("Factor3", "OS_p"), ("Factor4", "OS_p")]:
    for ver in ["original", "plate-centred"]:
        KEY[f"{f}_{col}_{ver}"] = float(w.loc[(f, ver), col])
json.dump(KEY, open(os.path.join(O, "key_numbers.json"), "w"), indent=1)

# ---------------------------------------------------------------- figure (appendix)
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.gridspec import GridSpec
from lusc.figstyle import apply_style, OI, GREY, LIGHT, W2, MM, TICK, SMALL
apply_style()
fig = plt.figure(figsize=(W2, 130 * MM))
gs = GridSpec(2, 2, figure=fig, width_ratios=[1, 1.35], height_ratios=[1, 1.15], hspace=0.62, wspace=0.62, left=0.10, right=0.97, top=0.93, bottom=0.08)
def letter(ax, s, dx=0.07):
    b = ax.get_position(); fig.text(b.x0 - dx, b.y1 + 0.03, s, fontsize=10, fontweight="bold", va="bottom", ha="left")

# a linkage
ax = fig.add_subplot(gs[0, 0])
names = {"plate_rna": "RNA plate", "plate_meth": "Methylation plate", "plate_mir": "miRNA plate", "tss": "TSS"}
M = pd.DataFrame(np.nan, index=list(names.values()), columns=list(names.values()) + ["Diagnosis year"])
for _, r in CV.iterrows():
    if r.var2 == "year (eta2)": M.loc[names[r.var1], "Diagnosis year"] = r.cramers_v
    else: M.loc[names[r.var1], names[r.var2]] = r.cramers_v; M.loc[names[r.var2], names[r.var1]] = r.cramers_v
im = ax.imshow(M.values.astype(float), cmap="Greys", vmin=0, vmax=1, aspect="auto")
for i in range(M.shape[0]):
    for j in range(M.shape[1]):
        v = M.values[i, j]
        if pd.notna(v): ax.text(j, i, f"{v:.2f}", ha="center", va="center", fontsize=TICK, color="white" if v > 0.6 else "black")
ax.set_xticks(range(M.shape[1])); ax.set_xticklabels([c.replace("Methylation", "Methyl.").replace(" plate", "\nplate").replace("Diagnosis year", "Diagnosis\nyear (\u03b7\u00b2)") for c in M.columns], fontsize=TICK)
ax.set_yticks(range(M.shape[0])); ax.set_yticklabels(M.index, fontsize=TICK); ax.tick_params(length=0)
ax.set_title("Batch variables are linked (Cram\u00e9r's V)", loc="left"); letter(ax, "a", 0.085)

# b whole-matrix tests
ax = fig.add_subplot(gs[0, 1])
GD["lab"] = GD.matrix + " \u00b7 " + GD.batch.str.replace("Processing plate", "plate")
labs = list(dict.fromkeys(GD.lab))
for i, l_ in enumerate(labs):
    for k, (tp, col) in enumerate([("raw", GREY), ("adjusted", OI["blue"])]):
        r = GD[(GD.lab == l_) & (GD.type == tp)].iloc[0]; y = i + (k - 0.5) * 0.3
        ax.plot([r.DSC_null_mean, r.DSC], [y, y], color=col, lw=0.8, alpha=0.6)
        ax.plot(r.DSC_null_mean, y, "|", color=col, ms=6); ax.plot(r.DSC, y, "o", color=col, ms=3.5)
        ax.text(0.64, y, f"gPCA p = {r.gPCA_p:.2f}", fontsize=TICK - 0.5, va="center", color=col)
ax.axvline(0.5, color=OI["vermillion"], lw=0.7, ls="--"); ax.text(0.505, len(labs) - 0.5, "DSC 0.5", color=OI["vermillion"], fontsize=TICK - 0.5, va="bottom")
ax.set_yticks(range(len(labs))); ax.set_yticklabels(labs, fontsize=TICK); ax.set_ylim(len(labs) - 0.3, -1.55)
ax.set_xlim(0.15, 0.82); ax.set_xlabel("DSC (tick: permutation null mean)")
ax.plot([], [], "o", color=GREY, ms=3.5, label="raw"); ax.plot([], [], "o", color=OI["blue"], ms=3.5, label="adjusted for subtype + purity")
ax.legend(loc="upper left", ncol=1, frameon=False, fontsize=TICK, handletextpad=0.3, borderaxespad=0.1)
for s_ in ["top", "right"]: ax.spines[s_].set_visible(False)
ax.set_title("Whole-matrix batch signal is weak (DSC < 0.5)", loc="left"); letter(ax, "b", 0.16)

# c excess eta2 heatmap (adjusted)
ax = fig.add_subplot(gs[1, 0])
bord = ["TSS", "RNA plate", "Methylation plate", "miRNA plate", "Diagnosis year"]; trg = FACTORS + ["ESTIMATE"]
H = adj.pivot(index="target", columns="batch", values="excess_eta2").reindex(index=trg, columns=bord)
Q = adj.pivot(index="target", columns="batch", values="perm_fdr").reindex(index=trg, columns=bord)
im = ax.imshow(H.values.clip(0), cmap="magma_r", vmin=0, vmax=0.15, aspect="auto")
for i in range(H.shape[0]):
    for j in range(H.shape[1]):
        if Q.values[i, j] < 0.05: ax.text(j, i, "\u2022", ha="center", va="center", fontsize=8, color="white" if H.values[i, j] > 0.09 else "black")
ax.set_xticks(range(len(bord))); ax.set_xticklabels([b.replace("Methylation", "Methyl.").replace(" plate", "\nplate").replace("Diagnosis year", "Diagnosis\nyear") for b in bord], fontsize=TICK)
ax.set_yticks(range(len(trg))); ax.set_yticklabels([t.replace("Factor", "F").replace("ESTIMATE", "Purity") for t in trg], fontsize=TICK); ax.tick_params(length=0)
cb = fig.colorbar(im, ax=ax, fraction=0.05, pad=0.03, ticks=[0, 0.05, 0.10, 0.15]); cb.set_label("Excess \u03b7\u00b2 (adjusted)", fontsize=TICK, rotation=270, labelpad=9); cb.ax.tick_params(labelsize=TICK)
ax.set_title("Batch share of factor variance (\u2022 FDR < 0.05)", loc="left"); letter(ax, "c", 0.085)

# d plate-centred sensitivity
ax = fig.add_subplot(gs[1, 1])
items = [("F1 \u03b7\u00b2 subtype", "Factor1", "subtype_eta2", False), ("F5 \u03b7\u00b2 subtype", "Factor5", "subtype_eta2", False),
         ("F4 \u03c1 with purity", "Factor4", "purity_rho", True), ("F2 NRF2 OR per SD", "Factor2", "nrf2_OR_perSD", False),
         ("F6 NRF2 OR per SD", "Factor6", "nrf2_OR_perSD", False)]
for i, (lab_, f, col, absval) in enumerate(items):
    a_, b_ = w.loc[(f, "original"), col], w.loc[(f, "plate-centred"), col]
    if absval: a_, b_ = abs(a_), abs(b_)
    ax.plot([a_, b_], [i, i], color=LIGHT, lw=2, zorder=1)
    ax.plot(a_, i, "o", color=GREY, ms=4.5, zorder=2); ax.plot(b_, i, "o", color=OI["orange"], ms=4.5, zorder=3)
    ax.text(max(a_, b_) + 0.03, i, f"{a_:.2f} \u2192 {b_:.2f}", va="center", fontsize=TICK)
ax.set_yticks(range(len(items))); ax.set_yticklabels([x[0] for x in items], fontsize=TICK); ax.set_ylim(len(items) - 0.5, -0.6)
ax.set_xlim(0, 1.0); ax.set_xlabel("Value (|\u03c1| for purity)")
ax.plot([], [], "o", color=GREY, ms=4, label="original"); ax.plot([], [], "o", color=OI["orange"], ms=4, label="RNA-plate-centred")
ax.legend(loc="lower left", frameon=False, fontsize=TICK)
for s_ in ["top", "right"]: ax.spines[s_].set_visible(False)
ax.set_title("Key results after removing plate means", loc="left"); letter(ax, "d", 0.16)
for ext in ("pdf", "png"):
    fig.savefig(os.path.join(FD, f"figA_batch_audit.{ext}"), dpi=600)
print(json.dumps({k: (round(v, 3) if isinstance(v, float) else v) for k, v in KEY.items()}, indent=0)[:3000])
