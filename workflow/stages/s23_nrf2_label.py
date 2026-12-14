"""Direction-aware NRF2-pathway alteration label for TCGA-LUSC (thesis v11, Chapters 2-5).

Sources: TCGA PanCanAtlas MC3 mutations and GISTIC2 thresholded copy number for NFE2L2, KEAP1 and CUL3 (cBioPortal study
lusc_tcga_pan_can_atlas_2018; ext/cbio_nrf2_axis.json). Primary tumours (sample type 01) only.
Rules (after Sanchez-Vega et al. 2018):
  NFE2L2 (activator): missense or in-frame indel, or high-level amplification (GISTIC +2); truncating variants excluded.
  KEAP1, CUL3 (repressors): any non-silent coding or splice-site variant, or deep deletion (GISTIC -2).
Altered = >= 1 qualifying event; wild type = profiled for both mutations and copy number with no qualifying event;
patients not profiled for both are NA (never wild type).
Usage: python s23_nrf2_label.py <workspace_dir> <mogonet_package_data_dir> <out_dir>
"""
import sys, os, json
import numpy as np, pandas as pd
from scipy.stats import fisher_exact

W, PKG, O = sys.argv[1:4]; os.makedirs(O, exist_ok=True)
J = lambda *a: os.path.join(W, *a)
GENES = {4780: "NFE2L2", 9817: "KEAP1", 8452: "CUL3"}
NONSILENT = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
             "Splice_Site", "Translation_Start_Site", "Nonstop_Mutation"}
ACTIVATING = {"Missense_Mutation", "In_Frame_Del", "In_Frame_Ins"}

old = pd.read_csv(J("tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")      # 494 eligible tumours
d = json.load(open(J("ext/cbio_nrf2_axis.json")))
mut = pd.DataFrame(d["mut"]); cna = pd.DataFrame(d["cna"])
mut = mut[mut.sampleId.str[13:15] == "01"].assign(gene=lambda x: x.entrezGeneId.map(GENES))
cna = cna[cna.sampleId.str[13:15] == "01"].assign(gene=lambda x: x.entrezGeneId.map(GENES))
mut = mut[mut.patientId.isin(old.index)]; cna = cna[cna.patientId.isin(old.index)]

prof_mut = set(old.index[old.mutation.notna()])                  # MC3-sequenced eligible tumours (476)
prof_cna = set(cna.patientId)
print("eligible", len(old), "| MC3-profiled", len(prof_mut), "| GISTIC-profiled", len(prof_cna),
      "| both", len(prof_mut & prof_cna))
print("mutation records by gene/type:\n", mut.groupby(["gene", "mutationType"]).size().to_string())

def qualifies(r):
    if r.mutationType not in NONSILENT: return False
    return r.mutationType in ACTIVATING if r.gene == "NFE2L2" else True
mut["qual"] = mut.apply(qualifies, axis=1)
cq = cna[((cna.gene == "NFE2L2") & (cna.value == 2)) | ((cna.gene != "NFE2L2") & (cna.value == -2))]

rows = []
for p in sorted(old.index):
    profiled = p in prof_mut and p in prof_cna
    r = {"patient": p, "profiled": profiled}
    for g in GENES.values():
        m = mut[(mut.patientId == p) & (mut.gene == g) & mut.qual]
        c = cq[(cq.patientId == p) & (cq.gene == g)]
        r[f"{g}_mut"] = ";".join(sorted(set(m.mutationType))) if len(m) else ""
        r[f"{g}_prot"] = ";".join(sorted(m.proteinChange.astype(str))) if len(m) else ""  # v7: sorted, input-order independent
        r[f"{g}_cna"] = ("AMP" if g == "NFE2L2" else "DEL") if len(c) else ""
        r[f"{g}_alt"] = int(bool(len(m) or len(c))) if profiled else np.nan
    r["nrf2_altered"] = (int(any(r[f"{g}_alt"] == 1 for g in GENES.values())) if profiled else np.nan)
    rows.append(r)
L = pd.DataFrame(rows).set_index("patient")

# three-view cohort = MOGONET package patients that are eligible
pkg = pd.read_csv(os.path.join(PKG, "labels.tsv"), sep="\t").patient.str.strip()
L["three_view"] = L.index.isin(set(pkg))
L["old_altered"] = ((old.mutation == 1) | (old.cnv_alt == 1)).astype(float).where(old.mutation.notna() & old.cnv_alt.notna())
L.to_csv(os.path.join(O, "nrf2_labels.tsv"), sep="\t")

# ---- summaries
S = []
for name, sub in [("sequenced eligible", L[L.profiled]), ("three-view", L[L.profiled & L.three_view])]:
    a = sub.nrf2_altered
    S.append(dict(cohort=name, n=len(sub), altered=int(a.sum()), prevalence=round(a.mean(), 3),
                  **{f"{g}_altered": int(sub[f"{g}_alt"].sum()) for g in GENES.values()},
                  NFE2L2_mut=int((sub.NFE2L2_mut != "").sum()), NFE2L2_amp=int((sub.NFE2L2_cna != "").sum()),
                  KEAP1_mut=int((sub.KEAP1_mut != "").sum()), KEAP1_del=int((sub.KEAP1_cna != "").sum()),
                  CUL3_mut=int((sub.CUL3_mut != "").sum()), CUL3_del=int((sub.CUL3_cna != "").sum())))
S = pd.DataFrame(S); S.to_csv(os.path.join(O, "nrf2_label_summary.tsv"), sep="\t", index=False); print(S.T.to_string())

seq = L[L.profiled]
fx = []
for a, b in [("NFE2L2", "KEAP1"), ("NFE2L2", "CUL3"), ("KEAP1", "CUL3")]:
    t = pd.crosstab(seq[f"{a}_alt"], seq[f"{b}_alt"]).reindex(index=[0, 1], columns=[0, 1], fill_value=0)
    orr, p = fisher_exact(t.values)
    fx.append(dict(pair=f"{a}-{b}", both=int(t.loc[1, 1]), only_a=int(t.loc[1, 0]), only_b=int(t.loc[0, 1]), neither=int(t.loc[0, 0]),
                   odds_ratio=orr, p=p))
FX = pd.DataFrame(fx); FX.to_csv(os.path.join(O, "nrf2_mutual_exclusivity.tsv"), sep="\t", index=False); print(FX.to_string(index=False))
ng = seq[[f"{g}_alt" for g in GENES.values()]].sum(1); print("altered tumours with 1/2/3 genes hit:", ng[ng > 0].value_counts().sort_index().to_dict())

# NFE2L2 Neh2 sensitivity and excluded NFE2L2 classes
nf = mut[(mut.gene == "NFE2L2") & mut.patientId.isin(seq.index)].copy()
nf["pos"] = pd.to_numeric(nf.proteinPosStart, errors="coerce")
q = nf[nf.qual]
print("NFE2L2 qualifying variants:", len(q), "| in Neh2 (codons 1-97):", int((q.pos <= 97).sum()),
      "| DLG 24-34 or ETGE 75-82:", int(q.pos.between(24, 34).sum() + q.pos.between(75, 82).sum()))
print("NFE2L2 non-qualifying (excluded) variants:", nf[~nf.qual].groupby("mutationType").size().to_dict(),
      "| patients affected only by excluded NFE2L2 variants:",
      len(set(nf[~nf.qual].patientId) - set(seq.index[seq.nrf2_altered == 1])))
print("old vs new label (sequenced):\n", pd.crosstab(seq.old_altered, seq.nrf2_altered).to_string())
