"""Inputs for the v11.3 landscape figures: one annotation table for the 494 eligible tumours and a count manifest.
Tracks: expression subtype, NRF2-pathway status (s23), ESTIMATE purity, stage, age, sex, MOFA2 factor scores, log2 RSEM of
SOX2/TP63/PIK3CA (3q26), and GISTIC2 calls (SOX2, TP63, PIK3CA, CDKN2A, PTEN) and mutations (TP53, CDKN2A, PTEN) from the
cBioPortal PanCancer Atlas LUSC study (ext/cbio_landscape.json; nonsynonymous calls only, primary tumours).
Usage: python s35_landscape_inputs.py <ws> <benchmark_dir> <v11_dir> <out_dir>"""
import sys, os, json
import numpy as np, pandas as pd

W, B, V, O = sys.argv[1:5]; os.makedirs(O, exist_ok=True)
sc = pd.read_csv(os.path.join(W, "tcga_nrf2_scores_cnv.tsv"), sep="\t").set_index("patient")
ov = pd.read_csv(os.path.join(W, "ov/data/verification/tcga.tsv"), sep="\t"); ov.index = sc.index
L = pd.read_csv(os.path.join(V, "nrf2_labels.tsv"), sep="\t", index_col=0)
A = ov[["subtype", "stage", "age", "sex", "ESTIMATE", "has_methy", "os_valid"] + [f"Factor{i}" for i in range(1, 14)]].copy()
A["subtype"] = A.subtype.str.capitalize(); A = A.join(L[["nrf2_altered"]])

def read_bench(f):
    X = pd.read_csv(os.path.join(B, f), sep=r"\s+", index_col=0)
    X.index = X.index.str.replace('"', ""); X.columns = X.columns.str.replace('"', "")
    st = X.columns.str.split(".").str[3].str[:2]; pt = X.columns.str.replace(".", "-").str[:12]
    return X, st, pt
R, st, pt = read_bench("exp")
gene = R.index.str.split("|").str[0]
for g in ("SOX2", "TP63", "PIK3CA"):
    row = R[gene == g].iloc[0]; t = row[st == "01"]; t.index = pt[st == "01"]
    A[f"{g}_expr"] = np.log2(t.reindex(A.index).astype(float) + 1)

J = json.load(open(os.path.join(W, "ext/cbio_landscape.json")))
sym = {v: k for k, v in J["genes"].items()}
cna = pd.DataFrame(J["cna"]); cna = cna[cna.sampleId.str.endswith("-01")]
cna["gene"] = cna.entrezGeneId.map(sym); cna["value"] = cna["value"] if "value" in cna else cna["alteration"]
C = cna.pivot_table(index="patientId", columns="gene", values="value", aggfunc="first")
for g in ("SOX2", "TP63", "PIK3CA", "CDKN2A", "PTEN"):
    A[f"{g}_cna"] = C[g].reindex(A.index)
mut = pd.DataFrame(J["mut"]); mut = mut[mut.sampleId.str.endswith("-01")]
NONSYN = {"Missense_Mutation", "Nonsense_Mutation", "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
          "Splice_Site", "Nonstop_Mutation", "Translation_Start_Site"}
mut = mut[mut.mutationType.isin(NONSYN)]; mut["gene"] = mut.entrezGeneId.map(sym)
seq = {s[:12] for s in J["sequenced"] if s.endswith("-01")}
for g in ("TP53", "CDKN2A", "PTEN"):
    hit = set(mut.patientId[mut.gene == g])
    A[f"{g}_mut"] = [(1.0 if p in hit else 0.0) if p in seq else np.nan for p in A.index]
A.index.name = "patient"; A.to_csv(os.path.join(O, "tumour_annotation.tsv"), sep="\t")

# count manifest (pairs follow the s18 rule: patients with both a 01 and an 11 sample)
rows = [("eligible tumours", len(A)), ("subtype classical", (A.subtype == "Classical").sum()), ("subtype basal", (A.subtype == "Basal").sum()),
        ("subtype secretory", (A.subtype == "Secretory").sum()), ("subtype primitive", (A.subtype == "Primitive").sum()),
        ("NRF2 profiled", A.nrf2_altered.notna().sum()), ("NRF2 altered", (A.nrf2_altered == 1).sum()),
        ("RNA pairs", len(set(pt[st == "01"]) & set(pt[st == "11"])))]
for f, name in (("methy", "CpG"), ("mirna", "microRNA")):
    X, s2, p2 = read_bench(f)
    rows += [(f"{name} pairs", len(set(p2[s2 == "01"]) & set(p2[s2 == "11"]))), (f"{name} normals", int((s2 == "11").sum())),
             (f"{name} eligible tumours", int(pd.Index(p2[s2 == "01"]).isin(A.index).sum()))]
for g in ("SOX2", "TP63", "PIK3CA"): rows.append((f"{g} amplified (GISTIC 2) / CNA-profiled", f"{int((A[f'{g}_cna'] == 2).sum())}/{int(A[f'{g}_cna'].notna().sum())}"))
for g in ("CDKN2A", "PTEN"): rows.append((f"{g} deep deletion / CNA-profiled", f"{int((A[f'{g}_cna'] == -2).sum())}/{int(A[f'{g}_cna'].notna().sum())}"))
for g in ("TP53", "CDKN2A", "PTEN"): rows.append((f"{g} mutated / sequenced", f"{int((A[f'{g}_mut'] == 1).sum())}/{int(A[f'{g}_mut'].notna().sum())}"))
M = pd.DataFrame(rows, columns=["quantity", "value"]); M.to_csv(os.path.join(O, "inputs_manifest.tsv"), sep="\t", index=False)
print(M.to_string(index=False))
