"""Reconstruct the compact thesis input table (tcga.tsv) from frozen upstream outputs (code v7).

Sources (all verified against the Git blob IDs in data/verification/sources.json before use):
  --history : data/frozen/msc_thesis_a2ca82ca   (Tziaxri/msc_thesis@a2ca82ca outputs: clinical, scores, purity,
              MOFA2 factor scores and orientation, archetype weights, consensus labels)
  --exp     : raw benchmark RNA matrix `exp` (Rappoport & Shamir release; Git blob 1782045a)
  --cbio    : data/frozen/msc_thesis_4066a3f/thesis_v3_analysis/data/cbioportal (cBioPortal snapshot)
  --cptac-cache (optional): CPTAC parquet cache; CPTAC is not used by thesis v11.x, so it is skipped when absent.
Writes <out>/tcga.tsv (494 rows in sorted participant order) and copies node03/node04/node06 tables.
Changes from v6.3: explicit --exp/--cbio/--out arguments; optional CPTAC; output no longer overwrites data/verification.
"""
import argparse
import hashlib
import json
from pathlib import Path

import numpy as np
import pandas as pd

ROOT = Path(__file__).resolve().parents[2]
DATA = ROOT / "data" / "verification"
TARGETS = ["GCLC", "GCLM", "TXNRD1"]
AXIS = {"NFE2L2", "KEAP1", "CUL3"}
QUALIFY = {
    "Missense_Mutation", "Nonsense_Mutation", "Nonstop_Mutation", "Splice_Site",
    "Frame_Shift_Del", "Frame_Shift_Ins", "In_Frame_Del", "In_Frame_Ins",
    "Translation_Start_Site",
}


def verify_files(directory, expected, git=False):
    for relative, digest in expected.items():
        contents = (directory / relative).read_bytes()
        if git:
            # Some legacy matrices were committed with literal CRLF bytes.
            for candidate in (contents, contents.replace(b"\r\n", b"\n")):
                header = b"blob " + str(len(candidate)).encode() + b"\0"
                actual = hashlib.sha1(header + candidate).hexdigest()
                if actual == digest:
                    break
        else:
            actual = hashlib.sha256(contents).hexdigest()
        if actual != digest:
            raise ValueError(f"Frozen source differs: {relative}")


def log_rna(path, patients):
    with path.open(encoding="utf-8") as stream:
        columns = [v.strip('"').replace(".", "-") for v in next(stream).split()]
        patient_columns = pd.Index(columns)
        values = {}
        for line in stream:
            name, rest = line.split(maxsplit=1)
            gene = name.strip('"').split("|")[0]
            if gene in TARGETS:
                if gene in values:
                    raise ValueError(f"Ambiguous raw RNA row: {gene}")
                vals = np.fromstring(rest, sep=" ")
                if len(vals) != len(columns) or not np.all(np.isfinite(vals) & (vals >= 0)):
                    raise ValueError(f"Invalid raw RNA measurements: {gene}")
                values[gene] = np.log2(1 + vals)
    if set(values) != set(TARGETS) or not patient_columns.is_unique:
        raise ValueError("RNA target labels or sample headers are ambiguous")
    return pd.DataFrame(values, index=patient_columns).loc[patients + "-01", TARGETS].set_axis(patients)


def build_tcga(history, exp_path, cbio):
    def read(path, index="participant"):
        return pd.read_csv(history / "outputs" / path, sep="\t", index_col=index,
                           float_precision="round_trip")

    clinical = read("node00/clinical_harmonised.tsv")
    clinical = clinical.loc[clinical["eligible"]].sort_index()
    result = clinical[["age", "sex", "stage", "pack_years", "has_methy", "in_intersect",
                       "os_valid", "os_months", "os_event", "pfi_months", "pfi_event", "tss"]].copy()
    available = read("node02/tumour_scores.tsv")
    score_cols = ["TF_NFE2L2", "subtype", "EPIC_CAFs", "EPIC_Macrophages"]
    scores = available[score_cols + [c for c in available if c.startswith("PROGENy_")]]
    cs = read("node06/consensus_labels.tsv")["CS"]
    result = result.join(cs, validate="one_to_one")
    purity = read("node02/purity_estimates.tsv")[["ABSOLUTE", "ESTIMATE"]]
    factors = read("node03/mofa_Z_union.tsv", 0)
    orientation = read("node03/factor_orientation.tsv", "factor")["sign"]
    if set(factors) != set(orientation.index) or not orientation.isin([-1, 1]).all():
        raise ValueError("Factor orientation schema mismatch")
    weights = read("node04/barycentric_total_k3.tsv")[["A1", "A2", "A3"]]
    for block in [scores, purity, factors.mul(orientation), weights, log_rna(exp_path, result.index)]:
        if set(result.index) != set(block.index):
            raise ValueError("Patient sets differ for a complete molecular block")
        result = result.join(block, validate="one_to_one")

    lists = json.loads((cbio / "genes_and_lists.json").read_text())
    seq = pd.Index(lists["lists"]["lusc_tcga_pan_can_atlas_2018_sequenced"])
    if not seq.is_unique or not seq.str.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-01").all():
        raise ValueError("The sequencing denominator must consist of unique primary tumour samples")
    variants = json.loads((cbio / "mutations_panel.json").read_text())
    if not AXIS.issubset(lists["g2e"]) or {x["gene"]["hugoGeneSymbol"] for x in variants}.isdisjoint(AXIS):
        raise ValueError("Regulator genes were not covered by the query")
    positives = {v["sampleId"] for v in variants if v["mutationType"] in QUALIFY
                 and v["gene"]["hugoGeneSymbol"] in AXIS}
    if not positives.issubset(seq):
        raise ValueError("Mutation outside the sequenced denominator")
    samples = result.index + "-01"
    result["mutation"] = np.where(samples.isin(seq), samples.isin(positives).astype(float), np.nan)
    if "TP53" not in lists["g2e"]:
        raise ValueError("Missing TP53 panel coverage")
    tp53 = {v["sampleId"] for v in variants if v["mutationType"] in QUALIFY and v["gene"]["hugoGeneSymbol"] == "TP53"}
    if not tp53.issubset(seq):
        raise ValueError("TP53 call outside sequenced denominator")
    result["tp53_mutation"] = np.where(samples.isin(seq), samples.isin(tp53).astype(float), np.nan)
    return result


def build_cptac(cache):
    protein = pd.read_parquet(cache / "proteomics_umich.parquet")
    mutations = pd.read_parquet(cache / "somatic_mutation_washu.parquet")
    tumours = protein.loc[~protein.index.str.endswith(".N")].sort_index()
    if not tumours.index.is_unique or not tumours.index.str.fullmatch(r"C3[LN]-\d+").all():
        raise ValueError("Unexpected CPTAC case identifiers")
    # LinkedOmics freeze v1.2 lists 108 LSCC cases. The two extra processed
    # profiles are outside this external cohort. Outcomes do not select cases.
    tumour_ids = pd.Index((DATA / "cptac_freeze_cases.txt").read_text().splitlines())
    if (not tumour_ids.is_unique or len(tumour_ids) != 108 or
            not tumour_ids.isin(tumours.index).all() or not tumour_ids.isin(mutations.index).all()):
        raise ValueError("Incomplete or ambiguous external cohort membership")
    selected = {}
    for gene in TARGETS:
        columns = [col for col in tumours if col.split("|")[0] == gene]
        if len(columns) != 1:
            raise ValueError(f"Ambiguous protein identity: {gene}")
        selected[gene] = tumours.loc[tumour_ids, columns[0]]
    result = pd.DataFrame(selected)
    if result.isna().any().any():
        raise ValueError("The three-protein endpoint requires all three proteins")
    calls = mutations["Gene"].isin(AXIS) & mutations["Mutation"].isin(QUALIFY)
    result["mutation"] = result.index.isin(mutations.index[calls]).astype(int)
    return result


def export_frame(frame, name, out):
    frame = frame.reset_index(drop=True)
    frame.index = pd.RangeIndex(1, len(frame) + 1, name="row")
    frame.to_csv(out / name, sep="\t", na_rep="NA", lineterminator="\n")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--history", type=Path, required=True)
    parser.add_argument("--exp", type=Path, required=True)
    parser.add_argument("--cbio", type=Path, required=True)
    parser.add_argument("--cptac-cache", type=Path, default=None)
    parser.add_argument("--out", type=Path, required=True)
    args = parser.parse_args()
    args.out.mkdir(parents=True, exist_ok=True)
    metadata = json.loads((DATA / "sources.json").read_text())
    verify_files(args.history, metadata["historical"], git=True)
    repo_files = metadata["repository"]
    verify_files(args.exp.parent, {args.exp.name: repo_files["data/raw/exp"]}, git=True)
    verify_files(args.cbio, {Path(k).name: v for k, v in repo_files.items() if "cbioportal" in k}, git=True)
    verify_files(DATA, metadata["pathway_outputs"], git=True)
    export_frame(build_tcga(args.history, args.exp, args.cbio), "tcga.tsv", args.out)
    if args.cptac_cache is not None:
        verify_files(args.cptac_cache, metadata["cptac_sha256"])
        export_frame(build_cptac(args.cptac_cache), "cptac.tsv", args.out)
    else:
        print("CPTAC cache not supplied: cptac.tsv skipped (not used by thesis v11.x)")
    for name in ["node03/factor_survival_cox.tsv", "node04/archetype_selection.tsv", "node06/mprs_cv_folds.tsv"]:
        path = args.history / "outputs" / name
        (args.out / path.name).write_bytes(path.read_bytes().replace(b"\r\n", b"\n"))
    print("tcga.tsv and node tables written to", args.out)


if __name__ == "__main__":
    main()
