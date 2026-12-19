"""Materialise reportable results with reproducible row selectors and file digests.

No dependency on a legacy metric or manually rounded result. Unit conversions
precede rounding. This release's input hashes are retained for private audit.
"""
from functools import lru_cache
from hashlib import sha256
import json
import math
from pathlib import Path
import re
import sys
import pandas as pd

EN = "Elastic net (3 views)"
RNA = "Elastic net (RNA)"
MG = "MOGONET (3 views)"
TARGET = "Target score (19 genes)"
SUB = "Subtype only"
STRICT = "Subtype disjoint_minus_genes"


def digest(path):
    h = sha256()
    with Path(path).open("rb") as f:
        for chunk in iter(lambda: f.read(1024 * 1024), b""):
            h.update(chunk)
    return h.hexdigest()


class Register:
    def __init__(self, base):
        self.base = Path(base)
        self.records = {}

    @lru_cache(maxsize=48)
    def read(self, source):
        return pd.read_table(self.base / (source + ".tsv"), float_precision="round_trip")

    def get(self, name, source, field="n", digits=0, *, where=None, op="one", multiplier=1):
        if not re.fullmatch("[a-zA-Z0-9_]+", name) or name in self.records:
            raise ValueError(f"Bad or duplicate key {name}")
        frame = self.read(source)
        where = where or {}
        for k, v in where.items():
            frame = frame.loc[frame[k].eq(v)]
        if frame.empty:
            raise KeyError((source, where, name))
        values = frame[field]
        if op == "one":
            if len(values) != 1:
                raise ValueError(f"Ambiguous {name} ({len(values)} rows)")
            v = values.iloc[0]
        elif op in ("min", "max", "sum", "median", "nunique", "count"):
            v = getattr(values, op)()
        elif op == "below_05":
            v = (values < .05).sum()
        elif op == "above_one":
            v = (values > 1).sum()
        else:
            raise ValueError(op)
        x = float(v) * multiplier
        if not math.isfinite(x) or (digits == 0 and not x.is_integer()):
            raise ValueError((name, x))
        self.records[name] = dict(source=source + ".tsv", where=where, field=field,
                                  operation=op, matched_rows=len(values), multiplier=multiplier,
                                  value=int(x) if digits == 0 else x, places=digits, printed=f"{x:.{digits}f}")

    def fields(self, source, where, specs):
        for spec in specs.split():
            key, field, *digits = spec.split("/")
            self.get(key, source, field, int(digits[0]) if digits else 0, where=where)


def catalogue(base):
    r = Register(base)
    add, cols = r.get, r.fields
    for name in ("union", "neoadjuvant", "eligible", "rna", "methylation", "mirna", "three_view",
                 "mc3", "cna", "dna", "dna_missing", "cna_only", "both_missing", "prediction",
                 "three_view_unlabelled", "labelled_incomplete", "os", "os_factors", "os_clinical",
                 "os_dna", "os_dna_adjusted", "paired_rna", "paired_methylation", "paired_mirna"):
        add(name, "cohort/flow", where={"key": name})
    for key in ["prediction", "dna", "labelled_incomplete"]:
        add(key+"_pos", "cohort/flow", "altered", where={"key": key})
        if key in {"prediction", "dna"}:
            add(key+"_neg", "cohort/dna_patterns",
                where={"cohort": key, "NFE2L2": 0, "KEAP1": 0, "CUL3": 0})
    for key in ["os", "os_factors", "os_clinical", "os_dna", "os_dna_adjusted"]:
        add(key+"_events", "cohort/flow", "events", where={"key": key})
    cols("cohort/characteristics", {"group": "eligible"},
         "classical/classical primitive/primitive basal/basal secretory/secretory absolute/absolute "
         "age/age_median sites/sites male/male smokingNA/smoking_missing packsNA/pack_years_missing")
    cols("cohort/centroid_summary", {"model": "original"}, "ref/reference_n refpred/reference_in_benchmark "
         "refagree/agreement_with_reference reftargets/target_genes")
    cols("cohort/centroid_summary", {"model": "disjoint_minus_genes"},
         "outsideref/reference_n reclass/changed_benchmark")
    cols("cohort/overlap", {"rna": 1, "methylation": 1, "mirna": 1}, "rawthree/raw")
    cols("cohort/overlap", {"rna": 1, "methylation": 0, "mirna": 0}, "onlyrna/eligible")
    for view, code in [("RNA", "rna"), ("miRNA", "mir")]:
        cols("de_s18/summary", {"screen": "eligible", "view": view},
             f"{code}tested/genes {code}q/q05 {code}up/up {code}down/down {code}prior/df_prior/2")
    cols("cohort/markers", {"gene": "SFTPC"},
         "sftpc/mean_delta/2 sftlo/ci_low/2 sfthi/ci_high/2 sftmin/loo_mean_min/2 sftmax/loo_mean_max/2")
    cols("omics/dmp_summary", {}, "cpgtested/tested cpgq/q05 gains/gained losses/lost")
    cols("omics/methylation_context", {"direction": "gained", "category": "Island"},
         "islands/n_tested islandgains/n_dmp islandor/OR/2 islandlo/lo/2 islandhi/hi/2")
    cols("omics/methylation_context", {"direction": "lost", "category": "OpenSea"},
         "seas/n_tested sealoss/n_dmp seaor/OR/2 sealo/lo/2 seahi/hi/2")
    cols("omics/cis_summary", {"sample": "primary", "region": "promoter"},
         "cisfamily/family promoters/pairs promrho/median/3 promsig/negative_q promnegative/negative")
    add("promneg", "omics/cis_summary", "fraction", 1, where={"sample": "primary", "region": "promoter"},
        multiplier=100)
    cols("omics/cis_summary", {"sample": "primary", "region": "body"},
         "bodies/pairs bodyrho/median/3")
    cols("omics/cis_summary", {"sample": "partial", "region": "promoter"}, "prompart/median/3")
    cols("omics/cis_summary", {"sample": "unfiltered", "region": "promoter"}, "ciswide/family promwide/median/3")
    for source, prefix in [("all", "allpairs"), ("pairs", "candidates")]:
        path = "omics/mirna_target_" + source
        add(prefix, path, "gene", op="count")
        add(prefix+"mir", path, "mirna", op="nunique")
        add(prefix+"genes", path, "gene", op="nunique")
    control = "omics/mirna_target_control"
    add("targetor", control, "OR", op="above_one")
    for field in ("q", "q_perm_all", "q_perm_subtype"):
        add("target_"+field, control, field, op="below_05")
    for code in ("429", "200b"):
        cols(control, {"mirna": "hsa-mir-"+code}, f"or{code}/OR/2 hits{code}/anticorrelated_targets "
             f"targets{code}/n_targets_expressed other{code}/n_other otherhits{code}/anticorrelated_other")
    for c in ("GOBP", "KEGG"):
        cols("gsea/families", {"ranking": "tumour_vs_normal", "collection": c},
             f"{c}n/eligible {c}sig/significant {c}plus/positive {c}minus/negative")
    add("unavailable", "gsea/families", "unavailable", op="sum")
    add("pathways", "latent/progeny_tumour_normal", "q", op="below_05")
    cols("v113/subtype_tracks", {"key": "SOX2_amp"}, "soxhits/Classical_events soxn/Classical_n")
    add("soxpct", "v113/subtype_tracks", "Classical", 1, where={"key": "SOX2_amp"}, multiplier=100)
    for code, view in [("R", "mRNA"), ("M", "methylation"), ("U", "miRNA")]:
        cols("latent/mofa_variance", {"design": "union", "view": view},
             f"features{code}/n_features rtwo{code}/total_pct/1")
    cols("latent/mofa_variance", {"design": "union", "view": "mRNA"}, "k/active_factors seed/seed")
    cols("latent/mofa_missing_views", {"factor": "Factor3"}, "sdratio/sd_ratio_missing_over_complete/2")
    for fc in [1, 2, 3, 4, 5, 6, 7, 13]:
        cols("latent/mofa_stability", {"factor": f"Factor{fc}"}, f"recover{fc}/recovered")
    add("batchhits", "batch/axis_tests", "q", where={"adjustment": "residual"}, op="below_05")
    add("batchsize", "batch/axis_tests", "q", where={"adjustment": "residual"}, op="count")
    cols("batch/plate_adjusted", {"model": "fixed", "factor": "Factor1"}, "platen/n plates/plates")
    for idx, key in enumerate(("all", "1-97", "24-34 or 75-82", "DLG or ETGE")):
        cols("cohort/nfe2l2_positions", {"cohort": "dna", "protein_start": key},
             f"mut{idx}/records carriers{idx}/patients")
    cols("nrf2_target_score_stats", {"subtype": "All"},
         "sauc/AUROC/3 sauclo/auc_lo/3 sauchi/auc_hi/3 scoregap/median_diff/3 scorelo/diff_lo/3 "
         "scorehi/diff_hi/3 scoresd/score_sd/3 highref/high_reference")
    cols("nrf2_target_score_stats", {"subtype": "Classical"},
         "classpos/n_altered classneg/n_reference classauc/AUROC/3 highclass/high_reference")
    for m, prefix in [("unadjusted", "raw"), ("subtype_estimate", "adj"),
                      ("subtype_only", "sub"), ("estimate_only", "pur")]:
        for fc in ([1, 2, 5, 6] if prefix in ("raw", "adj") else [1]):
            ident = prefix + str(fc)
            cols("latent/mofa_nrf2_sensitivities", {"model": m, "factor": f"Factor{fc}"},
                 f"{ident}/difference_sd/3 {ident}lo/lo/3 {ident}hi/hi/3")
    cols("endpoints/endpoint_summary", {"endpoint": "OS"}, "medianOS/median_months/1 follow/reverse_km_months/1 "
         "riskfive/at_risk_5y")
    add("minos", "endpoints/cox_models", "fdr_factors", 3, op="min",
        where={"endpoint": "OS", "model": "factor", "term": "score"})
    for e in ["DSS", "PFI"]:
        cols("endpoints/cox_models", {"endpoint": e, "model": "factor", "predictor": "F7", "term": "score"},
             f"{e}n/n {e}events/events {e}hr/HR/2 {e}lo/lo/2 {e}hi/hi/2 {e}q/fdr_factors/3 {e}both/q_secondary_26/3")
    cols("endpoints/deletion_ranges", {"endpoint": "PFI", "predictor": "F7"}, "pfileft/q_below_05")
    cols("endpoints/dna_models", {"endpoint": "OS", "model": "dna_full", "term": "dna"},
         "hrdna/HR/2 hrdnalo/lo/2 hrdnahi/hi/2")
    for model, code in [(EN, "en"), (RNA, "rnaen"), (MG, "mg"), (MG+" single", "single"),
                        (TARGET, "score"), (SUB, "subtype"), (STRICT, "strict"),
                        (EN+" seeded", "enrepeat"), (RNA+" seeded", "rnarepeat")]:
        cols("benchmark/summary", {"model": model}, f"{code}auc/AUROC/3 {code}ap/AP/3")
    cols("benchmark/summary", {"model": MG}, "extreme/extreme ties/tied_pairs comparisons/pairs "
         "preds/predictions randomap/random_ap/3 wrong/extreme_wrong flips/changed flipped/people_changed mgbrier/Brier/3")
    cols("benchmark/summary", {"model": EN}, "enpooled/pooled_auc/3 enbrier/Brier/3")
    for extra, code in [("", "diff"), (" seeded", "repeatdiff")]:
        cols("benchmark/contrasts", {"metric": "AUROC", "model": EN+extra, "reference": RNA+extra},
             f"{code}/difference/3 {code}lo/lo/3 {code}hi/hi/3 {code}p/p/3 {code}wins/wins {code}n/n")
    for name, code in [("MOGONET", "gcn"), ("Elastic net", "net")]:
        cols("bench_biomarkers/biomarker_overlap", {"method": name, "reference": "WikiPathways NRF2 pathway"},
             f"{code}top/n_top {code}overlap/overlap {code}background/universe_size {code}fold/fold/2")
    for prefix, code in [("allviews", EN), ("rnaonly", RNA)]:
        cols("benchmark/strata", {"assignment": "original", "model": code},
             f"{prefix}In/within/3 {prefix}Out/between/3")
    add("samepairs", "benchmark/strata", "same_pairs", where={"assignment": "original", "model": EN})
    add("sharepairs", "benchmark/strata", "within_fraction", 3, where={"assignment": "original", "model": EN})
    cols("bench_biomarkers/cutoff_sensitivity", {"reference": "WikiPathways NRF2 pathway"},
         "tiesize/tied tieslots/slots tielists/lists tiehits/min_hits tiefold/min_fold/2 tieq/max_q/3")
    return r.records


def macros(metrics):
    return "".join(r"\expandafter\def\csname result@" + key + r"\endcsname{\ensuremath{" +
                   entry["printed"] + "}}\n" for key, entry in sorted(metrics.items()))


def build(base):
    base = Path(base)
    hashes = {p.relative_to(base).as_posix(): digest(p) for p in sorted(base.rglob("*"))
              if p.is_file() and p.relative_to(base).parts[0] not in ("figures", "tables", "manifest.json")}
    return {"edition": "11.6", "inputs_sha256": hashes, "metrics": catalogue(base)}


if __name__ == "__main__":
    root = Path(sys.argv[1])
    release = build(root)
    (root / "manifest.json").write_text(json.dumps(release, indent=2, allow_nan=False) + "\n")
    (root / "tables").mkdir(exist_ok=True)
    (root / "tables/numbers.tex").write_text(macros(release["metrics"]))
    print(len(release["inputs_sha256"]), "inputs,", len(release["metrics"]), "reportable quantities")
