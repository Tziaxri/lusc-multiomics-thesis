"""Stage s99 (code v7): single source of truth for every number in thesis v11.5.

Recomputes all metrics from the pipeline outputs (src/lusc/metrics.py) and writes
  results/metrics_manifest.json   observed values with SHA-256 of each source file, comparison precision, Phase-1 claim ID
With --init-canonical it also (re)creates config/canonical_numbers.tsv, the reviewed expected values that
tests/test_headline_numbers.py checks every later run against. run_v12.sh never passes --init-canonical.

Usage: python s99_metrics_manifest.py <out_dir> <verification_dir> <patients.tsv> <lung_dir> <manifest.json> [--init-canonical <canonical.tsv>]
"""
import sys, os, json, hashlib, datetime, pathlib
import pandas as pd
sys.path.insert(0, str(pathlib.Path(__file__).resolve().parents[2] / "src"))
from lusc.metrics import collect, fmt

out, ver, pat, lung, man = sys.argv[1:6]
init = sys.argv[sys.argv.index("--init-canonical") + 1] if "--init-canonical" in sys.argv else None
df = collect(out, ver, pat, lung)
den = pd.read_csv(os.path.join(out, "00_cohort/denominators.tsv"), sep="\t", index_col=0)["n"]
extra = [dict(claim_id="K", macro=k, value=int(v), spec="int", thesis=None, source="00_cohort/denominators.tsv", label=f"Cohort denominator {k}", category="cohort")
         for k, v in den.items() if k not in set(df.macro)]
df = pd.concat([df, pd.DataFrame(extra)], ignore_index=True)

_h = {}
def sha(src):
    f = src.split(":")[0].split(" + ")[0].strip()
    p = os.path.join(lung, f[5:]) if f.startswith("LUNG/") else os.path.join(out, f.replace("*.tsv", "go_themes_de.tsv"))
    if p not in _h: _h[p] = hashlib.sha256(open(p, "rb").read()).hexdigest() if os.path.exists(p) else None
    return _h[p]

def thesis_match(r):
    if r.thesis is None or (isinstance(r.thesis, float) and pd.isna(r.thesis)): return None
    if r.spec == "str": return str(r.value) == str(r.thesis)
    return fmt(r.value, r.spec) == fmt(float(r.thesis), r.spec)

rec = []
for _, r in df.iterrows():
    v = r.value.item() if hasattr(r.value, "item") else r.value
    rec.append(dict(macro=r.macro, value=v, rounded=fmt(v, r.spec), spec=r.spec, claim_id=r.claim_id, category=r.category,
                    thesis_v11_4=r.thesis, thesis_match=thesis_match(r), label=r.label, source=r.source, source_sha256=sha(r.source)))
J = dict(generated=datetime.datetime.now().isoformat(timespec="seconds"), code_version="v7", results_dir=str(out),
         upstream={"msc_thesis": ["a2ca82ca442653adea17dafdebc3ba612cf061f6", "4066a3f0c6b353ed9129e8c8505a2e72b70b3f32"],
                   "tcga-lusc-multiomics": "22f829163fca360de1d04f9b02b177a2ccc8f977"},
         n_metrics=len(rec), n_headline_claims=int(df[df.category == "headline"].claim_id.nunique()),
         thesis_mismatches=[x["macro"] for x in rec if x["thesis_match"] is False], metrics=rec)
pathlib.Path(man).parent.mkdir(parents=True, exist_ok=True)
json.dump(J, open(man, "w"), indent=1, default=str, ensure_ascii=False)
print(f"metrics {len(rec)}; headline claims covered {J['n_headline_claims']}/58; thesis mismatches {J['thesis_mismatches']}")

if init:
    CORR = {"pctSOXtwoAmpClassical": "corrected_in_v11.5"}
    C = pd.DataFrame([dict(macro=x["macro"], canonical=x["rounded"], spec=x["spec"], thesis_v11_4=x["thesis_v11_4"],
                           thesis_status=CORR.get(x["macro"], "match" if x["thesis_match"] else ("new_in_v11.5" if x["thesis_match"] is None else "MISMATCH")),
                           claim_id=x["claim_id"], category=x["category"], label=x["label"], source=x["source"]) for x in rec])
    if (C.thesis_status == "MISMATCH").any(): sys.exit(f"unreviewed thesis mismatches: {C[C.thesis_status=='MISMATCH'].macro.tolist()}")
    C.to_csv(init, sep="\t", index=False); print("wrote", init, len(C))
