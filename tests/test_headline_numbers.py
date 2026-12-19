"""Historical metric compatibility against v7 and its v11.4 traceability fields.

These checks cover the registered expectations, not every number in the manuscript.
LUSC_RESULTS selects the historical results and LUSC_VERIFICATION the rebuilt inputs.
"""
import os, re, json, math, pathlib, sys
import pandas as pd, pytest
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from lusc.metrics import collect, fmt

RES = pathlib.Path(os.environ.get("LUSC_RESULTS", ROOT / "results/v12"))
CANON = pd.read_csv(ROOT / "config/canonical_numbers.tsv", sep="\t", dtype=str, keep_default_na=False)
if not (RES / "mofa_fit_summary.tsv").exists():
    pytest.skip(f"no pipeline outputs in {RES}; run run_v12.sh first", allow_module_level=True)

def _lung():
    if os.environ.get("LUNG"): return os.environ["LUNG"]
    p = ROOT / "config/local_paths.env"
    if p.exists():
        for line in p.read_text().splitlines():
            m = re.match(r"\s*LUNG=(.+)", line)
            if m: return m.group(1).strip().strip('"')
    return None
LUNG = _lung() if _lung() and os.path.isdir(_lung()) else None
VERIFICATION = pathlib.Path(os.environ.get("LUSC_VERIFICATION", ROOT / "build/verification"))
OBS = collect(RES, VERIFICATION, ROOT / "data/frozen/project/tcga_nrf2_scores_cnv.tsv", LUNG).set_index("macro")
DEN = pd.read_csv(RES / "00_cohort/denominators.tsv", sep="\t", index_col=0)["n"]

def observed(macro):
    if macro in OBS.index: return OBS.loc[macro, "value"]
    if macro in DEN.index: return int(DEN[macro])
    return None

def same(a, b, spec):
    if spec == "str": return str(a) == str(b)
    x, y = fmt(a, spec), fmt(float(b), spec)
    return (math.isnan(x) and math.isnan(y)) or x == y

ROWS = CANON.to_dict("records")

@pytest.mark.parametrize("row", ROWS, ids=[r["macro"] for r in ROWS])
def test_reproduces_canonical(row):
    v = observed(row["macro"])
    if v is None and row["source"].startswith("LUNG/") and LUNG is None:
        pytest.skip("raw benchmark directory (LUNG) not available")
    assert v is not None, f"{row['macro']} not produced by the pipeline"
    assert same(v, row["canonical"], row["spec"]), f"{row['macro']}: observed {fmt(v, row['spec'])} vs canonical {row['canonical']} ({row['source']})"

HEAD = [r for r in ROWS if r["thesis_v11_4"] != ""]

@pytest.mark.parametrize("row", HEAD, ids=[r["macro"] for r in HEAD])
def test_matches_printed_thesis(row):
    v = observed(row["macro"])
    if v is None and LUNG is None: pytest.skip("raw benchmark directory (LUNG) not available")
    if row["thesis_status"] == "corrected_in_v11.5":
        assert not same(v, row["thesis_v11_4"], row["spec"]), f"{row['macro']} now matches v11.4; drop the correction flag"
        assert same(v, row["canonical"], row["spec"])
    else:
        assert same(v, row["thesis_v11_4"], row["spec"]), f"{row['macro']}: observed {fmt(v, row['spec'])} vs thesis v11.4 {row['thesis_v11_4']}"

def test_all_58_headline_claims_covered():
    ids = set(CANON.claim_id[CANON.category == "headline"])
    assert ids == {f"C{i:02d}" for i in range(58)}, sorted({f"C{i:02d}" for i in range(58)} - ids)

def test_no_unverified_numbers():
    assert not CANON.thesis_status.str.contains("UNVERIFIED|MISMATCH").any()

def test_manifest_in_sync():
    p = ROOT / "results/metrics_manifest.json"
    if not p.exists(): pytest.skip("results/metrics_manifest.json not written yet (stage s99)")
    M = {m["macro"]: m for m in json.load(open(p))["metrics"]}
    missing = set(CANON.macro) - set(M)
    assert not missing, sorted(missing)[:10]
    bad = [k for k in CANON.macro if not same(M[k]["value"], CANON.set_index("macro").loc[k, "canonical"], M[k]["spec"])]
    assert not bad, bad[:10]

def test_macro_names_latex_safe():
    assert CANON.macro.str.fullmatch(r"[A-Za-z]+").all()
    assert not CANON.macro.duplicated().any()
