"""Stage 00 - write the canonical cohort table used by every downstream stage."""
import sys, pathlib, pandas as pd
ROOT = pathlib.Path(__file__).resolve().parents[2]; sys.path.insert(0, str(ROOT / "src"))
from lusc.cohort import build_cohort, denominators
man = pd.read_csv(sys.argv[1] if len(sys.argv) > 1 else ROOT / "tests/fixtures/cohort_manifest.tsv", sep="\t")
c = build_cohort(man)
out = pathlib.Path(sys.argv[2]) if len(sys.argv) > 2 else ROOT / "results/00_cohort"; out.mkdir(parents=True, exist_ok=True)   # v7: optional out dir
c.to_csv(out / "canonical_cohort.tsv", sep="\t", index=False)
pd.Series(denominators(c)).to_csv(out / "denominators.tsv", sep="\t", header=["n"])
print(denominators(c))
