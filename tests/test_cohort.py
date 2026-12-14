import sys, pathlib
import pandas as pd, pytest
ROOT = pathlib.Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT / "src"))
from lusc.cohort import build_cohort, denominators

MAN = pd.read_csv(ROOT / "tests/fixtures/cohort_manifest.tsv", sep="\t")
CANON = pd.read_csv(ROOT / "config/canonical_numbers.tsv", sep="\t").set_index("macro")["canonical"]

def test_canonical_denominators():
    d = denominators(build_cohort(MAN))
    for k, v in d.items():
        assert v == int(CANON[k]), (k, v, CANON[k])

def test_membership_is_nested():
    c = build_cohort(MAN)
    assert (c.analysis_os <= c.complete).all() and (c.complete <= c.eligible).all()

def test_neoadjuvant_never_in_analysis():
    c = build_cohort(MAN)
    assert not c.loc[c.neoadjuvant, ["eligible", "complete", "analysis_os"]].any().any()

def test_admin_censoring_only_shortens():
    a, b = build_cohort(MAN), build_cohort(MAN, admin_censor_days=1825)
    assert (b.os_time.fillna(0) <= a.os_time.fillna(0)).all()
    assert b.os_event.sum() <= a.os_event.sum()

def test_duplicate_patients_rejected():
    with pytest.raises(ValueError):
        build_cohort(pd.concat([MAN, MAN.head(1)]))
