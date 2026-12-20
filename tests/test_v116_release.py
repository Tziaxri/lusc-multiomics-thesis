"""Negative tests for release scope, validity and changes in source or precision."""
from pathlib import Path
import json
import os
import sys

import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow.v116.manifest import Register, macros
from workflow.v116.verify_release import compare, verify


def test_repeated_key_invalid_value_and_vague_selector_fail(tmp_path):
    (tmp_path / "fake.tsv").write_text("group\tn\nAA\t2\nBB\t3\nCC\tNA\n")
    reg = Register(tmp_path)
    reg.get("n", "fake", where={"group": "AA"})
    assert reg.records["n"]["value"] == 2
    assert r"\ensuremath{2}" in macros(reg.records)
    with pytest.raises(ValueError, match="duplicate"):
        reg.get("n", "fake")
    with pytest.raises(ValueError, match="Ambiguous"):
        reg.get("duplicate", "fake")
    with pytest.raises(ValueError):
        reg.get("missing", "fake", where={"group": "CC"})
    with pytest.raises(KeyError):
        reg.get("absent", "fake", where={"group": "DD"})


@pytest.mark.parametrize("bad", ["value", "printed", "source", "field", "extra"])
def test_locked_expected_cell(tmp_path, bad):
    (tmp_path / "fake.tsv").write_text("n\n3.678\n")
    reg = Register(tmp_path)
    reg.get("estimate", "fake", digits=2)
    lock = tmp_path / "test.tsv"
    selector = json.dumps(dict(where={}, operation="one", multiplier=1, matched_rows=1, places=2))
    lock.write_text("key\texpected\ttolerance\tprinted\tsource\tfield\tselector\n"
                    f"estimate\t3.678\t1e-8\t3.68\tfake.tsv\tn\t{selector}\n")
    compare(reg.records, lock)
    if bad == "extra":
        reg.records["second"] = reg.records["estimate"]
    else:
        reg.records["estimate"][bad] = 3.6781 if bad == "value" else "unexpected"
    with pytest.raises(ValueError):
        compare(reg.records, lock)


@pytest.mark.skipif(not os.environ.get("LUSC_V116"), reason="Provide a completed release to verify artefacts")
def test_generated_release():
    verify(Path(os.environ["LUSC_V116"]))


def test_table_prints_true_zero_after_rounding():
    from workflow.v116.tables import fmt

    assert fmt(-0.00029, 3) == "$0.000$"
    assert fmt(-0.00051, 3) == "$-0.001$"
    assert fmt(0.284767, 2) == "$0.28$"


def test_reproducible_gzip_stage(tmp_path):
    """Two unchanged data copies have stable digests without any real patient data."""
    import subprocess
    import pandas as pd

    script = Path(__file__).resolve().parents[1] / "workflow/stages/s26_nrf2_benchmark_prepare.py"
    population = [f"example{i}" for i in range(40)]
    frame = pd.DataFrame({"nrf2_altered": [0, 1] * 20, "three_view": True, "profiled": True},
                         index=population)
    frame.to_csv(tmp_path / "nrf2_labels.tsv", sep="\t")
    files = ("rna_log2rsem.tsv.gz", "methylation_mvalues.tsv.gz", "mirna_log2.tsv.gz")
    for filename in files:
        pd.DataFrame({"TEST": range(40)}, index=population).to_csv(tmp_path / filename, sep="\t")
    for root in ("first", "second"):
        subprocess.run([sys.executable, str(script), tmp_path, tmp_path, tmp_path / root], check=True)
    for filename in files:
        a = (tmp_path / "first" / filename).read_bytes()
        assert a[4:8] == bytes(4)
        assert a == (tmp_path / "second" / filename).read_bytes()


def test_different_selector_same_rounded_number_fails(tmp_path):
    (tmp_path / "t.tsv").write_text("group\tn\nAA\t2\nBB\t2\n")
    reg = Register(tmp_path)
    reg.get("n", "t", where={"group": "BB"})
    lock = tmp_path / "locked.tsv"
    lock.write_text('key\texpected\ttolerance\tprinted\tsource\tfield\tselector\n'
                    'n\t2\t0\t2\tt.tsv\tn\t{"where":{"group":"AA"},"operation":"one","multiplier":1,"matched_rows":1,"places":0}\n')
    with pytest.raises(ValueError):
        compare(reg.records, lock)
