"""Negative tests for release scope, validity and changes in source or precision."""
from pathlib import Path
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
    lock.write_text("key\texpected\ttolerance\tprinted\tsource\tfield\nestimate\t3.678\t1e-8\t3.68\tfake.tsv\tn\n")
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
