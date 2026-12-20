"""Ensure staged inputs are checked before any production analysis."""
from pathlib import Path
import sys
import pytest

sys.path.insert(0, str(Path(__file__).resolve().parents[1]))
from workflow.v116.inputs import digest, validate, check


def test_directory_digest_covers_names_contents_and_membership(tmp_path):
    p = tmp_path / "sub"
    p.mkdir()
    x = p / "x"
    x.write_text("original")
    expected = digest(tmp_path)
    x.write_text("changed")
    assert digest(tmp_path) != expected
    x.write_text("original")
    assert digest(tmp_path) == expected
    x.rename(p / "y")
    assert digest(tmp_path) != expected
    x.write_text("original")
    assert digest(tmp_path) != expected


def test_missing_changed_and_repeated_input_rejected(tmp_path):
    f = tmp_path / "test"
    f.write_text("known snapshot")
    spec = [("base", "test", digest(f))]
    assert validate(spec, {"base": tmp_path}) == 1
    with pytest.raises(ValueError, match="Duplicate"):
        validate(spec * 2, {"base": tmp_path})
    with pytest.raises(ValueError, match="missing"):
        validate(spec, {"base": tmp_path / "absent"})
    f.write_text("other snapshot")
    with pytest.raises(ValueError, match="mismatch"):
        validate(spec, {"base": tmp_path})


def test_project_inputs_clean():
    assert check({}, project_only=True) >= 55


def test_full_release_requires_configured_external_sources():
    with pytest.raises(ValueError, match="required"):
        check({})
