"""No research files or network required for provenance tests."""
from hashlib import sha256
import json
from pathlib import Path
import re
import sys
import zipfile

import pytest

ROOT = Path(__file__).resolve().parents[1]
sys.path.insert(0, str(ROOT))
from tools.check_figure_sources import HISTORICAL, check_code, git_blob, matches, source_url


def test_artwork_bytes_matter_even_if_names_change(tmp_path):
    image = b"fixture, not a genuine paper image"
    registry = [{"key": "example", "sha256": sha256(image).hexdigest()}]
    tree = tmp_path / "source"
    tree.mkdir()
    f = tree / "old-name.png"
    f.write_bytes(image)
    assert matches([tree], registry) == matches([f], registry) == {"example"}
    archive = tmp_path / "new.zip"
    with zipfile.ZipFile(archive, "w") as z:
        z.writestr("diagrams/new-name.png", image)
        z.writestr("../unused.txt", b"no extraction")
        z.writestr("original.txt", image)
    assert matches([archive], registry) == {"example"}
    assert not (tmp_path / "diagrams").exists()
    f.write_bytes(b"changed")
    assert not matches([tree], registry)
    with pytest.raises(ValueError):
        matches([tree / "missing"], registry)


def test_pinned_sources_use_full_revisions_and_valid_hosts():
    code = json.loads((ROOT / "config/v117_plot_sources.json").read_text())
    for key, row in code.items():
        assert key.isalnum() and re.fullmatch(r"[a-f0-9]{40}", row["ref"])
        assert re.fullmatch(r"[a-f0-9]{40}", row["sha"])
        assert row["ref"] in source_url(row)
        assert not Path(row["path"]).is_absolute() and ".." not in Path(row["path"]).parts
        assert source_url(row).startswith(("https://github.com/", "https://gitlab.com/"))
    assert "/-/blob/" in source_url(code["dzclin"])
    art = json.loads((ROOT / "config/v117_reference_art.json").read_text())
    assert len({r["key"] for r in art}) == len(art) == len({r["sha256"] for r in art})
    assert len(HISTORICAL) == 7 and HISTORICAL.issubset({r["key"] for r in art})
    for row in art:
        assert row["licence_or_status"] and row["source_url"].startswith("https://")
        assert re.fullmatch(r"[a-f0-9]{64}", row["sha256"])


def test_exact_git_object_identity_without_network_calls(tmp_path):
    f = tmp_path / "owner" / "repo" / "script.py"
    f.parent.mkdir(parents=True)
    f.write_bytes(b"")
    assert git_blob(f) == "e69de29bb2d1d6434b8b29ae775ad8c2e48c5391"
    registry = {"script": {"repo": "owner/repo", "path": f.name, "sha": git_blob(f)}}
    assert not check_code(tmp_path, registry)
    f.write_bytes(b"\n")
    assert check_code(tmp_path, registry) == ["script"]
    (tmp_path / "script").write_bytes(b"")
    assert not check_code(tmp_path, registry)


def test_method_links_resolve_to_the_indexed_files_and_distinct_plot_functions():
    text = (ROOT / "docs/FIGURE_METHODS.md").read_text()
    links = dict(re.findall(r"^\[(\w+)\]: (https://\S+)$", text, re.M))
    sources = json.loads((ROOT / "config/v117_plot_sources.json").read_text())
    assert {v.split("#", 1)[0] for v in links.values()} == {source_url(r) for r in sources.values()}
    assert set(links) == set(re.findall(r"\]\[(\w+)\]", text))

    # These functions share one R file. A correct file URL can still open the wrong plot.
    fit = source_url(sources["limmaSA"])
    assert links["limmaVolcano"] == fit + "#L3"
    assert links["limmaSA"] == fit + "#L193"
    assert links["mfcheck"] == source_url(sources["mfqc"]) + "#L119"
    assert links["mfqc"] == source_url(sources["mfqc"]) + "#L186"
