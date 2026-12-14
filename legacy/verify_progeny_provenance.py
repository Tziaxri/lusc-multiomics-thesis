# LEGACY (code v7): Release check from Tziaxri/tcga-lusc-multiomics; expects results/03_rna_functional/progeny_validation/release_results_sha256.json, which this repository does not produce. The PROGENy implementation is still tested by tests/test_progeny.R against the fixtures in tests/fixtures/progeny.
"""Verify pinned fixture bytes and preservation of the released result tables."""
import hashlib
import json
from pathlib import Path

ROOT = Path(__file__).resolve().parents[1]
FX = ROOT / "tests/fixtures/progeny"
manifest = json.loads((FX / "provenance.json").read_text())
for name, expected in manifest["files_sha256"].items():
    assert hashlib.sha256((FX / name).read_bytes()).hexdigest() == expected, name
released = json.loads((ROOT / "results/03_rna_functional/progeny_validation/release_results_sha256.json").read_text())
for name, expected in released.items():
    assert hashlib.sha256((ROOT / name).read_bytes()).hexdigest() == expected, name
print(f"PASS: {len(manifest['files_sha256'])} pinned fixture files; {len(released)} released tables unchanged")
