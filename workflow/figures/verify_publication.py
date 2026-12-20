"""Verify a complete publication run without opening any private measurement file."""
import argparse
from hashlib import file_digest
import json
from pathlib import Path
import re

from PIL import Image
from lusc.figstyle import PRINT_PROFILES
from render_publication import SECTIONS, EXTRAS

ROOT = Path(__file__).resolve().parents[2]
NATIVE = {"clinical-coverage", "linked-atlas", "mofa-levels"}
STUDY = {k.replace("_", "-") for section in SECTIONS.values() for k in section.split()}
OPTIONAL = {k.replace("_", "-") for section in EXTRAS.values() for k in section.split()}
OVERVIEW_INPUTS = {
    "nrf2_labels.tsv", "nrf2_target_score.tsv", "nrf2_target_z.tsv",
    "latent/mofa_stability.tsv", "latent/mofa_nrf2_sensitivities.tsv",
    "benchmark/predictions.tsv", "bench_data/folds.tsv", "bench_data/labels.tsv",
    "benchmark/contrasts.tsv",
}
PRIVATE = re.compile(r"(TCGA-[a-zA-Z0-9]{2}-[a-zA-Z0-9]{4}|/home/|/Users/|file://)")


def check_paths(results, destination, build, details):
    """Fail before any work if an export would mix with a source directory."""
    if not (Path(results) / "v113/patient_tracks.tsv").is_file():
        raise ValueError("A completed analysis with tumour tracks is required")
    if details and not (Path(details) / "source.json").is_file():
        raise ValueError("Expected the manifest in FIGURE_DETAILS")
    out = Path(destination).resolve()
    for location in [results, build, details]:
        if not location:
            continue
        protected = Path(location).resolve()
        if out == protected or protected in out.parents or out in protected.parents:
            raise ValueError("Separate the export from the results, build and private inputs")
    if out.exists() or Path(destination).is_symlink():
        raise ValueError("Choose a new export directory")


def file_checks(file, expected, record):
    if file.is_symlink() or not file.is_file():
        raise ValueError(f"Missing regular file {file.name}")
    with file.open("rb") as stream:
        if file_digest(stream, "sha256").hexdigest() != expected:
            raise ValueError(f"Changed output {file.name}")
    if file.suffix in (".png", ".tif"):
        with Image.open(file) as im:
            res = im.info.get("dpi", (0, 0))
            if any(abs(axis - record["dpi"]) > .5 for axis in res):
                raise ValueError(f"Incorrect raster resolution in {file.name}")
            for length, pixels in zip(("width_mm", "height_mm"), im.size):
                if abs(pixels * 25.4 / record["dpi"] - record[length]) > .16:
                    raise ValueError(f"Incorrect raster size in {file.name}")
            im.verify()
    elif file.suffix == ".svg":
        text = file.read_text(encoding="utf-8")
        if "<text" not in text or PRIVATE.search(text):
            raise ValueError(f"Check text or local identifiers in {file.name}")
    elif file.suffix == ".pdf":
        with file.open("rb") as stream:
            if not stream.read(8).startswith(b"%PDF-"):
                raise ValueError(f"Invalid PDF header in {file.name}")
    elif file.suffix == ".eps":
        text = file.read_text(encoding="latin-1")
        if (not text.startswith("%!PS-Adobe-3.0 EPSF") or "FontType 42" not in text
                or PRIVATE.search(text)):
            raise ValueError(f"Check EPS format or identifiers in {file.name}")


def check_profile(folder, profile, draft=False, overview=False):
    if folder.is_symlink() or not folder.is_dir():
        raise ValueError("A profile must be a regular directory")
    reviewed = json.loads((ROOT / "config/v117_art_sources.json").read_text())
    width, dpi, *_ = PRINT_PROFILES[profile]
    found, values = {}, {}
    groups = [(False, OPTIONAL)] if overview else [(False, STUDY), (True, NATIVE)]
    if overview:
        reviewed = {name: reviewed[name] for name in OVERVIEW_INPUTS}
    for native, keys in groups:
        path = folder / "R" if native else folder
        index_file = path / "figure_index.json"
        if path.is_symlink() or index_file.is_symlink() or not index_file.is_file():
            raise ValueError("Expected a regular index in the release tree")
        index = index_file.read_text(encoding="utf-8")
        if PRIVATE.search(index):
            raise ValueError("Private path or case identifier in figure index")
        records = json.loads(index)
        if set(records) != keys:
            raise ValueError("Expected all figures for the chosen profile")
        expected = {"png"} if draft else {"svg", "pdf"}
        if not draft and profile == "bioinformatics":
            expected.add("tif")
            if overview:
                expected.add("eps")
        elif native or profile == "thesis":
            expected.add("png")
        files = {"figure_index.json"}
        for name, rec in records.items():
            if (rec["profile"] != profile or rec["draft"] != draft or rec["width_mm"] != width
                    or rec["dpi"] != (174 if draft else dpi) or not rec["title"] or not rec["description"]
                    or rec.get("layout_flags") or not rec["script"].startswith("workflow/")
                    or ".." in Path(rec["script"]).parts or not (ROOT / rec["script"]).is_file()):
                raise ValueError(f"Review figure metadata for {name}")
            if profile == "nature" and rec["height_mm"] > 170:
                raise ValueError(f"Oversize figure {name}")
            if set(rec["files"]) != {f"{name}.{ext}" for ext in expected}:
                raise ValueError(f"Incomplete output for {name}")
            for source, value in rec["inputs"].items():
                if reviewed.get(source) != value:
                    raise ValueError(f"Unreviewed source {source} in {name}")
                found[source] = value
            values[name] = (rec["inputs"], rec["checks"])
            for fname, sha in rec["files"].items():
                file_checks(path / fname, sha, rec)
                files.add(fname)
        allowed = files if native or overview else files | {"R"}
        if {f.name for f in path.iterdir()} != allowed:
            raise ValueError("Unexpected files in the release directory")
    if found != reviewed:
        raise ValueError("The complete set of approved measurements was not used")
    return values


def verify_release(root, mode):
    if root.is_symlink() or not root.is_dir():
        raise ValueError("Expected a regular release directory")
    profiles = list(PRINT_PROFILES) if mode in {"all", "overview"} else ["thesis" if mode == "draft" else mode]
    if {d.name for d in root.iterdir()} != set(profiles):
        raise ValueError("Expected the requested profiles in the release directory")
    previous = None
    for profile in profiles:
        current = check_profile(root / profile, profile, mode == "draft", mode == "overview")
        if previous is not None and current != previous:
            raise ValueError(f"Different source or measurement across profiles at {profile}")
        previous = current
        print(f"{profile}: verified {len(current)} figure(s), inputs, metadata and checksums")


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("directory", type=Path, nargs="?")
    parser.add_argument("--mode", choices=["all", "overview", "draft", *PRINT_PROFILES], default="thesis")
    parser.add_argument("--check-paths", nargs=4, metavar=("RESULTS", "DEST", "BUILD", "DETAILS"))
    args = parser.parse_args()
    if args.check_paths:
        check_paths(*args.check_paths)
    elif args.directory:
        verify_release(args.directory, args.mode)
    else:
        parser.error("Pass a release directory or --check-paths")


if __name__ == "__main__":
    main()
