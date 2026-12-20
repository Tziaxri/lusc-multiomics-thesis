#!/usr/bin/env python3
"""Check local code snapshots or previously obtained figure files, without uploads.

Print source URLs with "list". Use "code ROOT" with one local file per
source key, or a ROOT/owner/repository/ tree of pinned checkouts.
"artwork" reads image contents in place, including directly from ZIP files.
Matches attest to file identity only. Each item retains its own licence.
"""
import argparse
from hashlib import file_digest, sha1
import json
from pathlib import Path, PurePosixPath
import sys
from urllib.parse import quote
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[1]
CONFIG = ROOT / "config"
PICTURES = {".png", ".jpg", ".jpeg", ".pdf", ".svg", ".tiff", ".tif"}
# All registered images are below 2 MiB. Do not inflate large unrelated entries.
MAX_IMAGE = 8 * 1024**2
HISTORICAL = {"tcga", "jdr", "estimate", "integration", "mofa-code", "mogonet-code", "mlm"}


def source_url(row):
    host = row.get("host", "github.com")
    branch = "-/blob" if host == "gitlab.com" else "blob"
    return f"https://{host}/{row['repo']}/{branch}/{row['ref']}/{quote(row['path'])}"


def git_blob(path):
    # Compare against a published Git object ID. This is Git's blob format.
    body = path.read_bytes()
    header = f"blob {len(body)}\x00".encode()
    return sha1(header + body, usedforsecurity=False).hexdigest()


def check_code(directory, records):
    failed = []
    for key, row in records.items():
        f = directory / key
        if not f.is_file():
            f = directory / row["repo"] / row["path"]
        if not f.is_file() or f.is_symlink() or git_blob(f) != row["sha"]:
            failed.append(key)
    return failed


def picture_digests(source):
    if source.is_symlink():
        raise ValueError("Provide the original directory or file")
    if source.is_dir():
        for path in sorted(source.rglob("*")):
            if (not path.is_symlink() and path.is_file() and path.suffix.lower() in PICTURES
                    and path.stat().st_size <= MAX_IMAGE):
                with path.open("rb") as stream:
                    yield file_digest(stream, "sha256").hexdigest()
    elif source.suffix.lower() == ".zip":
        with ZipFile(source) as archive:
            members = archive.infolist()
            if len(members) > 5000 or sum(m.file_size for m in members) > 1024**3:
                raise ValueError("Use a smaller archive containing the relevant illustrations")
            for item in members:
                if item.is_dir() or item.file_size > MAX_IMAGE:
                    continue
                if PurePosixPath(item.filename).suffix.lower() in PICTURES:
                    with archive.open(item) as stream:
                        yield file_digest(stream, "sha256").hexdigest()
    elif source.is_file() and source.suffix.lower() in PICTURES and source.stat().st_size <= MAX_IMAGE:
        with source.open("rb") as stream:
            yield file_digest(stream, "sha256").hexdigest()
    else:
        raise ValueError("Supply a local directory, ZIP or individual image")


def matches(paths, records):
    found = {value for path in paths for value in picture_digests(path)}
    return {entry["key"] for entry in records if entry["sha256"] in found}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    mode = parser.add_subparsers(dest="action", required=True)
    mode.add_parser("list", help="Print source keys and pinned browser URLs")
    code = mode.add_parser("code", help="Check all reviewed Git blobs")
    code.add_argument("directory", type=Path)
    art = mode.add_parser("artwork", help="Look up local assets by SHA-256 without extracting a ZIP")
    art.add_argument("paths", type=Path, nargs="+")
    art.add_argument("--require", nargs="+", help="Registered keys, 'historical' or 'all'")
    args = parser.parse_args()
    records = json.loads((CONFIG / "v117_plot_sources.json").read_text())
    if args.action == "list":
        for key, row in records.items():
            print(key, source_url(row), row["sha"], sep="\t")
        return 0
    if args.action == "code":
        failed = check_code(args.directory, records)
        if failed:
            print("Missing or changed Git files:", ", ".join(sorted(failed)), file=sys.stderr)
            return 1
        print(f"Matched {len(records)} files in {len({x['repo'] for x in records.values()})} repositories")
        return 0
    assets = json.loads((CONFIG / "v117_reference_art.json").read_text())
    known = {row["key"] for row in assets}
    requested = set(args.require or [])
    if "all" in requested:
        requested = (requested - {"all"}) | known
    if "historical" in requested:
        requested = (requested - {"historical"}) | HISTORICAL
    if requested - known:
        parser.error("Unknown artwork key. See config/v117_reference_art.json")
    present = matches(args.paths, assets)
    for row in assets:
        if row["key"] in present:
            print(row["key"], row["licence_or_status"], row["source_url"], sep="\t")
    print(f"Matched {len(present)} registered files. Check each source's attribution and reuse terms.")
    if requested - present:
        print("Missing or changed artwork:", ", ".join(sorted(requested - present)), file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    sys.exit(main())
