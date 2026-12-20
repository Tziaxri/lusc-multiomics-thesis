"""Read-only input verification for the published release. Requires Python 3.11+."""
from argparse import ArgumentParser
import csv
import hashlib
import os
from pathlib import Path

ROOT = Path(__file__).resolve().parents[2]
LOCK = ROOT / "config/v116_sources.tsv"
FROZEN = ROOT / "data/frozen/MANIFEST.tsv"


def digest(path):
    if path.is_file():
        with path.open("rb") as stream:
            return hashlib.file_digest(stream, "sha256").hexdigest()
    if not path.is_dir():
        raise FileNotFoundError(path.name)
    # Bind the directory to all relative names as well as file bytes.
    h = hashlib.sha256()
    for f in sorted(p for p in path.rglob("*") if p.is_file()):
        h.update(f.relative_to(path).as_posix().encode() + b"\x00")
        h.update(bytes.fromhex(digest(f)))
    return h.hexdigest()


def validate(records, roots):
    errors, seen = [], set()
    for group, relative, expected in records:
        label = f"{group}/{relative}"
        if label in seen:
            raise ValueError(f"Duplicate input {label}")
        seen.add(label)
        if Path(relative).is_absolute() or ".." in Path(relative).parts:
            raise ValueError(f"Invalid input name {label}")
        if group not in roots:
            errors.append(f"{group} required")
            continue
        path = Path(roots[group]) / relative
        if not path.exists():
            errors.append(f"{label} missing")
        elif digest(path) != expected:
            errors.append(f"{label} SHA-256 mismatch")
    if errors:
        raise ValueError("Check input releases and local paths\n" + "\n".join(sorted(set(errors))))
    return len(seen)


def check(env, project_only=False, analysis=False):
    """Files for optional independent comparisons are checked whenever supplied."""
    if analysis and env.get("ORGDB") and not env.get("STUDY_DATA"):
        raise ValueError("STUDY_DATA required for the ORGDB centroid analysis")
    roots = {"project": ROOT}
    records = []
    with LOCK.open() as stream:
        for item in csv.DictReader(stream, delimiter="\t"):
            key = item["root"]
            if key != "project":
                if project_only:
                    continue
                if env.get(key):
                    roots[key] = Path(env[key])
                elif item["scope"] == "optional" or (analysis and item["scope"] == "report"):
                    continue
                elif analysis and item["scope"] == "study" and not env.get("STUDY_DATA"):
                    continue
            records.append((key, item["path"], item["sha256"]))
    count = validate(records, roots)
    # Verify the digest of the inventory before relying on its contents.
    with FROZEN.open() as stream:
        entries = [("project", row["file"], row["sha256"]) for row in csv.DictReader(stream, delimiter="\t")]
    return count + validate(entries, roots)


if __name__ == "__main__":
    parser = ArgumentParser(description=__doc__)
    modes = parser.add_mutually_exclusive_group()
    modes.add_argument("--project-only", action="store_true", help="Check just the archived repository inputs")
    modes.add_argument("--analysis", action="store_true", help="Permit analysis without the centroid resources")
    args = parser.parse_args()
    count = check(os.environ, args.project_only, args.analysis)
    print(f"Verified {count} input files or directory digests")
