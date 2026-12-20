#!/usr/bin/env python3
"""Install project research protocols from two audited GitHub revisions.

Python 3.11+ and PyYAML. No scripts from downloaded packages are run.
Use --archives DIR for offline copies named biomedical.zip and kdense.zip.
"""
import argparse
import hashlib
import json
from pathlib import Path, PurePosixPath
import shutil
import stat
from tempfile import TemporaryDirectory
from urllib.request import urlopen
import zipfile

import yaml


BIOMED = {
    "cancer-multiomics": "Review TCGA cohort alignment, molecular assays, differential analyses and genomic alterations.",
    "multiomics-integration": "Review joint sample alignment, view preprocessing, latent factor models and validation.",
    "survival-analysis": "Review survival endpoints, censoring, proportional hazards, diagnostics and competing events.",
}
PACKAGES = (
    ("biomedical", "zamushwani/biomedical-ai-skills", "ccdcf7afad9db03496071616480ff9cd7fd3af4b",
     "LICENSE", tuple(BIOMED)),
    ("kdense", "K-Dense-AI/scientific-agent-skills", "157fc7be3a4b6784821be0b58fa19d69b26990e0",
     "LICENSE.md", ("scientific-writing", "citation-management", "scientific-critical-thinking", "scientific-visualization")),
)


def digest(tree):
    return {str(p.relative_to(tree)): hashlib.sha256(p.read_bytes()).hexdigest()
            for p in sorted(tree.rglob("*")) if p.is_file()}


def prepare(archives, target):
    record = {}
    for local, repo, revision, licence, names in PACKAGES:
        source = archives / f"{local}.zip"
        with zipfile.ZipFile(source) as bundle:
            prefix = repo.split("/")[1] + "-" + revision + "/"
            if bundle.comment.decode() != revision or not all(i.startswith(prefix) for i in bundle.namelist()):
                raise ValueError(f"Unexpected revision for {repo}")
            for name in names:
                if name in record:
                    raise ValueError(f"Duplicate skill {name}")
                dest = target / name
                dest.mkdir()
                (dest / licence).write_bytes(bundle.read(prefix + licence))
                base = prefix + "skills/" + name + "/"
                for member in bundle.infolist():
                    if not member.filename.startswith(base) or member.is_dir():
                        continue
                    relative = PurePosixPath(member.filename[len(base):])
                    if (relative.is_absolute() or ".." in relative.parts or "\\" in str(relative)
                            or stat.S_ISLNK(member.external_attr >> 16)):
                        raise ValueError(f"Unsafe archive path {relative}")
                    output = dest / relative
                    output.parent.mkdir(exist_ok=True, parents=True)
                    data = bundle.read(member)
                    if relative.as_posix() == "SKILL.md" and name in BIOMED and not data.startswith(b"---\n"):
                        data = f"---\nname: {name}\ndescription: {BIOMED[name]}\n---\n\n".encode() + data
                    with output.open("xb") as handle:
                        handle.write(data)
                text = (dest / "SKILL.md").read_text()
                if not text.startswith("---\n"):
                    raise ValueError(f"No front matter in {name}")
                metadata = yaml.safe_load(text.split("---\n", 2)[1])
                if metadata["name"] != name or not metadata["description"].strip():
                    raise ValueError(f"Incorrect front matter in {name}")
                record[name] = dict(repository=repo, revision=revision, files=digest(dest))
    return record


def install(root, archives=None, check=False):
    """Refuse to replace an edited or partially installed directory."""
    with TemporaryDirectory() as work:
        staging = Path(work)
        lock = Path(__file__).with_name("research_skills.lock.json")
        records = json.loads(lock.read_text())
        if set(records) != {name for *_, names in PACKAGES for name in names}:
            raise ValueError("Unexpected list of skills in the lock")
        if not check or archives is not None:
            if archives is None:
                archives = staging
                for local, repo, revision, *_ in PACKAGES:
                    url = f"https://codeload.github.com/{repo}/zip/{revision}"
                    with urlopen(url, timeout=120) as r, (staging / f"{local}.zip").open("xb") as f:
                        shutil.copyfileobj(r, f)
            if prepare(archives, staging) != records:
                raise ValueError("Skill files differ from the pinned checksums. Inspect the sources.")
        dest = root / ".agents" / "skills"
        if dest.parent.is_symlink() or dest.is_symlink():
            raise ValueError(f"Linked installation directory {dest}")
        for name, info in records.items():
            existing = dest / name
            if (existing.is_symlink() or (existing.exists() and
                    (any(p.is_symlink() for p in existing.rglob("*")) or digest(existing) != info["files"]))):
                raise ValueError(f"Local changes preserved in {existing}. Reconcile before installation.")
            if check and not existing.exists():
                raise FileNotFoundError(existing)
        for name, info in records.items():
            if not check and not (dest / name).exists():
                shutil.copytree(staging / name, dest / name)
            if digest(dest / name) != info["files"]:
                raise ValueError(f"Post-install check failed for {name}")
            print(f"{name} @ {info['revision']} ({len(info['files'])} files) verified")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--root", type=Path, default=Path(__file__).resolve().parents[1])
    parser.add_argument("--archives", type=Path)
    parser.add_argument("--check", action="store_true", help="Verify installed files offline. Optionally compare archives.")
    arguments = parser.parse_args()
    install(arguments.root, arguments.archives, arguments.check)
