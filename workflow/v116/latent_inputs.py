"""Local read-only inputs for the LUSC MOFA and PROGENy checks.

The RNA exceptions and alias dictionary contain identifiers only. No observed
sample values are supplied by either file. See latent_keys/README.md.
"""
from __future__ import annotations

import hashlib
import json
from pathlib import Path
import tempfile

import numpy as np
import pandas as pd
import scipy


ROOT = Path(__file__).resolve().parents[2]
FROZEN = ROOT / "data/frozen/msc_thesis_a2ca82ca/outputs"
KEYS = Path(__file__).resolve().with_name("latent_keys")
# Byte-level checks for the original unmodified benchmark and symbol dictionaries.
DIGEST = {
    "exp": "2c9b0d94896d5d609ad74c0c1ee40bccd47ce0ae108e50c694c58238833cd236",
    "methy": "0490875d69caf392594d13a7e5b9dde1ff60fc3acaa12306bc241350f8d576b2",
    "mirna": "a74bcd8eb8df89a5fcd911a49570ed5645b5dddec846dd2cb05cb27673492017",
    "rna_symbol_changes.tsv": "3b387d2f3f8a5fd47ca9b53449feed6507a3a9a77a3260c3bdcede7cf5456da6",
    "progeny_aliases.tsv": "a98fdb4c3ed6584cfc449338d84a77e288b79eb7ffaf84bf7f190a5050edd4fb",
    "complete_matches.tsv": "8d65969d09958fff0221d7410d807a7b2b578e0a3318cf8a9e3602990b7f4346",
    "progeny_human_top500.csv": "f6a899695bdfc543efbafbef23460b2a2ff9a37eed76c6cb39a773c504c64957",
}
FLAG = {"exp": "has_exp", "methy": "has_methy", "mirna": "has_mirna"}
SUBTYPES = ["Classical", "Basal", "Secretory", "Primitive"]


def require(condition: bool, message: str) -> None:
    """Fail closed even under python -O. Keep messages free of participant keys."""
    if not condition:
        raise ValueError(message)


def sha256(path: Path) -> str:
    with path.open("rb") as stream:
        return hashlib.file_digest(stream, "sha256").hexdigest()


class Inputs:
    """Verify inputs against frozen manifests and log portable names and hashes."""

    def __init__(self):
        manifest = ROOT / "data/frozen/MANIFEST.tsv"
        self.frozen_hash = pd.read_csv(manifest, sep="\t").set_index("file").sha256
        require(self.frozen_hash.index.is_unique, "Duplicate file in the frozen manifest")
        self.used = {"data/frozen/MANIFEST.tsv": sha256(manifest)}

    def checked(self, path: Path, label: str | None = None, expected: str | None = None) -> Path:
        label = label or path.name
        digest = sha256(path)
        if expected is not None:
            require(digest == expected, f"SHA-256 mismatch for {label}")
        self.used[label] = digest
        return path

    def frozen(self, name: str) -> Path:
        path = FROZEN / name
        label = path.relative_to(ROOT).as_posix()
        require(label in self.frozen_hash, f"Missing manifest entry for {label}")
        return self.checked(path, label, self.frozen_hash.at[label])

    def original(self, path: Path) -> Path:
        return self.checked(path, path.name, DIGEST[path.name])

    def table(self, name: str) -> pd.DataFrame:
        x = pd.read_csv(self.frozen(name), sep="\t", index_col=0)
        require(x.index.is_unique and not x.index.hasnans, f"Invalid row keys in {name}")
        return x

    def report(self, **facts) -> dict:
        return {
            "inputs_sha256": self.used,
            "versions": {"numpy": np.__version__, "pandas": pd.__version__, "scipy": scipy.__version__},
            **facts,
        }


def read_key(name: str, audit: Inputs | None = None) -> pd.DataFrame:
    audit = audit or Inputs()
    key = pd.read_csv(audit.original(KEYS / name), sep="\t", keep_default_na=False, dtype=str)
    ids = key.iloc[:, 0]
    require(ids.is_unique and ids.ne("").all(), f"Duplicated or empty identifier in {name}")
    return key


def align(frame: pd.DataFrame | pd.Series, required: pd.Index,
          entity: str, *, allow_extra: bool = False):
    """Align by exact keys. A deliberate subset must explicitly allow extra rows."""
    observed = frame.index
    require(observed.is_unique and required.is_unique and not observed.hasnans and not required.hasnans,
            f"Missing or duplicate {entity} keys")
    require(required.isin(observed).all(), f"Required {entity} key absent")
    require(allow_extra or len(observed) == len(required), f"Unexpected extra {entity} keys")
    return frame.reindex(required)


def cohort(audit: Inputs) -> tuple[pd.DataFrame, pd.DataFrame]:
    all_cases = audit.table("node00/clinical_harmonised.tsv")
    require(pd.api.types.is_bool_dtype(all_cases.eligible), "Invalid eligibility flag")
    clinical = all_cases.loc[all_cases.eligible].sort_index()
    assays = clinical[list(FLAG.values())]
    require(assays.isin([0, 1]).all().all(), "Invalid assay flag")
    require((assays.sum(axis=1) == clinical.n_views).all(), "Inconsistent view count")
    require(len(clinical) == 494 and assays.sum().tolist() == [494, 368, 340]
            and clinical.n_views.eq(3).sum() == 339, "Cohort counts disagree with the frozen design")
    scores = align(audit.table("node02/tumour_scores.tsv"), clinical.index, "participant")
    scores["subtype"] = scores.subtype.str.capitalize()
    require(scores.subtype.isin(SUBTYPES).all(), "Missing or unexpected expression subtype")
    return clinical, scores


def assay(lung: Path, name: str, clinical: pd.DataFrame, audit: Inputs) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Read one original Shamir matrix, preserving distinct primary and adjacent samples."""
    path = audit.original(lung / name)
    with path.open() as stream:
        header = pd.Index([s.strip('"').upper().replace(".", "-") for s in next(stream).split()])
        require(header.is_unique and header.str.fullmatch(r"TCGA-[A-Z0-9]{2}-[A-Z0-9]{4}-(01|11)").all(),
                f"Invalid or duplicate primary/adjacent header in {name}")
        raw = pd.read_csv(stream, sep=r"\s+", header=None, index_col=0, engine="c")
    require(len(header) == raw.shape[1], f"Column count mismatch in {name}")
    require(raw.index.is_unique and not raw.index.hasnans, f"Duplicate or missing feature in {name}")
    values = raw.to_numpy()
    require(np.isfinite(values).all() and values.min() >= 0, f"Invalid assay value in {name}")
    if name == "methy":
        require(values.max() <= 1, "Methylation beta outside the unit interval")
    patient = header.str[:12]
    primary = header.str.endswith("-01") & patient.isin(clinical.index)
    adjacent = header.str.endswith("-11") & patient.isin(clinical.index)
    tumour = raw.iloc[:, primary]
    tumour.columns = patient[primary]
    normal = raw.iloc[:, adjacent]
    normal.columns = patient[adjacent]
    require(normal.columns.is_unique and tumour.columns.is_unique, f"Duplicate participant within {name} tissue")
    expected = clinical.index[clinical[FLAG[name]].eq(1)]
    tumour = align(tumour.T, expected, f"{name} participant").T
    return tumour, normal


def rna(lung: Path, clinical: pd.DataFrame, audit: Inputs) -> tuple[pd.DataFrame, pd.DataFrame]:
    """Reconstruct the archived current-symbol rows on eligible primary tumours."""
    tumour, normal = assay(lung, "exp", clinical, audit)
    changes = read_key("rna_symbol_changes.tsv", audit).set_index("raw_id")
    expressed = tumour.index[tumour.ge(1).mean(axis=1).ge(.2)]
    require(len(tumour) == 20531 and len(expressed) == 18088, "RNA abundance filter differs")
    require(changes.index.isin(expressed).all(), "RNA dictionary incompatible with expressed rows")
    require(changes.action.value_counts().to_dict() == {"rename": 2679, "exclude": 116},
            "Unexpected RNA identifier changes")
    selected = expressed[~expressed.isin(changes.index[changes.action.eq("exclude")])]
    relabel = changes.loc[changes.action.eq("rename"), "symbol"].to_dict()
    symbols = pd.Index([relabel.get(raw, raw.split("|")[0]) for raw in selected], name="symbol")
    # Historical filtering left no constant gene or duplicate current symbol.
    require(len(symbols) == 17972 and symbols.is_unique and not symbols.isin(["", "?"]).any(),
            "Invalid post-filter RNA symbol set")
    t = np.log2(tumour.loc[selected] + 1.)
    n = np.log2(normal.loc[selected] + 1.)
    t.index = n.index = symbols
    require((t.var(axis=1) > 0).all(), "Constant tumour RNA feature")
    # upstream pipeline/node01d_assemble.R rounds each transformed matrix before export.
    return t.round(5), n.round(5)


def write_outputs(out: Path, products: dict[str, pd.DataFrame | dict]) -> None:
    """Write fully computed tables, with a temporary file for each replacement."""
    out.mkdir(parents=True, exist_ok=True)
    for name, value in products.items():
        dest = out / name
        with tempfile.NamedTemporaryFile(mode="w", dir=out, delete=False, encoding="utf-8") as handle:
            tmp = Path(handle.name)
            try:
                if isinstance(value, pd.DataFrame):
                    value.to_csv(handle, sep="\t", index=False, na_rep="NA")
                else:
                    json.dump(value, handle, allow_nan=False, sort_keys=True, indent=2)
                    handle.write("\n")
            except Exception:
                tmp.unlink(missing_ok=True)
                raise
        tmp.replace(dest)
