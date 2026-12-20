"""Render the paper-informed figures from a verified v11.6 analysis directory."""
import argparse
from importlib import import_module
import json
from pathlib import Path
from lusc.figstyle import PRINT_PROFILES, journal_style
from publication.canvas import Book

SECTIONS = {
    "illustrations": "tissue mechanism",
    "planning": "design cohort workflow factor_design validation_design",
    "molecular": "paired markers enrichment footprints subtypes methylation mirna components",
    "integration": "stability loadings factor_sets composition survival hazards batch assumptions",
    "prediction": "oncoprint expression adjusted curves comparisons confidence features examples",
}

# A standalone paper figure uses several chapters. It is an alternative to the
# full set, selectable without adding duplicate results to the thesis.
EXTRAS = {"synthesis": "nrf2_summary"}


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--out", type=Path, required=True)
    parser.add_argument("--details", type=Path, help="Local output directory from prepare_publication.py")
    parser.add_argument("--only", nargs="+", help="Section or figure names")
    parser.add_argument("--profile", choices=PRINT_PROFILES, default="thesis")
    parser.add_argument("--draft", action="store_true", help="Check layout at 174 dpi")
    parser.add_argument("--formats", nargs="+", choices=("pdf", "svg", "png", "tif", "eps"))
    parser.add_argument("--source-lock", type=Path, help="Override the reviewed input digest file")
    cfg = parser.parse_args()
    base = cfg.results.resolve()
    target = cfg.out.resolve()
    if target == base or base in target.parents or target in base.parents:
        parser.error("Use a separate output directory to protect the analytical release")
    if cfg.details and (target == cfg.details.resolve() or cfg.details.resolve() in target.parents
                        or target in cfg.details.resolve().parents):
        parser.error("Keep prepared figure inputs and the export directory separate")
    if target.exists() and (not target.is_dir() or any(target.iterdir())):
        parser.error("Choose an empty export directory. Each render has its own index.")
    if cfg.draft and cfg.formats:
        parser.error("A draft uses PNG only. Remove --formats or --draft.")
    todo = {k.replace("-", "_") for k in (cfg.only or [])}
    tasks = [(sec, fn) for sec, funcs in {**SECTIONS, **EXTRAS}.items() for fn in funcs.split()
             if (not todo and sec in SECTIONS) or sec in todo or fn in todo]
    if "eps" in (cfg.formats or []) and tasks != [("synthesis", "nrf2_summary")]:
        parser.error("Use EPS only for --only nrf2-summary. Other figures can include transparency.")
    unknown = todo.difference({v for pair in tasks for v in pair})
    if unknown:
        parser.error(f"Unknown plot names {sorted(unknown)}")
    lock_file = cfg.source_lock or Path(__file__).resolve().parents[2] / "config/v117_art_sources.json"
    if not lock_file.is_file() and (not cfg.draft or cfg.source_lock):
        parser.error("Missing input digest file. Supply a reviewed --source-lock for final exports.")
    locked = json.loads(lock_file.read_text()) if lock_file.is_file() else None
    with journal_style(cfg.profile):
        book = Book(base, target, cfg.profile, cfg.draft, cfg.formats, locked=locked, details=cfg.details)
        for sec, fn in tasks:
            getattr(import_module("publication." + sec), fn)(book)
        if list(book.records) != [fn.replace("_", "-") for _, fn in tasks]:
            raise RuntimeError("Rendered figures do not match request")
        book.finish()


if __name__ == "__main__":
    main()
