"""Render the complete release on fixed, publication-sized artboards."""
from argparse import ArgumentParser
from importlib import import_module
from pathlib import Path
from artwork import Book
from lusc.figstyle import ARTBOARDS

SECTIONS = {
    "study": "tissue mechanism design cohort workflow factor_design validation_design",
    "molecular": "paired markers enrichment footprints subtypes methylation mirna components",
    "integration": "stability loadings factor_sets composition survival hazards batch assumptions",
    "prediction": "oncoprint expression adjusted curves comparisons confidence features",
}


def main():
    parser = ArgumentParser(description=__doc__)
    parser.add_argument("results", type=Path)
    parser.add_argument("--out", type=Path)
    parser.add_argument("--only", nargs="+", help="Section names or individual function names")
    parser.add_argument("--profile", choices=ARTBOARDS, default="thesis")
    parser.add_argument("--draft", action="store_true", help="PNG only, at 168 dpi")
    cfg = parser.parse_args()
    base = cfg.results
    if (cfg.only or cfg.draft or cfg.profile != "thesis") and cfg.out is None:
        parser.error("Choose a separate --out directory for customised exports")
    book = Book(base, cfg.out or base / "figures", cfg.profile, cfg.draft)
    todo = set(cfg.only or [])
    for chapter, functions in SECTIONS.items():
        for name in functions.split():
            if not cfg.only or name in cfg.only or chapter in cfg.only:
                getattr(import_module(chapter + "_v116"), name)(book)
                todo.discard(name)
        todo.discard(chapter)
    if todo:
        raise ValueError(f"Unknown plots {todo}")
    book.finish()


if __name__ == "__main__":
    main()
