#!/usr/bin/env bash
# Render the publication figures from an existing, complete v11.6 analysis.
# Usage: bash run_v117_figures.sh [thesis|nature|communications|science|bioinformatics|all|overview|draft]
set -euo pipefail
umask 077
cd "$(dirname "$0")"
if [ -f config/local_paths.env ]; then source config/local_paths.env; fi
if [ "$#" -gt 1 ]; then echo "Supply one print profile or all" >&2; exit 2; fi
mode=${1:-thesis}
case "$mode" in
  all|overview) profiles=(thesis nature communications science bioinformatics) ;;
  draft) profiles=(thesis) ;;
  thesis|nature|communications|science|bioinformatics) profiles=("$mode") ;;
  *) echo "Use thesis, nature, communications, science, bioinformatics, all, overview or draft" >&2; exit 2 ;;
esac
export OPENBLAS_NUM_THREADS=1 MKL_NUM_THREADS=1 OMP_NUM_THREADS=1 NUMEXPR_NUM_THREADS=1
export PYTHONPATH="$PWD/src" MPLBACKEND=Agg
PY=${PY:-python}
RS=${RS:-Rscript}
RS_ART=${RS_ART:-Rscript}
OUT=${OUT:-results/v116}
BUILD=${BUILD:-build/v116}
FIGURE_DIR=${FIGURE_DIR:-results/v117-$mode}
tools=workflow/figures
if [ -e "$FIGURE_DIR" ] || [ -L "$FIGURE_DIR" ]; then
  echo "Choose a fresh FIGURE_DIR for this run" >&2
  exit 2
fi
"$PY" "$tools/verify_publication.py" --check-paths "$OUT" "$FIGURE_DIR" "$BUILD" "${FIGURE_DETAILS:-}"
if [ "$mode" != overview ]; then
  "$RS_ART" --vanilla workflow/R/check_publication_env.R
fi
if [ "$mode" != overview ] && [ -z "${FIGURE_DETAILS:-}" ]; then
  : "${LUNG:?set LUNG to the benchmark release}"
  : "${ORGDB:?set ORGDB to the reviewed human annotation SQLite file}"
  : "${REF:?set REF to the reference-data directory}"
  mkdir -p build
  FIGURE_DETAILS=$(mktemp -d build/v117-private.XXXXXX)
  "$PY" "$tools/prepare_publication.py" "$OUT" --build "$BUILD" --lung "$LUNG" \
    --orgdb "$ORGDB" --rscript "$RS" --cdr "$REF/TCGA-CDR-SupplementalTableS1.xlsx" \
    --out "$FIGURE_DETAILS"
  printf 'Private inputs retained locally at %s\n' "$FIGURE_DETAILS"
fi
mkdir -p "$FIGURE_DIR"
for profile in "${profiles[@]}"; do
  dest="$FIGURE_DIR/$profile"
  extra=()
  companion=()
  case "$mode:$profile" in
    draft:*) extra=(--draft); companion=(draft) ;;
    *:thesis) extra=(--formats pdf svg png) ;;
    overview:bioinformatics) extra=(--formats pdf svg tif eps) ;;
    *:bioinformatics) extra=(--formats pdf svg tif) ;;
    *) extra=(--formats pdf svg) ;;
  esac
  printf 'Rendering %s\n' "$profile"
  if [ "$mode" = overview ]; then
    "$PY" "$tools/render_publication.py" "$OUT" --out "$dest" --only nrf2-summary \
       --profile "$profile" "${extra[@]}"
    continue
  fi
  "$PY" "$tools/render_publication.py" "$OUT" --out "$dest" --details "$FIGURE_DETAILS" \
     --profile "$profile" "${extra[@]}"
  "$RS_ART" --vanilla workflow/R/publication_panels.R "$OUT" "$dest/R" "$profile" "$FIGURE_DETAILS" "${companion[@]}"
done
"$PY" "$tools/verify_publication.py" "$FIGURE_DIR" --mode "$mode"
