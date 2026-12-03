#!/usr/bin/env bash
# Build the 30" land/coast rasters for one coastline dataset.
#   usage: scripts/prepare.sh <osm|gshhg> [lakes_km2]
# With lakes_km2 (e.g. 100), also rasterise GSHHG lakes at least that big (land runs that avoid lakes);
# that needs the GSHHG lake polygons, so run scripts/prepare.sh gshhg first.
# Set SL_WRAP to prefix every step, e.g. SL_WRAP="nice -n 10" to run at low priority.
set -euo pipefail
cd "$(dirname "$0")/.."
export SL_DATASET=$1
PY="${SL_PYTHON:-.venv/bin/python} -I"
run() { ${SL_WRAP:-} "$@"; }
echo "== $(date) prepare $SL_DATASET"
if [ "$1" = gshhg ]; then run $PY src/prep_gshhg.py; fi
run $PY src/build_rasters.py
run $PY src/test_raster.py
if [ -n "${2:-}" ]; then SL_LAKES=$2 run $PY src/build_rasters.py --lakes-only; fi
echo "== done $(date)"
