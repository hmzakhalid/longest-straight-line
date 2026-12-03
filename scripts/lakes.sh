#!/usr/bin/env bash
# Land, Suez crossable, avoiding GSHHG lakes of at least 100 km2: best line found (no ceiling).
# Needs: scripts/prepare.sh gshhg, then scripts/prepare.sh osm 100 (the lake rasters), and the
# Suez-crossable land run (scripts/run.sh osm land ellipsoid 1) for step 0.
# The raster bounds do not prune this problem (many lakes are narrower than a cell), so this
# ranks cells by their raster bound and checks the most promising ones exactly.
set -euo pipefail
cd "$(dirname "$0")/.."
export SL_OUT=${SL_OUT:-$PWD/results}
export SL_DATASET=osm SL_MEDIUM=land SL_FILL_SUEZ=1 SL_LAKES=100
PY="${SL_PYTHON:-.venv/bin/python} -I"
W=${SL_WORKERS:-6}
run() { ${SL_WRAP:-} "$@"; }
O=$($PY -c "import sys; sys.path.insert(0,'src'); import common; print(common.OUT)")
mkdir -p "$O"
# 0. the Suez-crossable run's 20,000 best cells, checked with lakes (7,250 km)
run $PY src/lbscan.py ellipsoid 20000 "$W" "$SL_OUT/osm-land-suezfilled/bnb_ellipsoid.json"
mv "$O/lbscan_ellipsoid.json" "$O/lbscan_from_suezfilled_ellipsoid.json"
# 1. known lines (7,622 km)
run $PY src/seed.py ellipsoid
# 2. three raster levels with the lake-aware bound, then exact checks of the best 5,000 cells (8,580 km)
run $PY src/bnb.py ellipsoid --lb 7622.128 --levels 3 --tag _coarse
run $PY src/lbscan.py ellipsoid 5000 "$W" "$O/bnb_ellipsoid_coarse.json"
mv "$O/lbscan_ellipsoid.json" "$O/lbscan_coarse4_ellipsoid.json"
# 3. five levels, keep the best 6,000 cells at 1', check them exactly (7,250 km; no improvement)
run $PY src/bnb.py ellipsoid --lb 8575 --levels 5 --tag _rank1m --keep-top 6000
run $PY src/lbscan.py ellipsoid 6000 "$W" "$O/bnb_ellipsoid_rank1m.json"
# 4. other searches' lines and ours, evaluated under this definition
run $PY src/check_lines.py out/neon_lines.json
