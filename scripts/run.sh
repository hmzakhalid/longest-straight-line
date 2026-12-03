#!/usr/bin/env bash
# Run one configuration of the search end to end.
#   usage: scripts/run.sh <dataset osm|gshhg> <medium water|land> <model ellipsoid|sphere> [suez 0|1] [lakes_km2]
#
# Environment:
#   SL_REGION=eurasia   land as mapped: cut Africa away along the Suez Canal, Red Sea and Mediterranean
#   SL_LEVELS=N         number of sub-raster (exact) levels (default 6; the land runs used 4)
#   SL_FINISH=finalize  finish from the exact stage's best line and ceiling (the land runs);
#                       default "refine" runs refine.py, certify.py and pinch.py (the sea runs)
#   SL_WORKERS=N        worker processes (default 6)
#   SL_WRAP="..."       prefix for every step, e.g. "nice -n 10"
#   SL_OUT=dir          where results go (default results/; the published results in out/ are never touched)
# Outputs go to $SL_OUT/<dataset>-<medium>[-suezfilled][-lakesN][-region]/ ($SL_OUT itself for osm water).
# A step is skipped when its output already exists in that folder, so an interrupted run resumes.
set -euo pipefail
cd "$(dirname "$0")/.."
export SL_OUT=${SL_OUT:-$PWD/results}
export SL_DATASET=$1 SL_MEDIUM=$2 SL_FILL_SUEZ=${4:-0} SL_LAKES=${5:-0}
MODEL=$3
PY="${SL_PYTHON:-.venv/bin/python} -I"
W=${SL_WORKERS:-6}
run() { ${SL_WRAP:-} "$@"; }
OUTDIR=$($PY -c "import sys; sys.path.insert(0,'src'); import common; print(common.OUT)")
mkdir -p "$OUTDIR"
echo "== $(date) $SL_DATASET $SL_MEDIUM $MODEL suez=$SL_FILL_SUEZ lakes=$SL_LAKES -> $OUTDIR"
# 1. a verified lower bound from known lines
[ -f "$OUTDIR/seed_$MODEL.json" ] || run $PY src/seed.py "$MODEL"
LB=$($PY -c "import json; print(json.load(open('$OUTDIR/seed_$MODEL.json'))['lb'])")
LB=$($PY -c "print(f'{$LB - 0.001:.3f}')")   # a hair under, so the seed line's own cell survives
# 2. raster branch and bound, 16' down to 30"
[ -f "$OUTDIR/bnb_$MODEL.json" ] || run $PY src/bnb.py "$MODEL" --lb "$LB"
# 3. raise the bar: check the raster's most promising cells exactly
[ -f "$OUTDIR/lbscan_$MODEL.json" ] || run $PY src/lbscan.py "$MODEL" 3000 "$W"
LB2=$($PY -c "import json; print(json.load(open('$OUTDIR/lbscan_$MODEL.json'))['length_km'])")
LB=$($PY -c "print(f'{max($LB, $LB2 - 0.001):.3f}')")
echo "bar for the exact stage: $LB km"
# 4. sub-raster levels with exact checks; raises the bar as it goes
run $PY src/bnb_exact.py "$MODEL" --lb "$LB" --levels "${SL_LEVELS:-6}" --workers "$W"
# 5. best line, certificate, closest approaches
if [ "${SL_FINISH:-refine}" = finalize ]; then
  run $PY src/finalize.py "$MODEL"
else
  run $PY src/refine.py "$MODEL" --workers "$W"
  run $PY src/certify.py
  run $PY src/pinch.py
fi
echo "== done $(date)"
