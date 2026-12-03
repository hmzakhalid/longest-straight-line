#!/usr/bin/env bash
# Download the coastline data into data/ (about 1.5 GB unpacked).
#   usage: scripts/download_data.sh [osm] [gshhg]      (default: both)
#
# OpenStreetMap publishes a fresh coastline every day, so today's files will not match the
# 2 December 2026 snapshot used in the paper (SHA-256 hashes in paper Appendix A). Results can
# shift by metres where the coastline was edited since then.
set -euo pipefail
cd "$(dirname "$0")/.."
DATA=${SL_DATA:-data}
want=${*:-osm gshhg}

if [[ " $want " == *" osm "* ]]; then
  mkdir -p "$DATA/osm" && cd "$DATA/osm"
  for f in land-polygons-split-4326 coastlines-split-4326; do
    [ -d "$f" ] || { curl -fLO "https://osmdata.openstreetmap.de/download/$f.zip"; unzip -q "$f.zip"; }
  done
  shasum -a 256 ./*.zip
  cd - >/dev/null
fi

if [[ " $want " == *" gshhg "* ]]; then
  mkdir -p "$DATA/gshhg" && cd "$DATA/gshhg"
  [ -d GSHHS_shp ] || { curl -fLO https://www.soest.hawaii.edu/pwessel/gshhg/gshhg-shp-2.3.7.zip; unzip -q gshhg-shp-2.3.7.zip; }
  shasum -a 256 gshhg-shp-2.3.7.zip
  cd - >/dev/null
fi
