"""Check the rasteriser assumption: every coastline point lies in a coast cell.

Densifies a random sample of coastline lines to ~50 m spacing and looks each
point up in the dilated coast raster.  Any miss would weaken the bounds.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import os

import numpy as np
import pyogrio
import shapely

from common import COAST_SHP, RASTER_DIR, TAG

co = np.load(os.path.join(RASTER_DIR, "coast_30s.npy"))
_m, _f, g, _d = pyogrio.raw.read(COAST_SHP, columns=[])
lines = shapely.from_wkb(g)
rng = np.random.default_rng(1)
pick = lines[rng.choice(lines.size, size=min(20000, lines.size), replace=False)]
pts = shapely.get_coordinates(shapely.segmentize(pick, 0.0005))
r = np.clip(np.floor((90 - pts[:, 1]) * 120).astype(int), 0, co.shape[0] - 1)
c = np.floor((pts[:, 0] + 180) * 120).astype(int) % co.shape[1]
miss = co[r, c] == 0
print(f"[{TAG}] {pts.shape[0]:,} coastline points from {pick.size:,} lines: {miss.sum()} outside coast cells")
