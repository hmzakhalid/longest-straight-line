"""Rasterise OSM land at 30 arc-seconds into two exact-in-meaning layers.

  land_center : cell centre lies on land (polygon interior)
  coast       : the coastline passes through the cell (all-touched), then
                dilated by one cell so GDAL edge cases cannot drop a cell

From these:
  certain land   = land_center & ~coast   (cell is entirely land)
  possible water = ~certain land          (cell holds at least some water)
A cell with no coastline crossing is all land or all water, so these are exact
up to the one-cell dilation, which only makes the bounds more cautious.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import os
import time

import numpy as np
import pyogrio
import shapely
from rasterio import features
from rasterio.transform import from_origin

from common import COAST_SHP, FINE_DEG, FINE_H, FINE_W, LAKES_KM2, LAKES_SHP, LAND_SHP, RASTER_DIR

os.makedirs(RASTER_DIR, exist_ok=True)
T = from_origin(-180.0, 90.0, FINE_DEG, FINE_DEG)


def load(path):
    t = time.time()
    _m, _f, g, _d = pyogrio.raw.read(path, columns=[])
    geoms = shapely.from_wkb(g)
    print(f"read {len(geoms):,} from {os.path.basename(path)} in {time.time()-t:.0f}s", flush=True)
    return geoms


def burn(geoms, all_touched):
    t = time.time()
    out = features.rasterize(
        ((gm, 1) for gm in geoms), out_shape=(FINE_H, FINE_W), transform=T,
        all_touched=all_touched, dtype="uint8", fill=0,
    )
    print(f"  rasterised in {time.time()-t:.0f}s, {out.mean()*100:.2f}% set", flush=True)
    return out


def dilate1(m):
    o = m.copy()
    o[1:] |= m[:-1]
    o[:-1] |= m[1:]
    h = o.copy()
    o[:, 1:] |= h[:, :-1]
    o[:, :-1] |= h[:, 1:]
    o[:, 0] |= h[:, -1]  # longitude wraps
    o[:, -1] |= h[:, 0]
    return o


def build_lakes(min_km2):
    """Lake layers: centre in a lake >= min_km2, and lake shore (all-touched, dilated)."""
    _m, _f, g, fields = pyogrio.raw.read(LAKES_SHP, columns=["area_km2"])
    lakes = shapely.from_wkb(g)[np.asarray(fields[0], float) >= min_km2]
    print(f"{lakes.size} lakes >= {min_km2:g} km2", flush=True)
    np.save(os.path.join(RASTER_DIR, f"lake_center_{min_km2:g}_30s.npy"), burn(lakes, all_touched=False))
    edges = shapely.boundary(lakes)
    np.save(os.path.join(RASTER_DIR, f"lake_edge_{min_km2:g}_30s.npy"), dilate1(burn(edges, all_touched=True)))


if __name__ == "__main__":
    import sys
    if "--lakes-only" in sys.argv:
        build_lakes(LAKES_KM2)
        raise SystemExit
    lc = burn(load(LAND_SHP), all_touched=False)
    np.save(os.path.join(RASTER_DIR, "land_center_30s.npy"), lc)
    co = burn(load(COAST_SHP), all_touched=True)
    co = dilate1(co)
    np.save(os.path.join(RASTER_DIR, "coast_30s.npy"), co)
    certain = lc & (1 - co)
    print(f"certain land {certain.mean()*100:.2f}%  any-land {(lc|co).mean()*100:.2f}%")
