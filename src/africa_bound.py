"""Rigorous ceiling for straight land lines inside mainland Africa.

Takes the bounding box of mainland Africa's coastline points (islands excluded as
listed), then the largest WGS84 geodesic distance between any two points of that
box: its boundary sampled every 0.05 deg (plus 12 km slack for the sampling) and
a 0.5 deg interior grid as a check. Any land line in mainland Africa is shorter.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os

import numpy as np
import pyogrio
import shapely

from common import GEOD, LAND_SHP, OUT, SUEZ_BOX, africa_cut

_m, _f, g, _d = pyogrio.raw.read(LAND_SHP, columns=[], bbox=(-18.5, -35.5, 52.0, 37.6))
P = shapely.from_wkb(g)
cut = africa_cut(P[shapely.intersects(P, shapely.box(*SUEZ_BOX))])
pts = shapely.get_coordinates(shapely.intersection(P[shapely.intersects(P, cut)], cut))
lo, la = pts[:, 0], pts[:, 1]
keep = (lo >= -18.5) & (lo <= 51.45) & (la >= -35.5) & (la <= 37.6)
keep &= ~((lo > 43) & (la < -10)) & ~((la > 27.5) & (lo < -13)) & ~((la > 28) & (lo < -10))
lo, la = lo[keep], la[keep]
box = (lo.min(), la.min(), lo.max(), la.max())
print("mainland Africa bounding box (lon_min, lat_min, lon_max, lat_max):", np.round(box, 3))
step = 0.05
xs = np.arange(box[0], box[2] + 1e-9, step); ys = np.arange(box[1], box[3] + 1e-9, step)
bx = np.concatenate([xs, np.full(ys.size, box[2]), xs[::-1], np.full(ys.size, box[0])])
by = np.concatenate([np.full(xs.size, box[1]), ys, np.full(xs.size, box[3]), ys[::-1]])
best = 0.0
for i in range(0, bx.size, 25):
    _, _, d = GEOD.inv(np.full(bx.size, bx[i]), np.full(bx.size, by[i]), bx, by)
    best = max(best, d.max())
# refine around the best boundary pair: all pairs among boundary points (every point vs all)
for i in range(bx.size):
    _, _, d = GEOD.inv(np.full(bx.size, bx[i]), np.full(bx.size, by[i]), bx, by)
    best = max(best, d.max())
gx, gy = np.meshgrid(np.arange(box[0], box[2], 0.5), np.arange(box[1], box[3], 0.5))
gx, gy = gx.ravel(), gy.ravel()
inner = 0.0
for i in range(gx.size):
    _, _, d = GEOD.inv(np.full(gx.size, gx[i]), np.full(gx.size, gy[i]), gx, gy)
    inner = max(inner, d.max())
bound = best / 1000 + 12.0
print(f"largest boundary-to-boundary distance {best/1000:.1f} km; interior grid max {inner/1000:.1f} km; ceiling {bound:.1f} km")
json.dump(dict(box=list(map(float, box)), boundary_max_km=best / 1000, interior_max_km=inner / 1000,
               ceiling_km=bound), open(os.path.join(OUT, "africa_bound.json"), "w"), indent=1)
