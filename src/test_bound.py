"""Empirical check of the branch-and-bound displacement bound d_l.

For random cells, compare the template line (cell centre a, west-edge lon0)
with random lines inside the cell at equal arc length over two circuits.
The largest separation must stay below d_l (km for the ellipsoid, km on the
6371 km sphere for the sphere model, which the raster dilation converts with
110.5 km/deg, i.e. more generously than the sphere's 111.19 km/deg).
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import numpy as np

from bnb import level_d_km, level_deg
from common import CIRCUIT, FINE_DEG as FINE, GEOD, R_SPHERE, points_at

from bnb_exact import d_for

rng = np.random.default_rng(7)
N = int(_sys.argv[1]) if len(_sys.argv) > 1 else 60
cases = [(f"L{l}", level_deg(l), level_d_km(l)) for l in (0, 3, 5)] + \
        [(f"exact {D*3600:.3g}\"", D, d_for(D)) for D in (FINE / 2, FINE / 64)]
worst_ratio = 0.0
for model in ("ellipsoid", "sphere"):
    for name, D, d in cases:
        worst = 0.0
        for _ in range(N):
            a = rng.uniform(0, 90)
            l0 = rng.uniform(-180, 180)
            a2 = a + rng.uniform(-D / 2, D / 2)
            l2 = l0 + rng.uniform(0, D)
            s = np.linspace(0, 2 * CIRCUIT[model], 8001)
            la1, lo1 = points_at(model, a, l0, s)
            la2, lo2 = points_at(model, a2, l2, s)
            if model == "ellipsoid":
                _, _, dist = GEOD.inv(lo1, la1, lo2, la2)
                sep = np.max(dist) / 1000
            else:
                p = np.radians(np.stack([la1, lo1])); q = np.radians(np.stack([la2, lo2]))
                c = (np.sin(p[0]) * np.sin(q[0]) + np.cos(p[0]) * np.cos(q[0]) * np.cos(p[1] - q[1]))
                sep = np.max(np.arccos(np.clip(c, -1, 1))) * R_SPHERE
            worst = max(worst, sep)
        worst_ratio = max(worst_ratio, worst / d)
        ok = "OK" if worst <= d else "FAIL"
        print(f"{model:9s} {name:12s}: worst separation {worst:10.5f} km vs d={d:10.5f} km "
              f"(ratio {worst/d:.3f}) {ok}", flush=True)
print(f"max ratio over {N} random cells per case: {worst_ratio:.3f}")

# Worst case sits at cell corners: template (a, lon0) against (a +- D/2, lon0 + D),
# with a on a grid up to 90 deg.  On the sphere this peaks near 0.68 of d.
print("corner grid:")
for model in ("ellipsoid", "sphere"):
    for name, D, d in (("L5", level_deg(5), level_d_km(5)), ("exact 0.469\"", level_deg(5) / 64, d_for(level_deg(5) / 64))):
        w = 0.0
        for a in np.arange(0.0, 90.01, 2.5):
            for sa in (-1, 1):
                for l0 in (0.0, 47.0):
                    s = np.linspace(0, 2 * CIRCUIT[model], 8001)
                    la1, lo1 = points_at(model, a, l0, s)
                    la2, lo2 = points_at(model, a + sa * D / 2, l0 + D, s)
                    if model == "ellipsoid":
                        sep = np.max(GEOD.inv(lo1, la1, lo2, la2)[2]) / 1000
                    else:
                        p = np.radians(np.stack([la1, lo1])); q = np.radians(np.stack([la2, lo2]))
                        c = np.sin(p[0]) * np.sin(q[0]) + np.cos(p[0]) * np.cos(q[0]) * np.cos(p[1] - q[1])
                        sep = np.max(np.arccos(np.clip(c, -1, 1))) * R_SPHERE
                    w = max(w, sep / d)
        print(f"{model:9s} {name:12s} corner-grid worst ratio {w:.3f}")
