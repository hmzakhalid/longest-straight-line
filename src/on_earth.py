"""How the sphere-model lines look on the real Earth.

Draws each great circle (geodetic lat/lon, as the 2018 paper did), measures the
curve's length on WGS84, and its largest sideways drift from the true geodesic
that starts at the same point with the same heading.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os

import numpy as np

from common import GEOD, OUT, points_at

p = json.load(open(os.path.join(OUT, "scan_paper.json")))
b = json.load(open(os.path.join(OUT, "best_sphere.json")))["best"]
lines = {"paper": (p["paper_params"]["a"], p["paper_params"]["lon0"],
                   p["paper_as_sphere"]["s0"], p["paper_as_sphere"]["s1"]),
         "sphere": (b["a"], b["lon0"], b["s0"], b["s1"])}
out = {}
for name, (a, l, s0, s1) in lines.items():
    s = np.linspace(s1, s0, 6401)  # Pakistan -> Kamchatka
    lat, lon = points_at("sphere", a, l, s)
    _, _, seg = GEOD.inv(lon[:-1], lat[:-1], lon[1:], lat[1:])
    az0, _, _ = GEOD.inv(lon[0], lat[0], lon[1], lat[1])
    cum = np.concatenate([[0], np.cumsum(seg)])
    glon, glat, _ = GEOD.fwd(np.full(s.size, lon[0]), np.full(s.size, lat[0]), np.full(s.size, az0), cum)
    _, _, sep = GEOD.inv(lon, lat, glon, glat)
    out[name] = dict(sphere_km=s1 - s0, on_wgs84_km=float(seg.sum() / 1000),
                     max_drift_km=float(sep.max() / 1000))
    print(name, {k: round(v, 1) for k, v in out[name].items()})
json.dump(out, open(os.path.join(OUT, "sphere_lines_on_wgs84.json"), "w"), indent=1)
