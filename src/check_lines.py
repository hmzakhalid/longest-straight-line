"""Evaluate lines given by their end points under this run's definition (env SL_*).

Each line is the WGS84 geodesic through its two published end points; we find its
northward equator crossing (a, lon0) and report the longest clear arc of the whole
geodesic, exactly as the search evaluates lines (1 km chords, 1 m tolerance, 1 m end pieces).
Used to check lines from other searches on our data.
Usage: python -I src/check_lines.py <lines.json>   (list of {name, start:[lat,lon], end:[lat,lon], claimed_km})
Writes OUT/check_lines_ellipsoid.json.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os
import sys

import numpy as np
from geographiclib.geodesic import Geodesic

from common import OUT, TAG
from exact import LandIndex

G = Geodesic.WGS84


def params_from_ends(lat1, lon1, lat2, lon2):
    """(a, lon0) of the geodesic through two points: azimuth and longitude at its northward equator crossing."""
    inv = G.Inverse(lat1, lon1, lat2, lon2)
    line = G.Line(lat1, lon1, inv["azi1"])
    s = np.arange(-40_000e3, 1.0, 10e3)
    lat = np.array([line.Position(x)["lat2"] for x in s])
    i = np.flatnonzero((lat[:-1] < 0) & (lat[1:] >= 0))[-1]
    lo, hi = s[i], s[i + 1]
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        if line.Position(mid)["lat2"] < 0:
            lo = mid
        else:
            hi = mid
    p = line.Position(hi)
    a, lon0 = p["azi2"], (p["lon2"] + 180.0) % 360.0 - 180.0
    if a < 0:  # same unoriented line: use the other direction's northward crossing
        raise ValueError("north-westward crossing; not needed for these lines")
    return float(a), float(lon0)


if __name__ == "__main__":
    lines = json.load(open(sys.argv[1]))
    li = LandIndex()
    out = []
    for ln in lines:
        a, l = params_from_ends(*ln["start"], *ln["end"])
        r = li.evaluate("ellipsoid", a, l, ds=1.0, margin_km=0.001)
        row = dict(name=ln["name"], a=a, lon0=l, claimed_km=ln.get("claimed_km"), length_km=r["length_km"],
                   start=r.get("start"), end=r.get("end"))
        out.append(row)
        print(f"[{TAG}] {ln['name']:40s} a={a:.6f} lon0={l:.6f}  clear {r['length_km']:10.2f} km "
              f"(claimed {ln.get('claimed_km')})  {r.get('start')} -> {r.get('end')}", flush=True)
    json.dump(out, open(os.path.join(OUT, "check_lines_ellipsoid.json"), "w"), indent=1)
