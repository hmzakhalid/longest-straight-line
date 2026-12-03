"""Recompute closest approaches to land for the saved lines (5 m resolution).

Updates pinch_points in out/best_{model}.json and min_clearance in the 1 km
margin result.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os

from common import OUT
from exact import LandIndex

li = LandIndex()
for model in ("ellipsoid", "sphere"):
    path = os.path.join(OUT, f"best_{model}.json")
    if not os.path.exists(path):
        continue
    b = json.load(open(path))
    r = b["best"]
    pin = li.clearance(model, r["a"], r["lon0"], r["s0"], r["s1"], ds=1.0)
    b["pinch_points"] = [dict(s_km=p[0], lat=p[1], lon=p[2], clearance_km=p[3],
                              from_end_km=r["s1"] - p[0]) for p in pin if p[3] < 100]
    json.dump(b, open(path, "w"), indent=1)
    print(model)
    for p in b["pinch_points"]:
        if p["clearance_km"] < 10:
            print(f"   {p['from_end_km']:8.1f} km from the s1 end  ({p['lat']:8.4f},{p['lon']:9.4f})  "
                  f"clearance {p['clearance_km']*1000:8.1f} m")
mp = os.path.join(OUT, "margin_ellipsoid_1km.json")
if not os.path.exists(mp):
    raise SystemExit
m = json.load(open(mp))
pin = li.clearance("ellipsoid", m["a"], m["lon0"], m["s0"] + 1, m["s1"] - 1, ds=1.0)
m["min_clearance_km"] = min(p[3] for p in pin)
m["pinch"] = [dict(s_km=p[0], lat=p[1], lon=p[2], clearance_km=p[3]) for p in pin if p[3] < 10]
json.dump(m, open(mp, "w"), indent=1)
print(f"margin line: {m['length_km']:.1f} km, min clearance {m['min_clearance_km']*1000:.0f} m")
