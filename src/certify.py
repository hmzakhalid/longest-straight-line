"""Certify the best lines against chord error.

The exact evaluator tests straight lat/lon chords; a chord strays from the true
curve by at most ~3.4 cm at 1 km spacing (worst case at the latitudes used).
Re-evaluate with every chord counting land within 1 m as a hit, so any land
touching the true curve is caught, and report the certified lengths.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os

import numpy as np

from common import OUT, points_at
from exact import LandIndex

li = LandIndex()
res = {}
for model in ("ellipsoid", "sphere"):
    path = os.path.join(OUT, f"best_{model}.json")
    if not os.path.exists(path):
        continue
    b = json.load(open(path))["best"]
    a, l = b["a"], b["lon0"]
    # measured chord error at this spacing: max distance of curve midpoints from chord midpoints
    s = np.arange(0, 80000, 1.0)
    la, lo = points_at(model, a, l, s)
    lam, lom = points_at(model, a, l, s[:-1] + 0.5)
    lo2 = lo[1:].copy(); d = lo2 - lo[:-1]; lo2[d > 180] -= 360; lo2[d < -180] += 360
    cm_lat, cm_lon = (la[:-1] + la[1:]) / 2, (lo[:-1] + lo2) / 2
    dlon = ((lom - cm_lon + 180) % 360) - 180
    err_m = np.hypot((lam - cm_lat) * 110574, dlon * 111320 * np.cos(np.radians(lam))).max()
    plain = li.evaluate(model, a, l, ds=1.0)
    cert = li.evaluate(model, a, l, ds=1.0, margin_km=0.001)
    res[model] = dict(a=a, lon0=l, chord_error_m=float(err_m), plain_km=plain["length_km"],
                      certified_km=cert["length_km"], start=cert["start"], end=cert["end"])
    print(f"{model}: max chord error {err_m*100:.1f} cm; plain {plain['length_km']:.3f} km; "
          f"certified (land within 1 m counts) {cert['length_km']:.3f} km  {cert['start']} -> {cert['end']}")
json.dump(res, open(os.path.join(OUT, "certified.json"), "w"), indent=1)
