"""First verified lower bound for a run: evaluate known lines, then scan nearby.

Known lines (by the run's medium):
  water - the 2018 paper's line, the GMT.jl (2025) geodesic, our OSM record line
  land  - the 2018 paper's line, the Wikipedia (gcmap) Liberia-Wenzhou line
Writes OUT/seed_<model>.json with the best exact length found (the --lb to use).
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os
import sys

import numpy as np

from common import MEDIUM, OUT, TAG, line_params_from_endpoints_sphere
from exact import LandIndex

model = sys.argv[1]
known = {
    "water": {
        "paper 2018": line_params_from_endpoints_sphere(25 + 17 / 60, 66 + 40 / 60, 58 + 37 / 60, 162 + 14 / 60),
        "GMT.jl 2025": (-29.78507941736848, -128.65015131489088),
        "OSM record": (30.01877, 51.29929),
    },
    "land": {
        "paper 2018": line_params_from_endpoints_sphere(24 + 33 / 60, 118 + 38 / 60, 37 + 2 / 60, -(8 + 55 / 60)),
        "Wikipedia/gcmap": line_params_from_endpoints_sphere(5.0476639, -9.1231278, 28.2854667, 121.6381417),
    },
}[MEDIUM]
li = LandIndex()
res = {}
for name, (a, l) in known.items():
    r = li.evaluate(model, a, l, ds=1.0)
    res[name] = dict(a=a, lon0=l, length_km=r["length_km"], start=r.get("start"), end=r.get("end"))
    print(f"[{TAG} {model}] {name:16s} {r['length_km']:10.2f} km  {r.get('start')} -> {r.get('end')}", flush=True)
best = max(res.values(), key=lambda v: v["length_km"])
a, l = best["a"], best["lon0"]
for half, step in ((0.5, 0.05), (0.05, 0.005), (0.005, 0.0005)):
    n = int(round(half / step))
    grid = [(a + i * step, l + j * step) for i in range(-n, n + 1) for j in range(-n, n + 1)]
    L, a, l = max((li.evaluate(model, x, y, detail=False)["length_km"], x, y) for x, y in grid)
r = li.evaluate(model, a, l, ds=1.0, margin_km=0.001)
lb = max(r["length_km"], best["length_km"])
print(f"[{TAG} {model}] seed after local scan: {r['length_km']:.2f} km (a={a:.5f}, lon0={l:.5f}); lb = {lb:.2f}")
os.makedirs(OUT, exist_ok=True)
json.dump(dict(known=res, scan=dict(a=a, lon0=l, length_km=r["length_km"], start=r.get("start"),
                                    end=r.get("end")), lb=lb),
          open(os.path.join(OUT, f"seed_{model}.json"), "w"), indent=1, default=float)
