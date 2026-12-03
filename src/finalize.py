"""Finish a run from its best certified line and its last exact-stage ceiling.

Takes the longest certified line among seed / lbscan / lbpolish / bnb_exact's own
best, evaluates it exactly (1 km chords, 1 m tolerance, 1 m end pieces), measures
its closest approaches, and writes OUT/best_<model>.json in refine.py's format.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os
import sys

from common import OUT, TAG, points_at
from exact import LandIndex

model = sys.argv[1]
cands = []
for name in ("seed", "lbscan", "lbpolish"):
    p = os.path.join(OUT, f"{name}_{model}.json")
    if os.path.exists(p):
        j = json.load(open(p))
        j = j.get("scan", j)
        cands.append((j["length_km"], j["a"], j["lon0"], name))
ex = json.load(open(os.path.join(OUT, f"bnb_exact_{model}.json")))
bl = ex["log"][-1].get("best_line")
if bl and bl[1] is not None:
    cands.append((bl[0], bl[1], bl[2], "bnb_exact"))
li = LandIndex()
best = None
for L, a, l, name in cands:
    r = li.evaluate(model, a, l, ds=1.0, margin_km=0.001)
    print(f"[{TAG} {model}] {name:9s} {r['length_km']:10.3f} km")
    if best is None or r["length_km"] > best["length_km"]:
        best = r
pin = li.clearance(model, best["a"], best["lon0"], best["s0"], best["s1"], ds=1.0)
coords = [[round(float(x), 5), round(float(y), 5)] for y, x in
          zip(*points_at(model, best["a"], best["lon0"], [best["s0"] + i * 20.0 for i in
                                                            range(int((best["s1"] - best["s0"]) // 20) + 1)] + [best["s1"]]))]
out = dict(model=model, best=best, global_upper_bound_km=ex["log"][-1]["max_ub"],
           exact_levels=ex["log"], lb_used=ex["lb"],
           pinch_points=[dict(s_km=p[0], lat=p[1], lon=p[2], clearance_km=p[3],
                              from_end_km=best["s1"] - p[0]) for p in pin if p[3] < 100],
           coords=coords)
json.dump(out, open(os.path.join(OUT, f"best_{model}.json"), "w"), indent=1)
print(f"[{TAG} {model}] BEST {best['length_km']:.3f} km  a={best['a']:.6f} lon0={best['lon0']:.6f}")
print(f"  start {best['start']}  end {best['end']}")
print(f"  ceiling {ex['log'][-1]['max_ub']:.2f} km (exact stage, cell {ex['log'][-1]['cell_deg']*3600:.3g}\")")
for p in pin:
    if p[3] < 10:
        print(f"  pinch ({p[1]:8.4f},{p[2]:9.4f})  clearance {p[3]*1000:8.1f} m")
