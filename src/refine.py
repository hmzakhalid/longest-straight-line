"""Turn branch-and-bound survivors into a verified best line.

1. exact-evaluate a 4x4 sub-grid inside every surviving 30" cell
2. polish the best lines with finer local grids (exact evaluator)
3. clearance at every pinch point along the winning run
4. write result JSON + GeoJSON for plotting
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import argparse
import json
import multiprocessing as mp
import os
import time

import numpy as np

from common import OUT, points_at
from exact import LandIndex


li = None


def _eval(job):
    model, a, l = job
    return (li.evaluate(model, a, l, ds=5.0, detail=False)["length_km"], a, l)


def polish(li, model, a, l, half, step):
    n = int(round(half / step))
    best = (-1, a, l)
    for da in np.arange(-n, n + 1) * step:
        for dl in np.arange(-n, n + 1) * step:
            r = li.evaluate(model, a + da, l + dl, ds=5.0)
            if r["length_km"] > best[0]:
                best = (r["length_km"], a + da, l + dl)
    return best


def line_geojson(model, a, l, s0, s1, step=20.0):
    s = np.append(np.arange(s0, s1, step), s1)
    lat, lon = points_at(model, a, l, s)
    return [[round(float(x), 5), round(float(y), 5)] for x, y in zip(lon, lat)]


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("model", choices=["sphere", "ellipsoid"])
    ap.add_argument("--tag", default="")
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    model = args.model
    bnb = json.load(open(os.path.join(OUT, f"bnb_{model}{args.tag}.json")))
    ex_path = os.path.join(OUT, f"bnb_exact_{model}{args.tag}.json")
    if os.path.exists(ex_path):  # tighter survivors from the sub-raster stage
        ex = json.load(open(ex_path))
        surv = [dict(a=c["a"], lon0=c["lon0"], a_half=c["cell_deg"] / 2,
                     lon_width=c["cell_deg"], ub=c["ub"]) for c in ex["survivors"]]
        bound = ex["log"][-1]["max_ub"] if surv else None
        print(f"[{model}] using {len(surv):,} sub-raster survivors", flush=True)
    else:
        surv = bnb["survivors"]
        bound = max(c["ub"] for c in surv)
    li = LandIndex()
    t = time.time()
    sub = (-0.5, 0.5) if len(surv) > 4000 else (-0.75, -0.25, 0.25, 0.75)
    jobs = [(model, c["a"] + fa * c["a_half"], c["lon0"] + (0.5 + fl / 2) * c["lon_width"])
            for c in surv for fa in sub for fl in sub]
    ctx = mp.get_context("fork")  # workers share the parent's polygon index
    with ctx.Pool(args.workers) as pool:
        found = pool.map(_eval, jobs, chunksize=64)
    found.sort(reverse=True)
    with open(os.path.join(OUT, f"dense_{model}{args.tag}.json"), "w") as f:
        json.dump(found[:5000], f)
    print(f"[{model}] {len(surv)} survivor cells, {len(found)} exact lines in {time.time()-t:.0f}s;"
          f" best {found[0][0]:.2f} km", flush=True)
    # polish the top distinct starting points
    tops = []
    for L, a, l in found:
        if all(abs(a - a2) > 0.01 or abs(l - l2) > 0.01 for _, a2, l2 in tops):
            tops.append((L, a, l))
        if len(tops) == 4:
            break
    polished = []
    for L, a, l in tops:
        b = polish(li, model, a, l, half=0.004, step=0.0005)
        b = polish(li, model, b[1], b[2], half=0.0005, step=0.0001)
        print(f"  polish {L:.2f} -> {b[0]:.2f} km  a={b[1]:.5f} lon0={b[2]:.5f}", flush=True)
        polished.append(b)
    polished.sort(reverse=True)
    L, a, l = polished[0]
    best = li.evaluate(model, a, l, ds=1.0)  # final number with 1 km chords
    pinch = li.clearance(model, a, l, best["s0"], best["s1"], ds=1.0)
    pinch = [p for p in pinch if p[3] < 100.0]
    max_ub = bound
    out = dict(model=model, best=best, global_upper_bound_km=max_ub,
               bnb_levels=bnb["levels"], lb_used=bnb["lb"],
               pinch_points=[dict(s_km=p[0], lat=p[1], lon=p[2], clearance_km=p[3]) for p in pinch],
               coords=line_geojson(model, a, l, best["s0"], best["s1"]))
    with open(os.path.join(OUT, f"best_{model}{args.tag}.json"), "w") as f:
        json.dump(out, f, indent=1)
    print(f"[{model}] BEST {best['length_km']:.2f} km  a={a:.5f} lon0={l:.5f}")
    print(f"  start {best['start']}  end {best['end']}")
    print(f"  global upper bound over survivors: {max_ub:.1f} km")
    for p in pinch:
        print(f"  pinch s={p[0]:8.0f} km  ({p[1]:8.3f},{p[2]:9.3f})  clearance {p[3]:7.2f} km")
