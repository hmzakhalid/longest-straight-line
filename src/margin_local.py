"""Local polish for the margin lines (1 km chords), seeded from the record line
and from margin.py's grid winner.  Overwrites out/margin_ellipsoid_<m>km.json
only if it finds a longer line, then re-measures its clearance at 5 m.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import argparse
import json
import multiprocessing as mp
import os

import numpy as np

from common import OUT
from exact import LandIndex

li = None
M = None


def _eval(job):
    a, l = job
    return (li.evaluate("ellipsoid", a, l, ds=1.0, margin_km=M)["length_km"], a, l)


def grid(pool, a, l, half, step):
    n = int(round(half / step))
    jobs = [(a + i * step, l + j * step) for i in range(-n, n + 1) for j in range(-n, n + 1)]
    return max(pool.map(_eval, jobs, chunksize=16))


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("--margin", type=float, required=True)
    ap.add_argument("--workers", type=int, default=10)
    args = ap.parse_args()
    M = args.margin
    li = LandIndex()
    path = os.path.join(OUT, f"margin_ellipsoid_{M:g}km.json")
    cur = json.load(open(path))
    rec = json.load(open(os.path.join(OUT, "best_ellipsoid.json")))["best"]
    seeds = [(rec["a"], rec["lon0"]), (cur["a"], cur["lon0"])]
    best = (cur["length_km"], cur["a"], cur["lon0"])
    with mp.get_context("fork").Pool(args.workers) as pool:
        for a, l in seeds:
            b = grid(pool, a, l, 0.3, 0.01)
            b = grid(pool, b[1], b[2], 0.012, 0.001)
            b = grid(pool, b[1], b[2], 0.0012, 0.0001)
            print(f"seed ({a:.4f},{l:.4f}) -> {b[0]:.1f} km a={b[1]:.5f} lon0={b[2]:.5f}", flush=True)
            best = max(best, b)
    L, a, l = best
    r = li.evaluate("ellipsoid", a, l, ds=0.5, margin_km=M)
    pin = li.clearance("ellipsoid", a, l, r["s0"] + 1, r["s1"] - 1, ds=1.0)
    minclr = min(p[3] for p in pin)
    if r["length_km"] > cur["length_km"]:
        plain = li.evaluate("ellipsoid", a, l)
        cur.update(a=a, lon0=l, length_km=r["length_km"], s0=r["s0"], s1=r["s1"],
                   min_clearance_km=minclr, plain_run=plain,
                   pinch=[dict(s_km=p[0], lat=p[1], lon=p[2], clearance_km=p[3]) for p in pin if p[3] < 10])
        json.dump(cur, open(path, "w"), indent=1)
    print(f"[margin {M} km] {cur['length_km']:.1f} km  min clearance {cur['min_clearance_km']*1000:.0f} m")
