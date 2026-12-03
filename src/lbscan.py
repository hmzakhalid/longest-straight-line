"""Raise the lower bound before the exact stage: exact-evaluate the raster's
most promising cells (highest upper bounds), then polish the best few.

Usage: python -I src/lbscan.py <model> [top_n] [workers] [survivors.json from another run]
With a fourth argument, candidate cells come from that file (e.g. the lake-free
problem seeded from the plain land run's raster survivors); the line lengths are
always evaluated under this run's definition.
Writes OUT/lbscan_<model>.json with the best certified line found.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import multiprocessing as mp
import os
import sys
import time

import numpy as np

from common import OUT, TAG
from exact import LandIndex

li = None
MODEL = sys.argv[1]
TOP = int(sys.argv[2]) if len(sys.argv) > 2 else 3000
WORKERS = int(sys.argv[3]) if len(sys.argv) > 3 else 3


def _eval(job):
    a, l = job
    return (li.evaluate(MODEL, a, l, ds=5.0, detail=False)["length_km"], a, l)


if __name__ == "__main__":
    li = LandIndex()
    src = sys.argv[4] if len(sys.argv) > 4 else os.path.join(OUT, f"bnb_{MODEL}.json")
    surv = json.load(open(src))["survivors"]
    surv.sort(key=lambda c: -c["ub"])
    jobs = []
    for c in surv[:TOP]:
        for fa in (-0.5, 0.5):
            for fl in (0.25, 0.75):
                jobs.append((c["a"] + fa * c["a_half"], c["lon0"] + fl * c["lon_width"]))
    t = time.time()
    with mp.get_context("fork").Pool(WORKERS) as pool:
        found = sorted(pool.map(_eval, jobs, chunksize=32), reverse=True)
    print(f"[{TAG} {MODEL}] {len(jobs)} lines from the top {TOP} cells in {time.time()-t:.0f}s; best {found[0][0]:.1f} km",
          flush=True)
    tops = []
    for f in found:
        if all(abs(f[1] - g[1]) > 0.02 or abs(f[2] - g[2]) > 0.02 for g in tops):
            tops.append(f)
        if len(tops) == 5:
            break
    best = (0.0, 0.0, 0.0)
    with mp.get_context("fork").Pool(WORKERS) as pool:
        for L, a, l in tops:
            for half, step in ((0.02, 0.002), (0.002, 0.0002)):
                n = int(round(half / step))
                grid = [(a + i * step, l + j * step) for i in range(-n, n + 1) for j in range(-n, n + 1)]
                L, a, l = max(pool.map(_eval, grid, chunksize=16))
            best = max(best, (L, a, l))
    L, a, l = best
    r = li.evaluate(MODEL, a, l, ds=1.0, margin_km=0.001)
    print(f"[{TAG} {MODEL}] best certified {r['length_km']:.2f} km a={a:.5f} lon0={l:.5f} {r['start']} -> {r['end']}")
    json.dump(dict(length_km=r["length_km"], a=a, lon0=l, start=r["start"], end=r["end"]),
              open(os.path.join(OUT, f"lbscan_{MODEL}.json"), "w"), indent=1)
