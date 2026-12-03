"""Best line that keeps at least --margin km from all land between its ends.

Heuristic (grid + polish) over a parameter box around the record family; the
box is wider than every branch-and-bound survivor.  The result's clearance is
then measured exactly, so the stated margin is verified for the line found.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import argparse
import json
import multiprocessing as mp
import os
import time

import numpy as np

from common import OUT
from exact import LandIndex

li = None
ARGS = None


def _eval(job):
    a, l = job
    r = li.evaluate(ARGS.model, a, l, ds=5.0, margin_km=ARGS.margin)
    return (r["length_km"], a, l)


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("model", choices=["sphere", "ellipsoid"])
    ap.add_argument("--margin", type=float, default=1.0)
    ap.add_argument("--workers", type=int, default=6)
    ARGS = ap.parse_args()
    li = LandIndex()
    t = time.time()
    A = np.arange(27.5, 31.0, 0.025)
    Lg = np.arange(49.5, 56.0, 0.025)
    jobs = [(a, l) for a in A for l in Lg]
    with mp.get_context("fork").Pool(ARGS.workers) as pool:
        found = sorted(pool.map(_eval, jobs, chunksize=128), reverse=True)
    print(f"grid {len(jobs):,} lines in {time.time()-t:.0f}s; best {found[0][0]:.1f} km", flush=True)
    tops = []
    for f in found:
        if all(abs(f[1] - g[1]) > 0.05 or abs(f[2] - g[2]) > 0.05 for g in tops):
            tops.append(f)
        if len(tops) == 5:
            break
    best = (0, 0, 0)
    for L, a, l in tops:
        for half, step in ((0.025, 0.0025), (0.0025, 0.00025)):
            n = int(round(half / step))
            jobs = [(a + i * step, l + j * step) for i in range(-n, n + 1) for j in range(-n, n + 1)]
            with mp.get_context("fork").Pool(ARGS.workers) as pool:
                L, a, l = max(pool.map(_eval, jobs, chunksize=32))
        print(f"  polish -> {L:.1f} km a={a:.5f} lon0={l:.5f}", flush=True)
        best = max(best, (L, a, l))
    L, a, l = best
    r = li.evaluate(ARGS.model, a, l, ds=0.5, margin_km=ARGS.margin)
    plain = li.evaluate(ARGS.model, a, l)
    # exact clearance along the margin run (excluding the run's own ends)
    pin = li.clearance(ARGS.model, a, l, r["s0"] + 1, r["s1"] - 1, ds=1.0)
    minclr = min(p[3] for p in pin) if pin else None
    out = dict(model=ARGS.model, margin_km=ARGS.margin, a=a, lon0=l, length_km=r["length_km"],
               s0=r["s0"], s1=r["s1"], min_clearance_km=minclr, plain_run=plain,
               pinch=[dict(s_km=p[0], lat=p[1], lon=p[2], clearance_km=p[3]) for p in pin if p[3] < 10])
    json.dump(out, open(os.path.join(OUT, f"margin_{ARGS.model}_{ARGS.margin:g}km.json"), "w"), indent=1)
    print(f"[margin {ARGS.margin} km] {r['length_km']:.1f} km  a={a:.5f} lon0={l:.5f}  "
          f"measured min clearance {minclr:.3f} km")
