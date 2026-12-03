"""Raise the lower bound from the exact stage's latest survivors.

Exact-evaluates (1 km chords) a 3x3 grid in each of the top-N surviving cells,
then polishes the best few on finer grids.  Writes OUT/lbpolish_<model>.json.
Usage: python -I src/lbpolish.py <model> [top_n] [workers]
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import multiprocessing as mp
import os
import sys
import time

from common import OUT, TAG
from exact import LandIndex

li = None
MODEL = sys.argv[1]
TOP = int(sys.argv[2]) if len(sys.argv) > 2 else 2000
WORKERS = int(sys.argv[3]) if len(sys.argv) > 3 else 3


def _eval(job):
    a, l = job
    return (li.evaluate(MODEL, a, l, ds=1.0, detail=False)["length_km"], a, l)


if __name__ == "__main__":
    li = LandIndex()
    surv = json.load(open(os.path.join(OUT, f"bnb_exact_{MODEL}.json")))["survivors"]
    surv.sort(key=lambda c: -c["ub"])
    jobs = [(c["a"] + fa * c["cell_deg"] / 2, c["lon0"] + fl * c["cell_deg"])
            for c in surv[:TOP] for fa in (-0.66, 0.0, 0.66) for fl in (0.17, 0.5, 0.83)]
    t = time.time()
    with mp.get_context("fork").Pool(WORKERS) as pool:
        found = sorted(pool.map(_eval, jobs, chunksize=16), reverse=True)
    print(f"[{TAG} {MODEL}] {len(jobs)} lines in {time.time()-t:.0f}s; best {found[0][0]:.2f} km", flush=True)
    tops = []
    for f in found:
        if all(abs(f[1] - g[1]) > 0.002 or abs(f[2] - g[2]) > 0.002 for g in tops):
            tops.append(f)
        if len(tops) == 6:
            break
    best = max(found)
    with mp.get_context("fork").Pool(WORKERS) as pool:
        for L, a, l in tops:
            for half, step in ((0.002, 0.0002), (0.0002, 0.00002)):
                n = int(round(half / step))
                grid = [(a + i * step, l + j * step) for i in range(-n, n + 1) for j in range(-n, n + 1)]
                L, a, l = max(pool.map(_eval, grid, chunksize=16))
            best = max(best, (L, a, l))
    L, a, l = best
    r = li.evaluate(MODEL, a, l, ds=1.0, margin_km=0.001)
    print(f"[{TAG} {MODEL}] best certified {r['length_km']:.2f} km a={a:.6f} lon0={l:.6f} {r['start']} -> {r['end']}")
    json.dump(dict(length_km=r["length_km"], a=a, lon0=l, start=r["start"], end=r["end"]),
              open(os.path.join(OUT, f"lbpolish_{MODEL}.json"), "w"), indent=1)
