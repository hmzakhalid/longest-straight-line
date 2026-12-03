"""Step 1: re-test the published line with the exact (polygon) evaluator.

* checks the land data treats Antarctic ice shelves as land
* rebuilds the paper's great circle from its published endpoints
* scans a neighbourhood of (a, lon0) in both Earth models, coarse to fine
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os
import sys
import time

import numpy as np
import shapely

from common import OUT, line_params_from_endpoints_sphere
from exact import LandIndex

os.makedirs(OUT, exist_ok=True)


def dms(d, m):
    return d + m / 60.0


PAPER_START = (dms(25, 17), dms(66, 40))     # Sonmiani, Pakistan
PAPER_END = (dms(58, 37), dms(162, 14))      # Karaginsky District, Kamchatka


def local_scan(li, model, a_c, l_c, half, step, keep=5):
    best = []
    na = int(round(half / step))
    t = time.time()
    for da in np.arange(-na, na + 1) * step:
        for dl in np.arange(-na, na + 1) * step:
            r = li.evaluate(model, a_c + da, l_c + dl, detail=False)
            best.append((r["coarse_km"], a_c + da, l_c + dl))
    best.sort(reverse=True)
    print(f"  scan {model} half={half} step={step}: {(2*na+1)**2} lines in "
          f"{time.time()-t:.0f}s; top {best[0][0]:.0f} km at a={best[0][1]:.4f} lon0={best[0][2]:.4f}",
          flush=True)
    return best[:keep]


if __name__ == "__main__":
    li = LandIndex()
    shelves = {"Ross Ice Shelf": (-81.5, -175.0), "Ronne Ice Shelf": (-78.5, -60.0),
               "Open Southern Ocean": (-60.0, -100.0)}
    for name, (la, lo) in shelves.items():
        hit = li.tree.query(shapely.points(lo, la), predicate="intersects").size > 0
        print(f"[data] {name} ({la},{lo}) -> {'LAND' if hit else 'water'}")

    a0, l0 = line_params_from_endpoints_sphere(*PAPER_START, *PAPER_END)
    print(f"[paper] great circle a={a0:.4f} lon0={l0:.4f}")
    results = {"paper_params": {"a": a0, "lon0": l0}}
    for model in ("sphere", "ellipsoid"):
        r = li.evaluate(model, a0, l0)
        print(f"[paper line as {model}] {r['length_km']:.1f} km  {r['start']} -> {r['end']}")
        results[f"paper_as_{model}"] = r
        # coarse-to-fine neighbourhood scan (heuristic; B&B makes it rigorous)
        cands = local_scan(li, model, a0, l0, half=1.0, step=0.1)
        for half, step in ((0.1, 0.01), (0.01, 0.001)):
            nxt = []
            for _, a, l in cands[:3]:
                nxt += local_scan(li, model, a, l, half, step)
            nxt.sort(reverse=True)
            cands = nxt
        _, a, l = cands[0]
        r = li.evaluate(model, a, l)
        print(f"[best near paper, {model}] {r['length_km']:.2f} km a={a:.4f} lon0={l:.4f} "
              f"{r['start']} -> {r['end']}", flush=True)
        results[f"best_local_{model}"] = r
    with open(os.path.join(OUT, "scan_paper.json"), "w") as f:
        json.dump(results, f, indent=1, default=float)
