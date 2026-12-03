"""Tighten the global upper bound below raster resolution.

Continues the branch and bound from the 30" survivors of bnb.py.  For a cell
with displacement bound d (every line in the cell stays within d km of the
template at equal arc length), a template point p BLOCKS the whole cell when
the disc of radius d around p is entirely land: then every line in the cell
is on land at that arc length.  The cell's upper bound is the longest stretch
of template between blocking points.

Deciding "disc is all land" cheaply:
  * raster: p's cell and every 30" cell within d are "certain land" (centre on
    land and no coastline through the cell)            -> blocks
  * p in a certain-water cell                          -> never blocks
  * anything else (coast cells, small islets)          -> exact polygon test:
    p inside a land polygon and its distance to that polygon's edge > d
Islets only begin to block once d is smaller than they are, so each level
halves d and keeps the cells that still might beat the best verified line.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import argparse
import json
import multiprocessing as mp
import os
import time

import numba as nb
import numpy as np
import shapely

from common import CIRCUIT, MEDIUM, OUT, WGS84_A, points_at, template
from bnb import base_layers
from exact import LandIndex

li = None
CLS = None  # 0 certain water, 1 coast/mixed, 2 certain land (30")
MODEL = None
DS = 0.25  # km, raster-stage sample spacing


def d_for(cell_deg):
    return 1.10 * WGS84_A * 1.5 * np.radians(cell_deg)


@nb.njit(cache=True)
def classify(cls, rows, lon, lon_w, d_km):
    H, W = cls.shape
    n = rows.size
    out = np.zeros(n, np.uint8)
    rv = int(np.ceil(d_km / (110.5 * (1.0 / 120.0))))
    for k in range(n):
        r = rows[k]
        c = int(np.floor((lon[k] + lon_w + 180.0) * 120.0)) % W
        v = cls[r, c]
        if v == 0:
            continue
        if v == 1:
            out[k] = 1
            continue
        # certain land: check every cell within d
        top = 90.0 - r / 120.0
        pole = max(abs(top), abs(top - 1.0 / 120.0)) + d_km / 110.5
        if pole >= 89.0:
            out[k] = 1
            continue
        rh = int(np.ceil(d_km / (110.5 * np.cos(np.radians(pole)) / 120.0)))
        ok = True
        for rr in range(max(0, r - rv), min(H, r + rv + 1)):
            for cc in range(c - rh, c + rh + 1):
                if cls[rr, cc % W] != 2:
                    ok = False
                    break
            if not ok:
                break
        out[k] = 2 if ok else 1
    return out


def max_gap(pos, L):
    b = np.sort(np.concatenate([[0.0, L], pos]))
    g = np.diff(b)
    i = int(np.argmax(g))
    return g[i], b[i], b[i + 1]


COARSE = 100  # coarse pass: every 100th sample (25 km)
SPARSE = True
INTERP_KM = 0.005  # >= interpolation error of fast_template below 89 deg (about 1 m); above, classify defers to exact tests


def fast_template(a):
    """Template at DS km: exact geodesic points every 1 km, linearly interpolated.

    Between 1 km samples the chord strays a few centimetres from the curve, far
    below the smallest d used (24 m).
    """
    lat1, lon1, s1 = template(MODEL, a, 1.0)
    lon1u = np.unwrap(np.radians(lon1))
    s = np.arange(0.0, s1[-1] + 1e-9, DS)
    lat = np.interp(s, s1, lat1)
    lon = (np.degrees(np.interp(s, s1, lon1u)) + 180.0) % 360.0 - 180.0
    return lat, lon, s


def window_ub(a, lw, d, lb, rows, lon, s, lo, hi):
    """Upper bound inside one stretch (lo, hi) bounded by blocking points."""
    i0 = int(np.ceil(lo / DS)) + 1
    i1 = min(int(np.floor(hi / DS)), s.size - 1)
    if i1 <= i0:
        return hi - lo
    ss_w = s[i0:i1]
    code = classify(CLS, rows[i0:i1], lon[i0:i1], lw, d + INTERP_KM)
    block = np.concatenate([[lo, hi], ss_w[code == 2]])
    gap, glo, ghi = max_gap_in(block)
    tested = np.zeros(ss_w.size, bool)
    sparse = True
    while gap >= lb:
        k = np.flatnonzero((code == 1) & ~tested & (ss_w > glo) & (ss_w < ghi))
        if k.size == 0:
            break
        if SPARSE and sparse and k.size > 64:  # a sparse sample first; densify only if the gap survives
            k = k[::8]
        sparse = not sparse
        tested[k] = True
        step = max(min(d / 2, DS), 0.01)
        ss = (ss_w[k][:, None] + np.arange(-0.5 * DS, 0.5 * DS, step)[None, :]).ravel()
        la, lo_ = points_at(MODEL, a, lw, ss)
        dp = li.forbidden_deep(la, lo_, d)
        if dp.any():
            block = np.concatenate([block, ss[dp]])
        gap, glo, ghi = max_gap_in(block)
    return gap


def max_gap_in(pos):
    b = np.sort(pos)
    g = np.diff(b)
    i = int(np.argmax(g))
    return g[i], b[i], b[i + 1]


def group_ub(job):
    """All cells sharing one `a`: job = (a, [lon_w...], cell_deg, lb).

    Coarse pass first: blocking points every 25 km split the template; only
    stretches at least `lb` long between them get the fine pass and exact tests.
    Blocking points from either pass are genuine, so the bound is unchanged.
    """
    a, lws, cell_deg, lb = job
    d = d_for(cell_deg)
    L = 2 * CIRCUIT[MODEL]
    lat, lon, s = fast_template(a)
    rows = np.clip(np.floor((90.0 - lat) * 120.0).astype(np.int64), 0, CLS.shape[0] - 1)
    rc, lc_, sc = rows[::COARSE], lon[::COARSE], s[::COARSE]
    res = []
    for lw in lws:
        code_c = classify(CLS, rc, lc_, lw, d + INTERP_KM)
        b = np.sort(np.concatenate([[0.0, L], sc[code_c == 2]]))
        gaps = np.diff(b)
        ub = 0.0
        for gi in np.flatnonzero(gaps >= lb):
            ub = max(ub, window_ub(a, lw, d, lb, rows, lon, s, b[gi], b[gi + 1]))
        small = gaps[gaps < lb]
        if small.size:
            ub = max(ub, float(small.max()))
        res.append(float(ub))
    return a, lws, res


def main():
    global li, CLS, MODEL
    ap = argparse.ArgumentParser()
    ap.add_argument("model", choices=["sphere", "ellipsoid"])
    ap.add_argument("--lb", type=float, required=True)
    ap.add_argument("--levels", type=int, default=4)
    ap.add_argument("--workers", type=int, default=8)
    args = ap.parse_args()
    MODEL = args.model
    src = json.load(open(os.path.join(OUT, f"bnb_{MODEL}.json")))
    # 0 = cell wholly in the medium we travel in, 2 = wholly in the forbidden one, 1 = mixed
    lc, co, lk, le = base_layers()
    if MEDIUM == "water":
        CLS = np.where(co == 1, 1, np.where(lc == 1, 2, 0)).astype(np.uint8)
    else:
        CLS = np.where(co == 1, 1, np.where(lc == 1, 0, 2)).astype(np.uint8)
        if lk is not None:
            CLS[(le == 1) & (CLS == 0)] = 1
            CLS[(lk == 1) & (le == 0)] = 2
    del lc, co, lk, le
    li = LandIndex()
    cell = src["survivors"][0]["lon_width"]
    cells = [(c["a"], c["lon0"]) for c in src["survivors"] if c["ub"] >= args.lb]
    print(f"[start] {len(cells):,} cells of {cell*3600:g}\" with raster UB >= {args.lb}", flush=True)
    log = []
    best_line = (args.lb, None, None)
    ctx = mp.get_context("fork")
    with ctx.Pool(args.workers) as pool:
        for lev in range(args.levels):
            half = cell / 2
            kids = {}
            for a, lw in cells:
                for da in (-half / 2, half / 2):
                    for dl in (0.0, half):
                        kids.setdefault(round(a + da, 9), []).append(lw + dl)
            cell = half
            t = time.time()
            jobs = [(a, lws, cell, args.lb) for a, lws in kids.items()]
            n_kids = sum(len(v) for v in kids.values())
            cells, ubs = [], []
            for a, lws, res in pool.imap_unordered(group_ub, jobs):
                for lw, u in zip(lws, res):
                    if u >= args.lb:
                        cells.append((a, lw))
                        ubs.append(u)
            mx = max(ubs) if ubs else float("nan")
            # raise the lower bound: exact-evaluate the most promising survivors
            for i in np.argsort(ubs)[::-1][:40]:
                a, lw = cells[i]
                r = li.evaluate(MODEL, a, lw + cell / 2, ds=1.0, detail=False)  # within ~2 km
                if r["length_km"] > best_line[0] - 3.0:
                    r = li.evaluate(MODEL, a, lw + cell / 2, ds=1.0, margin_km=0.001)  # certified
                    if r["length_km"] > best_line[0]:
                        best_line = (r["length_km"], a, lw + cell / 2)
            if best_line[0] > args.lb:
                args.lb = best_line[0]
                keep = [i for i, u in enumerate(ubs) if u >= args.lb]
                cells = [cells[i] for i in keep]
                ubs = [ubs[i] for i in keep]
            print(f"[exact {cell*3600:.3g}\" d={d_for(cell)*1000:.0f} m] {n_kids:,} cells -> "
                  f"{len(cells):,}  max UB {mx:.1f} km  best line {best_line[0]:.2f} km "
                  f"({time.time()-t:.0f}s)", flush=True)
            log.append(dict(cell_deg=cell, d_km=d_for(cell), cells=n_kids,
                            survivors=len(cells), max_ub=mx, lb=args.lb,
                            best_line=list(best_line)))
            with open(os.path.join(OUT, f"bnb_exact_{MODEL}.json"), "w") as f:
                json.dump(dict(lb=args.lb, log=log,
                               survivors=[dict(a=a, lon0=lw, cell_deg=cell, ub=u)
                                          for (a, lw), u in zip(cells, ubs)]), f)
            if not cells:
                break


if __name__ == "__main__":
    main()
