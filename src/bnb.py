"""Global branch-and-bound search for the longest line that never touches land.

Parameter space: a (azimuth at the northward equator crossing, 0..90 deg) x
lon0 (longitude of that crossing).  Level l uses cells of D_l = 16'/2^l in
both a and lon0, and a raster of the same cell size, so a lon0 step is exactly
one raster column and every line with the same `a` is one template shifted.

Upper bound for a parameter cell: every line in the cell stays within d_l km
of the cell's template line at equal arc length (d_l checked empirically in
test_bound.py).  So if the template is run against "possible water dilated by
d_l", any water stretch of any line in the cell shows up as a run at least as
long on the template.  Cells whose bound is below the best verified length
(LB) cannot hold a longer line and are dropped; the rest split into 4.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))

import argparse
import json
import os
import time

import numba as nb
import numpy as np

from common import FILL_SUEZ, FINE_DEG, LAKES_KM2, MEDIUM, OUT, RASTER_DIR, TAG, WGS84_A, template

BASE_ARCMIN = 16.0
N_LEVELS = 6  # 16', 8', 4', 2', 1', 0.5' (= the 30" base raster)
KM_PER_DEG_MIN = 110.5  # <= any degree of latitude, and <= N*cos(lat) per deg lon / cos(lat)


def level_deg(l):
    return BASE_ARCMIN / 60.0 / 2 ** l


def level_factor(l):
    return int(round(level_deg(l) / FINE_DEG))


def level_d_km(l):
    D = np.radians(level_deg(l))
    # half a cell in a, a full cell in lon0 (template sits at the cell's west edge)
    return 1.10 * WGS84_A * (0.5 * D + D) + 0.2


# ----------------------------------------------------------------------------
# masks
@nb.njit(parallel=True, cache=True)
def _hpool(water, f, rh):
    H, W = water.shape
    Wl = W // f
    out = np.zeros((H, Wl), np.uint8)
    for r in nb.prange(H):
        cs = np.zeros(W + 1, np.int64)
        for c in range(W):
            cs[c + 1] = cs[c] + water[r, c]
        if cs[W] == 0:
            continue
        h = rh[r]
        for J in range(Wl):
            lo = J * f - h
            hi = (J + 1) * f + h
            if hi - lo >= W:
                out[r, J] = 1
                continue
            cnt = 0
            if lo < 0:
                cnt += cs[W] - cs[W + lo]
                lo = 0
            if hi > W:
                cnt += cs[hi - W]
                hi = W
            cnt += cs[hi] - cs[lo]
            if cnt > 0:
                out[r, J] = 1
    return out


@nb.njit(parallel=True, cache=True)
def _vpool(hp, f, rv):
    H, Wl = hp.shape
    Hl = H // f
    out = np.zeros((Hl, Wl), np.uint8)
    for I in nb.prange(Hl):
        lo = max(0, I * f - rv)
        hi = min(H, (I + 1) * f + rv)
        for r in range(lo, hi):
            for J in range(Wl):
                out[I, J] |= hp[r, J]
    return out


def base_layers():
    """(land_centre, coast, lake_centre, lake_edge) 30" layers for this run."""
    lc = np.load(os.path.join(RASTER_DIR, "land_center_30s.npy"))
    co = np.load(os.path.join(RASTER_DIR, "coast_30s.npy"))
    if FILL_SUEZ:
        from rasterio import features
        from rasterio.transform import from_origin
        from common import suez_corridor
        T = from_origin(-180, 90, FINE_DEG, FINE_DEG)
        lc = lc | features.rasterize([(suez_corridor(), 1)], out_shape=lc.shape, all_touched=True,
                                     transform=T, dtype="uint8")
        # the strip's ends face the canal: mark them as coast (dilated by one cell)
        import pyogrio, shapely
        from common import LAND_SHP
        from exact import suez_sea_edges
        box = shapely.bounds(suez_corridor())
        _m, _f, g, _d = pyogrio.raw.read(LAND_SHP, columns=[], bbox=tuple(box))
        edges = suez_sea_edges(shapely.from_wkb(g), suez_corridor())
        e = features.rasterize([(edges, 1)], out_shape=lc.shape, all_touched=True, transform=T, dtype="uint8")
        from build_rasters import dilate1
        co = co | dilate1(e)
    from common import REGION
    if REGION == "eurasia":  # remove Africa: interior cells leave both layers; the cut's cells become coast
        from rasterio import features
        from rasterio.transform import from_origin
        import shapely
        import pyogrio
        from common import LAND_SHP, africa_cut
        from build_rasters import dilate1
        T = from_origin(-180, 90, FINE_DEG, FINE_DEG)
        from common import SUEZ_BOX
        _m, _f, g, _d = pyogrio.raw.read(LAND_SHP, columns=[], bbox=SUEZ_BOX)
        cut = africa_cut(shapely.from_wkb(g))
        af = features.rasterize([(cut, 1)], out_shape=lc.shape, transform=T, dtype="uint8")
        ab = dilate1(features.rasterize([(shapely.boundary(cut), 1)], out_shape=lc.shape, all_touched=True,
                                        transform=T, dtype="uint8"))
        inside = af & (1 - ab)
        has_land = lc | co
        lc = lc & (1 - inside)
        co = (co & (1 - inside)) | (ab & has_land)  # cut cells that hold land become coast; sea stays sea
    lk = le = None
    if MEDIUM == "land" and LAKES_KM2 > 0:
        lk = np.load(os.path.join(RASTER_DIR, f"lake_center_{LAKES_KM2:g}_30s.npy"))
        le = np.load(os.path.join(RASTER_DIR, f"lake_edge_{LAKES_KM2:g}_30s.npy"))
    return lc, co, lk, le


def possible_water():
    """Cells that may hold the medium we travel in (water to sail, land to drive)."""
    lc, co, lk, le = base_layers()
    if MEDIUM == "water":
        return ((1 - lc) | co).astype(np.uint8)
    m = (lc | co).astype(np.uint8)
    if lk is not None:
        m &= 1 - (lk & (1 - le))  # cells wholly inside a big lake are not land
    return m


def mask_path(l):
    name = f"ubmask_L{l}.npy" if TAG == "osm-water" else f"ubmask_{TAG.split('-', 1)[1]}_L{l}.npy"
    return os.path.join(RASTER_DIR, name)


def level_mask(l, water=None):
    path = mask_path(l)
    if os.path.exists(path):
        return np.load(path)
    if water is None:
        water = possible_water()
    H, W = water.shape
    f = level_factor(l)
    d = level_d_km(l)
    # most poleward latitude any point within d of this fine row can have
    top = 90.0 - np.arange(H) * FINE_DEG
    pole = np.maximum(np.abs(top), np.abs(top - FINE_DEG)) + d / KM_PER_DEG_MIN
    cosp = np.cos(np.radians(np.minimum(pole, 90.0)))
    with np.errstate(divide="ignore"):
        rh = np.where(pole >= 89.0, W,
                      np.ceil(d / (KM_PER_DEG_MIN * cosp) / FINE_DEG) + 1).astype(np.int64)
    rv = int(np.ceil(d / KM_PER_DEG_MIN / FINE_DEG)) + 1
    t = time.time()
    m = _vpool(_hpool(water, f, rh), f, rv)
    print(f"[mask L{l}] {m.shape} d={d:.2f} km rv={rv} water {m.mean()*100:.1f}% "
          f"({time.time()-t:.0f}s)", flush=True)
    np.save(path, m)
    return m


# ----------------------------------------------------------------------------
@nb.njit(parallel=True, cache=True)
def _ub_kernel(mask, rows, cols, shifts, need):
    Hl, Wl = mask.shape
    K = rows.size
    out = np.empty(shifts.size, np.int64)
    for t in nb.prange(shifts.size):
        j = shifts[t]
        best = 0
        cur = 0
        for k in range(K):
            c = cols[k] + j
            if c >= Wl:
                c -= Wl
            if mask[rows[k], c]:
                cur += 1
            else:
                if cur > best:
                    best = cur
                cur = 0
                if best < need and K - k - 1 < need:
                    break
        if cur > best:
            best = cur
        out[t] = best
    return out


def template_rc(model, a, l, ds):
    lat, lon, s = template(model, a, ds)
    D = level_deg(l)
    Hl, Wl = int(round(180 / D)), int(round(360 / D))
    rows = np.clip(np.floor((90.0 - lat) / D).astype(np.int64), 0, Hl - 1)
    cols = np.floor((lon + 180.0) / D).astype(np.int64) % Wl
    return rows, cols


def eval_level(model, l, mask, ai, js, lb):
    """Upper bounds (km) for cells (ai[n], js[n]) at level l."""
    D = level_deg(l)
    ds = 0.5 * KM_PER_DEG_MIN * D
    need = int(np.floor(lb / ds - 1))
    ub = np.zeros(ai.size)
    order = np.argsort(ai, kind="stable")
    uniq, start = np.unique(ai[order], return_index=True)
    bounds = list(start) + [ai.size]
    for u, (b0, b1) in enumerate(zip(bounds[:-1], bounds[1:])):
        idx = order[b0:b1]
        a = (uniq[u] + 0.5) * D
        rows, cols = template_rc(model, a, l, ds)
        best = _ub_kernel(mask, rows, cols, js[idx].astype(np.int64), need)
        ub[idx] = (best + 1) * ds
    return ub


def run(model, lb, levels=N_LEVELS, tag="", keep_top=0):
    D0 = level_deg(0)
    na = int(np.ceil(90.0 / D0))
    W0 = int(round(360 / D0))
    ai = np.repeat(np.arange(na), W0)
    js = np.tile(np.arange(W0), na)
    water = None
    log = []
    for l in range(levels):
        if water is None and not os.path.exists(mask_path(l)):
            water = possible_water()
        mask = level_mask(l, water)
        t = time.time()
        ub = eval_level(model, l, mask, ai, js, lb)
        keep = ub >= lb
        msg = (f"[{model} L{l} {level_deg(l)*60:g}'] cells {ai.size:,} -> survivors {keep.sum():,}"
               f"  max UB {ub.max():.0f} km  ({time.time()-t:.0f}s)")
        print(msg, flush=True)
        log.append(dict(level=l, cells=int(ai.size), survivors=int(keep.sum()),
                        max_ub=float(ub.max()), secs=time.time() - t))
        ai, js, ub = ai[keep], js[keep], ub[keep]
        del mask
        if l + 1 < levels:
            ai = np.repeat(2 * ai, 4) + np.tile([0, 0, 1, 1], ai.size)
            js = np.repeat(2 * js, 4) + np.tile([0, 1, 0, 1], js.size)
    Dl = level_deg(levels - 1)
    if keep_top:  # heuristic use only (candidate ranking): keep the best-bounded cells
        top = np.argsort(-ub)[:keep_top]
        ai, js, ub = ai[top], js[top], ub[top]
    surv = [dict(a=float((i + 0.5) * Dl), lon0=float(((j * Dl + 180) % 360) - 180),
                 a_half=Dl / 2, lon_width=Dl, ub=float(u)) for i, j, u in zip(ai, js, ub)]
    surv.sort(key=lambda r: -r["ub"])
    os.makedirs(OUT, exist_ok=True)
    with open(os.path.join(OUT, f"bnb_{model}{tag}.json"), "w") as f:
        json.dump(dict(model=model, lb=lb, levels=log, survivors=surv), f, indent=1)
    return surv


if __name__ == "__main__":
    ap = argparse.ArgumentParser()
    ap.add_argument("model", choices=["sphere", "ellipsoid"])
    ap.add_argument("--lb", type=float, required=True, help="verified length to beat (km)")
    ap.add_argument("--levels", type=int, default=N_LEVELS)
    ap.add_argument("--tag", default="")
    ap.add_argument("--keep-top", type=int, default=0, help="save only the N best-bounded cells (heuristic use)")
    a = ap.parse_args()
    run(a.model, a.lb, a.levels, a.tag, a.keep_top)
