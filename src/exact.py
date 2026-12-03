"""Exact line evaluator against coastline polygons (no raster).

evaluate(model, a, lon0) walks the line for two circuits in short straight
pieces (lat/lon chords; at 1 km their sideways error vs the true curve is
3.4 cm at most), finds the pieces that touch the forbidden medium, and
returns the longest stretch that touches none, with ends placed on 1 m pieces.

Medium (common.MEDIUM):
  water - sail: forbidden = land polygons.
  land  - drive: forbidden = the sea (outside the land polygons, crossing the
          coastline) and, with SL_LAKES, lakes at least that big.
"""
from __future__ import annotations

import time

import numpy as np
import pyogrio
import shapely
from pyproj import Transformer

from common import (CIRCUIT, COAST_SHP, FILL_SUEZ, LAKES_KM2, LAKES_SHP, LAND_SHP, MEDIUM, REGION,
                    africa_cut, points_at, suez_corridor)


def _read(path, with_area=False):
    _meta, _fids, geoms, fields = pyogrio.raw.read(path, columns=["area_km2"] if with_area else [])
    g = shapely.from_wkb(geoms)
    return (g, fields[0]) if with_area else g


def _deg_radius(lat_a, lat_b, km):
    """Degree radius that covers `km` in every direction near these latitudes.

    Within a degree of a pole the radius is 360 deg (everything nearby counts).
    """
    m0 = km / 110.5
    phi = np.maximum(np.abs(lat_a), np.abs(lat_b)) + m0 * 20
    return np.where(phi >= 89.0, 360.0, m0 / np.cos(np.radians(np.minimum(phi, 89.0))))


def _km_lower_bound(deg_dist, lat):
    """Degree-space distance -> a metric distance it can't exceed being below."""
    phi = np.minimum(np.abs(lat) + deg_dist, 90.0)  # reaches zero at the pole
    return np.maximum(deg_dist * 110.5 * np.cos(np.radians(phi)), 0.0)


def suez_sea_edges(polys, corridor):
    """Parts of the filled strip's outline that border the sea (its cut ends)."""
    tree = shapely.STRtree(polys)
    near = polys[tree.query(corridor)]
    land = shapely.union_all(near)
    return shapely.difference(shapely.boundary(corridor), land)


class LandIndex:
    def __init__(self, path: str = LAND_SHP, medium: str = MEDIUM, lakes_km2: float = LAKES_KM2,
                 fill_suez: bool = FILL_SUEZ):
        t = time.time()
        self.medium = medium
        self.polys = _read(path)
        corridor = suez_corridor() if fill_suez else None
        if corridor is not None:
            self.polys = np.append(self.polys, corridor)
        cut = africa_cut(self.polys) if REGION == "eurasia" else None
        if cut is not None:  # keep the Eurasian side only
            hit = shapely.intersects(self.polys, cut)
            kept = shapely.difference(self.polys[hit], cut)
            self.polys = np.concatenate([self.polys[~hit], kept[~shapely.is_empty(kept)]])
        self.tree = shapely.STRtree(self.polys)
        msg = f"[land] {len(self.polys):,} polygons" + (" (Africa removed)" if cut is not None else "")
        self.coast = self.lakes = None
        if medium == "land":
            coast = _read(COAST_SHP)
            if corridor is not None:  # the filled canal has no coastline inside the strip...
                hit = shapely.intersects(coast, corridor)
                coast = np.concatenate([coast[~hit], shapely.difference(coast[hit], corridor),
                                        [suez_sea_edges(self.polys[:-1], corridor)]])  # ...but its ends meet the sea
                coast = coast[~shapely.is_empty(coast)]
            if cut is not None:  # no coast inside the cut; the cut's edge on land is coast
                hit = shapely.intersects(coast, cut)
                coast = np.concatenate([coast[~hit], shapely.difference(coast[hit], cut)])
                edge = shapely.boundary(cut)
                on = self.polys[self.tree.query(edge, predicate="intersects")]
                coast = np.concatenate([coast, shapely.intersection(on, edge)])
                coast = coast[~shapely.is_empty(coast)]
            self.coast = coast
            self.coast_tree = shapely.STRtree(self.coast)
            msg += f", {len(self.coast):,} coastline lines"
            if lakes_km2 > 0:
                lakes, area = _read(LAKES_SHP, with_area=True)
                self.lakes = lakes[np.asarray(area, float) >= lakes_km2]
                self.lake_tree = shapely.STRtree(self.lakes)
                msg += f", {len(self.lakes):,} lakes >= {lakes_km2:g} km2"
        print(msg + f" indexed in {time.time() - t:.1f}s" + (" (Suez filled)" if corridor is not None else ""))

    # ------------------------------------------------------------------
    def _segments(self, lat, lon):
        """Chord segments k->k+1; antimeridian-crossing chords get a +-360 copy."""
        lon2 = lon[1:].copy()
        d = lon2 - lon[:-1]
        lon2[d > 180] -= 360
        lon2[d < -180] += 360
        coords = np.stack(
            [np.stack([lon[:-1], lat[:-1]], -1), np.stack([lon2, lat[1:]], -1)], 1
        )
        segs = shapely.linestrings(coords)
        idx = np.arange(len(segs))
        wrap = np.abs(lon2) > 180
        if wrap.any():
            c2 = coords[wrap].copy()
            c2[:, :, 0] -= 360 * np.sign(lon2[wrap])[:, None]
            segs = np.concatenate([segs, shapely.linestrings(c2)])
            idx = np.concatenate([idx, idx[wrap]])
        return segs, idx

    def _query(self, tree, segs, idx, lat, lon, tol_km):
        if tol_km <= 0:
            si, _ = tree.query(segs, predicate="intersects")
        else:
            r = _deg_radius(lat[:-1], lat[1:], tol_km)[idx]
            si, _ = tree.query(segs, predicate="dwithin", distance=r)
        return idx[si]

    def blocked(self, lat, lon, tol_km=0.0):
        """Sorted indices k of chords (point k -> k+1) that touch the forbidden medium.

        With tol_km > 0, anything within tol_km also counts (radius chosen so it is
        never smaller than tol_km in any direction).
        """
        segs, idx = self._segments(lat, lon)
        if self.medium == "water":
            hits = self._query(self.tree, segs, idx, lat, lon, tol_km)
        else:
            # a chord that crosses no coastline is all land or all sea: test its midpoint
            hits = [self._query(self.coast_tree, segs, idx, lat, lon, tol_km)]
            lon2 = lon[1:].copy(); d = lon2 - lon[:-1]
            lon2[d > 180] -= 360; lon2[d < -180] += 360
            mlon = ((lon[:-1] + lon2) / 2 + 180) % 360 - 180
            mid = shapely.points(np.stack([mlon, (lat[:-1] + lat[1:]) / 2], -1))
            on_land = np.zeros(mid.size, bool)
            on_land[self.tree.query(mid, predicate="intersects")[0]] = True
            hits.append(np.flatnonzero(~on_land))
            if self.lakes is not None:
                hits.append(self._query(self.lake_tree, segs, idx, lat, lon, tol_km))
            hits = np.concatenate(hits)
        return np.unique(hits)

    def forbidden_deep(self, lat, lon, d_km):
        """Points whose whole disc of radius d_km lies in the forbidden medium."""
        pts = shapely.points(np.stack([lon, lat], -1))
        out = np.zeros(lat.size, bool)
        ip, pp = self.tree.query(pts, predicate="intersects")
        if self.medium == "water":
            if ip.size:
                dd = shapely.distance(pts[ip], shapely.boundary(self.polys[pp]))
                np.logical_or.at(out, ip, _km_lower_bound(dd, lat[ip]) > d_km)
            return out
        on_land = np.zeros(lat.size, bool)
        on_land[ip] = True
        k = np.flatnonzero(~on_land)  # at sea: deep if the nearest land is farther than d
        if k.size:
            dd = np.full(k.size, np.inf)
            # land across the antimeridian can only matter where the d-disc reaches it
            phi = np.minimum(np.abs(lat[k]) + d_km / 110.5, 90.0)
            with np.errstate(divide="ignore"):
                reach = np.where(phi >= 89.0, 360.0, d_km / (110.5 * np.cos(np.radians(phi))))
            near_am = np.abs(lon[k]) + reach >= 180.0
            for shift in (0.0, 360.0, -360.0):
                lo_k = lon[k] + shift
                use = np.ones(k.size, bool) if shift == 0.0 else near_am
                if not use.any():
                    continue
                q = shapely.points(np.stack([lo_k[use], lat[k][use]], -1))
                a_, b_ = self.tree.query_nearest(q, return_distance=False, all_matches=False)
                dist = np.full(q.size, np.inf)
                dist[a_] = shapely.distance(q[a_], self.polys[b_])
                sub = np.flatnonzero(use)
                dd[sub] = np.minimum(dd[sub], dist)
            out[k] = _km_lower_bound(dd, lat[k]) > d_km
        if self.lakes is not None:
            il, pl = self.lake_tree.query(pts, predicate="intersects")
            if il.size:
                dd = shapely.distance(pts[il], shapely.boundary(self.lakes[pl]))
                np.logical_or.at(out, il, _km_lower_bound(dd, lat[il]) > d_km)
        return out

    def _forbidden_near(self, box):
        """Geometries that make up the forbidden medium's edge inside a box."""
        if self.medium == "water":
            return self.polys[self.tree.query(box)]
        parts = [self.coast[self.coast_tree.query(box)]]
        if self.lakes is not None:
            parts.append(self.lakes[self.lake_tree.query(box)])
        return np.concatenate(parts)

    def _end_piece(self, model, a, lon0, sa, sb, margin_km, last: bool, step=0.001):
        ss = np.arange(sa, sb + step / 2, step)
        la, lo = points_at(model, a, lon0, ss)
        hit = self.blocked(la, lo, margin_km)
        if hit.size == 0:  # tolerance-only chord with nothing on the curve: drop the whole chord
            return float(sb if last else sa)
        return float(ss[hit.max() + 1] if last else ss[hit.min()])

    # ------------------------------------------------------------------
    def evaluate(self, model: str, a: float, lon0: float, ds: float = 5.0,
                 length_km: float | None = None, detail: bool = True,
                 margin_km: float = 0.0):
        if length_km is None:
            length_km = 2 * CIRCUIT[model]
        n = int(np.ceil(length_km / ds)) + 1
        s = np.arange(n) * ds
        lat, lon = points_at(model, a, lon0, s)
        L = self.blocked(lat, lon, margin_km)
        if margin_km > 0.01:  # real margins: chord-resolution ends; tiny tolerances keep detail
            detail = False
        if L.size == 0:
            return dict(length_km=np.inf)
        gaps = np.diff(L)  # clear chords strictly between blocked chords
        g = int(np.argmax(gaps))
        k0, k1 = int(L[g]), int(L[g + 1])  # bounding blocked chords
        coarse = (k1 - k0 - 1) * ds
        res = dict(model=model, medium=self.medium, a=float(a), lon0=float(lon0), k0=k0, k1=k1,
                   coarse_km=coarse)
        if not detail:
            res.update(length_km=coarse, s0=float(s[k0 + 1]), s1=float(s[k1]))
            return res
        # Endpoints: split each bounding chord into 1 m pieces (chord error ~1e-7 m)
        # and take the last / first piece that touches land (or the tolerance).
        # Conservative: the water stretch never includes a piece that touches land.
        s0 = self._end_piece(model, a, lon0, s[k0], s[k0 + 1], margin_km, last=True)
        s1 = self._end_piece(model, a, lon0, s[k1], s[k1 + 1], margin_km, last=False)
        (la0, la1), (lo0, lo1) = points_at(model, a, lon0, [s0, s1])
        res.update(length_km=float(s1 - s0), s0=float(s0), s1=float(s1),
                   start=(float(la0), float(lo0)), end=(float(la1), float(lo1)))
        return res

    # ------------------------------------------------------------------
    def clearance(self, model, a, lon0, s0, s1, ds=1.0, near_deg=1.0):
        """Distance (km) from the run to the nearest land, at local minima.

        Returns a list of pinch points (s, lat, lon, clearance_km), plus the
        endpoints are excluded (they touch land by definition).
        """
        s = np.arange(s0 + ds, s1 - ds, ds)
        lat, lon = points_at(model, a, lon0, s)
        pts = shapely.points(np.stack([lon, lat], -1))
        # coarse degree-space distance to find candidates
        dd = np.full(s.size, np.inf)
        sources = [(self.tree, self.polys)] if self.medium == "water" else \
            [(self.coast_tree, self.coast)] + ([(self.lake_tree, self.lakes)] if self.lakes is not None else [])
        for tree, geoms in sources:
            i_pt, i_g = tree.query_nearest(pts, max_distance=near_deg, return_distance=False, all_matches=False)
            if i_pt.size:
                dd[i_pt] = np.minimum(dd[i_pt], shapely.distance(pts[i_pt], geoms[i_g]))
        # also catch the antimeridian neighbourhood
        out = []
        # local minima of degree-distance profile
        for k in range(1, s.size - 1):
            if np.isfinite(dd[k]) and dd[k] <= dd[k - 1] and dd[k] <= dd[k + 1]:
                out.append(k)
        res = []
        for k in out:
            # the true closest approach lies within one sample of a sampled minimum:
            # resample +-1.5 km at 5 m and measure in a projection centred there
            res.append(self.closest_approach(model, a, lon0, float(s[k]), near_deg=near_deg))
        # merge minima closer than 20 km, keep the smallest
        res.sort()
        merged = []
        for r in res:
            if merged and r[0] - merged[-1][0] < 20:
                if r[3] < merged[-1][3]:
                    merged[-1] = r
            else:
                merged.append(r)
        return merged

    def closest_approach(self, model, a, lon0, s_c, half=1.5, step=0.005, near_deg=1.0):
        """(s, lat, lon, km): minimum distance from the line to land near arc length s_c.

        Points within +-half km of s_c are measured in an azimuthal equidistant
        projection centred on the line at s_c; over a few km its distance error is
        far below a metre.
        """
        ss = np.arange(s_c - half, s_c + half + 1e-9, step)
        la, lo = points_at(model, a, lon0, ss)
        lat_c, lon_c = points_at(model, a, lon0, [s_c])
        lat_c, lon_c = float(lat_c[0]), float(lon_c[0])
        w = near_deg / max(np.cos(np.radians(lat_c)), 0.05)
        boxes = [shapely.box(lon_c - w, lat_c - near_deg, lon_c + w, lat_c + near_deg)]
        if abs(lon_c) + w > 180:  # land just across the antimeridian
            sh = -360.0 * np.sign(lon_c)
            boxes.append(shapely.box(lon_c + sh - w, lat_c - near_deg, lon_c + sh + w, lat_c + near_deg))
        cand = np.concatenate([self._forbidden_near(b) for b in boxes])
        if cand.size == 0:
            return (float(s_c), lat_c, lon_c, np.inf)
        tr = Transformer.from_crs(
            "EPSG:4326", f"+proj=aeqd +lat_0={lat_c} +lon_0={lon_c} +ellps=WGS84 +units=km",
            always_xy=True)
        proj = lambda xy: np.stack(tr.transform(xy[:, 0], xy[:, 1]), -1)
        land = shapely.union_all([shapely.transform(p, proj) for p in cand])
        x, y = tr.transform(lo, la)
        dist = shapely.distance(shapely.points(np.stack([x, y], -1)), land)
        i = int(np.argmin(dist))
        return (float(ss[i]), float(la[i]), float(lo[i]), float(dist[i]))
