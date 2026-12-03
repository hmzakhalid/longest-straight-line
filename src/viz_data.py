"""Export compact data for the globe page.

  out/viz/land.json   – world land outline (from the 30" raster, 6' cells,
                        polygonised and simplified; seam-free)
  out/viz/lines.json  – the published line and the two best lines, plus
                        zoom insets with full-detail OSM coastline
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os

import numpy as np
import shapely
from rasterio import features
from rasterio.transform import from_origin

from common import OUT, RASTER_DIR, points_at
from exact import LandIndex

VIZ = os.path.join(OUT, "viz")
os.makedirs(VIZ, exist_ok=True)


def rnd(c, k=3):
    return np.round(np.asarray(c, float), k).tolist()


def world_land():
    lc = np.load(os.path.join(RASTER_DIR, "land_center_30s.npy"))
    f = 12  # 6 arc-minutes
    H, W = lc.shape
    m = lc.reshape(H // f, f, W // f, f).mean(axis=(1, 3)) >= 0.5
    T = from_origin(-180, 90, f / 120, f / 120)
    polys = [shapely.geometry.shape(g) for g, v in
             features.shapes(m.astype(np.uint8), mask=m, transform=T) if v == 1]
    polys = [p.simplify(0.06, preserve_topology=True) for p in polys]
    polys = [shapely.geometry.polygon.orient(p, sign=-1.0) for p in polys if p.area > 0.02]  # d3 wants clockwise exteriors
    feats = []
    for p in polys:
        rings = [rnd(p.exterior.coords, 2)] + [rnd(r.coords, 2) for r in p.interiors if
                                                 shapely.Polygon(r).area > 0.05]
        feats.append(rings)
    json.dump(feats, open(os.path.join(VIZ, "land.json"), "w"), separators=(",", ":"))
    print(f"land.json: {len(feats)} polygons, {os.path.getsize(os.path.join(VIZ, 'land.json'))/1e6:.2f} MB")


def inset(li, lat, lon, half_deg_lat=0.45, simplify=0.0004):
    hw = half_deg_lat / max(np.cos(np.radians(lat)), 0.2)
    box = shapely.box(lon - hw, lat - half_deg_lat, lon + hw, lat + half_deg_lat)
    out = []
    for p in li.polys[li.tree.query(box, predicate="intersects")]:
        g = shapely.intersection(p, box).simplify(simplify, preserve_topology=True)
        for q in getattr(g, "geoms", [g]):
            if q.geom_type == "Polygon" and not q.is_empty:
                out.append([rnd(q.exterior.coords, 5)])
    return dict(lat=lat, lon=lon, half_lat=half_deg_lat, half_lon=hw, land=out)


PLACES = [  # (lat, lon, name) for labelling insets
    (58.35, 162.1, "East coast of Kamchatka, Russia"),
    (25.45, 66.55, "Sonmiani coast, Balochistan, Pakistan"),
    (51.9, -176.2, "Andreanof Islands, Aleutians (east of Adak)"),
    (-56.49, -68.72, "Diego Ramírez Islands, Chile"),
    (-59.45, -27.2, "Southern Thule, South Sandwich Islands"),
    (-28.6, 32.4, "KwaZulu-Natal coast, South Africa"),
    (-12.25, 43.65, "Mohéli, Comoros"),
]


def place_name(lat, lon):
    d = [abs(lat - a) + abs(((lon - b + 180) % 360) - 180) * np.cos(np.radians(lat)) for a, b, _ in PLACES]
    i = int(np.argmin(d))
    return PLACES[i][2] if d[i] < 1.5 else f"{lat:.2f}, {lon:.2f}"


def line_coords(model, a, l, s0, s1, step=15.0):
    s = np.append(np.arange(s0, s1, step), s1)
    la, lo = points_at(model, a, l, s)
    return np.stack([np.round(lo, 4), np.round(la, 4)], -1).tolist()


def fine_track(model, a, l, s0, s1, lat, lon, half_lat):
    """Densely sampled piece of the line inside an inset box."""
    s = np.arange(s0, s1, 0.2)
    la, lo = points_at(model, a, l, s)
    hw = half_lat / max(np.cos(np.radians(lat)), 0.2)
    dl = (lo - lon + 180) % 360 - 180
    k = (np.abs(la - lat) < half_lat * 1.2) & (np.abs(dl) < hw * 1.2)
    return np.stack([np.round(lo[k], 5), np.round(la[k], 5)], -1).tolist()


if __name__ == "__main__":
    world_land()
    li = LandIndex()
    lines = {}
    paper = json.load(open(os.path.join(OUT, "scan_paper.json")))
    pp = paper["paper_params"]
    pr = paper["paper_as_sphere"]
    lines["paper"] = dict(model="sphere", a=pp["a"], lon0=pp["lon0"], length_km=pr["length_km"],
                          start=pr["start"], end=pr["end"],
                          coords=line_coords("sphere", pp["a"], pp["lon0"], pr["s0"], pr["s1"]))
    for model in ("sphere", "ellipsoid"):
        b = json.load(open(os.path.join(OUT, f"best_{model}.json")))
        r = b["best"]
        entry = dict(model=model, a=r["a"], lon0=r["lon0"], length_km=r["length_km"],
                     start=r["start"], end=r["end"], upper_bound_km=b["global_upper_bound_km"],
                     pinch=b["pinch_points"],
                     coords=line_coords(model, r["a"], r["lon0"], r["s0"], r["s1"]))
        insets = []
        # tight passes: < 10 km, not the final approach to either landfall, one per 150 km
        tight = []
        for p in sorted(b["pinch_points"], key=lambda p: p["clearance_km"]):
            if p["clearance_km"] >= 10 or min(p["s_km"] - r["s0"], r["s1"] - p["s_km"]) < 60:
                continue
            if all(abs(p["s_km"] - q["s_km"]) > 150 for q in tight):
                tight.append(p)
        tight.sort(key=lambda p: p["s_km"])
        spots = [("start", r["start"][0], r["start"][1], None)] + \
                [("pinch", p["lat"], p["lon"], p["clearance_km"]) for p in tight] + \
                [("end", r["end"][0], r["end"][1], None)]
        near_end = [p for p in b["pinch_points"]
                    if p["clearance_km"] < 1 and min(p["s_km"] - r["s0"], r["s1"] - p["s_km"]) < 60]
        for kind, la, lo, clr in spots:
            ins = inset(li, la, lo)
            for p in near_end:  # a skim just before landfall belongs to that end's panel
                end_s = r["s0"] if abs(la - r["start"][0]) < 1e-9 else r["s1"]
                if kind != "pinch" and abs(p["s_km"] - end_s) < 60:
                    ins["skim_m"] = p["clearance_km"] * 1000
                    ins["skim_before_landfall_km"] = abs(p["s_km"] - end_s)
            ins.update(kind=kind, name=place_name(la, lo), clearance_km=clr,
                       s_km=None if kind != "pinch" else next(p["s_km"] for p in tight if p["lat"] == la))
            ins["track"] = fine_track(model, r["a"], r["lon0"], r["s0"], r["s1"], la, lo, ins["half_lat"])
            insets.append(ins)
        entry["insets"] = insets
        entry["s0"] = r["s0"]
        entry["s1"] = r["s1"]
        lines[model] = entry
    # search funnel for the true-geodesic run
    fin = os.path.join(OUT, "bnb_ellipsoid_final.json")
    bb = json.load(open(fin if os.path.exists(fin) else os.path.join(OUT, "bnb_ellipsoid.json")))
    fun = [dict(label="start", cells=bb["levels"][0]["cells"], survivors=bb["levels"][0]["cells"])]
    for lv in bb["levels"]:
        m = 16 / 2 ** lv["level"]
        fun.append(dict(label=f"{m:g}′" if m >= 1 else f"{m*60:g}″", cells=lv["cells"], survivors=lv["survivors"]))
    ex = os.path.join(OUT, "bnb_exact_ellipsoid.json")
    if os.path.exists(ex):
        for lv in json.load(open(ex))["log"]:
            fun.append(dict(label=f"{lv['cell_deg']*3600:.2g}″ exact", cells=lv["cells"], survivors=lv["survivors"]))
    lines["funnel"] = fun
    lines["margins"] = []
    for tag in ("0.1", "1"):
        mg = os.path.join(OUT, f"margin_ellipsoid_{tag}km.json")
        if not os.path.exists(mg):
            continue
        m = json.load(open(mg))
        la, lo = points_at("ellipsoid", m["a"], m["lon0"], [m["s0"], m["s1"]])
        if la[0] > 40:
            la, lo = la[::-1], lo[::-1]
        lines["margins"].append(dict(margin_km=m["margin_km"], length_km=m["length_km"],
                               min_clearance_km=m["min_clearance_km"], a=m["a"], lon0=m["lon0"],
                               start=[float(la[0]), float(lo[0])], end=[float(la[1]), float(lo[1])],
                               coords=[]))
    sw = os.path.join(OUT, "sphere_lines_on_wgs84.json")
    if os.path.exists(sw):
        for k, v in json.load(open(sw)).items():
            lines[k]["on_wgs84_km"] = v["on_wgs84_km"]
            lines[k]["max_drift_km"] = v["max_drift_km"]
    # tell the story Pakistan -> Kamchatka (templates run the other way)
    for key in ("paper", "sphere", "ellipsoid"):
        e = lines.get(key)
        if not e:
            continue
        if e["start"][1] > 100:  # starts in Kamchatka: flip
            e["start"], e["end"] = e["end"], e["start"]
            e["coords"] = e["coords"][::-1]
            if "insets" in e:
                e["insets"] = e["insets"][::-1]
                for ins in e["insets"]:
                    ins["kind"] = {"start": "end", "end": "start"}.get(ins["kind"], ins["kind"])
                    if ins.get("s_km") is not None:
                        ins["from_start_km"] = e["s1"] - ins["s_km"]
    lines["land"] = []
    for tag, label in (("osm-land-suezfilled", "Suez Canal crossable"), ("osm-land-eurasia", "Coastline as mapped")):
        p = os.path.join(OUT, tag, "best_ellipsoid.json")
        if not os.path.exists(p):
            continue
        b = json.load(open(p))
        r = b["best"]
        lines["land"].append(dict(label=label, length_km=r["length_km"], upper_bound_km=b["global_upper_bound_km"],
                                  start=r["start"], end=r["end"],
                                  coords=line_coords("ellipsoid", r["a"], r["lon0"], r["s0"], r["s1"])))
    json.dump(lines, open(os.path.join(VIZ, "lines.json"), "w"), separators=(",", ":"))
    print(f"lines.json {os.path.getsize(os.path.join(VIZ, 'lines.json'))/1e6:.2f} MB")
