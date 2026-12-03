"""Figures for the paper (matplotlib; no network, no global polygon load).

  fig_map.pdf     the record lines over sea and land, with the 2018 sea line
  fig_globe.pdf   the sea record seen from above three points of its path
  fig_drift.pdf   sideways distance of the 2018 great circle from the WGS84 geodesic
  fig_raster.pdf  the raster stage at Cape Horn: 30" classes and three upper-bound masks
  fig_funnel.pdf  per level: ceiling minus best line, and surviving cells
  fig_pinch.pdf   the sea record's three tightest passes, at 100 km and at the scale of the miss
  fig_land.pdf    the land records on a globe, and the Suez crossing

Every number a caption quotes is measured here and written to <paper>/figvals.tex
(and <out_root>/figvals.json); the near misses are re-measured on the full-detail
OpenStreetMap polygons (bounding-box reads only).
Usage: python -I src/figures.py <out_root> <paper_dir>
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.patheffects as pe
import matplotlib.pyplot as plt
import numpy as np
import pyogrio
import shapely
from matplotlib.patches import PathPatch
from matplotlib.patches import Polygon as MplPolygon
from matplotlib.path import Path
from pyproj import Transformer

from bnb import level_d_km, level_deg, level_factor
from common import FINE_DEG, GEOD, LAND_SHP, RASTER_DIR, points_at, suez_corridor

OUT_ROOT, PAPER = sys.argv[1], sys.argv[2]
plt.rcParams.update({"font.size": 8, "font.family": "serif", "axes.edgecolor": "#666666",
                     "axes.linewidth": 0.6, "xtick.color": "#444444", "ytick.color": "#444444",
                     "xtick.major.width": 0.5, "ytick.major.width": 0.5, "legend.frameon": False})
# validated categorical slots (dataviz reference palette, light): blue, orange, aqua
SEA_C, OLD_C, LAND_C = "#257de0", "#f47230", "#00b894"
INK, MUTED = "#191919", "#666666"
LAND_FC, SEA_FC, COAST_FC = "#e4dcc8", "#eef3f6", "#9a8c6a"
HALO = [pe.withStroke(linewidth=3.2, foreground="white")]
VALS = {}


# ----------------------------------------------------------------------------
# helpers
def load(*parts):
    return json.load(open(os.path.join(OUT_ROOT, *parts)))


def bnb_levels(sub=""):
    """Raster-stage level log of a run: its saved summary if present, else the full branch-and-bound output."""
    for name in ("bnb_levels_ellipsoid.json", "bnb_ellipsoid_final.json", "bnb_ellipsoid.json"):
        if os.path.exists(os.path.join(OUT_ROOT, sub, name)):
            return load(sub, name)["levels"]
    raise FileNotFoundError(f"no branch-and-bound output in {os.path.join(OUT_ROOT, sub)}")


def best(tag):
    return load(*(([tag] if tag != "osm-water" else []) + ["best_ellipsoid.json"]))["best"]


def split_lon(lon, lat):
    """Break a track where it jumps across the antimeridian."""
    cut = np.flatnonzero(np.abs(np.diff(lon)) > 180) + 1
    return zip(np.split(lon, cut), np.split(lat, cut))


def track(model, a, lon0, s0, s1, step=10.0):
    s = np.append(np.arange(s0, s1, step), s1)
    la, lo = points_at(model, a, lon0, s)
    return lo, la


def land_in(bbox):
    """Full-detail OpenStreetMap land inside bbox (lon0, lat0, lon1, lat1), as one geometry."""
    _m, _f, g, _d = pyogrio.raw.read(LAND_SHP, columns=[], bbox=tuple(bbox))
    if len(g) == 0:
        return shapely.Polygon()
    return shapely.intersection(shapely.union_all(shapely.from_wkb(g)), shapely.box(*bbox))


def local(lat, lon):
    """Azimuthal equidistant metres around (lat, lon): point and geometry transforms."""
    tr = Transformer.from_crs("EPSG:4326", f"+proj=aeqd +lat_0={lat} +lon_0={lon} +datum=WGS84 +units=m",
                              always_xy=True)

    def pts(lo, la):
        x, y = tr.transform(np.asarray(lo, float), np.asarray(la, float))
        return np.asarray(x), np.asarray(y)

    def geom(g):
        return shapely.transform(g, lambda xy: np.column_stack(tr.transform(xy[:, 0], xy[:, 1])))
    return pts, geom


def patch(g, **kw):
    paths = []
    for p in shapely.get_parts(g):
        if p.geom_type != "Polygon" or p.is_empty:
            continue
        for ring in [p.exterior, *p.interiors]:
            xy = np.asarray(ring.coords)
            codes = np.full(len(xy), Path.LINETO)
            codes[0], codes[-1] = Path.MOVETO, Path.CLOSEPOLY
            paths.append(Path(xy, codes))
    return PathPatch(Path.make_compound_path(*paths), **kw) if paths else None


def add(ax, g, **kw):
    p = patch(g, **kw)
    if p is not None:
        ax.add_patch(p)


def panel_tag(ax, s):
    ax.text(0.0, 1.02, s, transform=ax.transAxes, ha="left", va="bottom", fontsize=8, color=INK)


# ----------------------------------------------------------------------------
# globe rendering (orthographic, sphere; land from the search's own 30" raster)
_LAND = None


def land_raster(step=6):
    global _LAND
    if _LAND is None:
        lc = np.load(os.path.join(RASTER_DIR, "land_center_30s.npy"), mmap_mode="r")
        _LAND = (np.ascontiguousarray(lc[::step, ::step]) > 0, FINE_DEG * step)
    return _LAND


def frame(lat, lon):
    la, lo = np.radians(lat), np.radians(lon)
    c = np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])
    e = np.array([-np.sin(lo), np.cos(lo), 0.0])
    return c, e, np.cross(c, e)


def globe(ax, lat_c, lon_c, lines, n=900):
    """Draw a shaded globe centred on (lat_c, lon_c); lines = [(lon, lat, kwargs)]."""
    land, res = land_raster()
    c, e, nv = frame(lat_c, lon_c)
    m = 2 * n
    g = (np.arange(m) + 0.5) / m * 2 - 1
    x, y = np.meshgrid(g, -g)
    r2 = x * x + y * y
    inside = r2 <= 1
    z = np.sqrt(np.clip(1 - r2, 0, 1))
    p = z[..., None] * c + x[..., None] * e + y[..., None] * nv
    lat = np.degrees(np.arcsin(np.clip(p[..., 2], -1, 1)))
    lon = np.degrees(np.arctan2(p[..., 1], p[..., 0]))
    row = np.clip(((90 - lat) / res).astype(int), 0, land.shape[0] - 1)
    col = (((lon + 180) / res).astype(int)) % land.shape[1]
    isl = land[row, col]
    light = np.array([-0.45, 0.55, 0.70])
    light /= np.linalg.norm(light)
    shade = 0.78 + 0.22 * np.clip(x * light[0] + y * light[1] + z * light[2], 0, 1)
    sea = np.array([0.80, 0.87, 0.92])
    lnd = np.array([0.89, 0.85, 0.75])
    rgb = np.where(isl[..., None], lnd, sea) * shade[..., None]
    rgba = np.concatenate([rgb, inside[..., None].astype(float)], axis=-1)
    rgba = rgba.reshape(n, 2, n, 2, 4).mean(axis=(1, 3))  # 2x2 supersampling, soft limb
    ax.imshow(rgba, extent=(-1, 1, -1, 1), interpolation="bilinear", zorder=0)

    def proj(lo, la):
        la_, lo_ = np.radians(la), np.radians(lo)
        q = np.stack([np.cos(la_) * np.cos(lo_), np.cos(la_) * np.sin(lo_), np.sin(la_)], -1)
        px, py, pz = q @ e, q @ nv, q @ c
        px, py = np.where(pz > 0, px, np.nan), np.where(pz > 0, py, np.nan)
        return px, py

    for k in range(-180, 180, 30):  # graticule
        gx, gy = proj(np.full(181, k), np.linspace(-90, 90, 181))
        ax.plot(gx, gy, color="white", lw=0.35, alpha=0.8, zorder=1)
    for k in range(-60, 90, 30):
        gx, gy = proj(np.linspace(-180, 180, 361), np.full(361, k))
        ax.plot(gx, gy, color="white", lw=0.35, alpha=0.8, zorder=1)
    for lo, la, kw in lines:
        px, py = proj(lo, la)
        ax.plot(px, py, zorder=3, solid_capstyle="round", path_effects=HALO, **kw)
    ax.add_patch(plt.Circle((0, 0), 1, fc="none", ec="#8a9aa6", lw=0.6, zorder=4))
    ax.set_xlim(-1.03, 1.03); ax.set_ylim(-1.03, 1.03); ax.set_aspect("equal"); ax.axis("off")
    return proj


# ----------------------------------------------------------------------------
def fig_map():
    land = load("viz", "land.json")
    fig, ax = plt.subplots(figsize=(7.2, 3.8))
    for rings in land:
        ax.add_patch(MplPolygon(np.array(rings[0]), closed=True, fc=LAND_FC, ec="#b9ae94", lw=0.2))
    ax.set_xlim(-180, 180); ax.set_ylim(-90, 90); ax.set_aspect("equal")
    ax.set_xticks(range(-180, 181, 60)); ax.set_yticks(range(-90, 91, 30))
    ax.set_xticklabels([f"{abs(v)}°{'W' if v < 0 else 'E' if v > 0 else ''}" for v in range(-180, 181, 60)])
    ax.set_yticklabels([f"{abs(v)}°{'S' if v < 0 else 'N' if v > 0 else ''}" for v in range(-90, 91, 30)])
    ax.grid(lw=0.25, color="#c8c8c8"); ax.set_facecolor(SEA_FC)
    sea = best("osm-water")
    paper = load("scan_paper.json")
    pp, pr = paper["paper_params"], paper["paper_as_sphere"]
    lc, la = best("osm-land-suezfilled"), best("osm-land-eurasia")
    items = [
        (track("ellipsoid", sea["a"], sea["lon0"], sea["s0"], sea["s1"]), SEA_C, "-", 1.5,
         f"Sea record (WGS84 geodesic), {sea['length_km']:,.1f} km"),
        (track("sphere", pp["a"], pp["lon0"], pr["s0"], pr["s1"]), OLD_C, (0, (3, 2)), 1.0,
         "Sea, 2018 great circle"),
        (track("ellipsoid", lc["a"], lc["lon0"], lc["s0"], lc["s1"]), LAND_C, "-", 1.5,
         f"Land record, Suez crossable, {lc['length_km']:,.1f} km"),
        (track("ellipsoid", la["a"], la["lon0"], la["s0"], la["s1"]), LAND_C, (0, (4, 2)), 1.3,
         f"Land record, coastline as mapped, {la['length_km']:,.1f} km"),
    ]
    # largest distance from the plotted 2018 curve to the plotted record (nearest point, 0.5 km record samples)
    (plo, pla), (rlo, rla) = items[1][0], track("ellipsoid", sea["a"], sea["lon0"], sea["s0"] - 200,
                                                  sea["s1"] + 200, step=0.5)
    vec = lambda la_, lo_: np.c_[np.cos(np.radians(la_)) * np.cos(np.radians(lo_)),
                                 np.cos(np.radians(la_)) * np.sin(np.radians(lo_)), np.sin(np.radians(la_))]
    V, P = vec(rla, rlo), vec(pla, plo)
    j = np.concatenate([np.argmax(P[i:i + 500] @ V.T, 1) for i in range(0, len(P), 500)])
    _, _, dsep = GEOD.inv(plo, pla, rlo[j], rla[j])
    VALS["map_sep_km"] = float(np.max(dsep) / 1000)
    VALS["map_sep_median_km"] = float(np.median(dsep) / 1000)
    for (lo, lat), c, ls, lw, lab in items:
        first = True
        for x, y in split_lon(lo, lat):
            ax.plot(x, y, color=c, ls=ls, lw=lw, label=lab if first else None, solid_capstyle="round")
            first = False
    kw = dict(fontsize=6.5, color=INK, path_effects=HALO)
    ax.text(-95, -50, "sea", ha="center", **kw)
    ax.text(30, 22, "land, Suez crossable", ha="center", rotation=12, **kw)
    ax.text(45, 61, "land, as mapped", ha="center", **kw)
    leg = ax.legend(loc="lower left", fontsize=6.3, frameon=True, framealpha=0.92, edgecolor="none")
    leg.get_frame().set_facecolor("white")
    fig.tight_layout()
    fig.savefig(os.path.join(PAPER, "fig_map.pdf"))
    plt.close(fig)


def fig_globe():
    sea = best("osm-water")
    lo, la = track("ellipsoid", sea["a"], sea["lon0"], sea["s0"], sea["s1"], step=5.0)
    # Pakistan is at s1, Kamchatka at s0
    views = [("(a) Leaving Pakistan", 3500.0), ("(b) Through the Drake Passage", 14600.0),
             ("(c) Arriving in Kamchatka", 29500.0)]
    fig, axes = plt.subplots(1, 3, figsize=(7.2, 2.65))
    for ax, (title, from_pk) in zip(axes, views):
        cla, clo = points_at("ellipsoid", sea["a"], sea["lon0"], sea["s1"] - from_pk)
        proj = globe(ax, float(cla[0]), float(clo[0]), [(lo, la, dict(color=SEA_C, lw=1.6))])
        for (ela, elo) in (sea["start"], sea["end"]):
            ex, ey = proj(np.array([elo]), np.array([ela]))
            ax.plot(ex, ey, "o", ms=3.2, mfc=SEA_C, mec="white", mew=0.7, zorder=5)
        ax.set_title(title, fontsize=8, color=INK, pad=3)
    fig.tight_layout(w_pad=0.6)
    fig.savefig(os.path.join(PAPER, "fig_globe.pdf"), dpi=300)
    plt.close(fig)


def fig_drift():
    p = load("scan_paper.json")
    a, l = p["paper_params"]["a"], p["paper_params"]["lon0"]
    s0, s1 = p["paper_as_sphere"]["s0"], p["paper_as_sphere"]["s1"]
    s = np.linspace(s1, s0, 6401)  # Pakistan -> Kamchatka, as in on_earth.py
    lat, lon = points_at("sphere", a, l, s)
    _, _, seg = GEOD.inv(lon[:-1], lat[:-1], lon[1:], lat[1:])
    az0, _, _ = GEOD.inv(lon[0], lat[0], lon[1], lat[1])
    cum = np.concatenate([[0], np.cumsum(seg)])
    n = s.size
    glon, glat, gback = GEOD.fwd(np.full(n, lon[0]), np.full(n, lat[0]), np.full(n, az0), cum)
    az, _, d = GEOD.inv(glon, glat, lon, lat)
    ang = np.radians(np.asarray(az) - (np.asarray(gback) + 180))
    side = -np.asarray(d) * np.sin(ang) / 1000  # + = left of the direction of travel
    along = np.asarray(d) * np.cos(ang) / 1000
    ref = load("sphere_lines_on_wgs84.json")["paper"]["max_drift_km"]
    assert abs(np.max(np.asarray(d)) / 1000 - ref) < 1e-6, "drift does not reproduce on_earth.py"
    VALS["drift_max_km"] = float(np.abs(side).max())
    VALS["drift_along_max_m"] = float(np.abs(along).max() * 1000)
    VALS["drift_at_km"] = float(cum[np.argmax(np.abs(side))] / 1000)
    fig, ax = plt.subplots(figsize=(7.2, 2.2))
    x = cum / 1000
    ax.axhline(0, color=MUTED, lw=0.6)
    ax.plot(x, side, color=OLD_C, lw=1.6)
    i = int(np.argmax(np.abs(side)))
    ax.plot(x[i], side[i], "o", ms=4, mfc=OLD_C, mec="white", mew=0.8)
    ax.annotate(f"{abs(side[i]):.1f} km", (x[i], side[i]), xytext=(8, 6 if side[i] > 0 else -6),
                textcoords="offset points", fontsize=7, color=INK, va="center")
    ins = {i["name"]: i for i in load("viz", "lines.json")["ellipsoid"]["insets"]}
    for key, name in (("KwaZulu", "South Africa"), ("Diego", "Drake Passage"), ("Andreanof", "Aleutians")):
        from_pk = next(i["from_start_km"] for n, i in ins.items() if n.startswith(key))
        ax.axvline(from_pk, color="#cccccc", lw=0.5, zorder=0)
        ax.text(from_pk, 1.0, name, transform=ax.get_xaxis_transform(), rotation=0, ha="center",
                va="bottom", fontsize=6.3, color=MUTED)
    ax.set_xlim(0, x[-1]); ax.set_xlabel("distance from Pakistan along the line (km)")
    ax.set_ylabel("offset to the left (km)")
    ax.grid(axis="y", lw=0.25, color="#d8d8d8")
    for sp in ("top", "right"):
        ax.spines[sp].set_visible(False)
    fig.tight_layout()
    fig.savefig(os.path.join(PAPER, "fig_drift.pdf"))
    plt.close(fig)


def fig_raster():
    from matplotlib.colors import ListedColormap
    sea = best("osm-water")
    lat0, lat1, lon0, lon1 = -57.1, -54.3, -71.6, -64.6
    k = np.cos(np.radians(0.5 * (lat0 + lat1)))
    lo, la = track("ellipsoid", sea["a"], sea["lon0"], sea["s0"], sea["s1"], step=1.0)
    keep = (lo > lon0 - 1) & (lo < lon1 + 1) & (la > lat0 - 1) & (la < lat1 + 1)
    lo, la = lo[keep], la[keep]
    coast = shapely.boundary(land_in((lon0, lat0, lon1, lat1)))

    def win(arr, D):
        i0, i1 = int(np.floor((90 - lat1) / D)), int(np.ceil((90 - lat0) / D))
        j0, j1 = int(np.floor((lon0 + 180) / D)), int(np.ceil((lon1 + 180) / D))
        return np.asarray(arr[i0:i1, j0:j1]), (-180 + j0 * D, -180 + j1 * D, 90 - i1 * D, 90 - i0 * D)

    fig, axes = plt.subplots(1, 4, figsize=(7.2, 2.0))
    lc = np.load(os.path.join(RASTER_DIR, "land_center_30s.npy"), mmap_mode="r")
    co = np.load(os.path.join(RASTER_DIR, "coast_30s.npy"), mmap_mode="r")
    a_lc, ext = win(lc, FINE_DEG)
    a_co, _ = win(co, FINE_DEG)
    cls = np.where(a_co > 0, 2, np.where(a_lc > 0, 1, 0))
    axes[0].imshow(cls, extent=ext, cmap=ListedColormap([SEA_FC, LAND_FC, COAST_FC]), vmin=0, vmax=2,
                   interpolation="nearest")
    for g in shapely.get_parts(coast):
        xy = np.asarray(g.coords)
        if len(xy):
            axes[0].plot(xy[:, 0], xy[:, 1], color=INK, lw=0.3)
    panel_tag(axes[0], "(a) 30″ cells")
    ins = next(i for i in load("viz", "lines.json")["ellipsoid"]["insets"] if i["name"].startswith("Diego"))
    for ax in (axes[0], axes[3]):
        ax.annotate("Diego Ramírez", (ins["lon"] - 0.05, ins["lat"] + 0.02), xytext=(-69.9, -55.65),
                    fontsize=6.2, color=INK, ha="center", path_effects=HALO,
                    arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5))
    VALS["raster_d_km"] = {}
    for ax, lev, tag in zip(axes[1:], (1, 3, 5), "bcd"):
        m = np.load(os.path.join(RASTER_DIR, f"ubmask_L{lev}.npy"), mmap_mode="r")
        D = level_deg(lev)
        assert m.shape[1] * level_factor(lev) * FINE_DEG == 360
        a_m, ext = win(m, D)
        ax.imshow(a_m, extent=ext, cmap=ListedColormap([LAND_FC, SEA_FC]), vmin=0, vmax=1,
                  interpolation="nearest")
        d = level_d_km(lev)
        VALS["raster_d_km"][lev] = d
        cell = f"{D*60:g}′" if D * 60 >= 1 else f"{D*3600:g}″"
        panel_tag(ax, f"({tag}) {cell} cells, d = {d:.1f} km")
    for ax in axes:
        ax.plot(lo, la, color=SEA_C, lw=1.2, solid_capstyle="round")
        ax.set_xlim(lon0, lon1); ax.set_ylim(lat0, lat1); ax.set_aspect(1 / k)
        ax.set_xticks([]); ax.set_yticks([])
    # scale bar on the first panel: 50 km
    sb = 50 / (111.32 * k)
    axes[0].plot([lon0 + 0.3, lon0 + 0.3 + sb], [lat0 + 0.22] * 2, color=INK, lw=1.2)
    axes[0].text(lon0 + 0.3 + sb / 2, lat0 + 0.3, "50 km", ha="center", va="bottom", fontsize=6.3,
                 color=INK, path_effects=HALO)
    from matplotlib.patches import Patch
    fig.legend(handles=[Patch(fc=SEA_FC, ec="#999999", lw=0.4, label="sea cell (a); may hold sea (b–d)"),
                        Patch(fc=LAND_FC, ec="#999999", lw=0.4, label="land cell (a); ruled out (b–d)"),
                        Patch(fc=COAST_FC, label="coast cell"),
                        plt.Line2D([], [], color=INK, lw=0.6, label="coastline (OSM)"),
                        plt.Line2D([], [], color=SEA_C, lw=1.2, label="sea record")],
               loc="lower center", ncol=5, fontsize=6.2, bbox_to_anchor=(0.5, -0.01), handlelength=1.6,
               columnspacing=1.2)
    fig.tight_layout(rect=(0, 0.08, 1, 1), w_pad=0.5)
    fig.savefig(os.path.join(PAPER, "fig_raster.pdf"), dpi=300)
    plt.close(fig)


def fig_funnel():
    runs = [("Sea", SEA_C, "-", bnb_levels(),
             load("bnb_exact_ellipsoid.json")["log"], load("certified.json")["ellipsoid"]["certified_km"]),
            ("Land, Suez crossable", LAND_C, "-",
             bnb_levels("osm-land-suezfilled"),
             load("osm-land-suezfilled", "bnb_exact_ellipsoid.json")["log"],
             best("osm-land-suezfilled")["length_km"]),
            ("Land, as mapped", LAND_C, (0, (4, 2)),
             bnb_levels("osm-land-eurasia"),
             load("osm-land-eurasia", "bnb_exact_ellipsoid.json")["log"],
             best("osm-land-eurasia")["length_km"])]
    fig, (a1, a2) = plt.subplots(1, 2, figsize=(7.2, 2.5))
    VALS["final_gap_km"] = {}
    for name, c, ls, raster, exact, L in runs:
        cell = [level_deg(e["level"]) * 3600 for e in raster] + [e["cell_deg"] * 3600 for e in exact]
        ub = [e["max_ub"] for e in raster] + [e["max_ub"] for e in exact]
        sv = [e["survivors"] for e in raster] + [e["survivors"] for e in exact]
        gap = np.array(ub) - L
        VALS["final_gap_km"][name] = float(gap[-1])
        a1.plot(cell, gap, color=c, ls=ls, lw=1.5, marker="o", ms=3, mec="white", mew=0.5, label=name)
        a2.plot(cell, sv, color=c, ls=ls, lw=1.5, marker="o", ms=3, mec="white", mew=0.5, label=name)
    for ax in (a1, a2):
        ax.set_xscale("log"); ax.set_yscale("log"); ax.invert_xaxis()
        ax.set_xticks([960, 240, 60, 15, 3.75, 0.94])
        ax.set_xticklabels(["16′", "4′", "1′", "15″", "3.75″", "0.94″"])
        ax.minorticks_off()
        ax.axvline(21.2, color="#bbbbbb", lw=0.6)
        ax.text(23, 1.0, "raster ", transform=ax.get_xaxis_transform(), ha="right", va="bottom",
                fontsize=6.3, color=MUTED)
        ax.text(19.5, 1.0, " exact", transform=ax.get_xaxis_transform(), ha="left", va="bottom",
                fontsize=6.3, color=MUTED)
        ax.set_xlabel("cell size")
        ax.grid(lw=0.25, color="#e0e0e0")
        for sp in ("top", "right"):
            ax.spines[sp].set_visible(False)
    a1.set_ylabel("ceiling minus best line (km)")
    a2.set_ylabel("cells still open")
    a1.legend(loc="lower left", fontsize=6.5)
    panel_tag(a1, "(a)"); panel_tag(a2, "(b)")
    fig.tight_layout()
    fig.savefig(os.path.join(PAPER, "fig_funnel.pdf"))
    plt.close(fig)


def closest(a, lon0, s_lo, s_hi, near):
    """Closest approach of the sea record to full-detail land for s in [s_lo, s_hi] km (1 m steps).

    Returns (clearance_m, s_km, lat, lon of the line point, lat, lon of the land point)."""
    s = np.arange(s_lo, s_hi, 0.001)
    la, lo = points_at("ellipsoid", a, lon0, s)
    pts, geom = local(*near)
    half = 0.15
    land = land_in((lo.min() - half / np.cos(np.radians(la.mean())), la.min() - half,
                    lo.max() + half / np.cos(np.radians(la.mean())), la.max() + half))
    lg = geom(land)
    x, y = pts(lo, la)
    dist = shapely.distance(shapely.points(x, y), lg)
    i = int(np.argmin(dist))
    p, q = shapely.get_coordinates(shapely.shortest_line(shapely.Point(x[i], y[i]), lg))
    inv = Transformer.from_crs(f"+proj=aeqd +lat_0={near[0]} +lon_0={near[1]} +datum=WGS84 +units=m",
                               "EPSG:4326", always_xy=True)
    qlo, qla = inv.transform(q[0], q[1])
    return float(dist[i]), float(s[i]), float(la[i]), float(lo[i]), float(qla), float(qlo)


def nice(x):
    """Smallest of 1, 1.5, 2, 3, 4, 5, 6, 8 times a power of ten that is >= x."""
    e = 10.0 ** np.floor(np.log10(x))
    return next(m * e for m in (1, 1.5, 2, 3, 4, 5, 6, 8, 10) if m * e >= x)


def fig_pinch():
    sea = best("osm-water")
    ins = {i["name"]: i for i in load("viz", "lines.json")["ellipsoid"]["insets"]}
    start = next(i for i in ins.values() if i["kind"] == "start")
    pinch = sorted([i for i in ins.values() if i["kind"] == "pinch"], key=lambda i: i["clearance_km"])[:2]
    jobs = [(start["name"], "skims the coast", sea["s1"] - start["skim_before_landfall_km"])] + \
        [(p["name"], "misses land", p["s_km"]) for p in pinch]
    fig, axes = plt.subplots(2, 3, figsize=(7.2, 4.6))
    VALS["pinch"] = []
    for col, (name, verb, s_c) in enumerate(jobs):
        near = points_at("ellipsoid", sea["a"], sea["lon0"], s_c)
        near = (float(near[0][0]), float(near[1][0]))
        clr, s_c, lla, llo, qla, qlo = closest(sea["a"], sea["lon0"], s_c - 2.0,
                                          min(s_c + 2.0, sea["s1"] - 0.5), near)
        VALS["pinch"].append(dict(name=name, clearance_m=clr, line=[lla, llo], land=[qla, qlo]))
        pts, geom = local(lla, llo)
        # top: 100 km context; bottom: a window sized to the miss
        for row, h in ((0, 50_000.0), (1, nice(4 * clr))):
            ax = axes[row, col]
            dlat = h / 110_574 * 1.6
            dlon = dlat / np.cos(np.radians(lla))
            land = geom(land_in((llo - dlon, lla - dlat, llo + dlon, lla + dlat)))
            ax.set_facecolor(SEA_FC)
            add(ax, land, fc=LAND_FC, ec=LAND_FC, lw=0.3)
            s = np.linspace(max(s_c - 2.5 * h / 1000, sea["s0"]), min(s_c + 2.5 * h / 1000, sea["s1"]), 2001)
            tla, tlo = points_at("ellipsoid", sea["a"], sea["lon0"], s)
            tx, ty = pts(tlo, tla)
            ax.plot(tx, ty, color=SEA_C, lw=1.4, solid_capstyle="round")
            unit, f = ("m", 1.0) if h < 1500 else ("km", 1000.0)
            ax.set_xlim(-h, h); ax.set_ylim(-h, h); ax.set_aspect("equal")
            ticks = np.array([-h / 2, 0, h / 2]) if row else np.array([-40e3, -20e3, 0, 20e3, 40e3])
            ax.set_xticks(ticks); ax.set_yticks(ticks)
            ax.set_xticklabels([f"{t/f:g}" for t in ticks], fontsize=6)
            ax.set_yticklabels([f"{t/f:g}" for t in ticks], fontsize=6)
            ax.set_xlabel(unit, fontsize=6.5, labelpad=1)
            if row == 0:
                ax.plot(0, 0, "o", ms=6, mfc="none", mec=INK, mew=0.8)
                ax.set_title(name, fontsize=7.2, color=INK, pad=3)
            else:
                qx, qy = pts(qlo, qla)
                ax.plot([0, qx], [0, qy], color=INK, lw=0.8)
                ax.plot([0, qx], [0, qy], "o", ms=2.6, color=INK)
                lab = f"{clr:.1f} m" if clr < 10 else f"{clr:.0f} m" if clr < 1000 else f"{clr/1000:.2f} km"
                ax.text(0.5, 0.95, f"{verb} by {lab}", transform=ax.transAxes, ha="center", va="top",
                        fontsize=7, color=INK, path_effects=HALO)
    fig.tight_layout(h_pad=1.0, w_pad=1.0)
    fig.savefig(os.path.join(PAPER, "fig_pinch.pdf"), dpi=300)
    plt.close(fig)


def fig_land():
    lc, la_ = best("osm-land-suezfilled"), best("osm-land-eurasia")
    early = load("earlier_land_lines.json")
    # the Wikipedia line is a great circle (drawn in geodetic lat/lon, as the text measures it)
    wiki = early["Wikipedia/gcmap (Greenville - Wenzhou) | sphere | suez crossable"]
    wiki_sea = early["Wikipedia/gcmap (Greenville - Wenzhou) | sphere | suez sea"]
    t_c = track("ellipsoid", lc["a"], lc["lon0"], lc["s0"], lc["s1"], step=5.0)
    t_m = track("ellipsoid", la_["a"], la_["lon0"], la_["s0"], la_["s1"], step=5.0)
    fig = plt.figure(figsize=(7.2, 3.5))
    g1 = fig.add_axes([0.0, 0.02, 0.43, 0.88])
    mid = points_at("ellipsoid", lc["a"], lc["lon0"], 0.5 * (lc["s0"] + lc["s1"]))
    proj = globe(g1, float(mid[0][0]) + 4, float(mid[1][0]),
                 [(t_c[0], t_c[1], dict(color=LAND_C, lw=1.6)),
                  (t_m[0], t_m[1], dict(color=LAND_C, lw=1.3, ls=(0, (4, 2))))])
    for b in (lc, la_):
        for ela, elo in (b["start"], b["end"]):
            ex, ey = proj(np.array([elo]), np.array([ela]))
            g1.plot(ex, ey, "o", ms=3.2, mfc=LAND_C, mec="white", mew=0.7, zorder=5)
    panel_tag(g1, "(a) The two land records")
    # (b) Suez
    ax = fig.add_axes([0.50, 0.19, 0.48, 0.71])
    bbox = (31.85, 29.85, 33.35, 31.45)
    land = land_in(bbox)
    ax.set_facecolor(SEA_FC)
    add(ax, land, fc=LAND_FC, ec="none")
    strip = suez_corridor()
    add(ax, strip, fc="none", ec=MUTED, lw=0.6, hatch="//////", alpha=0.55)
    s = np.arange(0, 40_100, 0.5)
    for b, model, c, ls, lw, lab in ((lc, "ellipsoid", LAND_C, "-", 1.6, "land record, Suez crossable"),
                                     (wiki, "sphere", OLD_C, (0, (1.2, 1.2)), 1.5, "Wikipedia great circle")):
        ss = np.arange(b["s0"], b["s1"], 0.5) if b is lc else s
        tla, tlo = points_at(model, b["a"], b["lon0"], ss)
        keep = (tlo > bbox[0] - 0.5) & (tlo < bbox[2] + 0.5) & (tla > bbox[1] - 0.5) & (tla < bbox[3] + 0.5)
        ax.plot(np.where(keep, tlo, np.nan), np.where(keep, tla, np.nan), color=c, ls=ls, lw=lw, label=lab,
                solid_capstyle="round")
    ws = wiki_sea["start"]
    ax.plot(ws[1], ws[0], "o", ms=4.5, mfc="white", mec=OLD_C, mew=1.2, zorder=5)
    ax.annotate("Wikipedia line's land stretch\nends here if the canal is sea", (ws[1], ws[0]),
                xytext=(31.88, 29.93), fontsize=6.3, color=INK, ha="left",
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5), path_effects=HALO)
    kw = dict(fontsize=6.5, color=MUTED, ha="center", style="italic")
    ax.text(32.55, 31.36, "Mediterranean Sea", **kw)
    ax.text(32.0, 30.75, "Egypt", **kw)
    ax.text(33.12, 30.55, "Sinai", **kw)
    ax.annotate("Suez Canal", (32.315, 30.85), xytext=(31.98, 30.98), fontsize=6.3, color=INK,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5), path_effects=HALO)
    ax.annotate("Great Bitter Lake", (32.40, 30.35), xytext=(32.62, 30.28), fontsize=6.3, color=INK,
                arrowprops=dict(arrowstyle="-", color=MUTED, lw=0.5), path_effects=HALO)
    k = np.cos(np.radians(30.65))
    ax.set_xlim(bbox[0], bbox[2]); ax.set_ylim(bbox[1], bbox[3]); ax.set_aspect(1 / k)
    ax.set_xticks([32, 32.5, 33]); ax.set_yticks([30, 30.5, 31])
    ax.set_xticklabels(["32°E", "32.5°E", "33°E"], fontsize=6.3)
    ax.set_yticklabels(["30°N", "30.5°N", "31°N"], fontsize=6.3)
    from matplotlib.patches import Patch
    h, l = ax.get_legend_handles_labels()
    h.append(Patch(fc="none", ec=MUTED, hatch="//////", lw=0.6, label="strip counted as land"))
    ax.legend(handles=h, loc="upper center", bbox_to_anchor=(0.5, -0.09), ncol=2, fontsize=6.3,
              handlelength=2.2, columnspacing=1.0)
    panel_tag(ax, "(b) The Suez crossing")
    fig.savefig(os.path.join(PAPER, "fig_land.pdf"), dpi=300)
    plt.close(fig)


def write_vals():
    json.dump(VALS, open(os.path.join(OUT_ROOT, "figvals.json"), "w"), indent=1)
    p = {d["name"].split(",")[0].split(" ")[0]: d["clearance_m"] for d in VALS["pinch"]}
    lines = [
        "% written by src/figures.py; do not edit",
        f"\\newcommand{{\\FVdrift}}{{{VALS['drift_max_km']:.1f}}}",
        f"\\newcommand{{\\FVmapsep}}{{{VALS['map_sep_km']:.1f}}}",
        f"\\newcommand{{\\FVdriftalong}}{{{VALS['drift_along_max_m']:.0f}}}",
        f"\\newcommand{{\\FVdriftat}}{{{VALS['drift_at_km']:.0f}}}",
        f"\\newcommand{{\\FVdA}}{{{VALS['raster_d_km'][1]:.1f}}}",
        f"\\newcommand{{\\FVdB}}{{{VALS['raster_d_km'][3]:.1f}}}",
        f"\\newcommand{{\\FVdC}}{{{VALS['raster_d_km'][5]:.1f}}}",
        f"\\newcommand{{\\FVgapsea}}{{{VALS['final_gap_km']['Sea']*1000:.0f}}}",
        f"\\newcommand{{\\FVgapland}}{{{VALS['final_gap_km']['Land, Suez crossable']:.1f}}}",
        f"\\newcommand{{\\FVgapmapped}}{{{VALS['final_gap_km']['Land, as mapped']*1000:.0f}}}",
        f"\\newcommand{{\\FVskim}}{{{p['Sonmiani']:.1f}}}",
        f"\\newcommand{{\\FValeut}}{{{p['Andreanof']:.0f}}}",
        f"\\newcommand{{\\FVdiego}}{{{p['Diego']/1000:.2f}}}",
    ]
    open(os.path.join(PAPER, "figvals.tex"), "w").write("\n".join(lines) + "\n")
    print(json.dumps(VALS, indent=1))


if __name__ == "__main__":
    only = sys.argv[3:] or ["map", "globe", "drift", "raster", "funnel", "pinch", "land"]
    for name in only:
        globals()[f"fig_{name}"]()
        print("wrote", name, flush=True)
    if not sys.argv[3:]:
        write_vals()
