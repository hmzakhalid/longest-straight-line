"""Shared constants and line templates for the longest-straight-line search.

Two Earth models:
  * "sphere"    – the 2018 paper's model: great circles computed with spherical
                  trigonometry on geodetic lat/lon, lengths on a 6371 km sphere.
  * "ellipsoid" – true WGS84 geodesics (Karney's algorithm via PROJ / pyproj).
                  A geodesic is the straightest possible path on the real Earth's
                  reference surface: zero sideways curvature, i.e. you never turn.

Any (unoriented) line is fixed by two numbers:
  a    – azimuth (deg east of north) where the line crosses the equator going
         north, a in [0, 90]  (a and -a are the same line traversed backwards)
  lon0 – longitude of that northward equator crossing (the "node").
Because both Earth models are symmetric about the polar axis, every line with
the same `a` is the same shape rotated in longitude.  So one template per `a`
plus a longitude shift covers the whole family.
"""
from __future__ import annotations

import os
from functools import lru_cache

import numpy as np
from pyproj import Geod

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
DATA = os.environ.get("SL_DATA", os.path.join(ROOT, "data"))

# Which run this is (environment variables, so every script agrees):
#   SL_DATASET = osm | gshhg     coastline source
#   SL_MEDIUM  = water | land    stay on the sea (sail) or on land (drive)
#   SL_LAKES   = 0 | <km2>       land only: also avoid lakes at least this big
DATASET = os.environ.get("SL_DATASET", "osm")
MEDIUM = os.environ.get("SL_MEDIUM", "water")
LAKES_KM2 = float(os.environ.get("SL_LAKES", "0"))
#   SL_FILL_SUEZ = 1             treat the Suez Canal as land (bridges cross it), joining Africa and Asia
FILL_SUEZ = os.environ.get("SL_FILL_SUEZ", "0") == "1"
#   SL_REGION = eurasia          land only: drop Africa (cut along the Suez Canal, Red Sea and
#                                Mediterranean), i.e. the longest line on the Eurasian landmass
REGION = os.environ.get("SL_REGION", "")
TAG = (f"{DATASET}-{MEDIUM}" + ("-suezfilled" if FILL_SUEZ else "")
       + (f"-lakes{LAKES_KM2:g}" if MEDIUM == "land" and LAKES_KM2 > 0 else "")
       + (f"-{REGION}" if REGION else ""))

_out_root = os.environ.get("SL_OUT", os.path.join(ROOT, "out"))
OUT = _out_root if TAG == "osm-water" else os.path.join(_out_root, TAG)  # first run kept at out/
RASTER_DIR = os.path.join(DATA, "raster") if DATASET == "osm" else os.path.join(DATA, "raster", DATASET)

if DATASET == "osm":
    LAND_SHP = os.path.join(DATA, "osm", "land-polygons-split-4326", "land_polygons.shp")
    COAST_SHP = os.path.join(DATA, "osm", "coastlines-split-4326", "lines.shp")
else:  # prepared by prep_gshhg.py
    LAND_SHP = os.path.join(DATA, "gshhg", "prepared", "land_polygons.shp")
    COAST_SHP = os.path.join(DATA, "gshhg", "prepared", "coast_lines.shp")
LAKES_SHP = os.path.join(DATA, "gshhg", "prepared", "lakes.shp")  # GSHHG level 2, used for SL_LAKES

GEOD = Geod(ellps="WGS84")
R_SPHERE = 6371.0  # km, matches the paper (288 deg 35' -> 32 090 km)
WGS84_A = 6378.137  # km
# Length of one full circuit for each model (km).  Ellipsoid circuits are a
# little shorter than the equator for inclined lines; the equator is an upper bound.
CIRCUIT = {"sphere": 2 * np.pi * R_SPHERE, "ellipsoid": 2 * np.pi * WGS84_A}

FINE_ARCSEC = 30  # base raster resolution
FINE_DEG = FINE_ARCSEC / 3600.0
FINE_W = int(round(360 / FINE_DEG))  # 43200
FINE_H = int(round(180 / FINE_DEG))  # 21600


def template(model: str, a_deg: float, ds_km: float, length_km: float | None = None):
    """Points along the line with node at lon 0, azimuth a, from s=0 to length.

    Returns (lat, lon, s) arrays; lon in [-180, 180).
    Default length is two circuits so every run (<= one circuit) that starts
    anywhere on the first circuit is fully contained.
    """
    if length_km is None:
        length_km = 2 * CIRCUIT[model]
    n = int(np.ceil(length_km / ds_km)) + 1
    s = np.arange(n, dtype=np.float64) * ds_km
    if model == "sphere":
        th = s / R_SPHERE
        a = np.radians(a_deg)
        lat = np.degrees(np.arcsin(np.clip(np.sin(th) * np.cos(a), -1, 1)))
        lon = np.degrees(np.arctan2(np.sin(a) * np.sin(th), np.cos(th)))
    elif model == "ellipsoid":
        lon, lat, _ = GEOD.fwd(
            np.zeros(n), np.zeros(n), np.full(n, float(a_deg)), s * 1000.0
        )
        lon = np.asarray(lon)
        lat = np.asarray(lat)
    else:
        raise ValueError(model)
    lon = (lon + 180.0) % 360.0 - 180.0
    return lat, lon, s


def points_at(model: str, a_deg: float, lon0: float, s_km):
    """lat/lon of the line (a, lon0) at arc lengths s_km from its node."""
    s_km = np.atleast_1d(np.asarray(s_km, dtype=np.float64))
    if model == "sphere":
        th = s_km / R_SPHERE
        a = np.radians(a_deg)
        lat = np.degrees(np.arcsin(np.clip(np.sin(th) * np.cos(a), -1, 1)))
        lon = np.degrees(np.arctan2(np.sin(a) * np.sin(th), np.cos(th))) + lon0
    else:
        n = s_km.size
        lon, lat, _ = GEOD.fwd(
            np.full(n, float(lon0)), np.zeros(n), np.full(n, float(a_deg)), s_km * 1000.0
        )
        lon = np.asarray(lon)
        lat = np.asarray(lat)
    lon = (lon + 180.0) % 360.0 - 180.0
    return lat, lon


def line_params_from_endpoints_sphere(lat1, lon1, lat2, lon2, long_way=True):
    """(a, lon0) of the great circle through two points (sphere model)."""
    def vec(lat, lon):
        la, lo = np.radians(lat), np.radians(lon)
        return np.array([np.cos(la) * np.cos(lo), np.cos(la) * np.sin(lo), np.sin(la)])

    p, q = vec(lat1, lon1), vec(lat2, lon2)
    n = np.cross(p, q)
    n /= np.linalg.norm(n)
    z = np.array([0.0, 0.0, 1.0])
    node = np.cross(z, n)
    node /= np.linalg.norm(node)
    t = np.cross(n, node)  # direction of travel p->q (short way) at node
    if t[2] < 0:  # this node is the southward crossing; use the other one
        node, t = -node, -t
        # orientation reversed relative to p->q; irrelevant for unoriented lines
    lon0 = np.degrees(np.arctan2(node[1], node[0]))
    east = np.array([-np.sin(np.radians(lon0)), np.cos(np.radians(lon0)), 0.0])
    a = np.degrees(np.arctan2(t @ east, t[2]))
    if a < 0:  # same line, other direction: northward node is the antipode
        a = -a
        lon0 = lon0 + 180.0
    lon0 = (lon0 + 180.0) % 360.0 - 180.0
    return float(a), float(lon0)


def suez_corridor():
    """Polygon that fills the Suez Canal, its lakes and banks between 30.0N and 31.15N.

    OpenStreetMap maps the canal as sea, which splits Africa from Asia.  With
    SL_FILL_SUEZ=1 this strip counts as land: 0.18 deg either side of the
    canal's course, cut off well short of the Mediterranean and the Gulf of Suez.
    """
    import shapely
    course = [(32.31, 31.25), (32.32, 30.97), (32.33, 30.66), (32.30, 30.57),
              (32.40, 30.33), (32.50, 30.20), (32.56, 29.96)]
    strip = shapely.buffer(shapely.linestrings(course), 0.18)
    return shapely.intersection(strip, shapely.box(31.0, 30.0, 34.0, 31.15))


CANAL_COURSE = [(32.31, 31.30), (32.32, 30.97), (32.33, 30.66), (32.30, 30.57), (32.40, 30.33),
                (32.50, 30.20), (32.56, 29.96)]


SUEZ_BOX = (31.6, 26.5, 36.5, 31.35)


def africa_cut(land_polys):
    """The region to remove for the as-mapped land problem: Africa, cut along water.

    Away from Suez the coarse polygon below runs through open water. In a box over the
    canal, the Gulf of Suez and the northern Red Sea (31.6-36.5 E, 26.5-31.35 N) it is
    replaced by the African land itself: the land in the box splits into pieces at
    that water, and a piece is African if it reaches the box's western edge. Pieces
    that reach neither edge (islands) are kept, so no Asian land is removed.
    """
    import shapely
    coarse = africa_polygon()
    box = shapely.box(*SUEZ_BOX)
    west_edge = shapely.linestrings([(SUEZ_BOX[0], SUEZ_BOX[1]), (SUEZ_BOX[0], SUEZ_BOX[3])])
    near = land_polys[shapely.intersects(land_polys, box)]
    parts = shapely.get_parts(shapely.intersection(shapely.union_all(near), box))
    african = [p for p in parts if p.geom_type == "Polygon" and shapely.intersects(p, west_edge)]
    return shapely.union_all([shapely.difference(coarse, box)] + african)


def africa_polygon():
    """Africa (with Madagascar) as a polygon cut along water: the Suez Canal's course,
    the Gulf of Suez, the Red Sea, Bab-el-Mandeb, the Gulf of Aden, open ocean, the
    Strait of Gibraltar and the Mediterranean between Europe and Africa."""
    import shapely
    ring = [(32.31, 31.30), (32.32, 30.97), (32.33, 30.66), (32.30, 30.57), (32.40, 30.33),
            (32.50, 30.20), (32.56, 29.96), (32.70, 29.60), (33.10, 28.90), (33.60, 28.10),
            (34.00, 27.40), (34.70, 26.80), (36.20, 24.30), (37.60, 22.00), (38.90, 19.80),
            (40.30, 17.30), (41.70, 15.20), (42.80, 13.70), (43.35, 12.60), (44.50, 12.00),
            (47.00, 12.80), (50.00, 13.20), (53.00, 12.80), (56.00, 10.00), (60.00, 0.0),
            (60.00, -50.0), (-30.0, -50.0), (-30.0, 34.5), (-6.50, 35.80), (-5.60, 35.95),
            (-4.00, 36.10), (0.0, 37.00), (5.0, 37.60), (9.50, 37.70), (11.70, 37.30),
            (13.00, 35.20), (15.00, 34.30), (20.00, 33.60), (25.00, 33.20), (29.00, 31.90),
            (31.00, 31.70), (32.31, 31.30)]
    return shapely.Polygon(ring)
