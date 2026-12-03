"""Prepare GSHHG 2.3.7 (full resolution) in the layout the pipeline expects.

  land_polygons.shp - level 1 (ocean coastline) north of 60 S, cut into pieces of
                      at most ~4,000 vertices for a fast index.  South of 60 S we
                      use the OpenStreetMap land polygons instead: GSHHG's two
                      Antarctic polygons (level 5) are self-intersecting, and no
                      repair keeps the continent's interior.
  coast_lines.shp   - the boundaries of those polygons, before cutting
  lakes.shp         - level 2 (lakes) with their area in km2 (field area_km2)
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import os

import numpy as np
import pyogrio
import shapely
from pyproj import Geod

from common import DATA

CUT_LAT = -60.0

SRC = os.path.join(DATA, "gshhg", "GSHHS_shp", "f")
DST = os.path.join(DATA, "gshhg", "prepared")
os.makedirs(DST, exist_ok=True)
MAXV = 4000


def read(level):
    _m, _f, g, _d = pyogrio.raw.read(os.path.join(SRC, f"GSHHS_f_L{level}.shp"), columns=[])
    return shapely.from_wkb(g)


def cut(p):
    """Split a polygon by its bounding-box midline until every piece is small."""
    if shapely.get_num_coordinates(p) <= MAXV:
        return [p]
    x0, y0, x1, y1 = p.bounds
    if x1 - x0 >= y1 - y0:
        xm = (x0 + x1) / 2
        boxes = [shapely.box(x0 - 1, y0 - 1, xm, y1 + 1), shapely.box(xm, y0 - 1, x1 + 1, y1 + 1)]
    else:
        ym = (y0 + y1) / 2
        boxes = [shapely.box(x0 - 1, y0 - 1, x1 + 1, ym), shapely.box(x0 - 1, ym, x1 + 1, y1 + 1)]
    out = []
    for b in boxes:
        g = shapely.intersection(p, b)
        for q in shapely.get_parts(g):
            if q.geom_type == "Polygon" and not q.is_empty:
                out += cut(q)
    return out


def write(path, geoms, gtype, fields=None):
    pyogrio.raw.write(path, geometry=shapely.to_wkb(geoms), field_data=fields[1] if fields else [],
                      fields=fields[0] if fields else [], geometry_type=gtype, crs="EPSG:4326",
                      driver="ESRI Shapefile")


if __name__ == "__main__":
    north = shapely.box(-180, CUT_LAT, 180, 90)
    land = shapely.intersection(shapely.make_valid(read(1)), north)
    land = np.array([q for g in land for q in shapely.get_parts(g) if q.geom_type == "Polygon" and not q.is_empty])
    _m, _f, g, _d = pyogrio.raw.read(os.path.join(DATA, "osm", "land-polygons-split-4326", "land_polygons.shp"),
                                     columns=[], bbox=(-180, -90, 180, CUT_LAT))
    south = shapely.intersection(shapely.from_wkb(g), shapely.box(-180, -90, 180, CUT_LAT))
    south = np.array([q for g in south for q in shapely.get_parts(g) if q.geom_type == "Polygon" and not q.is_empty])
    print(f"GSHHG north of {CUT_LAT}: {land.size:,} polygons; OSM south of it: {south.size:,}", flush=True)
    n_north = land.size
    land = np.concatenate([land, south])
    b = shapely.bounds(land)
    print(f"land: {land.size:,} polygons, lon {b[:,0].min():.2f}..{b[:,2].max():.2f}", flush=True)
    rings = []
    # coastline: GSHHG rings north of the cut, OSM's own coastline south of it (the OSM
    # land polygons are tiles, so their outlines would add false coast along tile seams)
    _m, _f, g, _d = pyogrio.raw.read(os.path.join(DATA, "osm", "coastlines-split-4326", "lines.shp"),
                                     columns=[], bbox=(-180, -90, 180, CUT_LAT))
    south_coast = shapely.intersection(shapely.from_wkb(g), shapely.box(-180, -90, 180, CUT_LAT))
    rings += [q for g in south_coast for q in shapely.get_parts(g) if q.geom_type == "LineString" and not q.is_empty]
    for p in land[:n_north]:
        rings.append(shapely.linestrings(shapely.get_coordinates(p.exterior)))
        rings += [shapely.linestrings(shapely.get_coordinates(r)) for r in p.interiors]
    # long rings -> chunks for the index
    lines = []
    for r in rings:
        c = shapely.get_coordinates(r)
        for i in range(0, len(c) - 1, MAXV):
            lines.append(shapely.linestrings(c[i:i + MAXV + 1]))
    write(os.path.join(DST, "coast_lines.shp"), np.array(lines), "LineString")
    pieces = [q for p in land for q in cut(p)]
    write(os.path.join(DST, "land_polygons.shp"), np.array(pieces), "Polygon")
    print(f"coast lines {len(lines):,}, land pieces {len(pieces):,}", flush=True)
    lakes = shapely.make_valid(read(2))
    lakes = np.array([q for g in lakes for q in shapely.get_parts(g) if q.geom_type == "Polygon"])
    geod = Geod(ellps="WGS84")
    area = np.array([abs(geod.geometry_area_perimeter(p)[0]) / 1e6 for p in lakes])
    write(os.path.join(DST, "lakes.shp"), lakes, "Polygon", (["area_km2"], [area]))
    print(f"lakes {lakes.size:,}; >=100 km2: {(area >= 100).sum():,}; largest {area.max():,.0f} km2")
