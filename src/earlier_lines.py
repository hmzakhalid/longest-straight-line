"""Earlier land lines evaluated on our data (saved for the paper's comparisons).

The 2018 land great circle (Jinjiang - Sagres) and Wikipedia's Liberia - Wenzhou great
circle, on the sphere and as the geodesic with the same (azimuth, node), with the Suez
Canal as sea and as crossable. Writes earlier_land_lines.json to $SL_OUT (default out/).
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os

from common import ROOT, line_params_from_endpoints_sphere
from exact import LandIndex

lines = {"paper 2018 (Jinjiang - Sagres)": (24 + 33 / 60, 118 + 38 / 60, 37 + 2 / 60, -(8 + 55 / 60)),
         "Wikipedia/gcmap (Greenville - Wenzhou)": (5.0476639, -9.1231278, 28.2854667, 121.6381417)}
out = {}
for suez in (False, True):
    li = LandIndex(medium="land", lakes_km2=0, fill_suez=suez)
    for name, ends in lines.items():
        a, l = line_params_from_endpoints_sphere(*ends)
        for model in ("sphere", "ellipsoid"):
            r = li.evaluate(model, a, l, ds=1.0, margin_km=0.001)
            key = f"{name} | {model} | suez {'crossable' if suez else 'sea'}"
            out[key] = dict(length_km=r["length_km"], start=r["start"], end=r["end"], a=a, lon0=l)
            print(f"{key:80s} {r['length_km']:10.2f} km")
out_dir = os.environ.get("SL_OUT", os.path.join(ROOT, "out"))
os.makedirs(out_dir, exist_ok=True)
json.dump(out, open(os.path.join(out_dir, "earlier_land_lines.json"), "w"), indent=1)
