"""Numerical check for the displacement lemma on the WGS84 ellipsoid.

Lemma: for lines with azimuth in [a - D/2, a + D/2] and node longitude in
[lon0, lon0 + D], the point at arc length s stays within
    (D/2) * max|m12| + D * a_eq
of the template, where m12 is the reduced length (|dP/d azimuth|) and a_eq the
equatorial radius (>= N cos(lat) = |dP/d lon0|).  The search uses
d = 1.65 * a_eq * D, which holds if max|m12| <= 1.3 * a_eq over the template.
This tabulates max|m12| / a_eq over s in [0, 2 circuits] for azimuths 0..90.
"""
import os as _os, sys as _sys
_sys.path.insert(0, _os.path.dirname(_os.path.abspath(__file__)))
import json
import os

import numpy as np
from geographiclib.geodesic import Geodesic

from common import CIRCUIT, OUT, WGS84_A

G = Geodesic.WGS84
L = 2 * CIRCUIT["ellipsoid"] * 1000
s = np.linspace(0, L, 4001)
rows = []
worst = 0.0
for az in np.arange(0.0, 90.01, 1.0):
    line = G.Line(0.0, 0.0, az, Geodesic.REDUCEDLENGTH | Geodesic.DISTANCE_IN)
    m = np.array([line.Position(x, Geodesic.REDUCEDLENGTH)["m12"] for x in s])
    r = np.abs(m).max() / (WGS84_A * 1000)
    worst = max(worst, r)
    rows.append((float(az), float(r)))
print(f"max |m12| / a_eq over two circuits, azimuth 0..90: {worst:.4f}  (lemma needs <= 1.3)")
for az, r in rows[::15]:
    print(f"  azimuth {az:4.0f}: {r:.4f}")
os.makedirs(OUT, exist_ok=True)
json.dump(dict(max_ratio=worst, rows=rows), open(os.path.join(OUT, "proof_m12.json"), "w"), indent=1)
