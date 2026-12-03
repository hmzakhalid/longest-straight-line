# Longest straight lines over sea and land, on the real Earth

How far can you go in a straight line without touching land, or without leaving it?
Chabukswar and Mukherjee ([arXiv:1804.07389](https://arxiv.org/abs/1804.07389), 2018) answered both
on a perfect sphere with 1-arc-minute relief data. This repository repeats the search on the real,
flattened Earth: true geodesics on the WGS84 ellipsoid, checked against OpenStreetMap's metre-scale
coastline, with a branch-and-bound search that covers every geodesic on Earth.

Paper: [`paper/main.pdf`](paper/main.pdf). Its LaTeX source is in [`paper/`](paper/).
Interactive globe: **[hmzakhalid.github.io/longest-straight-line](https://hmzakhalid.github.io/longest-straight-line/)**.

![The longest straight line at sea, from Pakistan to Kamchatka, on three globes](docs/globe.png)

<sub>Coastlines in all images: © [OpenStreetMap contributors](https://www.openstreetmap.org/copyright), ODbL.</sub>

## Results

OpenStreetMap coastline of 2 December 2026, WGS84 geodesics.

| Question | Longest line | No geodesic is longer than | From → to |
|---|---:|---:|---|
| Sea: never touch land | **32,079.93 km** | 32,080.06 km | Sonmiani, Pakistan (25.4700°N 66.5661°E) → east Kamchatka (58.3359°N 162.1130°E) |
| Land: Suez Canal may be crossed anywhere | **13,630.37 km** | 13,637.0 km | Liberia (6.6489°N 11.2236°W) → Fujian, China (25.4720°N 119.6070°E) |
| Land: coastline as mapped | **11,266.93 km** | 11,267.50 km | Cape St. Vincent, Portugal (37.0225°N 8.9970°W) → Jinjiang, China (24.5576°N 118.6523°E) |
| Land: also avoid lakes ≥ 100 km² | 8,580 km (best found) | open | not solved; see the paper, Section 6 |

- **Certified lengths.** Each line is checked against the coastline polygons. Land within 1 m of any 1 km
  chord counts as a hit, and the ends are placed on 1 m pieces of the curve
  ([`src/certify.py`](src/certify.py), [`out/certified.json`](out/certified.json)).
- **Ceilings.** The middle column bounds every geodesic on Earth. The bound rests on a displacement
  lemma that is exact on the sphere; on the ellipsoid its key constant is checked numerically
  ([`src/proof_m12.py`](src/proof_m12.py), [`src/test_bound.py`](src/test_bound.py)).
- **Compared with 2018.** The paper found a 32,090 km sea line and an 11,241 km land line on a sphere.
  Drawn on the real Earth, its sea line is not straight: it bends up to 29.8 km away from the geodesic
  with the same start and heading.
- **Razor-thin passes.** The sea record skims the Pakistan coast by 1.4 m, passes 56 m from an island
  in the Aleutians, and passes 1.17 km from a Diego Ramírez rock off Chile. Requiring 25 m of clearance
  drops the same line to 32,071.5 km. The best lines found that keep 100 m and 1 km from all land are
  32,063.5 km and 32,060.0 km (heuristic, no ceiling).
- **A second coastline.** On GSHHG 2.3.7 (with OpenStreetMap south of 60°S) the sea record is
  32,078.07 km, with ceiling 32,078.16 km.
- **The sphere model.** On the same coastline, the best great circle on a 6,371 km sphere is 32,098.955 km
  (ceiling 32,099.09 km). On the ellipsoid that great circle measures 32,079.5 km and bends 29.9 km.

![The two land records, and how the Suez-crossable line crosses the canal](docs/land.png)

![Closest approaches of the sea record to land](docs/pinch.png)

## How the search works

The paper has the full method, with a formula for every measurement (Sections 3–4, Appendix C).

1. **Two numbers per line.** Every geodesic is fixed by its azimuth α where it crosses the equator going
   north, and the longitude λ₀ of that crossing. Both Earth models are symmetric about the polar axis,
   so all lines with the same α are one shape shifted in longitude. One template per azimuth covers
   them all.
2. **Raster stage.** A branch and bound over (α, λ₀) runs from 16′ cells down to 30″. Every line in a
   cell stays within a distance *d* of the cell's template (the displacement lemma). Running the
   template over "possible water (or land), dilated by *d*" then gives an upper bound for the whole
   cell. Cells that cannot beat the best verified line are dropped.
3. **Sub-raster stage.** Below 30″, the survivors are tested against the exact polygons, and points
   certified to be deep inside the obstacle block a cell. The sea search goes down to cells 0.47″
   across, where every line stays within 24 m of its template ([`src/bnb_exact.py`](src/bnb_exact.py)).
4. **Certification.** The best line is re-checked against the true curve, not just its samples.

## Repository layout

| Path | Contents |
|---|---|
| [`src/`](src/) | The search and every check. [`common.py`](src/common.py) holds the run definitions and templates; [`exact.py`](src/exact.py) is the polygon evaluator. |
| [`scripts/`](scripts/) | Download the data, build rasters, run a configuration end to end, package the paper for arXiv. |
| [`out/`](out/) | Results as JSON. The OpenStreetMap sea run is at the top level; other runs are in `out/<dataset>-<medium>[-suezfilled][-lakesN][-eurasia]/`. |
| [`paper/`](paper/) | LaTeX source, figures and the built PDF. |
| [`lean/`](lean/) | Lean 4 proofs of the logic of the upper bounds, with Mathlib; each geometric fact the proofs take as given is a labelled hypothesis. Start with [`StraightLine/Summary.lean`](lean/StraightLine/Summary.lean). |
| [`site/`](site/) | The interactive globe, published to [GitHub Pages](https://hmzakhalid.github.io/longest-straight-line/). Locally: `python3 -m http.server -d site`. |

Key result files:

| File | What it holds |
|---|---|
| `out/certified.json` | Certified sea lines, both Earth models |
| `out/best_ellipsoid.json`, `out/best_sphere.json` | Best sea line per model, its ceiling, closest approaches, coordinates |
| `out/bnb_*.json`, `out/*/bnb_levels_*.json` | Cells, survivors and upper bounds per search level |
| `out/osm-land-suezfilled/best_ellipsoid.json` | Land record, Suez crossable |
| `out/osm-land-eurasia/best_ellipsoid.json` | Land record, coastline as mapped (Africa cut away along water) |
| `out/africa_bound.json` | Why mainland Africa cannot hold a longer land line: no two points of its bounding box are more than 10,733 km apart |
| `out/gshhg-water/` | The sea search on GSHHG |
| `out/osm-land-suezfilled-lakes100/` | The lake version: best lines found, and other lines checked under that definition |
| `out/sphere_lines_on_wgs84.json`, `out/earlier_land_lines.json` | Earlier and sphere-model lines measured on the real Earth |
| `out/proof_m12.json` | The numerical check behind the displacement lemma on the ellipsoid |

`out/small_margins.json` holds the record line re-evaluated with 25, 50 and 100 m of required clearance.
It came from a one-off call to `LandIndex.evaluate(..., margin_km=...)` in [`src/exact.py`](src/exact.py).

## Reproduce

You need Python 3.12 and about 20 GB of free disk space: the downloads are about 5 GB unpacked and the
rasters about 13 GB. The runs here were capped at 10 cores and 20 GB of RAM. Building and checking the
OpenStreetMap rasters took about 35 minutes. The sea search's branch-and-bound stages take seconds to
minutes; the land runs take hours.

```bash
python3.12 -m venv .venv && .venv/bin/pip install -r requirements.txt
scripts/download_data.sh            # OpenStreetMap land polygons + coastlines, GSHHG 2.3.7
scripts/prepare.sh gshhg            # GSHHG prepared like OpenStreetMap, plus its lake polygons
scripts/prepare.sh osm 100          # 30" rasters, plus GSHHG lakes >= 100 km2 for the lake version
export SL_OUT=$PWD/results          # new results go here; the published ones in out/ stay untouched
PY=".venv/bin/python -I"
```

Every step below writes to `$SL_OUT`. A step whose output is already there is skipped, so an
interrupted run resumes. Start from an empty `results/` for a clean run.

OpenStreetMap publishes a new coastline every day. Today's download will not match the 2 December 2026
snapshot used here: the paper's Appendix A gives its SHA-256 hashes. Lengths can shift by metres where
the coast has been edited since then.

**Sea.** These are the steps the OpenStreetMap sea run used, in order:

```bash
$PY src/test_bound.py 400                       # checks the displacement bound (random lines + cell corners)
$PY src/scan_paper.py                           # re-tests the 2018 line; first lower bound
$PY src/bnb.py ellipsoid --lb 32062.08          # raster branch and bound, 16' to 30"
$PY src/bnb_exact.py ellipsoid --lb 32079.88 --levels 6   # sub-raster levels with exact checks
$PY src/refine.py ellipsoid                     # exact check of the survivors, polish
$PY src/bnb.py sphere --lb 32083.0              # the same search on the 2018 paper's sphere
$PY src/bnb_exact.py sphere --lb 32098.73 --levels 6
$PY src/refine.py sphere
$PY src/certify.py                              # both models: 1 m chord tolerance, 1 m end pieces
$PY src/margin.py ellipsoid --margin 1          # best line keeping 1 km clear (heuristic)
$PY src/margin_local.py --margin 1              # local polish of that line
$PY src/margin.py ellipsoid --margin 0.1        # the same for 100 m
$PY src/margin_local.py --margin 0.1
$PY src/pinch.py                                # closest approaches to land, both models
$PY src/on_earth.py                             # sphere-model lines measured on the ellipsoid
$PY src/proof_m12.py                            # numerical check for the lemma's constant
```

**Everything else** runs through [`scripts/run.sh`](scripts/run.sh). It finds a lower bound from known
lines, then runs the raster stage, an exact scan of the best raster cells and the sub-raster stage, and
finishes from the best line:

```bash
scripts/run.sh gshhg water ellipsoid                                        # sea on GSHHG
SL_LEVELS=4 SL_FINISH=finalize scripts/run.sh osm land ellipsoid 1          # land, Suez crossable
SL_LEVELS=4 SL_FINISH=finalize SL_REGION=eurasia scripts/run.sh osm land ellipsoid 0   # land as mapped
scripts/lakes.sh                                                            # land avoiding lakes (best found)
$PY src/africa_bound.py                                                     # ceiling for mainland Africa
$PY src/earlier_lines.py                                                    # earlier land lines on our data
```

`SL_WORKERS` sets the number of processes. `SL_WRAP` puts a prefix before every step, for example
`SL_WRAP="nice -n 10"`. [`src/lbpolish.py`](src/lbpolish.py) can raise the bar from the exact stage's
survivors if a run stalls. The `--lb` values in the sea commands are the bars that run used, each the
length of a line already verified on that coastline: 32,062.08 km is `best_local_ellipsoid` in
`scan_paper.json`, 32,083.0 km is the 2018 line itself on the sphere, and 32,079.88 km and 32,098.73 km
are lines verified earlier in those runs. On a newer
coastline, take them from your own outputs instead, or use `scripts/run.sh osm water ellipsoid`,
which works out its bars itself.

**Figures and paper:**

```bash
$PY src/viz_data.py                                # globe data, in $SL_OUT/viz
cp "$SL_OUT"/viz/*.json site/                      # for the page in site/
$PY src/figures.py "$SL_OUT" paper                 # all figures, plus paper/figvals.tex
(cd paper && pdflatex main && pdflatex main)       # or: (cd paper && tectonic main.tex)
scripts/make_arxiv.sh                              # paper/arxiv.tar.gz; stops if a placeholder is left
```

To redraw the published figures from the published results, use `$PY src/figures.py out paper`.

**Lean proofs:**

```bash
cd lean && lake exe cache get && lake build     # prints the axioms each theorem uses
```

See [`lean/README.md`](lean/README.md) for what is proved and what is taken as given.

Software versions are pinned in [`requirements.txt`](requirements.txt), matching the paper's
Appendix A.

## Citation

If you use this code or these results, please cite the paper ([`CITATION.cff`](CITATION.cff)). Until the
arXiv version appears, cite:

> Hamza Bin Khalid, *Longest Straight-Line Paths over Sea and Land on the WGS84 Ellipsoid*, 2026.
> https://github.com/hmzakhalid/longest-straight-line

## Licences and data

- **Code:** MIT ([`LICENSE`](LICENSE)).
- **Paper and figures** (`paper/`, `docs/`): CC BY 4.0.
- **Results** (`out/`, `site/*.json`): derived from OpenStreetMap data, © OpenStreetMap contributors, and
  available under the [Open Database License](https://opendatacommons.org/licenses/odbl/). Results under
  `out/gshhg-water/` also use [GSHHG](https://www.soest.hawaii.edu/pwessel/gshhg/) (Wessel and Smith,
  LGPL).
- **Libraries:** geodesics come from GeographicLib and PROJ (Karney's algorithm).

## Acknowledgements

The author used AI tools to accelerate this work. Under the author's direction, Claude (Anthropic) wrote and ran the search code and
drafted the paper. Codex (OpenAI) independently checked the code and the claims. Gemini (Google) ran a
separate blind search from the 2018 paper alone. The paper's acknowledgements give the details.
