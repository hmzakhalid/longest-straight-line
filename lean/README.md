# Lean proofs for the straight-line paper

The logic of the paper's bounds, checked by Lean 4 with Mathlib (toolchain in `lean-toolchain`).
Read `StraightLine/Summary.lean`: it restates every proved theorem with a step label (S05, S07, ...)
and labels each hypothesis as geometry, numerics, program or raster: facts taken as given. The table at
the end maps each step to its place in the paper.

Build: `lake exe cache get` (downloads Mathlib's compiled files), then `lake build` (about 30 s). The build prints `#print axioms`
for each theorem; all use only Lean's standard `propext`, `Classical.choice` and `Quot.sound`.
There is no `sorry`, `axiom` or `native_decide` in these files.

| File | Steps | What is proved |
|---|---|---|
| `Constants.lean` | S05, S07, S09, S11, S12, S20 | WGS84 constants; 110.5 km below every degree of latitude and longitude/cos φ; `1.10 a (0.5D + D) = 1.65 a D`; πb > 19,900 km; ceilings below one lap; period ≤ 2πa |
| `Displacement.lean` | S06–S07 | the cell displacement bound from the two sensitivity hypotheses and max\|m12\| ≤ 1.3a |
| `RunBound.lean` | S10 | the raster bound `(n* + 1) δ`, and that the `+ 1` is needed |
| `GapBound.lean` | S11 | the gap bound between blocking points |
| `Ceiling.lean` | S13 | branch and bound gives a valid ceiling for any bars |
| `TwoLaps.lean` | S05 | a bound proved on `[0, 2C]` holds for every clear arc anywhere |
| `Jacobi.lean` | S07 | the lemma's constant: \|m12\| < 1.045a over two laps, from the Jacobi equation and WGS84's curvature range (energy method), so the 1.3a the search uses is proved, not sampled |

Not proved here: the ellipsoid geometry (Mathlib has no geodesics, Jacobi fields or cut loci; the
Jacobi equation for m12 enters `Jacobi.lean` as its one geometric hypothesis), the rasteriser, and that
the Python search implements these rules and ran correctly on the data.

| Step | What it is | In the paper |
|---|---|---|
| S05 | Two laps of each template are enough | Section 3 |
| S06 | The displacement lemma | Section 4.1, Lemma 1 |
| S07 | The lemma's constant | Section 4.1, equation (4); Appendices B and C |
| S09 | Widening the raster by the lemma's distance | Section 4.2, equations (6)-(7) |
| S10 | The raster bound and branch and bound | Section 4.2, equation (8); Table 1 |
| S11 | Blocking discs below the raster | Section 4.3, equations (10)-(11) |
| S12 | Certifying a line's length | Section 4.4, equations (12)-(13) |
| S13 | The bar, the ceiling and the gap | Section 4.4; Tables 1 and 3 |
| S20 | Africa ruled out by geometry | Section 6; Appendix C |
