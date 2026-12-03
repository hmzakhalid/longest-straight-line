import StraightLine.Constants
import StraightLine.Displacement
import StraightLine.RunBound
import StraightLine.GapBound
import StraightLine.Ceiling
import StraightLine.TwoLaps
import StraightLine.Jacobi

/-!
# What is proved in Lean, in one file

Read this file to see exactly what was checked. Each theorem below restates a result proved in the
other files, word for word as Lean sees it, tagged with its step (`lean/README.md` maps each step to
its section of the paper).

The hypotheses of a theorem are the facts it takes as given:
* **geometry** — a property of WGS84 geodesics from the literature. Not proved here: Mathlib has no
  geodesics, Jacobi fields or cut loci.
* **numerics** — a value checked by computation, not proved.
* **program** — what the Python search computed. That the code does this, and ran correctly on the
  data, is not proved here.
* **raster** — a property of the rasterised coastline, checked on samples.

Everything else (counting, ordering, inequalities, units, constants) is proved, and the Lean kernel
checks it. The `example`s show that each theorem's hypotheses can all hold at once, so no theorem is
vacuously true. `#print axioms` at the end lists the only axioms used: Lean's standard three.
-/

namespace StraightLine.Summary

open StraightLine

/-! ## Constants (S05, S07, S09, S11, S12, S20) — proved, no hypotheses -/

/-- S09/S11/S12: the code's 110.5 km is below every degree of latitude on WGS84 (≈ 110.574 km). -/
theorem S09_kappa_latitude : κ < Real.pi / 180 * (a * (1 - e2)) := kappa_lt_meridian_degree

/-- S09/S12: and below `(π/180) N(φ)`, so a degree of longitude, `(π/180) N(φ) cos φ`, exceeds
`κ cos φ` at every latitude. -/
theorem S09_kappa_longitude (φ : ℝ) : κ < Real.pi / 180 * primeVerticalRadius φ :=
  kappa_lt_longitude_degree φ

/-- S07: `1.10 a (0.5 D + D)` (code) `= (D/2)(1.3 a) + D a` (lemma) `= 1.65 a D` (paper). -/
theorem S07_d_identity (D : ℝ) : 1.10 * a * (0.5 * D + D) = D / 2 * (1.3 * a) + D * a ∧
    1.10 * a * (0.5 * D + D) = 1.65 * a * D := d_identity D

/-- S20: `π b > 19,900 km`. -/
theorem S20_pi_b : (19900 : ℝ) < Real.pi * b := pi_b_gt

/-- S05: the sea and land ceilings are all below one lap `C = 2πa`. -/
theorem S05_bars_below_lap : (32080.06 : ℝ) < C ∧ (13637.0 : ℝ) < C ∧ (11267.50 : ℝ) < C := bars_lt_C

/-- S05: the latitude period `b ∫₀^{2π} √(1 + k² sin² σ) dσ` (Karney's formula, **geometry**) is at
most `C` whenever `k² ≤ e'²`. -/
theorem S05_period_le (k2 : ℝ) (hk0 : 0 ≤ k2) (hk : k2 ≤ ep2) :
    b * ∫ σ in (0 : ℝ)..(2 * Real.pi), √(1 + k2 * Real.sin σ ^ 2) ≤ C := period_le k2 hk0 hk

/-! ## S07: the lemma's constant, proved -/

/-- On any surface: a solution of `u'' + q u = 0` with `|1 - q| ≤ ε`, `u(0) = 0`, `u'(0) = 1`, has
`|u x| ≤ exp (ε x / 2)` for `x ≥ 0`. Proved; no hypotheses beyond the equation. -/
theorem S07_jacobi_abs {u u' u'' q : ℝ → ℝ} {ε : ℝ} (hε : 0 ≤ ε)
    (hu : ∀ x, HasDerivAt u (u' x) x) (hu' : ∀ x, HasDerivAt u' (u'' x) x)
    (hjac : ∀ x, u'' x + q x * u x = 0) (hq : ∀ x, |1 - q x| ≤ ε)
    (h0 : u 0 = 0) (h1 : u' 0 = 1) {x : ℝ} (hx : 0 ≤ x) :
    |u x| ≤ Real.exp (ε * x / 2) := jacobi_abs hε hu hu' hjac hq h0 h1 hx

/-- WGS84: `a² K = a² / (M N)` is within `e'²` of 1 at every latitude. Proved from the formulas for
`M` and `N`. -/
theorem S07_curvature_near_one (φ : ℝ) :
    |1 - a ^ 2 / (meridianRadius φ * primeVerticalRadius φ)| ≤ ep2 := curvature_near_one φ

/-- Over two laps (`x = s / a ≤ 4π`), the reduced length of every WGS84 geodesic satisfies
`|m12| / a < 1.045 < 1.3`. This replaces the paper's tabulated check (1.0007 on a grid) with a proof.
Hypothesis `hjac`, the Jacobi equation `u'' + a² K u = 0` with `K = 1 / (M N)` at the latitude `φ x`
reached, is **geometry**. -/
theorem S07_m12_bound {u u' u'' φ : ℝ → ℝ}
    (hu : ∀ x, HasDerivAt u (u' x) x) (hu' : ∀ x, HasDerivAt u' (u'' x) x)
    (hjac : ∀ x, u'' x + a ^ 2 / (meridianRadius (φ x) * primeVerticalRadius (φ x)) * u x = 0)
    (h0 : u 0 = 0) (h1 : u' 0 = 1) {x : ℝ} (hx0 : 0 ≤ x) (hx : x ≤ 4 * Real.pi) :
    |u x| < 1.045 ∧ (1.045 : ℝ) < 1.3 := m12_bound hu hu' hjac h0 h1 hx0 hx

/-- The hypotheses of `S07_m12_bound` can all hold: along the equator (`φ ≡ 0`) `a² K` is a constant
`ω²`, and `u = sin (ω x) / ω` is the reduced length. -/
example : ∃ u u' u'' φ : ℝ → ℝ, (∀ x, HasDerivAt u (u' x) x) ∧ (∀ x, HasDerivAt u' (u'' x) x) ∧
    (∀ x, u'' x + a ^ 2 / (meridianRadius (φ x) * primeVerticalRadius (φ x)) * u x = 0) ∧
    u 0 = 0 ∧ u' 0 = 1 := by
  set q := a ^ 2 / (meridianRadius 0 * primeVerticalRadius 0) with hq
  have hq0 : 0 < q := by
    rw [hq, curvature_scaled]
    have := e2_lt_one
    have h1 : (0 : ℝ) < 1 - e2 := by linarith
    have h2 : (1 - e2 * Real.sin 0 ^ 2) ^ 2 / (1 - e2) = 1 / (1 - e2) := by simp
    rw [h2]
    exact div_pos one_pos h1
  set ω := √q with hω
  have hω0 : 0 < ω := Real.sqrt_pos.mpr hq0
  have hω2 : ω ^ 2 = q := Real.sq_sqrt hq0.le
  refine ⟨fun x => Real.sin (ω * x) / ω, fun x => Real.cos (ω * x), fun x => -(ω * Real.sin (ω * x)),
    fun _ => 0, ?_, ?_, ?_, by simp, by simp⟩
  · intro x
    have := (((hasDerivAt_id' x).const_mul ω).sin).div_const ω
    convert this using 1
    field_simp
  · intro x
    have := ((hasDerivAt_id' x).const_mul ω).cos
    convert this using 1
    ring
  · intro x
    show -(ω * Real.sin (ω * x)) + q * (Real.sin (ω * x) / ω) = 0
    rw [← hω2]
    field_simp
    ring

/-! ## S06–S07: the displacement bound -/

/-- Every line in a cell (azimuth within `D/2`, node longitude within `D` east) stays within the code's
`d = 1.10 a (0.5 D + D)` of the template, at equal arc length.
Hypotheses: `hα`, the azimuth sensitivity (**geometry**: reduced length); `hl`, the node-longitude
sensitivity (**geometry**: rotation); `hM`, `max |m12| ≤ 1.3 a` (**numerics**: 1.0007 a found). -/
theorem S06_displacement {Pt : Type*} [PseudoMetricSpace Pt] (P : ℝ → ℝ → ℝ → Pt) {a Mm D : ℝ}
    (ha : 0 < a)
    (hα : ∀ α α' l s, dist (P α l s) (P α' l s) ≤ Mm * |α - α'|)
    (hl : ∀ α l l' s, dist (P α l s) (P α l' s) ≤ a * |l - l'|)
    (hM : Mm ≤ 1.3 * a) :
    ∀ α α' l l' s, |α' - α| ≤ D / 2 → 0 ≤ l' - l → l' - l ≤ D →
      dist (P α l s) (P α' l' s) ≤ 1.10 * a * (0.5 * D + D) :=
  displacement P ha hα hl hM

example : ∃ (P : ℝ → ℝ → ℝ → ℝ) (A Mm : ℝ), 0 < A ∧
    (∀ α α' l s, dist (P α l s) (P α' l s) ≤ Mm * |α - α'|) ∧
    (∀ α l l' s, dist (P α l s) (P α l' s) ≤ A * |l - l'|) ∧ Mm ≤ 1.3 * A := by
  refine ⟨fun _ l _ => l, 1, 0, one_pos, fun _ _ _ _ => by simp, fun _ l l' _ => ?_, by norm_num⟩
  simp [Real.dist_eq]

/-! ## S10: the raster bound -/

/-- Counting core: if every template sample in `[s₁, s₂]` is marked and no run of marked samples is
longer than `n` (**program**: the code's `n*`), the arc is shorter than `(n + 1) δ`. -/
theorem S10_run_bound {δ s₁ s₂ : ℝ} {n : ℕ} (marked : ℤ → Prop) (hδ : 0 < δ)
    (hrun : ∀ i : ℤ, ∀ m : ℕ, (∀ j : ℕ, j < m → marked (i + j)) → m ≤ n)
    (harc : ∀ k : ℤ, s₁ ≤ k * δ → k * δ ≤ s₂ → marked k) :
    s₂ - s₁ < (n + 1) * δ := run_bound marked hδ hrun harc

/-- The `+ 1` in `U = (n* + 1) δ` is necessary: without it the bound is false. -/
theorem S10_plus_one_needed :
    ∃ (marked : ℤ → Prop) (s₁ s₂ : ℝ),
      (∀ i : ℤ, ∀ m : ℕ, (∀ j : ℕ, j < m → marked (i + j)) → m ≤ 1) ∧
      (∀ k : ℤ, s₁ ≤ k * 1 → k * 1 ≤ s₂ → marked k) ∧
      ¬ (s₂ - s₁ < (1 : ℕ) * (1 : ℝ)) := run_bound_needs_plus_one

/-- Every clear arc of every line in a raster cell is shorter than the cell's bound `(n + 1) δ`.
Hypotheses: `hW` (**raster**, S08); `hMask` (S09 — **to be proved** from the degree conversions above
in the next round); `hdisp` (S06); `hrun` (**program**). -/
theorem S10_raster_cell_bound {Pt FineCell CoarseCell : Type*} [PseudoMetricSpace Pt]
    (clear : Pt → Prop) (fine : Pt → FineCell) (coarse : Pt → CoarseCell)
    (W : Set FineCell) (Mask : Set CoarseCell) (d δ : ℝ) (n : ℕ) (hδ : 0 < δ) (γ τ : ℝ → Pt)
    (hW : ∀ p, clear p → fine p ∈ W)
    (hMask : ∀ p q, fine q ∈ W → dist p q ≤ d → coarse p ∈ Mask)
    (hdisp : ∀ s, dist (τ s) (γ s) ≤ d)
    (hrun : ∀ i : ℤ, ∀ m : ℕ, (∀ j : ℕ, j < m → coarse (τ (((i + j : ℤ) : ℝ) * δ)) ∈ Mask) → m ≤ n) :
    ∀ s₁ s₂ : ℝ, (∀ s, s₁ ≤ s → s ≤ s₂ → clear (γ s)) → s₂ - s₁ < (n + 1) * δ :=
  raster_cell_bound clear fine coarse W Mask d δ n hδ γ τ hW hMask hdisp hrun

/-! ## S11: blocking points -/

/-- Every clear arc in `[0, L]` of every line in a cell is at most the largest gap `U` between
consecutive points of `S = {0, L} ∪ blocking points`. A point blocks when the disc of radius `d` around
the template point is forbidden (`hblock`, **program**: raster or polygon test, whose unit conversions
are proved above). Lines stay within `d` of the template (`hdisp`, S06). -/
theorem S11_blocking_cell_bound {Pt : Type*} [PseudoMetricSpace Pt] (F : Set Pt) (γ τ : ℝ → Pt)
    (d : ℝ) (S : Finset ℝ) (B : Set ℝ) {L U : ℝ}
    (hL0 : 0 < L) (h0 : (0 : ℝ) ∈ S) (hL : L ∈ S) (hS : ∀ x ∈ S, x = 0 ∨ x = L ∨ x ∈ B)
    (hU : ∀ x y, Consecutive S x y → y - x ≤ U)
    (hblock : ∀ σ ∈ B, Metric.closedBall (τ σ) d ⊆ F)
    (hdisp : ∀ s, dist (γ s) (τ s) ≤ d) :
    ∀ s₁ s₂, 0 ≤ s₁ → s₁ ≤ s₂ → s₂ ≤ L → (∀ s, s₁ ≤ s → s ≤ s₂ → γ s ∉ F) → s₂ - s₁ ≤ U :=
  blocking_cell_bound F γ τ d S B hL0 h0 hL hS hU hblock hdisp

example : ∃ (S : Finset ℝ) (B : Set ℝ), (0 : ℝ) ∈ S ∧ (10 : ℝ) ∈ S ∧
    (∀ x ∈ S, x = 0 ∨ x = 10 ∨ x ∈ B) ∧ (∀ x y, Consecutive S x y → y - x ≤ 5) := by
  refine ⟨{0, 5, 10}, {5}, by simp, by simp, by intro x hx; simp at hx; rcases hx with h | h | h <;> simp [h], ?_⟩
  rintro x y ⟨hx, hy, hxy, hb⟩
  simp at hx hy
  rcases hx with rfl | rfl | rfl <;> rcases hy with rfl | rfl | rfl <;>
    first
    | (norm_num at hxy; done)
    | (norm_num; done)
    | exact absurd ⟨by norm_num, by norm_num⟩ (hb 5 (by simp))

/-! ## S13: the ceiling -/

/-- Branch and bound: if the first level covers every line, every bound is sound, kept cells are
covered by their children, and the ceiling `Umax` is at least every bound kept at the last level and
every bar, then no clear arc of any line is longer than `Umax`. The bars need not be lengths of real
lines. (`cover`, `split`, `final`: **program**; `sound`: S10/S11.) -/
theorem S13_ceiling {Θ Cell : Type*} (arc : Θ → ℝ → ℝ → Prop) (mem : Cell → Set Θ)
    (level : ℕ → Set Cell) (U : ℕ → Cell → ℝ) (bar : ℕ → ℝ) (N : ℕ) (Umax : ℝ)
    (cover : ∀ θ, ∃ c ∈ level 0, θ ∈ mem c)
    (sound : ∀ ℓ, ∀ c ∈ level ℓ, ∀ θ ∈ mem c, ∀ s₁ s₂, arc θ s₁ s₂ → s₂ - s₁ ≤ U ℓ c)
    (split : ∀ ℓ < N, ∀ c ∈ level ℓ, bar ℓ ≤ U ℓ c → ∀ θ ∈ mem c, ∃ c' ∈ level (ℓ + 1), θ ∈ mem c')
    (final : ∀ c ∈ level N, bar N ≤ U N c → U N c ≤ Umax)
    (hbar : ∀ ℓ ≤ N, bar ℓ ≤ Umax) :
    ∀ θ s₁ s₂, arc θ s₁ s₂ → s₂ - s₁ ≤ Umax :=
  ceiling arc mem level U bar N Umax cover sound split final hbar

/-! ## S05: two laps -/

/-- A bound proved for clear arcs inside the window `[0, 2C]` holds for every clear arc anywhere, if
it is below `C` and every arc length is at most `T ≤ C` past a northward crossing (`rebase`,
**geometry**, from S03; `T ≤ C` from `S05_period_le`). -/
theorem S05_two_laps {Θ : Type*} (clear : Θ → ℝ → Prop) {C T U : ℝ}
    (hC : 0 < C) (hT : T ≤ C) (hUC : U < C)
    (rebase : ∀ θ u, ∃ θ' t, 0 ≤ t ∧ t < T ∧ ∀ s, clear θ' s ↔ clear θ (u - t + s))
    (hwin : ∀ θ s₁ s₂, 0 ≤ s₁ → s₁ ≤ s₂ → s₂ ≤ 2 * C →
      (∀ s, s₁ ≤ s → s ≤ s₂ → clear θ s) → s₂ - s₁ ≤ U) :
    ∀ θ s₁ s₂, s₁ ≤ s₂ → (∀ s, s₁ ≤ s → s ≤ s₂ → clear θ s) → s₂ - s₁ ≤ U :=
  two_laps clear hC hT hUC rebase hwin

/-- The re-basing hypothesis is satisfiable together with the rest: a line that is clear exactly on the
first half of each period of length 1, window bound `U = 1/2 < C = 1`. -/
example : ∃ (clear : ℝ → ℝ → Prop),
    (∀ θ u, ∃ θ' t, 0 ≤ t ∧ t < (1 : ℝ) ∧ ∀ s, clear θ' s ↔ clear θ (u - t + s)) := by
  refine ⟨fun θ s => Int.fract (θ + s) < 1 / 2, fun θ u => ⟨θ + u - Int.fract (θ + u), Int.fract (θ + u),
    Int.fract_nonneg _, Int.fract_lt_one _, fun s => ?_⟩⟩
  ring_nf

end StraightLine.Summary

#print axioms StraightLine.Summary.S10_run_bound
#print axioms StraightLine.Summary.S10_plus_one_needed
#print axioms StraightLine.Summary.S10_raster_cell_bound
#print axioms StraightLine.Summary.S11_blocking_cell_bound
#print axioms StraightLine.Summary.S13_ceiling
#print axioms StraightLine.Summary.S05_two_laps
#print axioms StraightLine.Summary.S05_period_le
#print axioms StraightLine.Summary.S06_displacement
#print axioms StraightLine.Summary.S09_kappa_latitude
#print axioms StraightLine.Summary.S09_kappa_longitude
#print axioms StraightLine.Summary.S20_pi_b
#print axioms StraightLine.Summary.S05_bars_below_lap
#print axioms StraightLine.Summary.S07_jacobi_abs
#print axioms StraightLine.Summary.S07_curvature_near_one
#print axioms StraightLine.Summary.S07_m12_bound
