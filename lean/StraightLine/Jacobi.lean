import Mathlib
import StraightLine.Constants

/-!
# Step S07: the lemma's constant, proved

The displacement lemma (S06) needs `|m12| ≤ 1.3 a` over two laps. The paper tabulates
`max |m12| / a ≈ 1.0007` on a grid and assumes 1.3 between grid points. Here the bound is proved
for every arc length.

Along a geodesic the reduced length `m(s) = m12(s)` solves the Jacobi equation
`m'' + K(s) m = 0`, `m(0) = 0`, `m'(0) = 1`, where `K(s)` is the Gaussian curvature at the point
reached. That ODE fact is standard Riemannian geometry and enters as a hypothesis. With `x = s / a`
and `u(x) = m(a x) / a` it reads `u'' + q u = 0`, `q = a² K`.

* Part 1 holds on any surface: if `|1 - q| ≤ ε`, then `u² + u'² ≤ exp (ε x)`, so
  `|u x| ≤ exp (ε x / 2)`. Proof: `E = u² + u'²` has `E' = 2 (1 - q) u u'` and `|2 u u'| ≤ E`, so
  `E' ≤ ε E`, and `E · exp (-ε x)` decreases from `E(0) = 1`.
* Part 2 is WGS84: `a² K = a² / (M N) = (1 - e² sin² φ)² / (1 - e²)`, so `|1 - a² K| ≤ e'²`.
* Part 3: over two laps (`x ≤ 4π`, that is `s ≤ 2C`), `|m12| / a ≤ exp (2π e'²) < 1.045`, below the
  1.3 the search uses.
-/

namespace StraightLine

open Real

/-- Part 1: the energy `u² + u'²` of a solution of `u'' + q u = 0` with `|1 - q| ≤ ε`, started at
`u = 0`, `u' = 1`, grows at most like `exp (ε x)`. -/
theorem jacobi_energy {u u' u'' q : ℝ → ℝ} {ε : ℝ} (hε : 0 ≤ ε)
    (hu : ∀ x, HasDerivAt u (u' x) x) (hu' : ∀ x, HasDerivAt u' (u'' x) x)
    (hjac : ∀ x, u'' x + q x * u x = 0) (hq : ∀ x, |1 - q x| ≤ ε)
    (h0 : u 0 = 0) (h1 : u' 0 = 1) {x : ℝ} (hx : 0 ≤ x) :
    u x ^ 2 + u' x ^ 2 ≤ exp (ε * x) := by
  set F : ℝ → ℝ := fun t => (u t ^ 2 + u' t ^ 2) * exp (-(ε * t)) with hF
  have hderiv : ∀ t, HasDerivAt F
      ((2 * u t * u' t + 2 * u' t * u'' t) * exp (-(ε * t))
        + (u t ^ 2 + u' t ^ 2) * (exp (-(ε * t)) * (-ε))) t := by
    intro t
    have hE := ((hu t).pow 2).add ((hu' t).pow 2)
    have hX : HasDerivAt (fun t => exp (-(ε * t))) (exp (-(ε * t)) * (-ε)) t := by
      have := (((hasDerivAt_id t).const_mul ε).neg).exp
      simpa using this
    convert hE.mul hX using 1
    simp only [Pi.add_apply, Pi.pow_apply, Nat.cast_ofNat]
    ring
  have hnonpos : ∀ t, deriv F t ≤ 0 := by
    intro t
    rw [(hderiv t).deriv]
    have hpos : 0 < exp (-(ε * t)) := exp_pos _
    have hab : |2 * u t * u' t| ≤ u t ^ 2 + u' t ^ 2 := by
      rw [abs_le]
      constructor <;> nlinarith [sq_nonneg (u t + u' t), sq_nonneg (u t - u' t)]
    have hmul : (1 - q t) * (2 * u t * u' t) ≤ ε * (u t ^ 2 + u' t ^ 2) :=
      calc (1 - q t) * (2 * u t * u' t) ≤ |(1 - q t) * (2 * u t * u' t)| := le_abs_self _
        _ = |1 - q t| * |2 * u t * u' t| := abs_mul _ _
        _ ≤ ε * (u t ^ 2 + u' t ^ 2) := mul_le_mul (hq t) hab (abs_nonneg _) hε
    have hu'' : u'' t = -(q t * u t) := by linarith [hjac t]
    have key : 2 * u t * u' t + 2 * u' t * u'' t - ε * (u t ^ 2 + u' t ^ 2) ≤ 0 := by
      rw [hu'']
      have hid : 2 * u t * u' t + 2 * u' t * -(q t * u t) - ε * (u t ^ 2 + u' t ^ 2)
          = (1 - q t) * (2 * u t * u' t) - ε * (u t ^ 2 + u' t ^ 2) := by ring
      rw [hid]
      linarith
    have hrw : (2 * u t * u' t + 2 * u' t * u'' t) * exp (-(ε * t))
          + (u t ^ 2 + u' t ^ 2) * (exp (-(ε * t)) * (-ε))
        = exp (-(ε * t)) * (2 * u t * u' t + 2 * u' t * u'' t - ε * (u t ^ 2 + u' t ^ 2)) := by
      ring
    rw [hrw]
    nlinarith
  have hanti : Antitone F :=
    antitone_of_deriv_nonpos (fun t => (hderiv t).differentiableAt) hnonpos
  have hF0 : F 0 = 1 := by simp [hF, h0, h1]
  have hFx : F x ≤ 1 := hF0 ▸ hanti hx
  have hexp : exp (-(ε * x)) * exp (ε * x) = 1 := by rw [← exp_add]; simp
  have hm := mul_le_mul_of_nonneg_right hFx (exp_pos (ε * x)).le
  calc u x ^ 2 + u' x ^ 2 = (u x ^ 2 + u' x ^ 2) * exp (-(ε * x)) * exp (ε * x) := by
        rw [mul_assoc, hexp, mul_one]
    _ ≤ 1 * exp (ε * x) := hm
    _ = exp (ε * x) := one_mul _

/-- Part 1, as a bound on `|u|`: `|u x| ≤ exp (ε x / 2)`. -/
theorem jacobi_abs {u u' u'' q : ℝ → ℝ} {ε : ℝ} (hε : 0 ≤ ε)
    (hu : ∀ x, HasDerivAt u (u' x) x) (hu' : ∀ x, HasDerivAt u' (u'' x) x)
    (hjac : ∀ x, u'' x + q x * u x = 0) (hq : ∀ x, |1 - q x| ≤ ε)
    (h0 : u 0 = 0) (h1 : u' 0 = 1) {x : ℝ} (hx : 0 ≤ x) :
    |u x| ≤ exp (ε * x / 2) := by
  have hE := jacobi_energy hε hu hu' hjac hq h0 h1 hx
  have hB : exp (ε * x / 2) ^ 2 = exp (ε * x) := by rw [sq, ← exp_add]; ring_nf
  have hsq : |u x| ^ 2 ≤ exp (ε * x / 2) ^ 2 := by
    rw [sq_abs, hB]; nlinarith [sq_nonneg (u' x)]
  have hBpos : 0 < exp (ε * x / 2) := exp_pos _
  nlinarith [abs_nonneg (u x)]

lemma one_sub_e2 : 1 - e2 = (1 - f) ^ 2 := by unfold e2; ring

lemma ep2_eq : ep2 = e2 / (1 - e2) := by
  have hf : 1 - f ≠ 0 := by unfold f; norm_num
  have ha : a ≠ 0 := by unfold a; norm_num
  rw [one_sub_e2]
  unfold ep2 b e2
  field_simp
  ring

/-- Part 2: on WGS84, `a² K = a² / (M N) = (1 - e² sin² φ)² / (1 - e²)`. -/
theorem curvature_scaled (φ : ℝ) :
    a ^ 2 / (meridianRadius φ * primeVerticalRadius φ) = (1 - e2 * sin φ ^ 2) ^ 2 / (1 - e2) := by
  have hw := one_sub_e2_sin_sq_pos φ
  have hs : √(1 - e2 * sin φ ^ 2) ^ 2 = 1 - e2 * sin φ ^ 2 := sq_sqrt hw.le
  have hs0 : 0 < √(1 - e2 * sin φ ^ 2) := sqrt_pos.mpr hw
  have he : 0 < 1 - e2 := by linarith [e2_lt_one]
  have ha : 0 < a := by unfold a; norm_num
  unfold meridianRadius primeVerticalRadius
  field_simp
  exact hs

/-- Part 2: `|1 - a² K| ≤ e'²` everywhere on WGS84. -/
theorem curvature_near_one (φ : ℝ) :
    |1 - a ^ 2 / (meridianRadius φ * primeVerticalRadius φ)| ≤ ep2 := by
  rw [curvature_scaled, ep2_eq]
  have hw := one_sub_e2_sin_sq_pos φ
  have hw1 := one_sub_e2_sin_sq_le_one φ
  have he0 := e2_pos
  have he : 0 < 1 - e2 := by linarith [e2_lt_one]
  have hlow : 1 - e2 ≤ 1 - e2 * sin φ ^ 2 := by nlinarith [sin_sq_le_one φ]
  rw [abs_le]
  constructor
  · -- q ≤ 1 / (1 - e²)
    rw [neg_le_sub_iff_le_add, div_le_iff₀ he]
    have : (1 - e2 * sin φ ^ 2) ^ 2 ≤ 1 := by nlinarith
    have hid : (e2 / (1 - e2) + 1) * (1 - e2) = 1 := by field_simp; ring
    linarith
  · -- q ≥ 1 - e², so 1 - q ≤ e² ≤ e² / (1 - e²)
    have hq : 1 - e2 ≤ (1 - e2 * sin φ ^ 2) ^ 2 / (1 - e2) := by
      rw [le_div_iff₀ he]; nlinarith
    have hle : e2 ≤ e2 / (1 - e2) := by
      rw [le_div_iff₀ he]; nlinarith
    linarith

lemma ep2_lt : ep2 < 0.00674 := by
  rw [ep2_eq]; unfold e2 f; norm_num

lemma ep2_nonneg : 0 ≤ ep2 := by
  rw [ep2_eq]; have := e2_pos; have := e2_lt_one; positivity

/-- Part 3: `exp (2π e'²) < 1.045`. -/
lemma exp_two_pi_ep2_lt : exp (2 * π * ep2) < 1.045 := by
  have hπ := pi_lt_d4
  have hπ0 := pi_pos
  have h0 := ep2_nonneg
  have h1 := ep2_lt
  set y := 2 * π * ep2 with hy
  have hy0 : 0 ≤ y := by positivity
  have hy1 : y < 0.04236 := by
    calc y = 2 * π * ep2 := rfl
      _ ≤ 2 * 3.1416 * 0.00674 := by gcongr
      _ < 0.04236 := by norm_num
  have habs : |y| ≤ 1 := by rw [abs_of_nonneg hy0]; linarith
  have hb := abs_exp_sub_one_sub_id_le habs
  rw [abs_le] at hb
  nlinarith

/-- Step S07: along any WGS84 geodesic, over two laps, `|m12| ≤ 1.045 a < 1.3 a`. In the units of the
docstring (`x = s / a`, `u = m12 / a`), `φ x` is the latitude reached at `x`, and the Jacobi equation
`u'' + a² K u = 0` with `K = 1 / (M N)` is the one geometric hypothesis. -/
theorem m12_bound {u u' u'' φ : ℝ → ℝ}
    (hu : ∀ x, HasDerivAt u (u' x) x) (hu' : ∀ x, HasDerivAt u' (u'' x) x)
    (hjac : ∀ x, u'' x + a ^ 2 / (meridianRadius (φ x) * primeVerticalRadius (φ x)) * u x = 0)
    (h0 : u 0 = 0) (h1 : u' 0 = 1) {x : ℝ} (hx0 : 0 ≤ x) (hx : x ≤ 4 * π) :
    |u x| < 1.045 ∧ (1.045 : ℝ) < 1.3 := by
  refine ⟨?_, by norm_num⟩
  have hb := jacobi_abs ep2_nonneg hu hu' hjac (fun t => curvature_near_one (φ t)) h0 h1 hx0
  have hmono : exp (ep2 * x / 2) ≤ exp (2 * π * ep2) := by
    apply exp_le_exp.mpr
    have := ep2_nonneg
    nlinarith
  linarith [exp_two_pi_ep2_lt]

end StraightLine
