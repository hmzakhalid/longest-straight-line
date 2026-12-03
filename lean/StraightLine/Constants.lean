import Mathlib

/-!
# Constants and unit conversions

WGS84 in kilometres, and the numerical facts the argument uses:
* S09, S11, S12: `κ = 110.5 km` is below one degree of latitude and one degree of longitude per
  `cos φ`, everywhere on WGS84;
* S07: the identity `1.10 * a * (0.5 D + D) = (D/2)(1.3 a) + D a`;
* S20: `π b > 19,900 km`;
* S05: every bar is below `C = 2πa`, and the latitude period of a WGS84 geodesic is at most `C`.
-/

namespace StraightLine

open Real

/-- WGS84 equatorial radius, km. -/
noncomputable def a : ℝ := 6378.137
/-- WGS84 flattening. -/
noncomputable def f : ℝ := 1 / 298.257223563
/-- Polar radius `b = a (1 - f)`, km. -/
noncomputable def b : ℝ := a * (1 - f)
/-- First eccentricity squared `e² = f (2 - f)`. -/
noncomputable def e2 : ℝ := f * (2 - f)
/-- The code's conversion constant `KM_PER_DEG_MIN`, km per degree. -/
noncomputable def κ : ℝ := 110.5
/-- One lap: the equator's length `2πa`, km (`CIRCUIT["ellipsoid"]`). -/
noncomputable def C : ℝ := 2 * π * a

lemma e2_pos : 0 < e2 := by unfold e2 f; norm_num
lemma e2_lt_one : e2 < 1 := by unfold e2 f; norm_num

/-- Meridian radius of curvature `M(φ) = a (1 - e²) / (1 - e² sin² φ)^{3/2}`. -/
noncomputable def meridianRadius (φ : ℝ) : ℝ :=
  a * (1 - e2) / ((1 - e2 * sin φ ^ 2) * √(1 - e2 * sin φ ^ 2))

/-- Prime-vertical radius `N(φ) = a / √(1 - e² sin² φ)`; a parallel has radius `N cos φ`. -/
noncomputable def primeVerticalRadius (φ : ℝ) : ℝ := a / √(1 - e2 * sin φ ^ 2)

lemma one_sub_e2_sin_sq_pos (φ : ℝ) : 0 < 1 - e2 * sin φ ^ 2 := by
  have h1 : sin φ ^ 2 ≤ 1 := sin_sq_le_one φ
  have := e2_lt_one
  nlinarith [e2_pos, sq_nonneg (sin φ)]

lemma one_sub_e2_sin_sq_le_one (φ : ℝ) : 1 - e2 * sin φ ^ 2 ≤ 1 := by
  nlinarith [e2_pos, sq_nonneg (sin φ)]

/-- `M(φ) ≥ a (1 - e²)`: the meridian is least curved-out at the equator. -/
theorem meridianRadius_ge (φ : ℝ) : a * (1 - e2) ≤ meridianRadius φ := by
  unfold meridianRadius
  have hx := one_sub_e2_sin_sq_pos φ
  have hx1 := one_sub_e2_sin_sq_le_one φ
  have hs : √(1 - e2 * sin φ ^ 2) ≤ 1 := by rw [sqrt_le_one]; exact hx1
  have hs0 : 0 < √(1 - e2 * sin φ ^ 2) := sqrt_pos.mpr hx
  have hden : 0 < (1 - e2 * sin φ ^ 2) * √(1 - e2 * sin φ ^ 2) := mul_pos hx hs0
  have hden1 : (1 - e2 * sin φ ^ 2) * √(1 - e2 * sin φ ^ 2) ≤ 1 := by nlinarith
  have hnum : 0 < a * (1 - e2) := by
    have := e2_lt_one; unfold a; nlinarith
  rw [le_div_iff₀ hden]
  nlinarith

/-- `N(φ) ≥ a`. -/
theorem primeVerticalRadius_ge (φ : ℝ) : a ≤ primeVerticalRadius φ := by
  unfold primeVerticalRadius
  have hx := one_sub_e2_sin_sq_pos φ
  have hs : √(1 - e2 * sin φ ^ 2) ≤ 1 := by rw [sqrt_le_one]; exact one_sub_e2_sin_sq_le_one φ
  have hs0 : 0 < √(1 - e2 * sin φ ^ 2) := sqrt_pos.mpr hx
  rw [le_div_iff₀ hs0]
  have : (0 : ℝ) < a := by unfold a; norm_num
  nlinarith

/-- S09/S11/S12: `κ` is below the shortest degree of latitude, `(π/180) a (1 - e²) ≈ 110.574 km`. -/
theorem kappa_lt_meridian_degree : κ < π / 180 * (a * (1 - e2)) := by
  have hπ := pi_gt_d4
  have hK : (0 : ℝ) < a * (1 - e2) := by unfold a e2 f; norm_num
  have h : (3.1415 : ℝ) / 180 * (a * (1 - e2)) < π / 180 * (a * (1 - e2)) := by
    apply mul_lt_mul_of_pos_right _ hK; linarith
  have h2 : κ < (3.1415 : ℝ) / 180 * (a * (1 - e2)) := by unfold κ a e2 f; norm_num
  linarith

/-- S09/S12: `κ` is below `(π/180) N(φ)` for every `φ`, so a degree of longitude, `(π/180) N(φ) cos φ`,
is more than `κ cos φ`. -/
theorem kappa_lt_longitude_degree (φ : ℝ) : κ < π / 180 * primeVerticalRadius φ := by
  have hπ := pi_gt_d4
  have hN := primeVerticalRadius_ge φ
  have ha : (0 : ℝ) < a := by unfold a; norm_num
  have h2 : κ < (3.1415 : ℝ) / 180 * a := by unfold κ a; norm_num
  have h3 : (3.1415 : ℝ) / 180 * a < π / 180 * a := by
    apply mul_lt_mul_of_pos_right _ ha; linarith
  have h4 : π / 180 * a ≤ π / 180 * primeVerticalRadius φ := by
    apply mul_le_mul_of_nonneg_left hN; positivity
  linarith

/-- S07: the code's `1.10 * a * (0.5 D + D)` is the lemma's `(D/2)(1.3 a) + D a`, i.e. `1.65 a D`. -/
theorem d_identity (D : ℝ) : 1.10 * a * (0.5 * D + D) = D / 2 * (1.3 * a) + D * a ∧
    1.10 * a * (0.5 * D + D) = 1.65 * a * D := by
  constructor <;> ring

/-- S20: `π b ≈ 19,970.3 km` exceeds `19,900 km`. -/
theorem pi_b_gt : (19900 : ℝ) < π * b := by
  have hπ := pi_gt_d4
  have hb : (0 : ℝ) < b := by unfold b a f; norm_num
  have h1 : (3.1415 : ℝ) * b < π * b := mul_lt_mul_of_pos_right hπ hb
  have h2 : (19900 : ℝ) < 3.1415 * b := by unfold b a f; norm_num
  linarith

/-- S05: every bar and ceiling in the paper is below one lap `C ≈ 40,075 km`. -/
theorem bars_lt_C : (32080.06 : ℝ) < C ∧ (13637.0 : ℝ) < C ∧ (11267.50 : ℝ) < C := by
  have hπ := pi_gt_d2
  have h : (2 * 3.14 : ℝ) * a < C := by
    unfold C; have : (0 : ℝ) < a := by unfold a; norm_num
    nlinarith
  have h2 : (32080.06 : ℝ) < 2 * 3.14 * a := by unfold a; norm_num
  refine ⟨by linarith, by linarith, by linarith⟩

/-- Second eccentricity squared `e'² = (a² - b²) / b²`. -/
noncomputable def ep2 : ℝ := (a ^ 2 - b ^ 2) / b ^ 2

/-- S05: the latitude period of a WGS84 geodesic is at most one lap. In Karney's parameterisation the
arc length of one period is `b ∫₀^{2π} √(1 + k² sin² σ) dσ` with `k² = e'² cos² α₀ ≤ e'²`. The integrand
is at most `√(1 + e'²) = a / b`, so the period is at most `2πa = C`. -/
theorem period_le (k2 : ℝ) (hk0 : 0 ≤ k2) (hk : k2 ≤ ep2) :
    b * ∫ σ in (0 : ℝ)..(2 * π), √(1 + k2 * sin σ ^ 2) ≤ C := by
  have ha : (0 : ℝ) < a := by unfold a; norm_num
  have hb : (0 : ℝ) < b := by unfold b a f; norm_num
  have hab : 1 + ep2 = (a / b) ^ 2 := by
    unfold ep2; field_simp; ring
  have hbound : ∀ σ, √(1 + k2 * sin σ ^ 2) ≤ a / b := by
    intro σ
    have hs : sin σ ^ 2 ≤ 1 := sin_sq_le_one σ
    have h1 : 1 + k2 * sin σ ^ 2 ≤ 1 + ep2 := by nlinarith [sq_nonneg (sin σ)]
    calc √(1 + k2 * sin σ ^ 2) ≤ √(1 + ep2) := sqrt_le_sqrt h1
      _ = a / b := by rw [hab, sqrt_sq (by positivity)]
  have hint : ∫ σ in (0 : ℝ)..(2 * π), √(1 + k2 * sin σ ^ 2) ≤ ∫ σ in (0 : ℝ)..(2 * π), a / b := by
    apply intervalIntegral.integral_mono_on (by positivity)
    · exact (by fun_prop : Continuous fun σ => √(1 + k2 * sin σ ^ 2)).intervalIntegrable _ _
    · exact intervalIntegrable_const
    · intro σ _; exact hbound σ
  rw [intervalIntegral.integral_const, smul_eq_mul] at hint
  have : b * ∫ σ in (0 : ℝ)..(2 * π), √(1 + k2 * sin σ ^ 2) ≤ b * ((2 * π - 0) * (a / b)) :=
    mul_le_mul_of_nonneg_left hint hb.le
  calc b * ∫ σ in (0 : ℝ)..(2 * π), √(1 + k2 * sin σ ^ 2) ≤ b * ((2 * π - 0) * (a / b)) := this
    _ = C := by unfold C; field_simp; ring

end StraightLine
