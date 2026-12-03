import Mathlib

/-!
# Steps S06–S07: the displacement bound `d = 1.65 a D`

The geometric content enters as two hypotheses about the point `P α λ s`, the point at arc length `s`
of the geodesic with node azimuth `α` and node longitude `λ`, angles in radians:
* changing the azimuth by `Δα` moves the point by at most `Mm * |Δα|`. Here `Mm` bounds the reduced
  length `|m12|`; this is the Jacobi-field / Gauss-lemma step and is not proved here;
* changing the node longitude by `Δλ` moves it by at most `a * |Δλ|`. This is a rotation about the axis,
  at speed `N cos φ ≤ a`.

From these, the triangle inequality gives the bound for a whole cell. With `Mm ≤ 1.3 a`, which is
checked numerically (`proof_m12.py`) and is not proved, it is the code's `1.10 * a * (0.5 D + D)`.
-/

namespace StraightLine

theorem displacement {Pt : Type*} [PseudoMetricSpace Pt] (P : ℝ → ℝ → ℝ → Pt) {a Mm D : ℝ}
    (ha : 0 < a)
    (hα : ∀ α α' l s, dist (P α l s) (P α' l s) ≤ Mm * |α - α'|)
    (hl : ∀ α l l' s, dist (P α l s) (P α l' s) ≤ a * |l - l'|)
    (hM : Mm ≤ 1.3 * a) :
    ∀ α α' l l' s, |α' - α| ≤ D / 2 → 0 ≤ l' - l → l' - l ≤ D →
      dist (P α l s) (P α' l' s) ≤ 1.10 * a * (0.5 * D + D) := by
  intro α α' l l' s h1 h2 h3
  calc dist (P α l s) (P α' l' s)
      ≤ dist (P α l s) (P α' l s) + dist (P α' l s) (P α' l' s) := dist_triangle _ _ _
    _ ≤ Mm * |α - α'| + a * |l - l'| := add_le_add (hα _ _ _ _) (hl _ _ _ _)
    _ ≤ (1.3 * a) * (D / 2) + a * D := by
        have e1 : |α - α'| = |α' - α| := abs_sub_comm _ _
        have e2 : |l - l'| = l' - l := by rw [abs_sub_comm]; exact abs_of_nonneg h2
        rw [e1, e2]
        have : Mm * |α' - α| ≤ (1.3 * a) * (D / 2) :=
          mul_le_mul hM h1 (abs_nonneg _) (by linarith)
        nlinarith
    _ = 1.10 * a * (0.5 * D + D) := by ring

end StraightLine
