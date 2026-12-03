import Mathlib

/-!
# Step S05: two laps of each template are enough

The search follows each template only for `s ∈ [0, 2C]`. The geometric input (from S03) is re-basing:
any arc length `u` on any line is at most `T` past a northward equator crossing, and starting the line
from that crossing gives another parameter `θ'` of the search. With `T ≤ C` (the latitude period of
every WGS84 geodesic is below the equator's length; see `Constants.period_le`) and every bound below
`C`, a bound proved for arcs inside the window holds for every clear arc anywhere on any line.
-/

namespace StraightLine

theorem two_laps {Θ : Type*} (clear : Θ → ℝ → Prop) {C T U : ℝ}
    (hC : 0 < C) (hT : T ≤ C) (hUC : U < C)
    -- re-basing: line θ seen from a northward crossing at most T before arc length u
    (rebase : ∀ θ u, ∃ θ' t, 0 ≤ t ∧ t < T ∧ ∀ s, clear θ' s ↔ clear θ (u - t + s))
    -- the bound the search proves, for clear arcs inside the window [0, 2C]
    (hwin : ∀ θ s₁ s₂, 0 ≤ s₁ → s₁ ≤ s₂ → s₂ ≤ 2 * C →
      (∀ s, s₁ ≤ s → s ≤ s₂ → clear θ s) → s₂ - s₁ ≤ U) :
    ∀ θ s₁ s₂, s₁ ≤ s₂ → (∀ s, s₁ ≤ s → s ≤ s₂ → clear θ s) → s₂ - s₁ ≤ U := by
  intro θ s₁ s₂ h12 hclear
  obtain ⟨θ', t, ht0, htT, hiff⟩ := rebase θ s₁
  set Lr := s₂ - s₁
  -- on θ' the arc is [t, t + Lr]; keep the part inside the window
  set e := min (t + Lr) (2 * C) with he
  have hsub : ∀ s, t ≤ s → s ≤ e → clear θ' s := by
    intro s h1 h2
    rw [hiff]
    apply hclear
    · linarith
    · have : s ≤ t + Lr := h2.trans (min_le_left _ _)
      linarith
  have hte : t ≤ e := le_min (by linarith) (by linarith)
  have hb := hwin θ' t e ht0 hte (min_le_right _ _) hsub
  rcases le_total (t + Lr) (2 * C) with h | h
  · rw [he, min_eq_left h] at hb
    linarith
  · rw [he, min_eq_right h] at hb
    linarith

end StraightLine
