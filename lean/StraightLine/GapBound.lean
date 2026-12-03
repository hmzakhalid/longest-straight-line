import Mathlib

/-!
# Step S11: the gap bound between blocking points

`src/bnb_exact.py` (`window_ub`, `group_ub`, `max_gap_in`) collects arc lengths `σ` at which every line of
the cell is certainly in the forbidden medium ("blocking points"). It adds the ends `0` and `L = 2C`, and
reports the largest gap between consecutive points. That number bounds every clear arc of every line in
the cell.
-/

namespace StraightLine

/-- Two points of `S` are consecutive when no point of `S` lies strictly between them. -/
def Consecutive (S : Finset ℝ) (x y : ℝ) : Prop :=
  x ∈ S ∧ y ∈ S ∧ x < y ∧ ∀ z ∈ S, ¬ (x < z ∧ z < y)

/-- Counting/ordering part. `S` holds `0`, `L` and genuine blocking points `B`. `U` is at least every
gap between consecutive points of `S`. A clear arc `[s₁, s₂] ⊆ [0, L]` containing no blocking point is
then at most `U` long. -/
theorem gap_bound (S : Finset ℝ) (B : Set ℝ) {L U s₁ s₂ : ℝ}
    (hL0 : 0 < L) (h0 : (0 : ℝ) ∈ S) (hL : L ∈ S) (hS : ∀ x ∈ S, x = 0 ∨ x = L ∨ x ∈ B)
    (hU : ∀ x y, Consecutive S x y → y - x ≤ U)
    (h01 : 0 ≤ s₁) (h12 : s₁ ≤ s₂) (h2L : s₂ ≤ L)
    (hclear : ∀ x ∈ B, ¬ (s₁ ≤ x ∧ x ≤ s₂)) : s₂ - s₁ ≤ U := by
  -- the largest point of S at or below s₁, and the smallest at or above s₂
  have hne1 : (S.filter (· ≤ s₁)).Nonempty := ⟨0, by simp [h0, h01]⟩
  have hne2 : (S.filter (s₂ ≤ ·)).Nonempty := ⟨L, by simp [hL, h2L]⟩
  set lo := (S.filter (· ≤ s₁)).max' hne1 with hlo
  set hi := (S.filter (s₂ ≤ ·)).min' hne2 with hhi
  have lo_mem : lo ∈ S.filter (· ≤ s₁) := Finset.max'_mem _ _
  have hi_mem : hi ∈ S.filter (s₂ ≤ ·) := Finset.min'_mem _ _
  simp only [Finset.mem_filter] at lo_mem hi_mem
  -- no point of S strictly between lo and hi
  have between : ∀ z ∈ S, ¬ (lo < z ∧ z < hi) := by
    rintro z hz ⟨hz1, hz2⟩
    by_cases a : z ≤ s₁
    · have : z ≤ lo := Finset.le_max' _ z (by simp [hz, a])
      linarith
    by_cases b : s₂ ≤ z
    · have : hi ≤ z := Finset.min'_le _ z (by simp [hz, b])
      linarith
    push Not at a b
    rcases hS z hz with h | h | h
    · linarith
    · linarith
    · exact hclear z h ⟨a.le, b.le⟩
  rcases lt_or_eq_of_le (show lo ≤ hi by linarith [lo_mem.2, hi_mem.2]) with hlt | heq
  · have := hU lo hi ⟨lo_mem.1, hi_mem.1, hlt, between⟩
    linarith [lo_mem.2, hi_mem.2]
  · -- lo = hi forces s₁ = s₂; U ≥ 0 because the last gap before L is positive
    have hs : s₁ = s₂ := by linarith [lo_mem.2, hi_mem.2]
    have hne3 : (S.filter (· < L)).Nonempty := ⟨0, by simp [h0, hL0]⟩
    set m := (S.filter (· < L)).max' hne3
    have m_mem : m ∈ S.filter (· < L) := Finset.max'_mem _ _
    simp only [Finset.mem_filter] at m_mem
    have hcons : Consecutive S m L := by
      refine ⟨m_mem.1, hL, m_mem.2, ?_⟩
      rintro z hz ⟨hz1, hz2⟩
      have : z ≤ m := Finset.le_max' _ z (by simp [hz, hz2])
      linarith
    have := hU m L hcons
    linarith [m_mem.2]

/-- Step S11, composed with the geometry. A point `σ` blocks when the disc of radius `d` around the
template point `τ σ` lies in the forbidden set `F`. Every line `γ` of the cell stays within `d` of the
template (S06–S07). So every clear arc of `γ` inside `[0, L]` is at most the largest gap. -/
theorem blocking_cell_bound {Pt : Type*} [PseudoMetricSpace Pt] (F : Set Pt) (γ τ : ℝ → Pt) (d : ℝ)
    (S : Finset ℝ) (B : Set ℝ) {L U : ℝ}
    (hL0 : 0 < L) (h0 : (0 : ℝ) ∈ S) (hL : L ∈ S) (hS : ∀ x ∈ S, x = 0 ∨ x = L ∨ x ∈ B)
    (hU : ∀ x y, Consecutive S x y → y - x ≤ U)
    -- a blocking point: the whole disc of radius d around the template point is forbidden
    (hblock : ∀ σ ∈ B, Metric.closedBall (τ σ) d ⊆ F)
    -- S06–S07
    (hdisp : ∀ s, dist (γ s) (τ s) ≤ d) :
    ∀ s₁ s₂, 0 ≤ s₁ → s₁ ≤ s₂ → s₂ ≤ L → (∀ s, s₁ ≤ s → s ≤ s₂ → γ s ∉ F) → s₂ - s₁ ≤ U := by
  intro s₁ s₂ h01 h12 h2L hclear
  refine gap_bound S B hL0 h0 hL hS hU h01 h12 h2L ?_
  rintro σ hσ ⟨a, b⟩
  exact hclear σ a b (hblock σ hσ (Metric.mem_closedBall.mpr (hdisp σ)))

end StraightLine
