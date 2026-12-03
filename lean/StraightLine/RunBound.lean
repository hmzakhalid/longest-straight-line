import Mathlib

/-!
# Step S10: the raster bound `U = (n* + 1) δ`

`src/bnb.py` (`_ub_kernel`, `eval_level`) walks a cell's template, sampled at arc lengths `k * δ`,
through the widened mask and records `n*`, the longest run of consecutive marked samples. It reports
`U = (n* + 1) * δ`.

Part 1 is pure counting: if every sample inside an arc `[s₁, s₂]` is marked, and no run of marked
samples is longer than `n`, then the arc is shorter than `(n + 1) * δ`. An example shows the `+ 1`
cannot be dropped.

Part 2 composes the counting with the geometry. The geometric facts enter as hypotheses:
* clear points lie in `W` (step S08);
* the mask holds everything within `d` of `W` (step S09);
* the template stays within `d` of every line in the cell (steps S06–S07).
-/

namespace StraightLine

/-- Counting lemma behind the raster bound. -/
theorem run_bound {δ s₁ s₂ : ℝ} {n : ℕ} (marked : ℤ → Prop) (hδ : 0 < δ)
    (hrun : ∀ i : ℤ, ∀ m : ℕ, (∀ j : ℕ, j < m → marked (i + j)) → m ≤ n)
    (harc : ∀ k : ℤ, s₁ ≤ k * δ → k * δ ≤ s₂ → marked k) :
    s₂ - s₁ < (n + 1) * δ := by
  by_contra h
  push Not at h
  set i : ℤ := ⌈s₁ / δ⌉ with hi
  have hlo : s₁ ≤ (i : ℝ) * δ := by
    have : s₁ / δ ≤ (i : ℝ) := Int.le_ceil _
    rwa [div_le_iff₀ hδ] at this
  have hhi : (i : ℝ) * δ < s₁ + δ := by
    have : (i : ℝ) < s₁ / δ + 1 := Int.ceil_lt_add_one _
    have h2 : (i : ℝ) * δ < (s₁ / δ + 1) * δ := mul_lt_mul_of_pos_right this hδ
    rwa [add_mul, div_mul_cancel₀ _ hδ.ne', one_mul] at h2
  have key : ∀ j : ℕ, j < n + 1 → marked (i + j) := by
    intro j hj
    apply harc
    · push_cast
      have : (0 : ℝ) ≤ (j : ℝ) * δ := by positivity
      nlinarith
    · push_cast
      have hj' : (j : ℝ) ≤ n := by exact_mod_cast Nat.lt_succ_iff.mp hj
      have : (j : ℝ) * δ ≤ (n : ℝ) * δ := mul_le_mul_of_nonneg_right hj' hδ.le
      nlinarith
  have := hrun i (n + 1) key
  omega

/-- The `+ 1` is needed. With `δ = 1`, only sample `1` marked (so `n* = 1`), the arc
`[0.1, 1.9]` has every sample in it marked but is longer than `n* * δ = 1`. -/
theorem run_bound_needs_plus_one :
    ∃ (marked : ℤ → Prop) (s₁ s₂ : ℝ),
      (∀ i : ℤ, ∀ m : ℕ, (∀ j : ℕ, j < m → marked (i + j)) → m ≤ 1) ∧
      (∀ k : ℤ, s₁ ≤ k * 1 → k * 1 ≤ s₂ → marked k) ∧
      ¬ (s₂ - s₁ < (1 : ℕ) * (1 : ℝ)) := by
  refine ⟨fun k => k = 1, 0.1, 1.9, ?_, ?_, ?_⟩
  · intro i m hm
    by_contra hcon
    push Not at hcon
    have h0 := hm 0 (by omega)
    have h1 := hm 1 (by omega)
    simp at h0 h1
    omega
  · intro k h1 h2
    simp only [mul_one] at h1 h2
    have a : (0 : ℤ) < k := by
      have : (0 : ℝ) < k := by linarith
      exact_mod_cast this
    have b : k < 2 := by
      have : (k : ℝ) < 2 := by linarith
      exact_mod_cast this
    show k = 1
    omega
  · norm_num

/-- Step S10, composed with the geometry. `γ s` is a line of the cell at arc length `s`, `τ s` the cell's
template. Every clear arc of the line is shorter than `(n + 1) * δ`. -/
theorem raster_cell_bound {Pt FineCell CoarseCell : Type*} [PseudoMetricSpace Pt]
    (clear : Pt → Prop) (fine : Pt → FineCell) (coarse : Pt → CoarseCell)
    (W : Set FineCell) (Mask : Set CoarseCell) (d δ : ℝ) (n : ℕ) (hδ : 0 < δ)
    (γ τ : ℝ → Pt)
    -- S08: every cell holding a clear point is in `W`
    (hW : ∀ p, clear p → fine p ∈ W)
    -- S09: the mask holds every coarse cell with a point within `d` of a `W` cell
    (hMask : ∀ p q, fine q ∈ W → dist p q ≤ d → coarse p ∈ Mask)
    -- S06–S07: the template is within `d` of the line at equal arc length
    (hdisp : ∀ s, dist (τ s) (γ s) ≤ d)
    -- the program's `n*`: no run of marked template samples is longer than `n`
    (hrun : ∀ i : ℤ, ∀ m : ℕ, (∀ j : ℕ, j < m → coarse (τ (((i + j : ℤ) : ℝ) * δ)) ∈ Mask) → m ≤ n) :
    ∀ s₁ s₂ : ℝ, (∀ s, s₁ ≤ s → s ≤ s₂ → clear (γ s)) → s₂ - s₁ < (n + 1) * δ := by
  intro s₁ s₂ hclear
  refine run_bound (fun k : ℤ => coarse (τ ((k : ℝ) * δ)) ∈ Mask) hδ ?_ ?_
  · intro i m hm
    exact hrun i m (fun j hj => by simpa using hm j hj)
  · intro k h1 h2
    exact hMask _ _ (hW _ (hclear _ h1 h2)) (hdisp _)

end StraightLine
