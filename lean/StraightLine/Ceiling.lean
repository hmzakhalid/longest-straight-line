import Mathlib

/-!
# Step S13: branch and bound gives a valid ceiling

`src/bnb.py` (`run`) and `src/bnb_exact.py` (`main`) start from cells covering all parameters. At each
level a cell is dropped when its bound is below the bar; otherwise it is split into children that
cover it. The ceiling reported is the largest bound among the cells that survive the last level.

The bar may differ from level to level (the exact stage raises it). Each level's bar only needs to be
at most the ceiling; it does not need to be the length of a certified line.
-/

namespace StraightLine

/-- `arc θ s₁ s₂` says line `θ` is clear on `[s₁, s₂]`. `level ℓ` is the set of cells evaluated at
level `ℓ` and `U ℓ c` the bound computed for cell `c` there. -/
theorem ceiling {Θ Cell : Type*} (arc : Θ → ℝ → ℝ → Prop) (mem : Cell → Set Θ)
    (level : ℕ → Set Cell) (U : ℕ → Cell → ℝ) (bar : ℕ → ℝ) (N : ℕ) (Umax : ℝ)
    -- every line lies in some first-level cell
    (cover : ∀ θ, ∃ c ∈ level 0, θ ∈ mem c)
    -- every bound is sound for every clear arc of every line in its cell
    (sound : ∀ ℓ, ∀ c ∈ level ℓ, ∀ θ ∈ mem c, ∀ s₁ s₂, arc θ s₁ s₂ → s₂ - s₁ ≤ U ℓ c)
    -- a cell that is kept (bound at least the bar) is covered by its children at the next level
    (split : ∀ ℓ < N, ∀ c ∈ level ℓ, bar ℓ ≤ U ℓ c → ∀ θ ∈ mem c, ∃ c' ∈ level (ℓ + 1), θ ∈ mem c')
    -- the ceiling is at least every bound kept at the last level...
    (final : ∀ c ∈ level N, bar N ≤ U N c → U N c ≤ Umax)
    -- ...and at least every bar
    (hbar : ∀ ℓ ≤ N, bar ℓ ≤ Umax) :
    ∀ θ s₁ s₂, arc θ s₁ s₂ → s₂ - s₁ ≤ Umax := by
  intro θ s₁ s₂ harc
  -- at every level ℓ ≤ N: either the arc is already below the ceiling, or θ is in a kept cell
  have key : ∀ ℓ ≤ N, s₂ - s₁ ≤ Umax ∨ ∃ c ∈ level ℓ, θ ∈ mem c ∧ bar ℓ ≤ U ℓ c := by
    intro ℓ
    induction ℓ with
    | zero =>
      intro _
      obtain ⟨c, hc, hθ⟩ := cover θ
      by_cases h : bar 0 ≤ U 0 c
      · exact Or.inr ⟨c, hc, hθ, h⟩
      · push Not at h
        have := sound 0 c hc θ hθ s₁ s₂ harc
        left; linarith [hbar 0 (Nat.zero_le N)]
    | succ k ih =>
      intro hk
      rcases ih (by omega) with h | ⟨c, hc, hθ, hkeep⟩
      · exact Or.inl h
      obtain ⟨c', hc', hθ'⟩ := split k (by omega) c hc hkeep θ hθ
      by_cases h : bar (k + 1) ≤ U (k + 1) c'
      · exact Or.inr ⟨c', hc', hθ', h⟩
      · push Not at h
        have := sound (k + 1) c' hc' θ hθ' s₁ s₂ harc
        left; linarith [hbar (k + 1) hk]
  rcases key N le_rfl with h | ⟨c, hc, hθ, hkeep⟩
  · exact h
  · exact (sound N c hc θ hθ s₁ s₂ harc).trans (final c hc hkeep)

end StraightLine
