import Std

namespace MiddleBoundary

inductive Word where
  | nil : Word
  | snoc : Word → Bool → Word

def zeros : Word → Nat
  | .nil => 0
  | .snoc w true => zeros w
  | .snoc w false => zeros w + 1

-- Match each new one with an unused earlier zero when possible.
def pairs : Word → Nat
  | .nil => 0
  | .snoc w false => pairs w
  | .snoc w true => if pairs w < zeros w then pairs w + 1 else pairs w

-- Distance to a word with t trailing zeros and all earlier bits set to one.
-- If t exceeds the word length, this is the all-zero center.
def cost : Word → Nat → Nat
  | .nil, _ => 0
  | .snoc w b, 0 => zeros (.snoc w b)
  | .snoc w true, t+1 => cost w t + 1
  | .snoc w false, t+1 => cost w t

theorem pairs_le_zeros (w : Word) : pairs w ≤ zeros w := by
  induction w with
  | nil => decide
  | snoc w b ih =>
    cases b with
    | false => simp only [pairs, zeros]; omega
    | true =>
      simp only [pairs, zeros]
      split <;> omega

theorem exact_distance (w : Word) :
    (∀ t, pairs w ≤ cost w t) ∧ ∃ t, cost w t = pairs w := by
  induction w with
  | nil => exact ⟨fun _ => Nat.le_refl _, 0, rfl⟩
  | snoc w b ih =>
    obtain ⟨lower, t, ht⟩ := ih
    have cap := pairs_le_zeros w
    cases b with
    | false =>
      constructor
      · intro t'
        cases t' with
        | zero => simp only [pairs, cost, zeros]; omega
        | succ j => exact lower j
      · exact ⟨t+1, ht⟩
    | true =>
      by_cases h : pairs w < zeros w
      · constructor
        · intro t'
          cases t' with
          | zero => simp only [pairs, cost, zeros, if_pos h]; omega
          | succ j =>
            have hj := lower j
            simp only [pairs, cost, if_pos h]
            omega
        · exact ⟨t+1, by simp only [cost, pairs, if_pos h, ht]⟩
      · constructor
        · intro t'
          cases t' with
          | zero => simpa only [cost, zeros, pairs, if_neg h] using cap
          | succ j =>
            have hj := lower j
            simp only [pairs, cost, if_neg h]
            omega
        · exact ⟨0, by simp only [cost, zeros, pairs, if_neg h]; omega⟩

theorem boundary_iff_ball (w : Word) (r : Nat) :
    pairs w ≤ r ↔ ∃ t, cost w t ≤ r := by
  obtain ⟨h, t, ht⟩ := exact_distance w
  constructor
  · intro hr
    exact ⟨t, by omega⟩
  · rintro ⟨j, hj⟩
    exact Nat.le_trans (h j) hj

#print axioms exact_distance
#print axioms boundary_iff_ball

end MiddleBoundary
