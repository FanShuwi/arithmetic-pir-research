import Mathlib.Tactic.Ring
import Mathlib.Data.Fin.Basic
import Mathlib.Data.ZMod.Basic

namespace StructuralCut

/-- The seed coordinate for forbidden offset f is -1-f. This equivalence
is the actual cyclic wrap condition at any positive-step coordinate. -/
theorem wrap_iff {m : ℕ} (f c : ZMod m) :
    (-1 - f) + c = -1 ↔ c = f := by
  constructor
  · intro h
    calc
      c = f + (1 + ((-1 - f) + c)) := by ring
      _ = f := by rw [h]; ring
  · intro h
    rw [h]
    ring

/-- On the public list of r+1 cuts assign the r forbidden residues to
all but c0. Every honest coordinate is active for the full-one target. -/
theorem unique_valid {r : ℕ} (c0 c : Fin (r+1)) :
    (∀ k : Fin r, c0.succAbove k ≠ c) ↔ c = c0 := by
  constructor
  · intro h
    by_contra ne
    obtain ⟨k, hk⟩ := Fin.exists_succAbove_eq ne
    exact (h k) hk
  · intro h
    rw [h]
    exact Fin.succAbove_ne c0

#print axioms wrap_iff
#print axioms unique_valid

end StructuralCut
