import Mathlib.Algebra.Ring.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

namespace PairedGate

/-- Two common tag positions can localize a child contribution to either end.
When the gate is nonzero off target, both local addresses (hence both rows
and both tags) must be unchanged. No division by a scale is needed. -/
theorem tag_split {R : Type*} [Ring R]
    (hit l r chosen : Bool) (g a b : R)
    (moves : hit = true → l = chosen ∧ r = !chosen)
    (idle : hit = false → (g = 0 ∨ (l = r ∧ a = b))) :
    ((if l = chosen then g*a else 0) - (if r = chosen then g*b else 0),
       (if r = chosen then 0 else g*b) - (if l = chosen then 0 else g*a))
      = (if hit then g*a else 0, if hit then g*b else 0) := by
  cases hit with
  | false =>
    rcases idle rfl with h | ⟨h,k⟩
    · simp [h]
    · simp [h,k]
  | true =>
    rcases moves rfl with ⟨hl,hr⟩
    subst l
    subst r
    cases chosen <;> simp

#print axioms tag_split
end PairedGate
