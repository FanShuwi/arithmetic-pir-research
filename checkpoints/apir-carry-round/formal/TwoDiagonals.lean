import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

namespace TwoDiagonals

/-- At two adjacent physical targets, eliminate the common off-target phase.
The two right-hand sides may be zero or two different prescribed values. -/
theorem mixed_entry {K : Type*} [Field K]
    (l l' r r' z z' t t' : K) (hn : z' ≠ 0)
    (h : l + z * r = t) (h' : l' + z' * r' = t') :
    l * r' - (z / z') * r * l' = t * r' - (z / z') * r * t' := by
  rw [← h, ← h']
  field_simp
  ring

#print axioms mixed_entry

end TwoDiagonals
