import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Field.Basic
import Mathlib.Tactic.Ring

namespace PrivatePair
open scoped BigOperators
variable {F X A B : Type*} [Field F] [Fintype A] [Fintype B] [DecidableEq X]

def unitRow (i z : X) : F := if z = i then 1 else 0

/-- A target that can be selected only after restricting to an unknown flat
still belongs to a query-local bank. Products of the original bank rows with
the basis of *all* allowed indicators form this bank. The indicator and the
restriction can depend on the target and on data unavailable to the endpoint. -/
theorem globalize (i : X) (flat : X → Prop) [DecidablePred flat] (hi : flat i)
    (rows : A → X → F) (masks : B → X → F) (c : A → F) (d : B → F)
    (fit : ∀ z, flat z → (∑ s : A, c s * rows s z) = unitRow i z)
    (maskFit : ∀ z, (∑ t : B, d t * masks t z) = if flat z then 1 else 0)
    (z : X) :
    (∑ s : A, ∑ t : B, (c s * d t) * (rows s z * masks t z)) = unitRow i z := by
  classical
  calc
    _ = (∑ s : A, c s * rows s z) * (∑ t : B, d t * masks t z) := by
      rw [Finset.sum_mul]
      apply Finset.sum_congr rfl
      intro s _
      rw [Finset.mul_sum]
      exact Finset.sum_congr rfl (fun t _ => by ring)
    _ = unitRow i z := by
      rw [maskFit]
      by_cases hz : flat z
      · simp [hz, fit z hz]
      · have hzi : z ≠ i := fun h => hz (h ▸ hi)
        simp [hz, unitRow, hzi]

#print axioms globalize
end PrivatePair
