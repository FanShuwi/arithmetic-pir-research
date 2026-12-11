import Mathlib.Data.Matrix.Basic
import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

open scoped BigOperators

namespace PIRIndicators

/-- Autocorrelation of a binary kernel on a finite elementary abelian 2-group.
The oddness hypothesis is its finite sum, in F₂, being one. -/
theorem convolution_self {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]
    (xor_self : ∀ x : G, x + x = 0)
    (f : G → ZMod 2) (odd : ∑ x, f x = 1) (s : G) :
    ∑ x, f x * f (x+s) = if s=0 then 1 else 0 := by
  by_cases hs : s=0
  · subst s
    have idem : ∀ u : ZMod 2, u*u=u := by decide
    simpa [idem] using odd
  · rw [if_neg hs]
    have twice : ∀ u : ZMod 2, u+u=0 := by decide
    apply Finset.sum_ninvolution (fun x : G => x+s)
    · intro x
      simp [add_assoc, xor_self, mul_comm, twice]
    · intro x _ h
      apply hs
      exact add_left_cancel (show x+s = x+0 by simpa using h)
    · simp
    · intro x
      simp [add_assoc, xor_self]

/-- The actual translation matrix has itself as a two-sided inverse in F₂. -/
theorem xor_matrix_square {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]
    (xor_self : ∀ x : G, x + x = 0)
    (f : G → ZMod 2) (odd : ∑ x, f x = 1) :
    (Matrix.of (fun i j : G => f (i+j))) *
    (Matrix.of (fun i j : G => f (i+j))) = 1 := by
  ext i j
  simp only [Matrix.mul_apply, Matrix.of_apply, Matrix.one_apply]
  have change : ∑ x, f (i+x) * f (x+j) = ∑ t, f t * f (t+(i+j)) := by
    apply Fintype.sum_equiv (Equiv.addLeft i)
    intro x
    have h : i+x+(i+j) = x+j := by
      calc
        i+x+(i+j) = (i+i)+(x+j) := by ac_rfl
        _ = x+j := by rw [xor_self, zero_add]
    simp [h]
  rw [change, convolution_self xor_self f odd]
  have iff0 : i+j=0 ↔ i=j := by
    constructor
    · intro h
      exact add_right_cancel (h.trans (xor_self j).symm)
    · rintro rfl
      exact xor_self _
  simp [iff0]

/-- The same result stated directly for a set of odd cardinality. -/
theorem odd_support_square {G : Type*} [AddCommGroup G] [Fintype G] [DecidableEq G]
    (xor_self : ∀ x : G, x+x=0) (S : Finset G) (hS : Odd S.card) :
    let f : G → ZMod 2 := fun x => if x ∈ S then 1 else 0
    (Matrix.of (fun i j : G => f (i+j))) * (Matrix.of (fun i j : G => f (i+j))) = 1 := by
  refine xor_matrix_square xor_self (fun x => if x ∈ S then 1 else 0) ?_
  obtain ⟨k, hk⟩ := hS
  have hsum : (∑ x : G, if x ∈ S then (1 : ZMod 2) else 0) = S.card := by
    rw [← Finset.sum_filter]
    simp
  rw [hsum, hk]
  push_cast
  have h2 : (2 : ZMod 2) = 0 := by decide
  simp [h2]

#print axioms odd_support_square
#print axioms convolution_self
#print axioms xor_matrix_square

end PIRIndicators
