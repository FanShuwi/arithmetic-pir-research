import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators

open scoped BigOperators
namespace AffineDirections

/-- Any system of sitewise constants along an alternating cycle kills the
difference between the two projected target demands after summation. -/
theorem cycleObstruction {I A : Type*} [Fintype I] [AddCommMonoid A]
    (p : I ≃ I) (L R : I → A) (u v : A)
    (hs : ∀ x, L x + R x = u) (ht : ∀ x, L (p x) + R x = v) :
    Fintype.card I • u = Fintype.card I • v := by
  classical
  calc
    Fintype.card I • u = ∑ _ : I, u := by simp
    _ = ∑ x, (L x + R x) := by simp_rw [hs]
    _ = (∑ x, L x) + (∑ x, R x) := Finset.sum_add_distrib
    _ = (∑ x, L (p x)) + (∑ x, R x) := by rw [Equiv.sum_comp]
    _ = ∑ x, (L (p x) + R x) := Finset.sum_add_distrib.symm
    _ = ∑ _ : I, v := by simp_rw [ht]
    _ = Fintype.card I • v := by simp

#print axioms cycleObstruction
end AffineDirections
