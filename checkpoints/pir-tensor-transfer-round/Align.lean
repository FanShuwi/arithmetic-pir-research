import Mathlib.Algebra.Order.BigOperators.Ring.Finset
import Mathlib.Tactic.Abel

/-! Algebraic part of PAIRING. The counts are in the actual seed group.
An arbitrary array A of counts includes all Boolean edge domains. -/
namespace Pairing
open Finset
variable {G I : Type*} [AddCommGroup G] [Fintype G] [Fintype I]
         (v : I → G) (A : G → I → ℕ)

def leftDegree (p : G) : ℕ := ∑ x, A (p - v x) x

omit [Fintype I] in
theorem at_one_pair (x y : I) :
    (∑ r : G, A (r + v y) x * A (r + v x) y) =
    ∑ p : G, A (p - v x) x * A (p - v y) y := by
  apply Fintype.sum_equiv (Equiv.addRight (v x + v y))
  intro r
  have eq₁ : Equiv.addRight (v x + v y) r - v x = r + v y := by
    change r + (v x + v y) - v x = _
    abel
  have eq₂ : Equiv.addRight (v x + v y) r - v y = r + v x := by
    change r + (v x + v y) - v y = _
    abel
  rw [eq₁, eq₂]

theorem paired_sum :
    (∑ x, ∑ y, ∑ r : G, A (r + v y) x * A (r + v x) y) =
    ∑ p : G, (leftDegree v A p)^2 := by
  simp_rw [at_one_pair v A]
  simp only [leftDegree, pow_two, Finset.sum_mul, Finset.mul_sum]
  rw [Finset.sum_comm (s := (Finset.univ : Finset G))]
  apply Finset.sum_congr rfl
  intro x _
  rw [Finset.sum_comm]
  simp only [Nat.mul_comm]

theorem sum_degree :
    (∑ p, leftDegree v A p) = ∑ x, ∑ r, A r x := by
  unfold leftDegree
  rw [Finset.sum_comm]
  apply Finset.sum_congr rfl
  intro x _
  apply Fintype.sum_equiv (Equiv.addRight (-v x))
  intro p
  simp only [sub_eq_add_neg]
  rfl

theorem mass_square :
    (∑ x, ∑ r : G, A r x)^2 ≤
       Fintype.card G * (∑ x, ∑ y, ∑ r : G, A (r + v y) x * A (r + v x) y) := by
  rw [paired_sum, ←sum_degree v A]
  simpa using Finset.sum_mul_sq_le_sq_mul_sq (Finset.univ : Finset G)
    (fun _ => 1) (leftDegree v A)

theorem diagonal [AddCommGroup I] (F : I → I → ℕ) :
    (∑ x, ∑ d, F x (x+d)) = ∑ x, ∑ y, F x y := by
  apply Finset.sum_congr rfl
  intro x _
  exact Fintype.sum_equiv (Equiv.addLeft x) _ _ (fun u => rfl)

#check mass_square
#check diagonal
#print axioms mass_square
#print axioms diagonal
end Pairing
