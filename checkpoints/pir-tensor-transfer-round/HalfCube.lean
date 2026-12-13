import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Group.Basic
import Mathlib.Tactic.Group

/- Binary labels are Bool-valued corner coordinates. A payload not using
one flip coordinate has equal sums on even and odd corners, for EVERY
commutative group, not only exponent two. The state identities below
also cover a left action by noncommuting permutations. -/
namespace HalfCube

variable {I : Type*} [DecidableEq I]
def flipAt (i : I) (x : I → Bool) : I → Bool :=
  fun j => if i = j then !(x j) else x j

def flipEquiv (i : I) : Equiv (I → Bool) (I → Bool) where
  toFun := flipAt i
  invFun := flipAt i
  left_inv := by intro x; funext j; by_cases h : i = j <;> simp [flipAt,h]
  right_inv := by intro x; funext j; by_cases h : i = j <;> simp [flipAt,h]

omit [DecidableEq I] in
theorem same_value {G : Type*} (even : I → Bool) (f : I → G) (τ : Equiv I I)
    (h : ∀ x, even (τ x) = !(even x)) (fixed : ∀ x, f (τ x) = f x) (x : I)
    [Zero G] :
    (if even x then f x else 0) = (if even (τ x) then 0 else f (τ x)) := by
  rw [h,fixed]
  cases even x <;> rfl

theorem half_sums [Fintype (I → Bool)] {G : Type*} [AddCommGroup G]
    (i : I) (even : (I → Bool) → Bool) (f : (I → Bool) → G)
    (h : ∀ x, even (flipAt i x) = !(even x)) (fixed : ∀ x, f (flipAt i x) = f x) :
    (∑ x, if even x then f x else 0) = ∑ x, if even x then 0 else f x := by
  apply Fintype.sum_equiv (flipEquiv i)
  exact fun x => same_value even f (flipEquiv i) h fixed x

variable {Γ : Type*} [Group Γ]

/- With the new motion a*b, the seed at the b end really is a
conjugate, not necessarily a*r. -/
theorem row_seed (a b r : Γ) : b * ((b⁻¹ * a * b) * r) = (a * b) * r := by group
theorem col_seed (a b r : Γ) : a * (b * r) = (a * b) * r := by group

/- In the quotient by the next filtration level, the two old
differences coincide, and their common element commutes with b. -/
theorem merge (a b c d : Γ) (same : a * b⁻¹ = c * d⁻¹)
    (central : (a * b⁻¹) * b = b * (a * b⁻¹)) :
    a * d = b * c := by
  calc
    a * d = (a * b⁻¹) * b * d := by group
    _ = b * (a * b⁻¹) * d := by rw [central]
    _ = b * (c * d⁻¹) * d := by rw [same]
    _ = b * c := by group

#check half_sums
#check row_seed
#check col_seed
#print axioms half_sums
#print axioms merge
end HalfCube
