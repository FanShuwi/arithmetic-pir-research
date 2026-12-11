import Mathlib.LinearAlgebra.TensorProduct.Basic
import Mathlib.Tactic.Abel
import Mathlib.Algebra.BigOperators.Ring.Finset

open scoped TensorProduct
namespace PairGlue

variable {R E F M Q : Type*} [CommRing R]
  [AddCommGroup E] [Module R E] [AddCommGroup F] [Module R F]
  [AddCommGroup M] [Module R M] [AddCommGroup Q] [Module R Q]

/-- A field is not required to remove the two same-role tensors. -/
theorem mixed_remainder (u v : E) (s t : F) :
    ((u + v) ⊗ₜ[R] (s + t)) - (u ⊗ₜ[R] s + v ⊗ₜ[R] t)
      = u ⊗ₜ[R] t + v ⊗ₜ[R] s := by
  simp only [TensorProduct.add_tmul, TensorProduct.tmul_add]
  abel

/-- D is the old-bank lattice. S is the interior lattice. The projection only
needs a kernel characterization ON the interior. Actual added rows span B.
The SAME integer combination must clear the outside and match the projection. -/
theorem simultaneous (S D B : Submodule R M)
    (p : S →ₗ[R] Q) (hD : D ≤ S)
    (hker : ∀ x : S, p x = 0 ↔ (x : M) ∈ D) (x : M) (hx : x ∈ S) :
    x ∈ D ⊔ B ↔ ∃ w : S, (w : M) ∈ B ∧ p w = p ⟨x, hx⟩ := by
  constructor
  · intro h
    rcases Submodule.mem_sup.mp h with ⟨u, hu, w, hw, heq⟩
    let uS : S := ⟨u, hD hu⟩
    have hz : p uS = 0 := (hker uS).mpr hu
    have sw : w ∈ S := by
      have eq : w = x-u := by rw [←heq]; abel
      rw [eq]
      exact S.sub_mem hx (hD hu)
    let wS : S := ⟨w, sw⟩
    refine ⟨wS, hw, ?_⟩
    have eq : uS + wS = (⟨x, hx⟩ : S) := Subtype.ext heq
    rw [← eq, map_add, hz, zero_add]
  · rintro ⟨w, hw, hp⟩
    have diff : x - (w : M) ∈ D :=
      (hker ((⟨x, hx⟩ : S) - w)).mp (by rw [map_sub, hp, sub_self])
    apply Submodule.mem_sup.mpr
    exact ⟨x-w, diff, w, hw, sub_add_cancel x w⟩

section RankOne
open scoped BigOperators
variable {I J K : Type*} [Fintype I] [Fintype J] [CommSemiring K]

/-- A rank-one adversarial database kills every dense response with columns
orthogonal to a. The unrestricted second-axis weights may differ by column. -/
theorem cold_columns (A : I → J → K) (a : I → K) (b : J → K)
    (h : ∀ j, (∑ i, A i j * a i) = 0) :
    (∑ j, ∑ i, (A i j * a i) * b j) = 0 := by
  simp_rw [← Finset.sum_mul, h, zero_mul, Finset.sum_const_zero]

/-- The other physical server may instead restrict only the second axis. -/
theorem cold_rows (A : I → J → K) (a : I → K) (b : J → K)
    (h : ∀ i, (∑ j, A i j * b j) = 0) :
    (∑ i, ∑ j, (A i j * b j) * a i) = 0 := by
  simp_rw [← Finset.sum_mul, h, zero_mul, Finset.sum_const_zero]

end RankOne
end PairGlue

#print axioms PairGlue.mixed_remainder
#print axioms PairGlue.simultaneous

#print axioms PairGlue.cold_columns
#print axioms PairGlue.cold_rows
