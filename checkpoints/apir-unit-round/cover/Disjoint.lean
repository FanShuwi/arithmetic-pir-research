import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.Group.Finset.Sigma

open Finset
open scoped BigOperators

namespace DyadicUnit

variable {ι : Type*} [DecidableEq ι]

def sign (s : Finset ι) : ℤ := (-1 : ℤ) ^ s.card

theorem sumSign (s : Finset ι) :
    ∑ t ∈ s.powerset, sign t = if s = ∅ then 1 else 0 := by
  classical
  have h := Finset.prod_add_one (f := fun _ : ι => (-1 : ℤ)) s
  by_cases hs : s = ∅
  · subst s
    simp [sign]
  · have hn := Finset.nonempty_iff_ne_empty.mpr hs
    simpa [hs, sign, hn, Finset.prod_const] using h.symm

def Down (f : Finset (Finset ι)) := ∀ ⦃e⦄, e ∈ f → ∀ ⦃t⦄, t ⊆ e → t ∈ f

theorem downSum (f : Finset (Finset ι)) (hf : Down f)
    (e : Finset ι) (he : e ∈ f) :
    (∑ t ∈ f, if t ⊆ e then sign t else 0) = if e = ∅ then 1 else 0 := by
  classical
  have h : f.filter (· ⊆ e) = e.powerset := by
    ext t
    simp only [Finset.mem_filter, Finset.mem_powerset]
    exact ⟨And.right, fun ht => ⟨hf he ht, ht⟩⟩
  rw [← Finset.sum_filter, h, sumSign]

/-- The entrywise integral zeta/sign/zeta factorization, on any down-set. -/
theorem disjointFactor (f : Finset (Finset ι)) (hf : Down f)
    (r s : Finset ι) (hr : r ∈ f) :
    (∑ t ∈ f, if t ⊆ r ∧ t ⊆ s then sign t else 0)
      = if Disjoint r s then 1 else 0 := by
  classical
  simpa only [Finset.subset_inter_iff, Finset.disjoint_iff_inter_eq_empty]
    using (downSum f hf (r ∩ s) (hf hr Finset.inter_subset_left))

def coefficient (f : Finset (Finset ι)) (s : Finset ι) : ℤ :=
  ∑ e ∈ f, if s ⊆ e then sign s * sign e else 0

/-- The specific integer inverse column used to retain only the top coefficient. -/
theorem isolateTop (f : Finset (Finset ι)) (hf : Down f)
    (r : Finset ι) (hr : r ∈ f) :
    (∑ s ∈ f, if Disjoint s r then coefficient f s else 0)
      = if r = ∅ then 1 else 0 := by
  classical
  calc
    _ = ∑ s ∈ f, ∑ e ∈ f, (if s ⊆ e \ r then sign s else 0) * sign e := by
      apply Finset.sum_congr rfl
      intro s _
      by_cases h : Disjoint s r <;> simp [h, coefficient, Finset.subset_sdiff, ite_mul]
    _ = ∑ e ∈ f, ∑ s ∈ f, (if s ⊆ e \ r then sign s else 0) * sign e :=
      Finset.sum_comm
    _ = ∑ e ∈ f, if e ⊆ r then sign e else 0 := by
      apply Finset.sum_congr rfl
      intro e he
      rw [← Finset.sum_mul, downSum f hf (e \ r) (hf he Finset.sdiff_subset)]
      simp [Finset.sdiff_eq_empty_iff_subset, ite_mul]
    _ = _ := downSum f hf r hr

end DyadicUnit

#print axioms DyadicUnit.disjointFactor
#print axioms DyadicUnit.isolateTop
