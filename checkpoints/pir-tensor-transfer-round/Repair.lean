import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Ring

/-!
Dyadic packet counts in REPAIR §2. At a fixed database, view, ordinary tape
and opposite proposal counts are natural numbers. Fixing the entire own
package in the replay affects only whether one's own guess hit.
-/
open Finset
namespace StreamRepair
variable {T U W : Type} [Fintype U] [Fintype W] [DecidableEq W]
variable (D M : ℕ) (K : T → W → ℕ) (env : W → ℕ) (w₀ : W)

def base (w : W) : ℕ :=
  (D - 1) * env w + if w = w₀ then D * M - (D - 1) * ∑ v, env v else 0

def repair (i : T) (w : W) : ℕ :=
  base D M env w₀ w - (D - 1) * K i w

theorem base_mass (hcap : (D - 1) * ∑ v, env v ≤ D * M) :
    ∑ w, base D M env w₀ w = D * M := by
  simp only [base, sum_add_distrib, ← mul_sum]
  simp [Nat.add_sub_of_le hcap]

theorem blend (hdom : ∀ i w, K i w ≤ env w) (i : T) (w : W) :
    (D - 1) * K i w + repair D M K env w₀ i w = base D M env w₀ w := by
  apply Nat.add_sub_of_le
  exact (Nat.mul_le_mul_left _ (hdom i w)).trans (Nat.le_add_right _ _)

theorem repair_mass (hD : 1 ≤ D)
    (hcap : (D - 1) * ∑ v, env v ≤ D * M)
    (hdom : ∀ i w, K i w ≤ env w)
    (hm : ∀ i, ∑ w, K i w = M) (i : T) :
    ∑ w, repair D M K env w₀ i w = M := by
  have h := sum_congr (s₁ := univ) (s₂ := univ) rfl (fun w _ => blend D M K env w₀ hdom i w)
  rw [sum_add_distrib, ← mul_sum, hm, base_mass D M env w₀ hcap] at h
  apply Nat.add_left_cancel (n := (D-1) * M)
  rw [h, Nat.sub_mul, one_mul, Nat.sub_add_cancel (Nat.le_mul_of_pos_left M hD)]

variable [DecidableEq U]
/-- Conditional incoming law. Units are counts with common denominator D*M
for one fixed opposite guess. The sum over opposite guesses then has
denominator D*D*M. In particular use a default also on two simultaneous hits. -/
def seen (code : T → U) (own : U) (i : T) (w : W) (other : U) : ℕ :=
  if own = code i then base D M env w₀ w
  else if other = code i then D * repair D M K env w₀ i w else D * K i w

theorem one_view (card : Fintype.card U = D) (hdom : ∀ i w, K i w ≤ env w)
    (code : T → U) (own : U) (i : T) (w : W) :
    ∑ other, seen D M K env w₀ code own i w other = D * base D M env w₀ w := by
  by_cases eq : own = code i
  · simp [seen, eq, card]
  · rw [← add_sum_erase _ _ (mem_univ (code i))]
    have h :
        ∑ other ∈ univ.erase (code i), seen D M K env w₀ code own i w other =
        (D-1) * (D * K i w) := by
      refine (sum_congr rfl (g := fun _ => D * K i w) ?_).trans ?_
      · intro y hy
        simp [seen, eq, (mem_erase.mp hy).1]
      · simp [card_erase_of_mem (mem_univ (code i)), card]
    rw [h]
    simp only [seen, if_neg eq, ite_true]
    rw [← blend D M K env w₀ hdom i w]
    ring

theorem exact_privacy (card : Fintype.card U = D) (hdom : ∀ i w, K i w ≤ env w)
    (code : T → U) (own : U) (i j : T) (w : W) :
    ∑ t, seen D M K env w₀ code own i w t =
        ∑ t, seen D M K env w₀ code own j w t := by
  exact (one_view D M K env w₀ card hdom code own i w).trans
    (one_view D M K env w₀ card hdom code own j w).symm

end StreamRepair

#print axioms StreamRepair.base_mass
#print axioms StreamRepair.repair_mass
#print axioms StreamRepair.exact_privacy
