import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Fintype.Pi
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-!
Common trial lemma for WEIGHTS §5, with k-1 early roles indexed by J.
The remaining role chooses t and uses the product of the signs in its column.
The test uses the full signed sum over a uniformly random table.
-/
open Finset
namespace JointDraw
variable {J T : Type} [Fintype J] [Fintype T] [DecidableEq J] [DecidableEq T]

abbrev Mask (J T : Type) := J × T → Bool
def sgn (b : Bool) : ℤ := if b then -1 else 1

@[simp] lemma flip (b : Bool) : sgn (!b) = -sgn b := by cases b <;> simp [sgn]
@[simp] lemma two (b : Bool) : sgn b * sgn b = 1 := by cases b <;> simp [sgn]

def char (f : J → T) (t : T) (m : Mask J T) :=
  ∏ j : J, (sgn (m (j,f j)) * sgn (m (j,t)))

def sw (x : J × T) (m : Mask J T) : Mask J T :=
   fun y => if y = x then !(m y) else m y

omit [Fintype T] in
lemma anti (f : J → T) (t : T) (j : J) (h : f j ≠ t) (m : Mask J T) :
    char f t (sw (j, f j) m) = - char f t m := by
  unfold char
  rw [← mul_prod_erase _ _ (mem_univ j), ← mul_prod_erase _ (fun j => sgn (m (j,f j)) * sgn (m (j,t))) (mem_univ j)]
  have e : (∏ l ∈ univ.erase j,
         sgn (sw (j,f j) m (l, f l)) * sgn (sw (j,f j) m (l, t))) =
         ∏ l ∈ univ.erase j, sgn (m (l, f l)) * sgn (m (l, t)) := by
    refine prod_congr rfl ?_
    intro l hl
    simp [sw, (mem_erase.mp hl).1]
  rw [e]
  simp [sw, Ne.symm h]

theorem align (f : J → T) (t : T) :
    (∑ m : Mask J T, char f t m) =
      if f = (fun _ => t) then (Fintype.card (Mask J T) : ℤ) else 0 := by
  split
  · rename_i h
    subst f
    simp [char]
  · rename_i h
    have e : ∃ j, f j ≠ t := by
      by_contra h'
      exact h (funext (fun j => by_contra (fun hj => h' ⟨j,hj⟩)))
    obtain ⟨j,hj⟩ := e
    let a := (j, f j)
    have twice (m : Mask J T) : sw a (sw a m) = m := by
      funext y
      by_cases hy : y=a <;> simp [sw, hy]
    let pi : Equiv.Perm (Mask J T) := ⟨sw a, sw a, twice, twice⟩
    have ht : ∑ m : Mask J T, char f t m = ∑ m : Mask J T, -char f t m := by
      symm
      refine Fintype.sum_equiv pi _ _ ?_
      exact fun m => (anti f t j hj m).symm
    rw [sum_neg_distrib] at ht
    omega

/-- Arbitrary signed contributions, including nonuniform selection counts. -/
theorem select (F : (J → T) → T → ℤ) (t : T) :
    (∑ m : Mask J T, ∑ f : J → T, char f t m * F f t) =
      (Fintype.card (Mask J T) : ℤ) * F (fun _ => t) t := by
  rw [sum_comm]
  simp_rw [← sum_mul, align, ite_mul, zero_mul]
  simp

#print axioms align
#print axioms select
end JointDraw
