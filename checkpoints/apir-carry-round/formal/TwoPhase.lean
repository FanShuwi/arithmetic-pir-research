import Mathlib.Algebra.Field.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Algebra.BigOperators.GroupWithZero.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Finset.Card

namespace TwoPhase
open scoped BigOperators

variable {I K : Type*} [Fintype I] [DecidableEq I] [Field K]

/-- The local binary contrast kills the selected weight on this axis. -/
def contrast (g : Bool → K) : Bool → K
  | false => g true
  | true => -(g false)

theorem contrast_zero (g : Bool → K) :
    (∑ b : Bool, contrast g b * g b) = 0 := by
  simp [Fintype.sum_bool, contrast, mul_comm]

/-- Every point is a word on the true two-symbol-per-axis grid. -/
def tensor (u : I → Bool → K) (x : I → Bool) : K := ∏ i, u i (x i)

def test (u : I → Bool → K) (f : (I → Bool) → K) : K :=
  ∑ x : I → Bool, tensor u x * f x

theorem factor (u v : I → Bool → K) :
    test u (tensor v) = ∏ i, ∑ b : Bool, u i b * v i b := by
  classical
  unfold test tensor
  simp only [← Finset.prod_mul_distrib, Fintype.prod_sum]

/-- On A take the contrast for the left weight; elsewhere for the right. -/
def bank (A : Finset I) (l r : I → Bool → K) (i : I) : Bool → K :=
  if i ∈ A then contrast (l i) else contrast (r i)

/-- Multiply an arbitrary separable weight by arbitrary single-axis factors on S. -/
def term (u v : I → Bool → K) (S : Finset I) (i : I) (b : Bool) : K :=
  u i b * (if i ∈ S then v i b else 1)

omit [Fintype I] [DecidableEq I] in
theorem missing {A S : Finset I} (h : S.card < A.card) :
    ∃ j ∈ A, j ∉ S := by
  by_contra! hh
  exact (Nat.not_le_of_lt h) (Finset.card_le_card hh)

theorem left_zero (A S : Finset I) (l r v : I → Bool → K)
    (h : S.card < A.card) :
    test (bank A l r) (tensor (term l v S)) = 0 := by
  obtain ⟨j, hj, hjs⟩ := missing h
  rw [factor]
  apply Finset.prod_eq_zero (Finset.mem_univ j)
  simpa [bank, term, hj, hjs] using contrast_zero (l j)

theorem right_zero (A S : Finset I) (l r v : I → Bool → K)
    (h : S.card < Aᶜ.card) :
    test (bank A l r) (tensor (term r v S)) = 0 := by
  obtain ⟨j, hj, hjs⟩ := missing h
  have hj' : j ∉ A := Finset.mem_compl.mp hj
  rw [factor]
  apply Finset.prod_eq_zero (Finset.mem_univ j)
  simpa [bank, term, hj', hjs] using contrast_zero (r j)

theorem spike (A : Finset I) (l r : I → Bool → K)
    (hl : ∀ i ∈ A, l i true ≠ 0) (hr : ∀ i ∉ A, r i true ≠ 0) :
    test (bank A l r) (fun x => if x = (fun _ => false) then 1 else 0) ≠ 0 := by
  classical
  simp only [test, mul_ite, mul_one, mul_zero, Finset.sum_ite_eq', Finset.mem_univ,
    if_true]
  apply Finset.prod_ne_zero_iff.mpr
  intro i _
  by_cases hi : i ∈ A
  · simpa [bank, hi, contrast] using hl i hi
  · simpa [bank, hi, contrast] using hr i hi

theorem sum_linearity {J : Type*} [Fintype J] (u : I → Bool → K)
    (w : J → K) (f : J → (I → Bool) → K) :
    test u (fun x => ∑ j, w j * f j x) = ∑ j, w j * test u (f j) := by
  classical
  simp only [test, Finset.mul_sum]
  rw [Finset.sum_comm]
  simp only [mul_left_comm]


theorem add_linearity (u : I → Bool → K) (f g : (I → Bool) → K) :
    test u (fun x => f x + g x) = test u f + test u g := by
  unfold test
  simp only [mul_add, Finset.sum_add_distrib]

/-- A spike cannot be the sum of two weighted low-support polynomial banks.
    Each individual term may contain different one-variable factors and
    each bank may have its own coefficients and supports. -/
theorem no_two_weight_spike {J₁ J₂ : Type*} [Fintype J₁] [Fintype J₂]
    (A : Finset I) (l r : I → Bool → K)
    (hl : ∀ i ∈ A, l i true ≠ 0) (hr : ∀ i ∉ A, r i true ≠ 0)
    (S₁ : J₁ → Finset I) (S₂ : J₂ → Finset I)
    (small₁ : ∀ j, (S₁ j).card < A.card)
    (small₂ : ∀ j, (S₂ j).card < Aᶜ.card)
    (v₁ : J₁ → I → Bool → K) (v₂ : J₂ → I → Bool → K)
    (c₁ : J₁ → K) (c₂ : J₂ → K) :
    ¬ (∀ x : I → Bool, (if x = (fun _ => false) then (1 : K) else 0) =
      (∑ j, c₁ j * tensor (term l (v₁ j) (S₁ j)) x) +
      (∑ j, c₂ j * tensor (term r (v₂ j) (S₂ j)) x)) := by
  intro he
  have eqn := congrArg (test (bank A l r)) (funext he)
  rw [add_linearity, sum_linearity, sum_linearity] at eqn
  have zl := fun j => left_zero A (S₁ j) l r (v₁ j) (small₁ j)
  have zr := fun j => right_zero A (S₂ j) l r (v₂ j) (small₂ j)
  simp only [zl, zr, mul_zero, Finset.sum_const_zero, add_zero] at eqn
  exact spike A l r hl hr eqn

#print axioms no_two_weight_spike

#print axioms contrast_zero
#print axioms factor
#print axioms left_zero
#print axioms right_zero
#print axioms spike
#print axioms sum_linearity

end TwoPhase
