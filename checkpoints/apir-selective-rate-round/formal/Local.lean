import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Tactic.Ring

/-!
Scaled identities over the integers, arbitrary number of tensor factors.
Only the four-letter local identities use finite decisions.
-/
namespace PrivateTriangle

open Finset

abbrev Letter := Fin 4
abbrev Role := Fin 3

def third (i x y : Letter) := i ^^^ x ^^^ y

def addr (i x y : Letter) (s : Role) : Letter :=
  if s = 0 then x else if s = 1 then y else third i x y

def coeff (i x y : Letter) (s : Role) : ℤ :=
  if x = y then if s = 2 then 1 else 0
  else if i = x then if s = 0 then -1 else 1
  else if i = y then if s = 1 then -1 else 1
  else if s = 2 then -1 else 1

def row (s : Role) (x w : Letter) : ℤ :=
  if s = 2 then (if x = w then 2 else 0)
  else if x = w then -1 else 1

def trans (s t : Role) (x w : Letter) : ℤ :=
  if (s = 2) ↔ (t = 2) then (if x = w then 2 else 0)
  else if x = w then -1 else 1

set_option maxRecDepth 12000
set_option maxHeartbeats 4000000

theorem recover_pair : ∀ i x y : Letter,
    third i x (third i x y) = y ∧ third i (third i x y) y = x := by decide

-- The two nontrivial projections of the three addresses.
def proj02 (i : Letter) : (Letter × Letter) ≃ (Letter × Letter) where
  toFun p := (p.1, third i p.1 p.2)
  invFun p := (p.1, third i p.1 p.2)
  left_inv p := Prod.ext rfl (recover_pair i p.1 p.2).1
  right_inv p := Prod.ext rfl (recover_pair i p.1 p.2).1

def proj12 (i : Letter) : (Letter × Letter) ≃ (Letter × Letter) where
  toFun p := (third i p.1 p.2, p.2)
  invFun p := (third i p.1 p.2, p.2)
  left_inv p := Prod.ext (recover_pair i p.1 p.2).2 rfl
  right_inv p := Prod.ext (recover_pair i p.1 p.2).2 rfl

theorem digit : ∀ i x y v : Letter,
    (∑ s : Role, coeff i x y s * row s (addr i x y s) v) =
      (if i = v then 2 else 0) := by decide

theorem change : ∀ (s t : Role) (x v : Letter),
    (∑ w : Letter, trans s t x w * row t w v) = 2 * row s x v := by decide

theorem off : ∀ (s : Role) (x w : Letter), x ≠ w → trans s s x w = 0 := by decide

variable {ι : Type} [Fintype ι] [DecidableEq ι]

def atDigit (i x y : ι → Letter) (j : ι) (s : Role) :=
  addr (i j) (x j) (y j) s

def factor (i x y : ι → Letter) (l : ι → Role) (t : Role) (w : ι → Letter) (j : ι) :=
  coeff (i j) (x j) (y j) (l j) * trans (l j) t (atDigit i x y j (l j)) (w j)

def hits (i x y : ι → Letter) (t : Role) (w : ι → Letter) :=
  (univ.filter (fun j => atDigit i x y j t = w j)).card

def freq (l : ι → Role) (t : Role) := (univ.filter (fun j => l j = t)).card

omit [DecidableEq ι] in
theorem supported (i x y : ι → Letter) (l : ι → Role) (t : Role)
    (hw : Fintype.card ι ≤ 3 * freq l t) (w : ι → Letter)
    (few : 3 * hits i x y t w < Fintype.card ι) :
    (∏ j, factor i x y l t w j) = 0 := by
  by_contra hn
  have sub : (univ.filter fun j => l j = t) ⊆
      (univ.filter fun j => atDigit i x y j t = w j) := by
    intro j hj
    have hjt := (mem_filter.mp hj).2
    refine mem_filter.mpr ⟨mem_univ j, ?_⟩
    by_contra hne
    apply hn
    apply prod_eq_zero (mem_univ j)
    simp only [factor, hjt, off t _ _ hne, mul_zero]
  have le : freq l t ≤ hits i x y t w := card_le_card sub
  exact (not_lt_of_ge (hw.trans (Nat.mul_le_mul_left 3 le))) few

omit [DecidableEq ι] in
theorem pigeonhole (l : ι → Role) :
    ∃ t : Role, Fintype.card ι ≤ 3 * freq l t := by
  have heq : freq l 0 + freq l 1 + freq l 2 = Fintype.card ι := by
    unfold freq
    simp only [card_filter, ← sum_add_distrib]
    have hr : ∀ a : Role, (if a = 0 then 1 else 0 : ℕ) +
      (if a = 1 then 1 else 0) + (if a = 2 then 1 else 0) = 1 := by decide
    simp [hr]
  by_cases h₀ : Fintype.card ι ≤ 3 * freq l 0
  · exact ⟨0,h₀⟩
  by_cases h₁ : Fintype.card ι ≤ 3 * freq l 1
  · exact ⟨1,h₁⟩
  exact ⟨2, by omega⟩

-- This is a certificate for every physical column v, with the support filter.
theorem tensor (i x y v : ι → Letter) (win : (ι → Role) → Role)
    (hw : ∀ l, Fintype.card ι ≤ 3 * freq l (win l)) :
    (∑ l : ι → Role, ∑ w : ι → Letter,
      if Fintype.card ι ≤ 3 * hits i x y (win l) w then
       (∏ j, factor i x y l (win l) w j) * ∏ j, row (win l) (w j) (v j)
      else 0) = if i = v then (4:ℤ) ^ Fintype.card ι else 0 := by
  let g : ι → Role → ℤ := fun j s =>
    2 * coeff (i j) (x j) (y j) s * row s (atDigit i x y j s) (v j)
  calc
    _ = ∑ l : ι → Role, ∏ j, g j (l j) := by
      apply sum_congr rfl
      intro l _
      have heq (j : ι) : g j (l j) =
          ∑ z : Letter, (coeff (i j) (x j) (y j) (l j) *
            trans (l j) (win l) (atDigit i x y j (l j)) z) *
            row (win l) z (v j) := by
        simp only [mul_assoc, ← mul_sum, change, g]
        ring
      simp_rw [heq]
      rw [Fintype.prod_sum (κ := fun _ : ι => Letter)]
      apply sum_congr rfl
      intro w _
      split
      · rw [← prod_mul_distrib]
        rfl
      · rename_i hno
        rw [prod_mul_distrib]
        exact (Eq.trans (congrArg (· * (∏ j, row (win l) (w j) (v j)))
          (supported i x y l _ (hw l) w (Nat.lt_of_not_ge hno))) (zero_mul _)).symm
    _ = ∏ j, ∑ s : Role, g j s := (Fintype.prod_sum (κ := fun _ : ι => Role) g).symm
    _ = ∏ j, (if i j = v j then (4:ℤ) else 0) := by
      apply prod_congr rfl
      intro j _
      simp only [g, atDigit, mul_assoc, ← mul_sum, digit]
      split <;> decide
    _ = _ := by
      split
      · rename_i e
        subst v
        simp
      · rename_i hne
        obtain ⟨j,hj⟩ := Function.ne_iff.mp hne
        apply prod_eq_zero (mem_univ j)
        simp [hj]

#print axioms recover_pair
#print axioms digit
#print axioms change
#print axioms supported
#print axioms pigeonhole
#print axioms tensor
end PrivateTriangle
