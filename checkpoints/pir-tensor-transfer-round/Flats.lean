import Mathlib.Algebra.Module.NatInt
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.Card
import Mathlib.Tactic.Linarith

/-!
A common list of directions from the one-step contraction count, CERTIFY §2.
No independence between certificates. The linear algebra establishing the
one-step count for alternating forms is separate.
-/
namespace ContractAll
open Finset
variable {V S I : Type} [Fintype V] [Nonempty V] [Fintype I]

def debt (r : ℕ) : ℕ := 2 ^ r - 1

omit [Nonempty V] in
theorem local_half (r : ℕ) (next : V → ℕ)
    (h : ∀ v, next v = r ∨ next v + 1 = r)
    (cnt : 0 < r → (∑ v, if next v = r then 1 else 0) * 2^r ≤ Fintype.card V) :
    2 * (∑ v, debt (next v)) ≤ Fintype.card V * debt r := by
  cases r with
  | zero =>
    have hz : ∀ v, next v = 0 := fun v => by have := h v; omega
    simp [hz,debt]
  | succ r =>
    have hpow : 0 < (2 : ℕ)^r := by positivity
    have point : ∀ v, 2 * debt (next v) + 1 =
        debt (r+1) + (if next v = r+1 then 1 else 0) * 2^(r+1) := by
      intro v
      rcases h v with h0 | h1
      · simp only [h0, if_true, one_mul, debt, pow_succ]; omega
      · have hv : next v = r := by omega
        have hn : next v ≠ r+1 := by omega
        rw [if_neg hn, hv]; simp only [zero_mul, debt, pow_succ]; omega
    have he := Finset.sum_congr (s₁:=Finset.univ) (s₂:=Finset.univ) rfl (fun v _ => point v)
    rw [sum_add_distrib, ← mul_sum, sum_const, card_univ, smul_eq_mul,
         sum_add_distrib, sum_const, card_univ, smul_eq_mul, ← sum_mul] at he
    have hh := cnt (by omega)
    omega

variable (level : S → ℕ) (step : S → V → S)

def total (f : I → S) : ℕ := ∑ i, debt (level (f i))

theorem one (f : I → S)
    (hl : ∀ s, 2 * (∑ v, debt (level (step s v))) ≤ Fintype.card V * debt (level s)) :
    ∃ v, 2 * total level (fun i => step (f i) v) ≤ total level f := by
  by_contra! hbad
  have hlt := Finset.sum_lt_sum_of_nonempty (s:=Finset.univ)
    Finset.univ_nonempty (fun v _ => hbad v)
  simp only [total, sum_const, card_univ, smul_eq_mul, ← mul_sum] at hlt
  have hle := Finset.sum_le_sum (s:=Finset.univ) (fun i _ => hl (f i))
  rw [← mul_sum, ← mul_sum, sum_comm] at hle
  exact (not_lt_of_ge hle) hlt

theorem finish (f : I → S) (t : ℕ)
    (hl : ∀ s, 2 * (∑ v, debt (level (step s v))) ≤ Fintype.card V * debt (level s))
    (budget : total level f < 2^t) :
    ∃ l : List V, l.length = t ∧ ∀ i, level (l.foldl step (f i)) = 0 := by
  induction t generalizing f with
  | zero =>
    refine ⟨[],rfl,fun i => ?_⟩
    have hle : debt (level (f i)) ≤ total level f :=
      Finset.single_le_sum (f:=fun j => debt (level (f j))) (fun _ _ => Nat.zero_le _)
        (Finset.mem_univ i)
    simp only [pow_zero] at budget
    simp only [List.foldl_nil]
    cases hval : level (f i) with
    | zero => rfl
    | succ k =>
      have hpow : 0 < (2 : ℕ)^k := by positivity
      rw [hval, debt, pow_succ] at hle
      omega
  | succ t ih =>
    obtain ⟨v,hv⟩ := one level step f hl
    rw [pow_succ] at budget
    obtain ⟨l,len,done⟩ := ih (fun i => step (f i) v) (by omega)
    exact ⟨v :: l, by simp [len], done⟩

#print axioms local_half
#print axioms finish
end ContractAll
