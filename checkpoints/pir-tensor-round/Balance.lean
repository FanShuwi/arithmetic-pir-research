import Mathlib.Algebra.BigOperators.Group.Finset.Powerset
import Mathlib.Algebra.Order.Field.Rat
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

open Finset
namespace BinaryBalance

/-- The incidence matrix on any s consecutive layers of an n-cube
has independent rows indexed by sets of size below s.
We use the version with an arbitrary additive coefficient group. -/
theorem layers {ι K : Type*} [DecidableEq ι] [AddCommGroup K]
    (s a : ℕ) (U : Finset ι) (g : Finset ι → K)
    (room : a+s ≤ U.card+1)
    (deg : ∀ B ⊆ U, s ≤ B.card → g B = 0)
    (zero : ∀ S ⊆ U, a ≤ S.card → S.card < a+s →
      ∑ B ∈ S.powerset, g B = 0) :
    ∀ B ⊆ U, g B = 0 := by
  induction s generalizing U g with
  | zero =>
    exact fun B h ↦ deg B h (Nat.zero_le _)
  | succ s ih =>
    have nz : ∀ B ⊆ U, B.Nonempty → g B = 0 := by
      intro B hB hne
      obtain ⟨i, hi⟩ := hne
      have hiU := hB hi
      have es : B.erase i ⊆ U.erase i := by
        exact erase_subset_erase i hB
      have aux := ih (U.erase i) (fun C => g (insert i C))
      rw [card_erase_of_mem hiU] at aux
      have pos : 0 < U.card := card_pos.mpr ⟨i, hiU⟩
      have aux' := aux (by omega)
      have high : ∀ B' ⊆ U.erase i, s ≤ B'.card → g (insert i B') = 0 := by
        intro B' h' hs
        have ni : i ∉ B' := not_mem_mono h' (not_mem_erase _ _)
        apply deg _ (insert_subset_iff.mpr ⟨hiU, Subset.trans h' (erase_subset _ _)⟩)
        rw [card_insert_of_not_mem ni]
        omega
      have middle : ∀ S ⊆ U.erase i, a ≤ S.card → S.card < a+s →
          ∑ B' ∈ S.powerset, g (insert i B') = 0 := by
        intro S hS ha hb
        have ni : i ∉ S := not_mem_mono hS (not_mem_erase _ _)
        have su := Subset.trans hS (erase_subset i U)
        have first := zero S su ha (by omega)
        have sz := card_insert_of_not_mem ni
        have second := zero (insert i S) (insert_subset_iff.mpr ⟨hiU, su⟩)
          (by omega) (by omega)
        rw [sum_powerset_insert ni, first, zero_add] at second
        exact second
      have goal' : g (insert i (B.erase i)) = 0 := aux' high middle _ es
      rwa [insert_erase hi] at goal'
    intro B h
    by_cases emp : B = ∅
    · subst B
      obtain ⟨S, hS, size⟩ := exists_subset_card_eq (show a ≤ U.card by omega)
      have eq := zero S hS (by omega) (by omega)
      rw [sum_eq_single_of_mem ∅ (mem_powerset.mpr (empty_subset S))] at eq
      · exact eq
      · intro T ht hne
        exact nz _ (Subset.trans (mem_powerset.mp ht) hS) (nonempty_iff_ne_empty.mpr hne)
    · exact nz B h (nonempty_iff_ne_empty.mpr emp)

theorem balanced {ι K : Type*} [DecidableEq ι] [AddCommGroup K]
    (U : Finset ι) (g : Finset ι → K)
    (s : ℕ) (size : s = (U.card+1)/3)
    (deg : ∀ B ⊆ U, s ≤ B.card → g B = 0)
    (zero : ∀ S ⊆ U, s ≤ S.card → S.card + s ≤ U.card →
      ∑ B ∈ S.powerset, g B = 0) :
    ∀ B ⊆ U, g B = 0 := by
  apply layers s s U g (by omega) deg
  intro S su ha hb
  exact zero S su ha (by omega)

theorem active (u b a : ℕ) (hu : 2 ≤ u)
    (ha : 1 ≤ a) (cap : a ≤ u + b - (u + b + 1) / 3) :
    3*(a-1) ≤ 2*((u-1)+b) := by omega

theorem weighted (q T S a P : ℚ) (lo : 1 < q)
    (hS : 3*S ≤ 3*a + 2*q*S + 2*(T-a))
    (tel : q*P = T+(q-1)*S) :
    q*(3-2*q)*P ≤ T+(q-1)*a := by
  have h := mul_le_mul_of_nonneg_left hS (show 0 ≤ q-1 by linarith)
  calc
    _ = (3-2*q) * (q * P) := by ring
    _ = (3-2*q) * (T+(q-1)*S) := by rw [tel]
    _ ≤ _ := by linarith

theorem weightCost (x : ℚ) (hx : 0 ≤ x) (hb : x ≤ 1/64) :
    1 + 7*x^2 ≤ (1+x)^2*(3-2*(1+x))*(1+11*x^2) := by
  have aux : 2*x+33*x^2+22*x^3 ≤ 1 := by
    have sq : x*x ≤ (1/64)*x := mul_le_mul_of_nonneg_right hb hx
    have cube : x*x*x ≤ 1/64*(x*x) := by
      rw [mul_comm (x*x) x]
      exact mul_le_mul_of_nonneg_right hb (mul_nonneg hx hx)
    linarith
  have hc := mul_le_mul_of_nonneg_left aux (sq_nonneg x)
  linarith

/-- A direct check of the arithmetic in ROW, equation (A).
The inputs fx and fv are the values of the piecewise dyadic function.
The hypotheses on fx only use its two middle intervals. -/
theorem rowTwoStep (x y z v fx fv r M : ℚ)
    (hy : 0 ≤ y)
    (fvl : fv ≤ v-M/4) (fvh : fv ≤ M/2)
    (fxl : M/2 < x → x ≤ M → fx ≤ M/2)
    (fxh : M < x → x ≤ 3*M/2 → fx ≤ x-M/2)
    (v1 : v ≤ fx+y) (v2 : 3*v ≤ 2*(x+y))
    (r1 : r ≤ fv+z) (r2 : 3*r ≤ 2*(v+z)) :
    5*r ≤ 2*x + 3*y + 4*z := by
  have aux : v + fv ≤ x + 3*y/2 := by
    by_cases big : v+fv ≤ x
    · linarith
    by_cases small : x ≤ 5*v/2-2*fv
    · linarith
    have h : M/2 < x := by linarith
    have g : x ≤ 3*M/2 := by linarith
    by_cases mid : x ≤ M
    · have := fxl h mid
      linarith
    · have := fxh (lt_of_not_ge mid) g
      linarith
  linarith

/-- A geometric sweep with arbitrary donor and excess sequences.
The final excess is zero. -/
def wsum (q : ℚ) : List ℚ → ℚ
  | [] => 0
  | z :: zs => z + q * wsum q zs

inductive Sweep : ℚ → List ℚ → List ℚ → List ℚ → Prop
  | last : Sweep 0 [] [] []
  | more {a b d : ℚ} {bs ds cs : List ℚ} (cap : 3*d ≤ 2*(a+b))
      (tail : Sweep d bs ds cs) : Sweep a (b::bs) (d::ds) ((a+b-d)::cs)

theorem accounting (q : ℚ) (hq : 1 < q)
    {a : ℚ} {bs ds cs : List ℚ} (s : Sweep a bs ds cs) :
    let T := a + q * wsum q bs
    let S := a + q * wsum q ds
    q * wsum q cs = T + (q-1)*S ∧ 3*S ≤ 3*a + 2*q*S + 2*(T-a) := by
  induction s with
  | last =>
      simp [wsum]
  | @more a b d bs ds cs cap tail ih =>
      dsimp [wsum] at ih ⊢
      obtain ⟨h₁,h₂⟩ := ih
      constructor
      · linarith [congrArg (fun z : ℚ => q * z) h₁]
      · have aux := mul_le_mul_of_nonneg_left h₂ (show 0 ≤ q by linarith)
        have cap' := mul_le_mul_of_nonneg_left cap (show 0 ≤ q by linarith)
        linarith

#print axioms rowTwoStep
#print axioms accounting

#print axioms layers
#print axioms balanced
#print axioms active
#print axioms weighted
#print axioms weightCost

end BinaryBalance
