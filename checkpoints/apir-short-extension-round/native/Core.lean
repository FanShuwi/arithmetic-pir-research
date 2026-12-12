import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring

/-!
For the terminal step, R may be a truncated series algebra over a split
finite free algebra.  D is 1-zZ and I is its geometric inverse.  The finite
set labels positions, so values of B, X at different positions may coincide.
-/
namespace ShortExtension
open Finset
variable {ι R : Type*} [DecidableEq ι] [CommRing R]

omit [DecidableEq ι] in
private lemma takePower (D : R) {s : Finset ι} (hs : s.Nonempty) :
    D * D ^ (s.card - 1) = D ^ s.card := by
  rw [← pow_succ', Nat.sub_add_cancel (card_pos.mpr hs)]

theorem terminal (s : Finset ι) (hs : s.Nonempty) (B X : ι → R)
    (D I : R) (hinv : D * I = 1) :
    D ^ (s.card - 1) * (∏ i ∈ s, (B i + I * X i)) -
      (∑ t ∈ s.powerset.erase ∅,
        D ^ (t.card - 1) * (∏ i ∈ t, B i) * ∏ i ∈ s \ t, X i)
      = I * ∏ i ∈ s, X i := by
  apply (isUnit_of_mul_eq_one D I hinv).mul_left_cancel
  rw [mul_sub, ← mul_assoc, takePower D hs, ← mul_assoc D I, hinv, one_mul]
  have hfull :
      D ^ s.card * (∏ i ∈ s, (B i + I * X i)) = ∏ i ∈ s, (D * B i + X i) := by
    rw [← prod_const (s := s) D, ← prod_mul_distrib]
    apply prod_congr rfl
    intro i _
    rw [mul_add, ← mul_assoc D I, hinv, one_mul]
  rw [hfull, prod_add (fun i => D * B i) X,
      ← sum_erase_add _ _ (empty_mem_powerset s), prod_empty, sdiff_empty, one_mul,
      Finset.mul_sum]
  have heq :
      (∑ t ∈ s.powerset.erase ∅, (∏ i ∈ t, D * B i) * ∏ i ∈ s \ t, X i)
       = ∑ t ∈ s.powerset.erase ∅, D *
           (D ^ (t.card - 1) * (∏ i ∈ t, B i) * ∏ i ∈ s \ t, X i) := by
    apply sum_congr rfl
    intro t ht
    have hn := nonempty_iff_ne_empty.mpr (mem_erase.mp ht).1
    rw [prod_mul_distrib, prod_const, ← mul_assoc D, ← mul_assoc D, takePower D hn]
  rw [heq]
  ring

/-- Sign convention for the *excess* on the requested marker over another marker.
    Empty J is the failure count, odd J send the other markers, even nonempty
    J send the requested marker. -/
theorem excess (s : Finset ι) (bad : ℤ) (copies : Finset ι → ℤ)
    (h : ∀ t ∈ s.powerset.erase ∅, copies t = bad) :
    bad + (∑ t ∈ s.powerset.erase ∅, (-1 : ℤ)^t.card * copies t)
      = if s = ∅ then bad else 0 := by
  have hsum :
      (∑ t ∈ s.powerset.erase ∅, (-1 : ℤ)^t.card * copies t)
      = (∑ t ∈ s.powerset.erase ∅, (-1 : ℤ)^t.card) * bad := by
    rw [sum_mul]
    exact sum_congr rfl fun t ht => by rw [h t ht]
  have halt := prod_one_add (f := fun _ : ι => (-1 : ℤ)) s
  simp only [prod_const, ← add_sum_erase _ _ (empty_mem_powerset s),
             card_empty, pow_zero] at halt
  rw [hsum, ← one_mul bad, ← mul_assoc, mul_one, ← add_mul, ← halt]
  by_cases h0 : s = ∅
  · simp [h0]
  · have hn : s.card ≠ 0 := card_ne_zero.mpr (nonempty_iff_ne_empty.mpr h0)
    simp [h0, zero_pow hn]

#print axioms ShortExtension.terminal
#print axioms ShortExtension.excess
end ShortExtension
