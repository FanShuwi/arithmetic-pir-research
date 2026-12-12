import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Linarith
import Mathlib.Data.Int.Basic

/-!
A filtered-ring statement of the shared-pool interpolation in PACKETS.md.
The cut used by the right factor depends on j. No evaluation of disjoint
copies of the entire spare pool is assumed.
-/
namespace PIRSpare
open Finset
variable {R : Type} [CommRing R]

structure Filtration (R : Type) [CommRing R] where
  atMost : R → ℤ → Prop
  zero : ∀ t, atMost 0 t
  mono : ∀ {x i j}, atMost x i → i ≤ j → atMost x j
  add : ∀ {x y i}, atMost x i → atMost y i → atMost (x+y) i
  sub : ∀ {x y i}, atMost x i → atMost y i → atMost (x-y) i
  mul : ∀ {x y i j}, atMost x i → atMost y j → atMost (x*y) (i+j)

theorem filteredSum (f : Filtration R) (F : ℕ → R) (t : ℤ) (n : ℕ)
    (h : ∀ i < n, f.atMost (F i) t) :
    f.atMost (∑ i ∈ range n, F i) t := by
  induction n with
  | zero => simpa using f.zero t
  | succ n ih =>
    rw [sum_range_succ]
    exact f.add (ih fun i hi => h i (by omega)) (h n (by omega))

def inc (P C : ℕ → R) : ℕ → R
  | 0 => P 0
  | j+1 => P (j+1) - C j * P j

theorem telescope (P C H : ℕ → R) (q : ℕ)
    (head : ∀ j < q, H j = C j * H (j+1)) :
    ∑ j ∈ range (q+1), inc P C j * H j = P q * H q := by
  induction q with
  | zero => simp [inc]
  | succ q ih =>
    rw [sum_range_succ, ih (fun j hj => head j (by omega)), head q (by omega), inc]
    ring

/-- L and H are the two desired products, including the pool on the
respective side of cut j. Rj needs accuracy q-j. -/
theorem sharedPool (f : Filtration R) (P Rj L H C : ℕ → R)
    (q : ℕ) (a b c : ℤ)
    (left : ∀ j ≤ q, f.atMost (L j) (a + c*j))
    (right : ∀ j ≤ q, f.atMost (H j) (b + c*((q:ℤ)-j)))
    (cut : ∀ j < q, f.atMost (C j) c)
    (lp : ∀ j < q, L (j+1) = C j * L j)
    (hp : ∀ j < q, H j = C j * H (j+1))
    (ep : ∀ j ≤ q, f.atMost (P j - L j) (a + c*j - j - 1))
    (er : ∀ j ≤ q, f.atMost (Rj j - H j)
                    (b + c*((q:ℤ)-j) - ((q:ℤ)-j) - 1)) :
    f.atMost ((∑ j ∈ range (q+1), inc P C j * Rj j) - L q * H q)
      (a+b+c*q-q-1) := by
  have idg : ∀ j ≤ q, f.atMost (inc P C j) (a+c*j-j) := by
    intro j hj
    cases j with
    | zero =>
      rw [inc, ← sub_add_cancel (P 0) (L 0)]
      exact f.add (f.mono (ep 0 hj) (by simp)) (by simpa using left 0 hj)
    | succ j =>
      have hh : j < q := hj
      have e : inc P C (j+1) = (P (j+1) - L (j+1)) - C j * (P j - L j) := by
        rw [inc, lp j hh]; ring
      rw [e]
      exact f.sub (f.mono (ep _ hj) (by linarith))
        (f.mono (f.mul (cut j hh) (ep j (Nat.le_of_lt hh))) (by push_cast; linarith))
  have corr := filteredSum f (fun j => inc P C j * (Rj j - H j)) (a+b+c*q-q-1)
    (q+1) (fun j hj => f.mono (f.mul (idg j (by omega)) (er j (by omega))) (by linarith))
  have ld := f.mono (f.mul (ep q (le_refl _)) (right q (le_refl _)))
    (show a+c*q-q-1+(b+c*((q:ℤ)-q)) ≤ a+b+c*q-q-1 by linarith)
  have out := f.add corr ld
  simp_rw [mul_sub, sum_sub_distrib, telescope P C H q hp] at out
  convert out using 1
  ring

/-- Width arithmetic at one quotient leaf. k is the budget for the initial
flat part of the sweep and its error terms. -/
theorem fitLeaf (ell d h b r k : ℕ) (he : ell ≤ h) (hd : d ≤ ell)
    (hb : b = (4*d+2)/3 + 3*(h-ell)) (hr : r ≤ k+ell) :
    3*(r+ell+b) ≤ 3*k+10*h+2 := by omega

#print axioms telescope
#print axioms sharedPool
#print axioms fitLeaf
end PIRSpare
