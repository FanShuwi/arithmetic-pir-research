import Mathlib.Algebra.Order.Ring.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

/-!
Two binary factors as used in TRANSPORT, §3.  The variables on the
left and right of oldNew are square roots.  The last two assumptions
compare the differences of the two input probabilities with the two
differences of the channel output probabilities.
-/
namespace Centered
variable {K : Type} [CommRing K] [LinearOrder K] [IsStrictOrderedRing K]

lemma one (x y a b c : K) (h : 1 ≤ a+b) (h' : x+y ≤ 2) (h'' : 0 ≤ x+y)
    (he : (a^2-b^2)^2 = c^2 * (x^2-y^2)^2) :
    (a-b)^2 ≤ 4*c^2*(x-y)^2 := by
  calc
    (a-b)^2 ≤ (a-b)^2 * (a+b)^2 := by
      have hl : 1 ≤ (a+b)^2 := by nlinarith
      nlinarith [mul_le_mul_of_nonneg_left hl (sq_nonneg (a-b))]
    _ = c^2 * (x-y)^2 * (x+y)^2 := by
      rw [show (a-b)^2 * (a+b)^2 = (a^2-b^2)^2 by ring, he]
      ring
    _ ≤ 4*c^2*(x-y)^2 := by
      have hu : (x+y)^2 ≤ 4 := by nlinarith
      nlinarith [mul_le_mul_of_nonneg_left hu (mul_nonneg (sq_nonneg c) (sq_nonneg (x-y)))]

theorem oldNew (x y u v a b d e c : K)
    (hp : x^2 + u^2 = 1) (hq : y^2 + v^2 = 1)
    (hp' : a^2 + d^2 = 1) (hq' : b^2 + e^2 = 1)
    (h : 1 ≤ a+b) (h' : x+y ≤ 2) (h'' : 0 ≤ x+y)
    (k : 1 ≤ d+e) (k' : u+v ≤ 2) (k'' : 0 ≤ u+v)
    (ha : (a^2-b^2)^2 = c^2 * (x^2-y^2)^2)
    (hb : (d^2-e^2)^2 = c^2 * (u^2-v^2)^2) :
    1 - (a*b + d*e) ≤ 4*c^2*(1 - (x*y + u*v)) := by
  have h1 := one _ _ _ _ _ h h' h'' ha
  have h2 := one _ _ _ _ _ k k' k'' hb
  have aux : (x-y)^2 + (u-v)^2 = 2*(1-(x*y+u*v)) := by linarith only [hp,hq]
  linarith only [hp',hq',h1,h2,congrArg (fun z : K => 4*c^2*z) aux]

/-! Arbitrary prefix tree, arbitrary arity of the original tensor.
The node stores the prefix affinity mass m, the two per-emitted-sign
affinities d and e, and the two subtrees.  Transmission is additive in
the two incoming leaves, multiplicative in the selected channel affinities.
-/

inductive Tree (R : Type)
  | leaf (m : R)
  | node (m d e : R) (l r : Tree R)

open Tree

def mass : Tree K → K
  | leaf m => m
  | node m _ _ _ _ => m

def old : Tree K → K
  | leaf m => m
  | node _ _ _ l r => old l + old r

def newMass : Tree K → K
  | leaf m => m
  | node _ d e l r => d * newMass l + e * newMass r

def valid (w : K) : Tree K → Prop
  | leaf m => 0 ≤ m
  | node m d e l r =>
      valid w l ∧ valid w r ∧ mass l + mass r ≤ m ∧
      0 ≤ d ∧ d ≤ 1 ∧ 0 ≤ e ∧ e ≤ 1 ∧
      m * (1-d) ≤ w * (m - (mass l+mass r)) ∧
      m * (1-e) ≤ w * (m - (mass l+mass r))

theorem total (w : K) (t : Tree K) (h : valid w t) :
    0 ≤ newMass t ∧ newMass t ≤ old t ∧ old t ≤ mass t ∧
    old t - newMass t ≤ w * (mass t - old t) := by
  induction t with
  | leaf m =>
    simp only [valid] at h
    simp [newMass,old,mass,h]
  | node m d e l r hl hr =>
    simp only [valid] at h
    obtain ⟨vl,vr,le,dl,du,el,eu,hd,he⟩ := h
    obtain ⟨l0,l1,l2,l3⟩ := hl vl
    obtain ⟨r0,r1,r2,r3⟩ := hr vr
    simp only [newMass,old,mass]
    refine ⟨add_nonneg (mul_nonneg dl l0) (mul_nonneg el r0), ?_, ?_, ?_⟩
    · nlinarith [mul_le_mul_of_nonneg_right du l0, mul_le_mul_of_nonneg_right eu r0]
    · linarith
    · have bnd : newMass l + newMass r ≤ m := by linarith
      rcases le_total d e with hde | hed
      · nlinarith [mul_le_mul_of_nonneg_right bnd (sub_nonneg.mpr du),
                   mul_le_mul_of_nonneg_right hde r0]
      · nlinarith [mul_le_mul_of_nonneg_right bnd (sub_nonneg.mpr eu),
                   mul_le_mul_of_nonneg_right hed l0]

#print axioms oldNew
#print axioms total
end Centered
