import Mathlib.Data.ZMod.Basic
import Mathlib.Algebra.Ring.Basic

namespace NativeTernary

def miss : Bool → ZMod 3
  | true => 0
  | false => 1

theorem pair_zero (x y : Bool) : miss x + miss y = 0 ↔ x = true ∧ y = true := by
  cases x <;> cases y <;> decide

theorem packed_zero {ι E : Type*} [Zero E]
    (encode : (ι → ZMod 3) → E) (emb : Function.Injective encode)
    (origin : encode (fun _ => 0) = 0) (b c : ι → Bool) :
    encode (fun i => miss (b i) + miss (c i)) = 0 ↔
    ∀ i, b i = true ∧ c i = true := by
  constructor
  · intro hz
    have eqv := emb (hz.trans origin.symm)
    intro i
    exact (pair_zero _ _).mp (congrFun eqv i)
  · intro hall
    have eqv : (fun i => miss (b i) + miss (c i)) = (fun _ => 0) := by
      funext i
      exact (pair_zero _ _).mpr (hall i)
    rw [eqv, origin]

theorem formal_invariant {R : Type*} [CommRing R] {ι : Type*}
    (alpha : R) (y z delta : ι → R) (H : (ι → R) → R) :
    H (fun i => alpha * (y i + delta i) - (z i + alpha * delta i)) =
      H (fun i => alpha * y i - z i) := by
  apply congrArg H
  funext i
  simp only [mul_add, add_sub_add_right_eq_sub]

#print axioms pair_zero
#print axioms packed_zero
#print axioms formal_invariant

end NativeTernary
