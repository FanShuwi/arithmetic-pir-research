import Mathlib.Data.ZMod.Basic
import Mathlib.Tactic.Ring

namespace NativeTernary

/-- Two independent Boolean deficits can share one prime-field coordinate. -/
theorem paired_deficit (x y : Bool) :
    ((if x then (0 : ZMod 3) else 1) + (if y then 0 else 1) = 0)
      ↔ x = true ∧ y = true := by
  cases x <;> cases y <;> decide

variable {R : Type*} [CommRing R]

/-- With either honest shift sign, a homogenized row argument stays invariant. -/
theorem row_invariant (alpha y z shift delta : R) :
    alpha * (y + shift * delta) - (z + shift * (alpha * delta)) =
      alpha * y - z := by ring

/-- The old term and the new invariant have the required constant after expansion. -/
theorem target_sign (alphaPower product remainder : R) :
    (1 - alphaPower) * product + (product * alphaPower + remainder) =
      product + remainder := by ring

/-- Reverse translation needs the opposite subtraction and no extra query. -/
theorem reverse_shift {X G : Type*} [AddCommGroup X] [AddCommGroup G]
    (f : X → G) (v : X) (out : G) (ident : ∀ x, f (x + v) - f x = out) (x : X) :
    f x - f (x - v) = out := by
  simpa using ident (x - v)

#print axioms paired_deficit
#print axioms row_invariant
#print axioms target_sign
#print axioms reverse_shift
end NativeTernary
