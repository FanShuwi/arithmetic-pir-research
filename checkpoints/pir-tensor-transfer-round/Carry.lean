import Mathlib.Data.List.Basic
import Mathlib.Data.Nat.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith

/-! Binary digit transfer of CHARTS.md. Each digit is weighted by 25, 10 or 4
according as the two input digits have weight 0, 1 or 2. -/
namespace CarryTest

def bit : Bool → ℕ
  | false => 0
  | true => 1

def step : Bool → Bool → Bool → ℕ
  | false, false, false => 25
  | false, false, true => 4
  | false, true, false => 0
  | false, true, true => 20
  | true, false, false => 20
  | true, false, true => 0
  | true, true, false => 25
  | true, true, true => 4

def digitWt (x y : Bool) := (if x then 2 else 5) * (if y then 2 else 5)
def charge (a c d x y : Bool) :=
  if bit x + bit y + bit c = bit a + 2 * bit d then digitWt x y else 0

theorem step_counts (a c d : Bool) :
    step a c d = charge a c d false false + charge a c d false true +
      charge a c d true false + charge a c d true true := by
  cases a <;> cases c <;> cases d <;> decide

def walk : List Bool → Bool → Bool → ℕ
  | [], c, d => if c = d then 1 else 0
  | a::w, c, d => step a c false * walk w false d + step a c true * walk w true d

def cap : List Bool → ℕ
  | [] => 1
  | [_] => 29
  | _::_::w => 805 * cap w

theorem pair_loss (a b c : Bool) :
    step a c false * (step b false false + step b false true)
      + step a c true * (step b true false + step b true true) ≤ 805 := by
  cases a <;> cases b <;> cases c <;> decide

theorem bound (w : List Bool) (c d : Bool) : walk w c d ≤ cap w := by
  match w with
  | [] => cases c <;> cases d <;> decide
  | [a] => cases a <;> cases c <;> cases d <;> decide
  | a::b::ws =>
    let t := cap ws
    have aux (s : Bool) :
        walk (b::ws) s d ≤ (step b s false + step b s true)*t := by
      rw [walk, Nat.add_mul]
      exact Nat.add_le_add (Nat.mul_le_mul_left _ (bound ws false d))
                           (Nat.mul_le_mul_left _ (bound ws true d))
    have h := Nat.add_le_add (Nat.mul_le_mul_left (step a c false) (aux false))
                              (Nat.mul_le_mul_left (step a c true) (aux true))
    rw [walk, cap]
    apply le_trans h
    rw [← Nat.mul_assoc, ← Nat.mul_assoc, ← Nat.add_mul]
    exact Nat.mul_le_mul_right t (pair_loss a b c)
termination_by w.length

theorem cyclic_bound (w : List Bool) :
    walk w false false + walk w true true ≤ 2*cap w := by
  rw [two_mul]
  exact Nat.add_le_add (bound w false false) (bound w true true)

#check step_counts
#check pair_loss
#check cyclic_bound
#print axioms cyclic_bound
end CarryTest
