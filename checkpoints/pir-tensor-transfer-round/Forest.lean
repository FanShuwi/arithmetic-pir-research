import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Algebra.Group.Basic
import Mathlib.Tactic.Abel
import Mathlib.Logic.Equiv.Basic

/-! Algebra at a vertex of FOREST and the word at one child in PAD-WORDS.
Only local algebra and finite bijections, not the entropy or complexity claims. -/
namespace ForestCheck

variable {A G S : Type*} [AddCommGroup A] [AddCommGroup G]

/-- The sign costs no branch of recursive calls on the heavy child. -/
theorem orient (f : G → A) (b delta : G) (neg : Bool) :
    let base := if neg then b + delta else b
    let step := if neg then -delta else delta
    f (base + step) - f base =
      if neg then -(f (b + delta) - f b) else f (b + delta) - f b := by
  cases neg <;> simp

/-- Triangular change of pads, depending on earlier coordinates.
No assertion of independence for two seeds on the same edge. -/
def advance (front : S ≃ S) (cell : S → G ≃ G) :
    S × G ≃ S × G where
  toFun p := (front p.1, cell p.1 p.2)
  invFun p := (front.symm p.1, (cell (front.symm p.1)).symm p.2)
  left_inv p := by simp
  right_inv p := by simp

/-- Each part of the two-sided telescope can use its own real seeds.
Agreement is required for the packet only, at the meeting point. -/
theorem meet (values : S → A) (first last : S) (l r : ℕ → S) (t u : ℕ)
    (hl : l 0 = first) (hr : r 0 = last)
    (join : l t = r u) :
    values last - values first =
    (∑ i ∈ Finset.range t, (values (l (i+1)) - values (l i))) -
    (∑ i ∈ Finset.range u, (values (r (i+1)) - values (r i))) := by
  have parts : ∀ (path : ℕ → S) (k : ℕ),
    (∑ i ∈ Finset.range k, (values (path (i+1)) - values (path i))) =
    values (path k) - values (path 0) := by
    intro path k
    induction k with
    | zero => simp
    | succ k h =>
      rw [Finset.sum_range_succ, h]
      abel
  rw [parts l, parts r, hl, hr, join]
  abel

/-- When a child sees a fixed sign, moves depend only on changes of
its parent digit. This is the net value of the four word segments. -/
theorem second_difference (f : G → A) (b d : G) :
    let c := b + d
    let e := c + d
    (f b - f c) - (f c - f e) + (f e - f c) - (f c - f b) =
    2 • (f b - 2 • f c + f e) := by
  dsimp
  abel

/-- For a child at a fixed unselected parent, the changes under the
two forward words need not agree. They are each undone once. -/
theorem siblings (x y : A) : x + y - x - y = 0 := by abel

#check orient
#check advance
#check meet
#check second_difference
#print axioms orient
#print axioms advance
#print axioms meet
#print axioms second_difference
#print axioms siblings
end ForestCheck
