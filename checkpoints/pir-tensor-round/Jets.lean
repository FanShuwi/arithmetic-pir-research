import Mathlib.Data.Fintype.Card
import Mathlib.Data.Fintype.Sum
import Mathlib.Data.Fintype.EquivFin
import Mathlib.Data.Fintype.Pi
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.Data.ZMod.Basic

/-!
Each center is a string of bits. A pattern assigns an optional exception label
to each position. We use the coordinate evaluations X₀ and Xⱼ, X₀ + Xⱼ at
(1,b) and at the exceptional basis vectors (0,eₖ). The incidence tested
below is precisely the nonzero support of a product of these evaluations.
-/
namespace BinaryJets
open Fintype Function
variable {I J : Type} [DecidableEq J]
abbrev Used (f : I → Option J) := {i : I // f i ≠ none}
abbrev Free (f : I → Option J) := {i : I // ¬ f i ≠ none}
abbrev Probe (I J : Type) := I → Option (J × Bool)
abbrev Pattern (I J : Type) := (J → Bool) × (I → Option J)

def valid (b : J → Bool) (v : Option J) : Option (J × Bool) → Prop
  | none => v = none
  | some (j,h) => v = some j ∨ (v = none ∧ b j = h)

def accepts (p : Probe I J) (w : Pattern I J) : Prop :=
  ∀ i, valid w.1 (w.2 i) (p i)

def tag {f : I → Option J} (s : Used f) := (f s.val).get (Option.isSome_iff_ne_none.mpr s.property)

omit [DecidableEq J] in
lemma tag_prop {f : I → Option J} (s : Used f) : f s.val = some (tag s) :=
  (Option.some_get _).symm

abbrev Reserve (f : I → Option J) := (Used f ⊕ J) ↪ Free f

theorem reserve {f : I → Option J} [Fintype I] [Fintype J]
    (h : 2 * card (Used f) + card J ≤ card I) : Nonempty (Reserve f) := by
  apply Embedding.nonempty_of_card_le
  rw [card_sum, card_subtype_compl (fun i => f i ≠ none)]
  change card (Used f) + card J ≤ card I - card (Used f)
  omega

variable {f : I → Option J}

noncomputable def test (a : J → Bool) (P : Reserve f) : Probe I J := fun i =>
  if h : f i ≠ none then
     some (tag (⟨i,h⟩ : Used f), !(a (tag (⟨i,h⟩ : Used f))))
  else
     match partialInv P ⟨i,h⟩ with
     | some (.inl s) => some (tag s, a (tag s))
     | some (.inr j) => some (j, a j)
     | none => none

theorem primary (a : J → Bool) (P : Reserve f) (s : Used f) :
    test a P s.val = some (tag s, !(a (tag s))) := by
  unfold test
  rw [dif_pos s.property]

theorem secondary (a : J → Bool) (P : Reserve f) (s : Used f) :
    test a P (P (.inl s)).val = some (tag s, a (tag s)) := by
  unfold test
  rw [dif_neg (P (.inl s)).property]
  simp only [Subtype.coe_eta, partialInv_left P.injective]

theorem observer (a : J → Bool) (P : Reserve f) (j : J) :
    test a P (P (.inr j)).val = some (j, a j) := by
  unfold test
  rw [dif_neg (P (.inr j)).property]
  simp only [Subtype.coe_eta, partialInv_left P.injective]

theorem self (a : J → Bool) (P : Reserve f) : accepts (test a P) (a,f) := by
  intro i
  by_cases h : f i ≠ none
  · let s : Used f := ⟨i,h⟩
    change valid a (f s.val) (test a P s.val)
    rw [primary,valid]
    exact Or.inl (tag_prop s)
  · unfold test
    rw [dif_neg h]
    change valid a (f i) _
    have hv : f i = none := not_ne_iff.mp h
    cases z : partialInv P ⟨i,h⟩ with
    | none => exact hv
    | some t => cases t <;> exact Or.inr ⟨hv,rfl⟩

omit [DecidableEq J] in
lemma separate (s : Used f) (y : Free f) : s.val ≠ y.val := by
  intro e
  apply y.property
  rw [←e]
  exact s.property

theorem isolate [Fintype I] {a b : J → Bool} {g : I → Option J} (P : Reserve f)
    (yes : accepts (test a P) (b,g)) (few : card (Used g) ≤ card (Used f)) :
    (b,g) = (a,f) := by
  have hit (s : Used f) : g s.val = some (tag s) ∨ (g s.val = none ∧ b (tag s) = !(a (tag s))) := by
    have h := yes s.val
    rwa [primary, valid] at h
  have partner (s : Used f) : g (P (.inl s)).val = some (tag s) ∨
      (g (P (.inl s)).val = none ∧ b (tag s) = a (tag s)) := by
    have h := yes (P (.inl s)).val
    rwa [secondary, valid] at h
  have hp (s : Used f) (e : b (tag s) = a (tag s)) : g s.val = some (tag s) := by
    rcases hit s with h|h
    · exact h
    · have h' := e.symm.trans h.2
      simp at h'
  let index (s : Used f) := if b (tag s) = a (tag s) then s.val else (P (.inl s)).val
  have filled (s : Used f) : g (index s) = some (tag s) := by
    unfold index
    split
    · apply hp s ‹_›
    · rename_i hn
      exact (partner s).resolve_right (fun w => hn w.2)
  let jump : Used f → Used g := fun s => ⟨index s, by rw [filled]; simp⟩
  have inj : Injective jump := by
    intro s t e
    have k : index s = index t := congrArg Subtype.val e
    unfold index at k
    split at k <;> split at k
    · exact Subtype.ext k
    · exact (separate s _ k).elim
    · exact (separate t _ k.symm).elim
    · exact Sum.inl.inj (P.injective (Subtype.ext k))
  have sur : Surjective jump :=
    ((bijective_iff_injective_and_card jump).mpr
      ⟨inj, Nat.le_antisymm (card_le_of_injective jump inj) few⟩).2
  have agree : b = a := by
    funext j
    have h := yes (P (.inr j)).val
    rw [observer,valid] at h
    change g (P (.inr j)).val = some j ∨ (g (P (.inr j)).val = none ∧ b j = a j) at h
    rcases h with h|h
    · let z : Used g := ⟨(P (.inr j)).val, by rw [h]; simp⟩
      obtain ⟨s,e⟩ := sur z
      have k : index s = (P (.inr j)).val := congrArg Subtype.val e
      unfold index at k
      split at k
      · exact (separate s _ k).elim
      · have e' := P.injective (Subtype.ext k)
        contradiction
    · exact h.2
  have fg : g = f := by
    funext i
    by_cases h : g i ≠ none
    · obtain ⟨s,e⟩ := sur ⟨i,h⟩
      have k : index s = i := congrArg Subtype.val e
      rw [←k,filled]
      simp only [index, agree,if_true]
      exact (tag_prop s).symm
    · by_cases ht : f i ≠ none
      · let s : Used f := ⟨i,ht⟩
        exact (hp s (congrFun agree _)).trans (tag_prop s).symm
      · exact (not_ne_iff.mp h).trans (not_ne_iff.mp ht).symm
  rw [agree,fg]


open scoped Classical

/-- Every K-valued dependence of the ordered test columns is trivial.
No hypotheses on K beyond additive commutativity are needed here. -/
theorem independent [Fintype I] [Fintype J] {K : Type} [AddCommGroup K]
    (t : ℕ) (room : card J + 2*t ≤ card I)
    (c : Pattern I J → K)
    (bounded : ∀ w, c w ≠ 0 → card (Used w.2) ≤ t)
    (relation : ∀ p : Probe I J, (∑ w, if accepts p w then c w else 0) = 0) :
    ∀ w, c w = 0 := by
  intro y
  by_contra ny
  let C := Finset.univ.filter (fun w => c w ≠ 0)
  have mem (w : Pattern I J) : w ∈ C ↔ c w ≠ 0 := by simp [C]
  obtain ⟨⟨a,f⟩,h,hi⟩ := Finset.exists_max_image C (fun w => card (Used w.2))
    ⟨y, (mem y).mpr ny⟩
  have cap : card (Used f) ≤ t := bounded _ ((mem _).mp h)
  obtain ⟨P⟩ := reserve (f := f) (by omega)
  have rel := relation (test a P)
  rw [Fintype.sum_eq_single (a,f)] at rel
  · rw [if_pos (self a P)] at rel
    exact ((mem _).mp h) rel
  · rintro ⟨b,g⟩ ne
    by_cases hv : c (b,g) ≠ 0
    · rw [if_neg (fun yes => ne (isolate P yes (hi (b,g) ((mem _).mpr hv))))]
    · simp [not_ne_iff.mp hv]

#print axioms reserve
#print axioms isolate
#print axioms independent
end BinaryJets
