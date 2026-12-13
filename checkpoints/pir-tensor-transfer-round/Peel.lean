import Mathlib.Data.Nat.Find
import Mathlib.Data.Finset.Card
import Mathlib.Data.Finset.Image
import Mathlib.Data.Finset.Insert
import Mathlib.Algebra.BigOperators.Group.Finset.Piecewise
import Mathlib.Algebra.Order.BigOperators.Group.Finset

/-!
The deterministic core of SIMULTANEOUS §5. The edge identifiers distinguish
colours, so there is no simplicity assumption on the underlying graph.
A stack lists visited vertices from its most recent end.
-/
namespace ShortPaths
open Finset
variable {V E : Type} [DecidableEq V]

def Walk (R : V → V → Prop) : List V → Prop
  | [] => True
  | [_] => True
  | y :: x :: rest => R x y ∧ Walk R (x :: rest)

structure Stage (R : V → V → Prop) (W : Finset V) (r : ℕ)
    (F : Finset V) (p : List V) : Prop where
  count : F.card ≤ r
  sub : F ⊆ W
  stack : ∀ x ∈ p, x ∈ W ∧ x ∉ F
  unique : p.Nodup
  linked : Walk R p
  closed : ∀ x ∈ F, ∀ y ∈ W, R x y → y ∈ F ∨ y ∈ p

theorem separate (R : V → V → Prop) (W : Finset V) (r : ℕ) (enough : r ≤ W.card)
    (short : ∀ p : List V, p.Nodup → Walk R p → p.length ≤ r) :
    ∃ F T : Finset V, F ⊆ W ∧ F.card = r ∧ F ⊆ T ∧ T.card ≤ 2*r ∧
      ∀ x ∈ F, ∀ y ∈ W, R x y → y ∈ T := by
  classical
  let P : ℕ → Prop := fun n => ∃ F : Finset V, ∃ p : List V,
    Stage R W r F p ∧ 2*F.card + p.length = n
  have initial : P 0 := by
    refine ⟨∅, [], ?_, by simp⟩
    constructor <;> simp [Walk]
  let m := Nat.findGreatest P (3*r)
  obtain ⟨F,p,h,hm⟩ : P m := Nat.findGreatest_spec (by omega : 0 ≤ 3*r) initial
  have noNext (D : Finset V) (s : List V) (hs : Stage R W r D s)
      (he : 2*D.card + s.length = m+1) : False := by
    have := short s hs.unique hs.linked
    have := hs.count
    exact Nat.findGreatest_is_greatest (P:=P) (Nat.lt_succ_self m)
      (by omega : m+1 ≤ 3*r) ⟨D,s,hs,he⟩
  have done : F.card = r := by
    by_contra eq
    have hf : F.card < r := Nat.lt_of_le_of_ne h.count eq
    cases p with
    | nil =>
      have ex : ∃ y ∈ W, y ∉ F := by
        by_contra! no
        have sub : W ⊆ F := fun y hy => no y hy
        have := card_le_card sub
        omega
      obtain ⟨y,hy,ny⟩ := ex
      apply noNext F [y] _ (by simp at hm ⊢; omega)
      refine ⟨h.count,h.sub,by simp [hy,ny],by simp,by simp [Walk],?_⟩
      intro u hu z hz adj
      exact Or.inl (by simpa using h.closed u hu z hz adj)
    | cons x q =>
      by_cases ex : ∃ y ∈ W, R x y ∧ y ∉ F ∧ y ∉ x::q
      · obtain ⟨y,hy,hxy,ny,yp⟩ := ex
        apply noNext F (y::x::q) _ (by simp only [List.length_cons] at hm ⊢; omega)
        refine ⟨h.count,h.sub,?_,List.nodup_cons.mpr ⟨yp,h.unique⟩,
          ⟨hxy,h.linked⟩,?_⟩
        · intro z hz
          rcases List.mem_cons.mp hz with rfl | hz
          · exact ⟨hy,ny⟩
          · exact h.stack z hz
        · intro u hu z hz adj
          exact (h.closed u hu z hz adj).imp_right (List.mem_cons_of_mem y)
      · have ⟨xw,nx⟩ := h.stack x List.mem_cons_self
        have clean := List.nodup_cons.mp h.unique
        apply noNext (insert x F) q _ (by
          rw [card_insert_of_not_mem nx]
          simp only [List.length_cons] at hm
          omega)
        refine ⟨by rw [card_insert_of_not_mem nx]; omega, insert_subset xw h.sub,?_,
          clean.2,?_,?_⟩
        · intro z hz
          have ⟨w,f⟩ := h.stack z (List.mem_cons_of_mem x hz)
          exact ⟨w, by
            intro g
            rcases mem_insert.mp g with rfl | zg
            · exact clean.1 hz
            · exact f zg⟩
        · cases q with
          | nil => trivial
          | cons z t => exact h.linked.2
        · intro u hu z hz adj
          have hn : z ∈ F ∨ z ∈ x::q := by
            rcases mem_insert.mp hu with rfl | hu
            · by_contra bad
              exact ex ⟨z,hz,adj,fun hZ => bad (Or.inl hZ),fun hZ => bad (Or.inr hZ)⟩
            · exact h.closed u hu z hz adj
          rcases hn with f | g
          · exact Or.inl (mem_insert_of_mem f)
          rcases List.mem_cons.mp g with rfl | zp
          · exact Or.inl (mem_insert_self _ _)
          · exact Or.inr zp
  refine ⟨F,F ∪ p.toFinset,h.sub,done,subset_union_left,?_,?_⟩
  · have := short p h.unique h.linked
    have h1 := card_union_le F p.toFinset
    have h2 := List.toFinset_card_le p
    omega
  · intro x hx y hy a
    simpa using h.closed x hx y hy a


variable (edges : Finset E) (left right : E → V)

def adj (x y : V) : Prop :=
  ∃ e ∈ edges, (left e = x ∧ right e = y) ∨ (right e = x ∧ left e = y)

def inside (S : Finset V) : Finset E :=
  edges.filter (fun e => left e ∈ S ∧ right e ∈ S)

def incidences (S : Finset V) (x : V) : Finset E :=
  (inside edges left right S).filter (fun e => left e = x ∨ right e = x)

theorem count (F T : Finset V) :
    ∑ x ∈ F, (incidences edges left right T x).card ≤
        2 * (inside edges left right T).card := by
  let S := inside edges left right T
  change ∑ x ∈ F, (S.filter (fun e => left e = x ∨ right e = x)).card ≤ 2 * S.card
  simp_rw [card_filter]
  rw [sum_comm]
  calc
    _ ≤ ∑ _e ∈ S, 2 := by
      apply sum_le_sum
      intro e _
      calc
        _ ≤ ∑ x ∈ F, ((if left e = x then 1 else 0) + (if right e = x then 1 else 0)) := by
          apply sum_le_sum
          intro x _
          by_cases h1 : left e = x <;> by_cases h2 : right e = x <;> simp [h1,h2]
        _ ≤ 2 := by
          rw [sum_add_distrib, sum_ite_eq, sum_ite_eq]
          split_ifs <;> decide
    _ = _ := by simp [Nat.mul_comm]

theorem low (r : ℕ) (hr : 0 < r)
    (short : ∀ l : List V, l.Nodup → Walk (adj edges left right) l → l.length ≤ r)
    (sparse : ∀ S : Finset V, S.Nonempty → S.card ≤ 2*r →
      (inside edges left right S).card < 4*S.card)
    (W : Finset V) (ne : W.Nonempty) :
    ∃ x ∈ W, (incidences edges left right W x).card ≤ 15 := by
  by_contra! high
  have bound (F T : Finset V) (sub : F ⊆ W) (pos : 0 < F.card) (ft : F ⊆ T)
      (size : T.card ≤ 2*F.card) (limit : T.card ≤ 2*r)
      (h : ∀ x ∈ F, ∀ y ∈ W, adj edges left right x y → y ∈ T) : False := by
    have pos' : T.Nonempty := (card_pos.mp pos).mono ft
    have cap := sparse T pos' limit
    have doubled := count edges left right F T
    have many : ∑ _x ∈ F, 16 ≤ ∑ x ∈ F, (incidences edges left right T x).card := by
      apply sum_le_sum
      intro x hx
      apply (high x (sub hx)).trans_le
      apply card_le_card
      intro e he
      have ⟨em, ends⟩ := mem_filter.mp he
      have ⟨ee, l, a⟩ := mem_filter.mp em
      refine mem_filter.mpr ⟨mem_filter.mpr ⟨ee,?_⟩,ends⟩
      rcases ends with e1 | e2
      · exact ⟨e1.symm ▸ ft hx,h x hx _ a ⟨e,ee,Or.inl ⟨e1,rfl⟩⟩⟩
      · exact ⟨h x hx _ l ⟨e,ee,Or.inr ⟨e2,rfl⟩⟩,e2.symm ▸ ft hx⟩
    simp [Nat.mul_comm] at many
    omega
  by_cases size : r ≤ W.card
  · obtain ⟨F,T,sub,hf,ft,ht,h⟩ := separate _ W r size short
    exact bound F T sub (by omega) ft (by omega) ht h
  · exact bound W W (Subset.refl _) (card_pos.mpr ne) (Subset.refl _)
      (by omega) (by omega) (fun _ _ _ hy _ => hy)


theorem assign (r : ℕ) (hr : 0 < r)
    (short : ∀ l : List V, l.Nodup → Walk (adj edges left right) l → l.length ≤ r)
    (sparse : ∀ S : Finset V, S.Nonempty → S.card ≤ 2*r →
      (inside edges left right S).card < 4*S.card)
    (W : Finset V) :
    ∃ f : E → V, (∀ e ∈ inside edges left right W, left e = f e ∨ right e = f e) ∧
      ∀ x ∈ W, ((inside edges left right W).filter (fun e => f e = x)).card ≤ 15 := by
  induction W using Finset.strongInductionOn with
  | _ W ih =>
    by_cases ne : W.Nonempty
    · obtain ⟨x,hx,small⟩ := low edges left right r hr short sparse W ne
      obtain ⟨f,ok,cost⟩ := ih (W.erase x) (erase_ssubset hx)
      let touch := fun e => left e = x ∨ right e = x
      let f' := fun e => if touch e then x else f e
      have shrink {e} (he : e ∈ inside edges left right W) (nt : ¬ touch e) :
          e ∈ inside edges left right (W.erase x) := by
        obtain ⟨em,l,a⟩ := mem_filter.mp he
        exact mem_filter.mpr ⟨em, mem_erase.mpr ⟨fun eq => nt (.inl eq),l⟩,
          mem_erase.mpr ⟨fun eq => nt (.inr eq),a⟩⟩
      refine ⟨f',?_,?_⟩
      · intro e he
        dsimp [f']
        split_ifs with t
        · exact t
        · exact ok e (shrink he t)
      · intro y hy
        by_cases eq : y = x
        · subst y
          apply le_trans _ small
          apply card_le_card
          intro e he
          obtain ⟨em,ef⟩ := mem_filter.mp he
          refine mem_filter.mpr ⟨em,?_⟩
          by_cases t : touch e
          · exact t
          · have ex : f e = x := by simpa [f',t] using ef
            rw [← ex]
            exact ok e (shrink em t)
        · apply le_trans _ (cost y (mem_erase.mpr ⟨eq,hy⟩))
          apply card_le_card
          intro e he
          obtain ⟨em,ef⟩ := mem_filter.mp he
          by_cases t : touch e
          · have ex : x = y := by simpa [f',t] using ef
            exact False.elim (eq ex.symm)
          · exact mem_filter.mpr ⟨shrink em t, by simpa [f',t] using ef⟩
    · have empty := not_nonempty_iff_eq_empty.mp ne
      exact ⟨left, fun _ _ => Or.inl rfl, by simp [empty]⟩

#print axioms ShortPaths.assign
end ShortPaths
