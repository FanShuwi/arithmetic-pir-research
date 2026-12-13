import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Option
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Finset.Powerset
import Mathlib.Data.Fintype.EquivFin
import Mathlib.Algebra.Order.BigOperators.Group.Finset
import Mathlib.Tactic.Abel

/-!
Binary obstruction in FIBRES.md. An abstract finite test may use any list
of test points with odd full-product sum. The relation of a color links the
test points on which its nuisance function must agree. We need the parity
over each color, not the number of points in an individual cell.
-/
namespace ManyCells
open Finset
abbrev B := ZMod 2
abbrev Bits (I : Type) := I → B
variable {I J X Y C E : Type} {k b : ℕ}

def mon (a : Finset I) (v : Bits I) := ∏ j ∈ a, v j

structure Test (k b : ℕ) (C I X : Type) [Fintype I] [Fintype X] where
  val : X → Bits I
  link : C → X → X → Prop
  top : (∑ x, mon univ (val x)) = 1
  kill : ∀ (c : C) (a : Finset I), a.card ≤ b → ∀ f : X → B,
    (∀ x y, link c x y → f x = f y) → (∑ x, mon a (val x) * f x) = 0
  share : ∀ (a : Finset I), a.card ≤ k → ∀ c : C, ∃ g : X → B,
    (∀ x y, link c x y → g x - g y = mon a (val x) - mon a (val y)) ∧
    (∀ d : C, d ≠ c → ∀ x y, link d x y → g x = g y)

def HasTest (k b : ℕ) (C : Type) : Prop :=
  ∃ (I X : Type) (_ : Fintype I) (_ : Fintype X), Nonempty (Test k b C I X)

theorem reindex (e : C ≃ E) (h : HasTest k b C) : HasTest k b E := by
  obtain ⟨I,X,i,x,⟨A⟩⟩ := h
  letI := i
  letI := x
  refine ⟨I,X,i,x,⟨A.val,fun c => A.link (e.symm c), A.top,
    fun c => A.kill (e.symm c), ?_⟩⟩
  intro a ha c
  obtain ⟨g, h₁,h₂⟩ := A.share a ha (e.symm c)
  exact ⟨g,h₁,fun d hd => h₂ (e.symm d) (e.symm.injective.ne hd)⟩

theorem blank : HasTest k b PEmpty := by
  refine ⟨Empty,Unit,inferInstance,inferInstance,
    ⟨(fun _ _ => 1), (fun _ _ _ => False), ?_, ?_, ?_⟩⟩
  · simp [mon]
  · intro c; exact PEmpty.elim c
  · intro _ _ c; exact PEmpty.elim c

theorem zero_sum (i : Fin (b+1)) (a : Finset (Fin (b+1))) (hi : i ∉ a)
    (g : Bits (Fin (b+1)) → B) (hg : ∀ x y, g x = g y) :
    (∑ x, mon a x * g x) = 0 := by
  classical
  let τ : Bits (Fin (b+1)) → Bits (Fin (b+1)) := fun x j => if j = i then x j + 1 else x j
  have htwo : ∀ x : B, x + x = 0 := by decide
  have hinv : ∀ x : B, x + 1 + 1 = x := by decide
  apply Finset.sum_involution (fun x _ => τ x)
  · intro x _
    have heq : mon a x = mon a (τ x) := by
      unfold mon
      apply Finset.prod_congr rfl
      intro j hj
      have hji : j ≠ i := by intro h; subst j; exact hi hj
      simp [τ,hji]
    rw [heq,hg x (τ x)]
    exact htwo _
  · intro x _ _ h
    have h' := congrFun h i
    simp [τ] at h'
  · intro x _; exact mem_univ _
  · intro x _
    funext j
    by_cases h : j = i <;> simp [τ,h,hinv]

theorem degree_zero : HasTest 0 b C := by
  classical
  refine ⟨Fin (b+1), Bits (Fin (b+1)), inferInstance, inferInstance,
    ⟨id, fun _ _ _ => True, ?_, ?_, ?_⟩⟩
  · rw [Fintype.sum_eq_single (fun _ => (1 : B))]
    · simp [mon]
    · intro x hx
      have ex : ∃ j, x j ≠ 1 := by
        by_contra! h
        exact hx (funext h)
      obtain ⟨j,hj⟩ := ex
      exact Finset.prod_eq_zero (mem_univ j) ((show ∀ z : B, z ≠ 1 → z = 0 by decide) _ hj)
  · intro _ a ha f hf
    obtain ⟨j,_,hj⟩ := Finset.exists_mem_not_mem_of_card_lt_card
      (s := a) (t := univ) (by simp; omega)
    exact zero_sum j a hj f (fun x y => hf x y trivial)
  · intro a ha c
    have : a = ∅ := Finset.card_eq_zero.mp (by omega)
    exact ⟨fun _ => 0, by simp [mon,this], by simp⟩

def pairval (a : X → Bits I) (d : Y → Bits J) (xy : X × Y) : Bits (I ⊕ J) :=
  Sum.elim (a xy.1) (d xy.2)

theorem pairmon (a : X → Bits I) (d : Y → Bits J)
    (s : Finset (I ⊕ J)) (u : X) (v : Y) :
    mon s (pairval a d (u,v)) = mon s.toLeft (a u) * mon s.toRight (d v) := by
  exact Finset.prod_sum_eq_prod_toLeft_mul_prod_toRight _ _

def together (h : C → X → X → Prop) (g : X → Y → Y → Prop) :
    Option C → X × Y → X × Y → Prop
  | none, (u,x), (v,y) => u = v ∧ g u x y
  | some c, (u,x), (v,y) => x = y ∧ h c u v

section
variable [Fintype I] [Fintype J] [Fintype X] [Fintype Y]
         (A : Test (k+1) b C I X) (D : Test k b X J Y)
include A D

theorem top_pair :
    (∑ xy, mon univ (pairval A.val D.val xy)) = 1 := by
  unfold mon pairval
  rw [Fintype.sum_prod_type]
  simp_rw [Fintype.prod_sum_type]
  simp only [Sum.elim_inl, Sum.elim_inr, ← Finset.mul_sum, ← Finset.sum_mul]
  change (∑ x, mon univ (A.val x)) * (∑ y, mon univ (D.val y)) = 1
  rw [A.top,D.top,one_mul]

theorem kill_pair (c : Option C) (a : Finset (I ⊕ J)) (ha : a.card ≤ b) (f : X × Y → B)
    (hf : ∀ x y, together A.link D.link c x y → f x = f y) :
    (∑ x, mon a (pairval A.val D.val x) * f x) = 0 := by
  cases c with
  | none =>
    rw [Fintype.sum_prod_type]
    apply Finset.sum_eq_zero
    intro u _
    simp_rw [pairmon,mul_assoc,← Finset.mul_sum]
    rw [D.kill u a.toRight (Finset.card_toRight_le.trans ha) (fun x => f (u,x))
        (fun x y h => hf (u,x) (u,y) ⟨rfl,h⟩),mul_zero]
  | some c =>
    rw [Fintype.sum_prod_type_right]
    apply Finset.sum_eq_zero
    intro x _
    have eq : ∀ u, mon a (pairval A.val D.val (u,x)) * f (u,x) =
        mon a.toRight (D.val x) * (mon a.toLeft (A.val u) * f (u,x)) := by
      intro u; rw [pairmon,mul_comm (mon a.toLeft _),mul_assoc]
    simp_rw [eq,← Finset.mul_sum]
    rw [A.kill c a.toLeft (Finset.card_toLeft_le.trans ha) (fun u => f (u,x))
        (fun u v h => hf (u,x) (v,x) ⟨rfl,h⟩),mul_zero]


-- Collapse an entire lower-stage derivative to the one active color u.
omit A in
theorem integrate (a : Finset J) (ha : a.card ≤ k) :
    ∃ G : (X → B) → Y → B, ∀ (g : X → B) (u : X) (x y : Y), D.link u x y →
      G g x - G g y = g u * (mon a (D.val x) - mon a (D.val y)) := by
  choose h h₁ h₂ using D.share a ha
  refine ⟨fun g y => ∑ v, g v * h v y, ?_⟩
  intro g u x y hxy
  rw [← Finset.sum_sub_distrib, Fintype.sum_eq_single u]
  · rw [← mul_sub,h₁ u x y hxy]
  · intro v hv
    rw [h₂ v u (Ne.symm hv) x y hxy,sub_self]

theorem share_pair (a : Finset (I ⊕ J)) (ha : a.card ≤ k+1) (c : Option C) :
    ∃ g : X × Y → B,
       (∀ x y, together A.link D.link c x y →
         g x - g y = mon a (pairval A.val D.val x) - mon a (pairval A.val D.val y)) ∧
       (∀ d : Option C, d ≠ c → ∀ x y, together A.link D.link d x y → g x = g y) := by
  by_cases he : a.toLeft = ∅
  · cases c with
    | none =>
      refine ⟨fun z => mon a.toRight (D.val z.2), ?_, ?_⟩
      · rintro ⟨u,x⟩ ⟨v,y⟩ _
        rw [pairmon,pairmon]; simp [he,mon]
      · rintro (_|c) hne ⟨u,x⟩ ⟨v,y⟩ h
        · exact (hne rfl).elim
        · obtain ⟨e,_⟩ := h; subst y; rfl
    | some c =>
      refine ⟨fun _ => 0, ?_, by simp⟩
      rintro ⟨u,x⟩ ⟨v,y⟩ h
      obtain ⟨e,_⟩ := h; subst y
      rw [pairmon,pairmon]; simp [he,mon]
  have hsum := Finset.card_toLeft_add_card_toRight (u:=a)
  have hne := Finset.card_pos.mpr (Finset.nonempty_iff_ne_empty.mpr he)
  have hright : a.toRight.card ≤ k := by omega
  obtain ⟨G,hG⟩ := integrate D a.toRight hright
  cases c with
  | none =>
    refine ⟨fun z => G (fun u => mon a.toLeft (A.val u)) z.2, ?_, ?_⟩
    · rintro ⟨u,x⟩ ⟨v,y⟩ h
      obtain ⟨e,hxy⟩ := h; subst v
      rw [pairmon,pairmon,← mul_sub]
      exact hG _ u x y hxy
    · rintro (_|c) hne ⟨u,x⟩ ⟨v,y⟩ h
      · exact (hne rfl).elim
      · obtain ⟨e,_⟩ := h; subst y; rfl
  | some c =>
    obtain ⟨g, hg, hg'⟩ := A.share a.toLeft (Finset.card_toLeft_le.trans ha) c
    refine ⟨fun z => g z.1 * mon a.toRight (D.val z.2) - G g z.2, ?_, ?_⟩
    · rintro ⟨u,x⟩ ⟨v,y⟩ h
      obtain ⟨e,huv⟩ := h; subst y
      simp only [pairmon, sub_sub_sub_cancel_right, ← sub_mul,hg u v huv]
    · rintro (_|d) hne ⟨u,x⟩ ⟨v,y⟩ h
      · obtain ⟨e,hxy⟩ := h; subst v
        have h0 := hG g u x y hxy
        rw [mul_sub] at h0
        dsimp only; rw [sub_eq_iff_eq_add.mp h0]; abel
      · obtain ⟨e,huv⟩ := h; subst y
        simp only [hg' d (fun he => hne (congrArg some he)) u v huv]
end

theorem one_more (old : HasTest (k+1) b C) (ih : ∀ (X : Type) [Finite X], HasTest k b X) :
    HasTest (k+1) b (Option C) := by
  obtain ⟨I,X,fI,fX,⟨A⟩⟩ := old
  letI := fI
  letI := fX
  obtain ⟨J,Y,fJ,fY,⟨D⟩⟩ := ih X
  letI := fJ
  letI := fY
  exact ⟨I ⊕ J,X × Y,inferInstance,inferInstance,⟨pairval A.val D.val, together A.link D.link,
    top_pair A D,kill_pair A D,share_pair A D⟩⟩

theorem all_colors (k b : ℕ) (C : Type) [Finite C] : HasTest k b C := by
  induction k generalizing C with
  | zero => exact degree_zero
  | succ k ih =>
    refine Finite.induction_empty_option (P := HasTest (k+1) b) ?_ blank ?_ C
    · intro A D e h; exact reindex e h
    · intro A inst h; exact one_more h ih


/- For a design on J, the shift with label x is the vector (mon q x) over
   Q. We allow different coefficient functions at the two endpoints and
   charge each element of A just once. Neither function has a mask-degree cap. -/
def Design [Fintype J] (Q A : Finset (Finset J)) : Prop :=
  ∃ (L R : Finset J → Bits Q → B), ∀ (x : Bits J) (y : Bits Q),
    (∑ a ∈ A, mon a x * (L a y + R a (fun u => y u + mon u.val x))) = mon univ x

section
variable [Fintype I] [Fintype J] [DecidableEq J] [Fintype X]

def tr (e : I ↪ J) (a : Finset J) : Finset I :=
  univ.filter (fun i => e i ∈ a)

omit [Fintype J] in
theorem mon_extend (e : I ↪ J) (a : Finset J) (x : Bits I) :
    mon a (Function.extend e x (fun _ => 1)) = mon (tr e a) x := by
  classical
  have hsub : (tr e a).map e ⊆ a := by
    intro j hj
    obtain ⟨i,hi,rfl⟩ := mem_map.mp hj
    exact (mem_filter.mp hi).2
  unfold mon
  rw [← Finset.prod_subset hsub,Finset.prod_map]
  · exact Finset.prod_congr rfl (fun i _ => e.injective.extend_apply x (fun _ => 1) i)
  · intro j hj hn
    refine Function.extend_apply' _ _ _ ?_
    rintro ⟨i,rfl⟩
    exact hn (mem_map.mpr ⟨i,mem_filter.mpr ⟨mem_univ _, hj⟩,rfl⟩)

theorem escape (T : Test k k Bool I X) {Q A : Finset (Finset J)}
    (h : Design Q A) (e : I ↪ J) : ∃ a ∈ Q ∪ A, k < (tr e a).card := by
  classical
  by_contra! low
  obtain ⟨L,R,hLR⟩ := h
  have hq (q : Q) := T.share (tr e q.val)
    (low q.val (mem_union_left _ q.property)) false
  choose g hg₀ hg₁ using hq
  let p : X → Bits J := fun x => Function.extend e (T.val x) (fun _ => 1)
  let y : X → Bits Q := fun x q => g q x
  let z : X → Bits Q := fun x q => g q x + mon q.val (p x)
  have left : ∀ x x', T.link true x x' → y x = y x' := by
    intro x x' hlink
    exact funext (fun q => hg₁ q true (by decide) x x' hlink)
  have right : ∀ x x', T.link false x x' → z x = z x' := by
    intro x x' hlink
    funext q
    dsimp only [z,p]
    rw [mon_extend,mon_extend]
    exact (show ∀ a b c d : B, a-b=c-d → a+c=b+d by decide) _ _ _ _ (hg₀ q x x' hlink)
  have h₁ (x : X) : (∑ a ∈ A, mon (tr e a) (T.val x) * (L a (y x) + R a (z x))) =
      mon univ (T.val x) := by
    have h₀ := hLR (p x) (y x)
    change (∑ a ∈ A, mon a (p x) * (L a (y x) + R a (z x))) = mon univ (p x) at h₀
    have hp (a : Finset J) : mon a (p x) = mon (tr e a) (T.val x) := mon_extend e a _
    have ht : tr e univ = univ := by simp [tr]
    simpa only [hp,ht] using h₀
  have hsum := T.top
  simp_rw [← h₁] at hsum
  rw [Finset.sum_comm] at hsum
  have hzero (a : Finset J) (ha : a ∈ A) :
      (∑ x, mon (tr e a) (T.val x) * (L a (y x) + R a (z x))) = 0 := by
    have hk := low a (mem_union_right _ ha)
    simp_rw [mul_add]
    rw [Finset.sum_add_distrib, T.kill true _ hk (fun x => L a (y x))
      (fun x x' h' => congrArg (L a) (left x x' h')),
      T.kill false _ hk (fun x => R a (z x)) (fun x x' h' => congrArg (R a) (right x x' h')),
      add_zero]
  rw [Finset.sum_eq_zero hzero] at hsum
  exact zero_ne_one hsum

theorem test_width (T : Test k k Bool I X) : k+1 ≤ Fintype.card I := by
  by_contra! h
  have e := T.kill true univ (by rw [card_univ]; omega) (fun _ => 1) (by simp)
  simp only [mul_one,T.top] at e
  exact one_ne_zero e

end


variable [DecidableEq J]
def shadow (s : ℕ) (G : Finset (Finset J)) :=
  G.biUnion (powersetCard s)
def cost (G : Finset (Finset J)) : ℕ := ∑ u ∈ G, 2 ^ u.card

theorem shadow_le (s : ℕ) (G : Finset (Finset J)) : (shadow s G).card ≤ cost G := by
  unfold shadow cost
  refine card_biUnion_le.trans (sum_le_sum ?_)
  intro a _
  rw [← card_powerset a]
  apply card_le_card
  intro j hj
  exact mem_powerset.mpr (mem_powersetCard.mp hj).1

theorem shadow_card {s : ℕ} {G : Finset (Finset J)} {d : Finset J}
    (hd : d ∈ shadow s G) : d.card = s := by
  obtain ⟨_,_,h⟩ := mem_biUnion.mp hd
  exact (mem_powersetCard.mp h).2

theorem covers [Fintype I] [Fintype J] [Fintype X] (T : Test k k Bool I X)
    {Q A : Finset (Finset J)} (h : Design Q A) (W : Finset J)
    (hw : W.card = Fintype.card I) :
    ∃ d ∈ shadow (k+1) (Q ∪ A), d ⊆ W := by
  classical
  let e := (Fintype.equivOfCardEq (α := I) (β := ↥W)
    (by rw [Fintype.card_coe,hw])).toEmbedding.trans (Function.Embedding.subtype _)
  obtain ⟨a,ha,ha'⟩ := escape T h e
  obtain ⟨v,hv,hsize⟩ := exists_subset_card_eq (show k+1 ≤ (tr e a).card from ha')
  refine ⟨v.map e, mem_biUnion.mpr ⟨a,ha,mem_powersetCard.mpr ⟨?_,by rwa [card_map]⟩⟩,?_⟩
  · intro j hj
    obtain ⟨i,hi,rfl⟩ := mem_map.mp hj
    exact (mem_filter.mp (hv hi)).2
  · intro j hj
    obtain ⟨i,_,rfl⟩ := mem_map.mp hj
    exact (Fintype.equivOfCardEq (α := I) (β := ↥W)
      (by rw [Fintype.card_coe,hw]) i).property

theorem count_cover [Fintype J] {s w : ℕ} (G : Finset (Finset J))
    (hs : s ≤ w) (hw : w ≤ Fintype.card J)
    (hc : ∀ W : Finset J, W.card = w → ∃ d ∈ shadow s G, d ⊆ W) :
    (Fintype.card J).choose s ≤ (shadow s G).card * w.choose s := by
  let n := Fintype.card J
  let D := shadow s G
  let ext (d : Finset J) := ((univ \ d).powersetCard (w - s)).image (fun a => a ∪ d)
  have hall : (univ : Finset J).powersetCard w ⊆ D.biUnion ext := by
    intro W hW
    have hw' := (mem_powersetCard.mp hW).2
    obtain ⟨d,hd,hsub⟩ := hc W hw'
    refine mem_biUnion.mpr ⟨d,hd,mem_image.mpr
      ⟨W \ d,mem_powersetCard.mpr ⟨?_,?_⟩,sdiff_union_of_subset hsub⟩⟩
    · intro a ha; exact mem_sdiff.mpr ⟨mem_univ a,(mem_sdiff.mp ha).2⟩
    · rw [card_sdiff hsub,hw',shadow_card hd]
  have he (d : Finset J) (hd : d ∈ D) : (ext d).card ≤ (n-s).choose (w-s) := by
    refine card_image_le.trans ?_
    rw [card_powersetCard,card_sdiff (subset_univ d),card_univ,shadow_card hd]
  have count : n.choose w ≤ D.card * (n-s).choose (w-s) := by
    have h := ((card_le_card hall).trans card_biUnion_le).trans (sum_le_sum he)
    simpa only [card_powersetCard,card_univ,sum_const,smul_eq_mul] using h
  apply Nat.le_of_mul_le_mul_right _ (Nat.choose_pos (n:=n-s) (k:=w-s) (by omega))
  rw [← Nat.choose_mul hw hs]
  rw [Nat.mul_assoc, Nat.mul_comm (w.choose s), ← Nat.mul_assoc]
  exact Nat.mul_le_mul_right _ count

/-- For each fixed k one finite threshold w works simultaneously in all
    ambient dimensions n ≥ w. This lower bound counts distinct subsets in
    the union of the two dictionaries, even if every duplicate is merged. -/
theorem design_lower (k : ℕ) :
    ∃ w : ℕ, k+1 ≤ w ∧ ∀ (J : Type) [Fintype J] [DecidableEq J]
      (Q A : Finset (Finset J)), Design Q A → w ≤ Fintype.card J →
      (Fintype.card J).choose (k+1) ≤ (shadow (k+1) (Q ∪ A)).card * w.choose (k+1) ∧
      (Fintype.card J).choose (k+1) ≤ (cost Q + cost A) * w.choose (k+1) := by
  obtain ⟨I,X,i,x,⟨T⟩⟩ := all_colors k k Bool
  letI := i
  letI := x
  refine ⟨Fintype.card I, test_width T, ?_⟩
  intro J fJ dec Q A h hw
  have h₀ := count_cover (Q ∪ A) (test_width T) hw (covers T h)
  refine ⟨h₀,h₀.trans (Nat.mul_le_mul_right _ ((shadow_le _ _).trans ?_))⟩
  unfold cost
  rw [← Finset.sum_union_inter]
  exact Nat.le_add_right _ _

#print axioms design_lower
end ManyCells
