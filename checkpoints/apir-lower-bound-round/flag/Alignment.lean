import Mathlib.LinearAlgebra.TensorProduct.Basic
import Mathlib.Tactic.Abel

namespace APIRLower

variable {K E P : Type*} [Field K] [AddCommGroup E] [Module K E]
  [AddCommGroup P] [Module K P]

/-- A longer common cut can be used to satisfy two locally chosen prefixes.
Only the syndrome of one lift has to be attainable on the common space. -/
theorem align (U V L R : Submodule K E) (f : E →ₗ[K] P) (u v : E)
    (hu : u ∈ U) (hv : v ∈ V) (he : f (u + v) = 0)
    (cut_mem : ∀ y : E, f y = 0 → y ∈ L ∧ y ∈ R)
    (hit : ∃ z ∈ U ⊓ V, f z = f u) :
    u + v ∈ (U ⊓ L) ⊔ (V ⊓ R) := by
  obtain ⟨z, hz, hfu⟩ := hit
  have left : f (u - z) = 0 := by rw [map_sub, hfu, sub_self]
  have right : f (v + z) = 0 := by
    rw [map_add, hfu, add_comm, ← map_add, he]
  refine Submodule.mem_sup.mpr ⟨u - z, ⟨U.sub_mem hu hz.1, (cut_mem _ left).1⟩,
    v + z, ⟨V.add_mem hv hz.2, (cut_mem _ right).2⟩, ?_⟩
  abel

#print axioms align
end APIRLower
