import Mathlib.Algebra.Group.Subgroup.Basic

/- An integer table modulo a modulus coprime to the cokernel exponent. -/
namespace ArchiveLift

theorem compatible_lift {A B : Type*} [AddCommGroup A] [AddCommGroup B]
    (D : A →+ B) (S : B →+ A) (q m a b : ℤ)
    (hS : ∀ z, D (S z) = q • z)
    (bez : a * q + b * m = 1)
    (P Y : A) (z : B) (err : D (Y - P) = m • z) :
    ∃ V W : A, D V = D P ∧ V = Y - m • W := by
  let W := a • S z + b • (Y - P)
  have hw : D W = z := by
    calc
      D W = a • (q • z) + b • (m • z) := by
        simp only [W, map_add, map_zsmul, hS, err]
      _ = (a * q + b * m) • z := by
        rw [add_zsmul, mul_zsmul, mul_zsmul]
      _ = z := by rw [bez, one_zsmul]
  refine ⟨Y - m • W, W, ?_, rfl⟩
  rw [map_sub] at err
  rw [map_sub, map_zsmul, hw, ← err, sub_sub_cancel]

#print axioms compatible_lift
end ArchiveLift
