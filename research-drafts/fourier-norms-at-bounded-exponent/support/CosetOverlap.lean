import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.GroupTheory.Index
import Mathlib.Algebra.BigOperators.Group.Finset.Basic

namespace CosetOverlap
open Matrix
open scoped Matrix BigOperators
variable {G : Type*} [Group G] [Fintype G]
noncomputable def kernel (H : Subgroup G) : Matrix G G ℤ := by
  classical
  exact fun x y => if x*y⁻¹ ∈ H then 1 else 0

theorem row_count (H K : Subgroup G) (x : G) :
    (kernel H * kernel K) x x = Nat.card ↥(H ⊓ K : Subgroup G) := by
  classical
  rw [Matrix.mul_apply]
  let f : G → ℤ := fun z => if z ∈ (H ⊓ K : Subgroup G) then 1 else 0
  calc ∑ y, kernel H x y * kernel K y x = ∑ y, f (y*x⁻¹) := by
         apply Finset.sum_congr rfl
         intro y _
         have inv_eq : (y*x⁻¹)⁻¹ = x*y⁻¹ := by simp
         have he : x*y⁻¹ ∈ H ↔ y*x⁻¹ ∈ H := by rw [← inv_eq, H.inv_mem_iff]
         by_cases h : y*x⁻¹ ∈ H <;> by_cases k : y*x⁻¹ ∈ K <;>
           simp [kernel, f, he, h, k, Subgroup.mem_inf]
       _ = ∑ z, f z := Equiv.sum_comp (Equiv.mulRight x⁻¹) f
       _ = _ := by
         simp [f, Nat.card_eq_fintype_card, Fintype.card_subtype]

/-- Integer numerator of Tr(P_H P_K). Dividing by |H||K| gives the overlap. -/
theorem overlap (H K : Subgroup G) :
    (kernel H * kernel K).trace =
      (Nat.card G : ℤ) * (Nat.card ↥(H ⊓ K : Subgroup G) : ℤ) := by
  classical
  simp [Matrix.trace, Matrix.diag, row_count, Nat.card_eq_fintype_card]

#print axioms overlap
end CosetOverlap
