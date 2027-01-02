import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Data.Real.Sqrt
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace TraceDuality
open Matrix
open scoped Matrix BigOperators
variable {i j k l : Type*} [Fintype i] [Fintype j] [Fintype k] [Fintype l]

/-- Squared Hilbert--Schmidt norm in real coordinates. -/
def hs2 (X : Matrix i j ℝ) : ℝ := ∑ u, ∑ v, (X u v)^2
theorem hs2_nonneg (X : Matrix i j ℝ) : 0 ≤ hs2 X :=
  Finset.sum_nonneg fun _ _ => Finset.sum_nonneg fun _ _ => sq_nonneg _

/-- A squared operator bound expressed on ordinary vectors. -/
def Bound (Z : Matrix i j ℝ) (b : ℝ) : Prop :=
  ∀ x : j → ℝ, (∑ u, ((Z *ᵥ x) u)^2) ≤ b * ∑ v, (x v)^2

theorem left_bound (Z : Matrix i j ℝ) (X : Matrix j k ℝ) (b : ℝ)
    (hZ : Bound Z b) : hs2 (Z*X) ≤ b * hs2 X := by
  unfold hs2
  calc ∑ u, ∑ v, ((Z*X) u v)^2 = ∑ v, ∑ u, ((Z*X) u v)^2 := Finset.sum_comm
       _ ≤ ∑ v, b * ∑ u, (X u v)^2 := by
          apply Finset.sum_le_sum
          intro v _
          exact hZ (fun u => X u v)
       _ = _ := by rw [← Finset.mul_sum, Finset.sum_comm]

theorem hs2_transpose (X : Matrix i j ℝ) : hs2 Xᵀ = hs2 X := by
  simp only [hs2, Matrix.transpose_apply]
  exact Finset.sum_comm

theorem pairing_sq (X Y : Matrix i j ℝ) :
    ((Xᵀ*Y).trace)^2 ≤ hs2 X * hs2 Y := by
  have hm := Finset.sum_mul_sq_le_sq_mul_sq (s := Finset.univ)
    (fun e : j × i => X e.2 e.1) (fun e : j × i => Y e.2 e.1)
  have sx : (∑ v : j, ∑ u : i, (X u v)^2) = hs2 X := Finset.sum_comm
  have sy : (∑ v : j, ∑ u : i, (Y u v)^2) = hs2 Y := Finset.sum_comm
  simpa only [Fintype.sum_prod_type, Matrix.trace, Matrix.diag, Matrix.mul_apply,
    Matrix.transpose_apply, sx, sy] using hm

/-- The trace-dual estimate for a rectangular perturbation. A contractive
dual test Z and a middle factor with squared operator bound b give the exact
dimension-free Schatten 2--infinity--2 estimate after taking square roots. -/
theorem dual_assembly (X : Matrix i j ℝ) (D : Matrix j k ℝ) (Y : Matrix l k ℝ)
    (Z : Matrix i l ℝ) (b : ℝ) (hD : Bound D b) (hZ : Bound Z 1) :
    ((Zᵀ * (X * D * Yᵀ)).trace)^2 ≤ hs2 X * (b * hs2 Y) := by
  have hxd := left_bound D Yᵀ b hD
  rw [hs2_transpose] at hxd
  have hp := pairing_sq X (Z * (D*Yᵀ)ᵀ)
  have hzy' := left_bound Z (D*Yᵀ)ᵀ 1 hZ
  rw [one_mul, hs2_transpose] at hzy'
  have eqtr : (Zᵀ*(X*D*Yᵀ)).trace = (Xᵀ*(Z*(D*Yᵀ)ᵀ)).trace := by
    calc (Zᵀ*(X*D*Yᵀ)).trace = ((Zᵀ*(X*D*Yᵀ))ᵀ).trace := (Matrix.trace_transpose _).symm
         _ = ((D*Yᵀ)ᵀ*(Xᵀ*Z)).trace := by
            simp only [Matrix.transpose_mul, Matrix.transpose_transpose, Matrix.mul_assoc]
         _ = ((Xᵀ*Z)*(D*Yᵀ)ᵀ).trace := Matrix.trace_mul_comm _ _
         _ = _ := by simp only [Matrix.mul_assoc]
  rw [eqtr]
  exact hp.trans (mul_le_mul_of_nonneg_left (hzy'.trans hxd) (hs2_nonneg X))

#print axioms dual_assembly
end TraceDuality
