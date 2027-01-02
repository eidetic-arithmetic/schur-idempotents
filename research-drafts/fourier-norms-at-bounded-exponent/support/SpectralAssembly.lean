import Mathlib.Data.Real.StarOrdered
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.LinearAlgebra.Matrix.Trace
import Mathlib.Tactic.NoncommRing
import Mathlib.Tactic.Linarith

namespace SpectralAssembly
open Matrix
open scoped Matrix BigOperators
variable {n m k : Type*} [Fintype n] [Fintype m] [Fintype k]
variable [DecidableEq n]

/-- The Gram square-root error is dominated even in positive-semidefinite order. -/
theorem root_defect_psd (A : Matrix n n ℝ) (hA : A.PosSemidef) :
    ((A - 1)^2 - (hA.sqrt - 1)^2).PosSemidef := by
  let H := hA.sqrt
  have hH : H.PosSemidef := hA.posSemidef_sqrt
  have hHH : H * H = A := hA.sqrt_mul_self
  have hp : (H^2 + H + H).PosSemidef := ((hH.pow 2).add hH).add hH
  have hs := hp.conjTranspose_mul_mul_same (H-1)
  rw [Matrix.conjTranspose_sub, hH.isHermitian.eq, Matrix.conjTranspose_one] at hs
  change ((A-1)^2 - (H-1)^2).PosSemidef
  rw [← hHH]
  convert hs using 1; noncomm_ring

theorem trace_psd (A : Matrix n n ℝ) (hA : A.PosSemidef) : 0 ≤ A.trace := by
  apply Finset.sum_nonneg
  intro i _
  simpa using hA.2 (Pi.single i 1)

/-- Squared Hilbert--Schmidt distance from the principal Gram root to the
identity is at most the squared Hilbert--Schmidt Gram error. -/
theorem root_defect_trace (A : Matrix n n ℝ) (hA : A.PosSemidef) :
    ((hA.sqrt-1)^2).trace ≤ ((A-1)^2).trace := by
  have h := trace_psd _ (root_defect_psd A hA)
  rwa [Matrix.trace_sub, sub_nonneg] at h

omit [DecidableEq n] in
/-- Exact overlap of two column maps in their common ambient space. -/
theorem overlap_trace (U : Matrix n m ℝ) (V : Matrix n k ℝ) :
    ((Uᴴ*V)ᴴ*(Uᴴ*V)).trace = ((U*Uᴴ)*(V*Vᴴ)).trace := by
  rw [Matrix.conjTranspose_mul, Matrix.conjTranspose_conjTranspose]
  calc ((Vᴴ * U) * (Uᴴ * V)).trace = (Vᴴ * ((U * Uᴴ) * V)).trace := by
          simp only [Matrix.mul_assoc]
       _ = (((U * Uᴴ) * V) * Vᴴ).trace := Matrix.trace_mul_comm _ _
       _ = _ := by simp only [Matrix.mul_assoc]

/-- A two-sided perturbation decomposes into exactly two errors. -/
theorem perturb {r s i j : Type*} [Fintype i] [Fintype j]
    (U W : Matrix r i ℝ) (D : Matrix i j ℝ) (V Z : Matrix j s ℝ) :
    U*D*V - W*D*Z = (U-W)*D*V + W*D*(V-Z) := by
  simp only [Matrix.sub_mul, Matrix.mul_sub]
  abel

/-- Exact nuclear-norm invariance on the supports of the polar factors,
including the case of singular Gram matrices and rectangular outer maps. -/
theorem support_isometries {r s : Type*} [Fintype r] [Fintype s] [DecidableEq s]
    (U : Matrix r m ℝ) (B : Matrix m n ℝ) (V : Matrix s n ℝ)
    (hu : (Uᴴ*U)*B = B)
    (hv : (Vᴴ*V)*(Matrix.posSemidef_conjTranspose_mul_self B).sqrt =
          (Matrix.posSemidef_conjTranspose_mul_self B).sqrt) :
    (Matrix.posSemidef_conjTranspose_mul_self (U*B*Vᴴ)).sqrt.trace =
    (Matrix.posSemidef_conjTranspose_mul_self B).sqrt.trace := by
  let H := (Matrix.posSemidef_conjTranspose_mul_self B).sqrt
  have hs : H.PosSemidef := (Matrix.posSemidef_conjTranspose_mul_self B).posSemidef_sqrt
  have hh : H*H = Bᴴ*B := (Matrix.posSemidef_conjTranspose_mul_self B).sqrt_mul_self
  have hv' : (Vᴴ*V)*H = H := hv
  have hpos : (V*H*Vᴴ).PosSemidef := hs.mul_mul_conjTranspose_same V
  have hsq : (V*H*Vᴴ)^2 = (U*B*Vᴴ)ᴴ*(U*B*Vᴴ) := by
    rw [pow_two, Matrix.conjTranspose_mul, Matrix.conjTranspose_mul,
      Matrix.conjTranspose_conjTranspose]
    calc (V*H*Vᴴ)*(V*H*Vᴴ) = V*(H*((Vᴴ*V)*H))*Vᴴ := by simp only [Matrix.mul_assoc]
         _ = V*(Bᴴ*B)*Vᴴ := by rw [hv', hh]
         _ = V*(Bᴴ*((Uᴴ*U)*B))*Vᴴ := by rw [hu]
         _ = _ := by simp only [Matrix.mul_assoc]
  have hr := hpos.eq_sqrt_of_sq_eq (Matrix.posSemidef_conjTranspose_mul_self (U*B*Vᴴ)) hsq
  change (Matrix.posSemidef_conjTranspose_mul_self (U*B*Vᴴ)).sqrt.trace = H.trace
  rw [← hr, Matrix.trace_mul_comm, ← Matrix.mul_assoc, hv']

#print axioms support_isometries
#print axioms root_defect_trace
#print axioms overlap_trace
#print axioms perturb
end SpectralAssembly
