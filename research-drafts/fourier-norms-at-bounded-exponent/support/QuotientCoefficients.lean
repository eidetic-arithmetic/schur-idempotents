import Mathlib.Data.Real.Basic
import Mathlib.GroupTheory.GroupAction.Basic
import Mathlib.Algebra.BigOperators.Group.Finset.Basic
import Mathlib.LinearAlgebra.Matrix.Trace

namespace QuotientCoefficients
open scoped BigOperators
variable {Q G Ω : Type*} [Group Q] [Fintype Q] [Group G] [MulAction G Ω] [Fintype Ω]

/-- Clearing the denominator in the finite-quotient coefficient expansion. -/
theorem quotient_count [DecidableEq Q] (h : Q → ℤ) (g : Q) :
    (∑ x : Q, ∑ y : Q, if x*y⁻¹ = g then h (x*y⁻¹) else 0)
      = (Fintype.card Q : ℤ) * h g := by
  rw [Finset.sum_comm]
  have hx (y : Q) : (∑ x : Q, if x*y⁻¹ = g then h (x*y⁻¹) else 0) = h g := by
    calc (∑ x : Q, if x*y⁻¹ = g then h (x*y⁻¹) else 0)
        = ∑ z : Q, if z = g then h z else 0 :=
            Equiv.sum_comp (Equiv.mulRight y⁻¹) (fun z => if z = g then h z else 0)
       _ = _ := by simp
  simp [hx]

/-- Exact factorization of the unnormalized convolution kernel of a
permutation coefficient. Both factors use permutations of the same vector. -/
theorem coefficient_factor (u v : Ω → ℝ) (x y : G) :
    (∑ t : Ω, u ((x*y⁻¹)⁻¹ • t) * v t) =
       ∑ t : Ω, u (y • t) * v (x • t) := by
  let f : Ω → ℝ := fun t => u ((x*y⁻¹)⁻¹ • t) * v t
  calc (∑ t, f t) = ∑ t, f (x • t) := (Equiv.sum_comp (MulAction.toPerm x) f).symm
       _ = _ := by simp [f, mul_smul]

#print axioms quotient_count
#print axioms coefficient_factor
end QuotientCoefficients
