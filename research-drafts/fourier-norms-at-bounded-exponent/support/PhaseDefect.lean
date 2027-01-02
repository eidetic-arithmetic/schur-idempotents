import Mathlib.Data.Real.Sqrt
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Ring

namespace PhaseDefect
open scoped BigOperators
variable {I J K : Type*} [Fintype I] [Fintype J] [Fintype K]

/-- Unit second moment and unit first moment force a constant on a finite
uniform probability space, including the trivial-character sample. -/
theorem rigidity (x : I → ℝ)
    (h₁ : (∑ i, x i) = (Fintype.card I : ℝ))
    (h₂ : (∑ i, (x i)^2) = (Fintype.card I : ℝ)) : ∀ i, x i = 1 := by
  have hzero : (∑ i, (x i-1)^2) = 0 := by
    calc (∑ i, (x i-1)^2) = ∑ i, ((x i)^2 - 2*x i + 1) := by
           apply Finset.sum_congr rfl
           intro i _
           ring
         _ = 0 := by rw [Finset.sum_add_distrib, Finset.sum_sub_distrib, ← Finset.mul_sum, h₁,h₂]; simp; ring
  intro i
  have le : (x i-1)^2 ≤ ∑ j, (x j-1)^2 :=
    Finset.single_le_sum (fun j _ => sq_nonneg (x j-1)) (Finset.mem_univ i)
  rw [hzero] at le
  nlinarith [sq_nonneg (x i-1)]

theorem prod_expectation (X : I → ℝ) (Y : J → ℝ) :
    (∑ i, ∑ j, X i * Y j) = (∑ i, X i) * ∑ j, Y j := by
  simp only [Finset.mul_sum, Finset.sum_mul]
  exact Finset.sum_comm

/-- Rigidity of a weighted sum of the SVD upper bounds at equality. -/
theorem saturated_modes (s X Y : K → ℝ) (hs : ∀ k, 0 < s k)
    (hx : ∀ k, 0 ≤ X k ∧ X k ≤ 1) (hy : ∀ k, 0 ≤ Y k ∧ Y k ≤ 1)
    (he : (∑ k, s k * (X k * Y k)) = ∑ k, s k) :
    ∀ k, X k = 1 ∧ Y k = 1 := by
  classical
  have hab (k : K) : X k * Y k ≤ 1 :=
    (mul_le_mul_of_nonneg_left (hy k).2 (hx k).1).trans_eq (mul_one _)
    |>.trans (hx k).2
  have hnon (k : K) : 0 ≤ s k - s k*(X k*Y k) := by
    nlinarith [mul_nonneg (hs k).le (sub_nonneg.mpr (hab k))]
  have hzero : (∑ k, (s k - s k*(X k*Y k))) = 0 := by
    rw [Finset.sum_sub_distrib, he, sub_self]
  intro k
  have hle := Finset.single_le_sum (fun j _ => hnon j) (Finset.mem_univ k)
  rw [hzero] at hle
  have hab1 : X k * Y k = 1 := by
    by_contra hh
    have := lt_of_le_of_ne (hab k) hh
    nlinarith [mul_pos (hs k) (sub_pos.mpr this)]
  have lx := mul_le_mul_of_nonneg_left (hy k).2 (hx k).1
  have ly := mul_le_mul_of_nonneg_right (hx k).2 (hy k).1
  rw [hab1, mul_one] at lx
  rw [hab1, one_mul] at ly
  exact ⟨le_antisymm (hx k).2 lx, le_antisymm (hy k).2 ly⟩

#print axioms rigidity
#print axioms prod_expectation
#print axioms saturated_modes
end PhaseDefect
