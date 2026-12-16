import SchurIdempotents.Reindex
/-!
# The factorization bound

Lemma 3.1(d) of the article, the elementary half of Grothendieck's characterization:
if `A i j = ⟨z i, w j⟩` with `‖z i‖² ≤ p` and `‖w j‖² ≤ q`, then the squared Schur norm of `A`
is at most `p q`.
-/
namespace SchurIdempotents
open Finset Matrix

variable {I J : Type*} [Fintype I] [Fintype J]

theorem SchurBound.of_factorization {A : I → J → Bool} {ι : Type*} [Fintype ι] (z : I → ι → ℝ)
    (w : J → ι → ℝ) {p q : ℝ} (hp : 0 ≤ p)
    (hz : ∀ i, ∑ k, z i k ^ 2 ≤ p) (hw : ∀ j, ∑ k, w j k ^ 2 ≤ q)
    (hA : ∀ i j, (if A i j then (1 : ℝ) else 0) = ∑ k, z i k * w j k) :
    SchurBound A (p * q) := by
  intro T K hT x
  rcases lt_or_ge K 0 with hK | hK
  · have := hT.isEmpty_of_neg hK
    simp [energy, mulVec, dotProduct]
  -- the columns of the factorization, applied to the input
  set v : ι → I → ℝ := fun k => T *ᵥ fun j => w j k * x j with hv
  have hout (i : I) : ((fun i j => if A i j then T i j else 0) *ᵥ x) i = ∑ k, z i k * v k i := by
    simp only [hv, mulVec, dotProduct, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun j _ => ?_
    have h1 : (if A i j then T i j else 0) = (if A i j then (1 : ℝ) else 0) * T i j := by
      split_ifs <;> ring
    rw [h1, hA, Finset.sum_mul, Finset.sum_mul]
    exact Finset.sum_congr rfl fun k _ => by ring
  calc energy ((fun i j => if A i j then T i j else 0) *ᵥ x)
      = ∑ i, (∑ k, z i k * v k i) ^ 2 := by simp only [energy, hout]
    _ ≤ ∑ i, (∑ k, z i k ^ 2) * ∑ k, v k i ^ 2 :=
        Finset.sum_le_sum fun i _ => Finset.sum_mul_sq_le_sq_mul_sq _ _ _
    _ ≤ ∑ i, p * ∑ k, v k i ^ 2 :=
        Finset.sum_le_sum fun i _ =>
          mul_le_mul_of_nonneg_right (hz i) (Finset.sum_nonneg fun _ _ => sq_nonneg _)
    _ = p * ∑ k, energy (v k) := by
        rw [← Finset.mul_sum, Finset.sum_comm]; rfl
    _ ≤ p * ∑ k, K * energy (fun j => w j k * x j) :=
        mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun k _ => hT _) hp
    _ = p * K * ∑ j, x j ^ 2 * ∑ k, w j k ^ 2 := by
        rw [mul_assoc, ← Finset.mul_sum]
        congr 2
        simp only [energy, Finset.mul_sum]
        rw [Finset.sum_comm]
        exact Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => by ring
    _ ≤ p * K * ∑ j, x j ^ 2 * q :=
        mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun j _ =>
          mul_le_mul_of_nonneg_left (hw j) (sq_nonneg _)) (mul_nonneg hp hK)
    _ = p * q * K * energy x := by
        rw [energy, ← Finset.sum_mul]; ring

end SchurIdempotents
