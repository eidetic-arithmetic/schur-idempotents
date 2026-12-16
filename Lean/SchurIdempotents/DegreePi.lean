import SchurIdempotents.DegreeBound
import Mathlib.Analysis.Real.Pi.Bounds
/-!
# A uniform degree bound at `4/π`

Below the threshold `4/π` the patterns of Proposition A.1 may be taken of size five: the fan `F_5` has
squared norm at least `41/25 > (4/π)²`, and the `4 × 4` inclusive triangle already has squared norm
above `(4/π)²`, by the certificate below. So every mask of norm at most `4/π` with pairwise distinct
columns has fewer than `2^140` ones in each row; the constant does not depend on how close the norm
is to `4/π`.
-/
namespace SchurIdempotents
open Matrix

private def cert4 : Matrix (Fin 4) (Fin 4) ℝ :=
  !![8, -6, -1, -1;
     4, 7, -6, -1;
     3, 3, 7, -6;
     4, 3, 4, 8]

private theorem cert4_bound : OpBound cert4 110 := by
  intro x
  rw [← sub_nonneg]
  have e : 110 * energy x - energy (cert4 *ᵥ x) =
      5 * (x 0 - 1/5 * x 1 - x 2 - 2/5 * x 3) ^ 2 +
      34/5 * (x 1 + 5/17 * x 2 - 27/34 * x 3) ^ 2 +
      41/17 * (x 2 + 44/41 * x 3) ^ 2 +
      11/82 * x 3 ^ 2 := by
    simp [energy, cert4, Matrix.mulVec, dotProduct, Fin.sum_univ_succ]
    ring
  rw [e]
  positivity

/-- The `4 × 4` inclusive triangle has squared Schur norm above `(4/π)²`. -/
theorem triangle4_large {u : ℝ} (h : SchurBound (fun i j : Fin 4 => decide (j ≤ i)) u) :
    (4 / Real.pi) ^ 2 < u := by
  let x : Fin 4 → ℝ := ![10, 8, 7, 6]
  have e := h cert4 110 cert4_bound x
  have he : energy ((fun i j => if decide (j ≤ i) then cert4 i j else 0) *ᵥ x) = 45825 := by
    norm_num [x, energy, cert4, Matrix.mulVec, dotProduct, Fin.sum_univ_succ]
  have hx : energy x = 249 := by
    simp [energy, x, Fin.sum_univ_succ]; norm_num
  rw [he, hx] at e
  have hpi := Real.pi_gt_d2
  have : (4 / Real.pi) ^ 2 < 45825 / 27390 := by
    rw [div_pow, div_lt_div_iff₀ (by positivity) (by norm_num)]
    nlinarith
  linarith

/-- **Uniform degree bound at `4/π`.** If `u ≤ (4/π)²`, every row of a column-separated mask
satisfying the bound `u` has fewer than `2^140` ones. -/
theorem uniform_row_degree_pi (u : ℝ) (hu : u ≤ (4 / Real.pi) ^ 2) :
    ∀ {X Y : Type*} (A : X → Y → Bool), RectBound A u →
      (∀ x y : Y, x ≠ y → ∃ r, A r x ≠ A r y) →
      ∀ (root : X) (s : Finset Y), (∀ y ∈ s, A root y = true) → s.card < 2 ^ 140 := by
  intro X Y A hA sep root s hs
  have hpi := Real.pi_gt_d2
  have h4 : (4 / Real.pi) ^ 2 < 1.63 := by
    rw [div_pow, div_lt_iff₀ (by positivity)]; nlinarith
  have := row_degree_lt_of (u := u) 4 4 (by norm_num) le_rfl
    (fun h => (not_lt_of_ge hu) (triangle4_large h)) (by norm_num; linarith) (by norm_num; linarith)
    A hA sep root s hs
  exact this.trans_eq (by rfl)

end SchurIdempotents
