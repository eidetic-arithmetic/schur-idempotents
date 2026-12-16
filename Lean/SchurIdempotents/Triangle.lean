import SchurIdempotents.Witnesses
namespace SchurIdempotents
open Matrix
open scoped Matrix BigOperators

def triangle (i j : Fin 8) := decide (j ≤ i)

private def certificate : Matrix (Fin 8) (Fin 8) ℝ :=
  !![61, -36, -8, -4, -2, -1, -1, 0;
     25, 52, -40, -10, -5, -3, -1, -1;
     16, 21, 50, -41, -11, -5, -3, -1;
     13, 14, 20, 50, -41, -11, -5, -2;
     11, 11, 14, 19, 50, -41, -10, -4;
     9, 10, 11, 14, 20, 50, -40, -8;
     9, 9, 10, 11, 14, 21, 52, -36;
     8, 9, 9, 11, 13, 16, 25, 61]

set_option maxHeartbeats 1600000 in
private theorem certificate_bound : OpBound certificate 5234 := by
  intro x
  rw [← sub_nonneg]
  have e : 5234 * energy x - energy (certificate *ᵥ x) =
    126*(x 1)^2 +
    44*(x 2)^2 +
    10*(x 3)^2 +
    43*(x 4)^2 +
    62*(x 5)^2 +
    28*(x 6)^2 +
    1*(x 7)^2 +
    14*(x 0 + x 1)^2 +
    13*(x 0 + x 2)^2 +
    22*(x 0 - x 3)^2 +
    4*(x 0 - x 4)^2 +
    43*(x 0 + x 5)^2 +
    1*(x 0 + x 6)^2 +
    19*(x 0 + x 7)^2 +
    27*(x 1 + x 2)^2 +
    10*(x 1 - x 3)^2 +
    3*(x 1 - x 5)^2 +
    34*(x 1 - x 6)^2 +
    11*(x 2 - x 3)^2 +
    23*(x 2 - x 4)^2 +
    12*(x 2 + x 5)^2 +
    37*(x 2 + x 6)^2 +
    5*(x 2 + x 7)^2 +
    14*(x 3 + x 4)^2 +
    17*(x 3 - x 5)^2 +
    16*(x 3 + x 6)^2 +
    38*(x 3 - x 7)^2 +
    25*(x 4 + x 5)^2 +
    2*(x 4 + x 6)^2 +
    27*(x 4 - x 7)^2 +
    24*(x 5 + x 6)^2 +
    14*(x 5 - x 7)^2 +
    27*(x 6 - x 7)^2 := by
    simp [energy,certificate,Matrix.mulVec,dotProduct,Fin.sum_univ_succ]
    ring
  rw [e]
  positivity

set_option maxHeartbeats 1600000 in
/-- An explicit rational certificate excludes triangular truncation already
in dimension eight, without an asymptotic spectral calculation. -/
theorem triangle_large {u : ℝ} (h : SchurBound triangle u) : 2 < u := by
  let x := fun (_ : Fin 8) => (1 : ℝ)
  have e := h certificate 5234 certificate_bound x
  have he : energy ((fun i j => if triangle i j then certificate i j else 0) *ᵥ x)=89629 := by
    norm_num [x,energy,triangle,certificate,Matrix.mulVec,dotProduct,Fin.sum_univ_succ]
  have hx : energy x=8 := by simp [energy,x]
  rw [he,hx] at e
  linarith
end SchurIdempotents
