import Mathlib
/-!
# A Riemann sum for `|cos|`

`∑_{k<2n} |cos(πk/(2n))| ≥ 4n/π − 1`, by comparing the decreasing half with an integral of
`cos` and the increasing half with an integral of `sin`.
-/
namespace SchurIdempotents
open Real Finset intervalIntegral

lemma integral_cos_scaled (n : ℕ) (hn : 0 < n) :
    ∫ x in (0 : ℝ)..n, cos (π / (2 * n) * x) = 2 * n / π := by
  have hc : π / (2 * n) ≠ 0 := by positivity
  rw [intervalIntegral.integral_comp_mul_left (fun x => cos x) hc, integral_cos]
  have : π / (2 * n) * (n : ℝ) = π / 2 := by field_simp
  rw [this, mul_zero, sin_pi_div_two, sin_zero, smul_eq_mul]
  field_simp
  norm_num

lemma integral_sin_scaled (n : ℕ) (hn : 0 < n) :
    ∫ x in (0 : ℝ)..n, sin (π / (2 * n) * x) = 2 * n / π := by
  have hc : π / (2 * n) ≠ 0 := by positivity
  rw [intervalIntegral.integral_comp_mul_left (fun x => sin x) hc, integral_sin]
  have : π / (2 * n) * (n : ℝ) = π / 2 := by field_simp
  rw [this, mul_zero, cos_pi_div_two, cos_zero, smul_eq_mul]
  field_simp
  norm_num

lemma sum_cos_ge (n : ℕ) (hn : 0 < n) :
    2 * n / π ≤ ∑ k ∈ range n, cos (π / (2 * n) * k) := by
  have hanti : AntitoneOn (fun x : ℝ => cos (π / (2 * n) * x)) (Set.Icc 0 (0 + n)) := by
    intro x hx y hy hxy
    refine antitoneOn_cos ⟨by have := hx.1; positivity, ?_⟩ ⟨by have := hy.1; positivity, ?_⟩
      (mul_le_mul_of_nonneg_left hxy (by positivity))
    · have h := hx.2; rw [zero_add] at h
      calc π / (2 * n) * x ≤ π / (2 * n) * n := mul_le_mul_of_nonneg_left h (by positivity)
        _ ≤ π := by field_simp; nlinarith [pi_pos]
    · have h := hy.2; rw [zero_add] at h
      calc π / (2 * n) * y ≤ π / (2 * n) * n := mul_le_mul_of_nonneg_left h (by positivity)
        _ ≤ π := by field_simp; nlinarith [pi_pos]
  have := hanti.integral_le_sum
  simp only [zero_add] at this
  rw [integral_cos_scaled n hn] at this
  exact this

lemma sum_sin_succ_ge (n : ℕ) (hn : 0 < n) :
    2 * n / π ≤ ∑ k ∈ range n, sin (π / (2 * n) * ((k + 1 : ℕ) : ℝ)) := by
  have hmono : MonotoneOn (fun x : ℝ => sin (π / (2 * n) * x)) (Set.Icc 0 (0 + n)) := by
    intro x hx y hy hxy
    have hb (z : ℝ) (hz : z ∈ Set.Icc (0 : ℝ) (0 + n)) :
        π / (2 * n) * z ∈ Set.Icc (-(π / 2)) (π / 2) := by
      have h1 := hz.1; have h2 := hz.2; rw [zero_add] at h2
      constructor
      · have : 0 ≤ π / (2 * n) * z := by positivity
        linarith [pi_pos]
      · calc π / (2 * n) * z ≤ π / (2 * n) * n := mul_le_mul_of_nonneg_left h2 (by positivity)
          _ = π / 2 := by field_simp
    exact monotoneOn_sin (hb x hx) (hb y hy) (mul_le_mul_of_nonneg_left hxy (by positivity))
  have := hmono.integral_le_sum
  simp only [zero_add] at this
  rw [integral_sin_scaled n hn] at this
  exact this

/-- `∑_{k<2n} |cos(πk/(2n))| ≥ 4n/π − 1`. -/
theorem sum_abs_cos_ge (n : ℕ) (hn : 0 < n) :
    4 * n / π - 1 ≤ ∑ k ∈ range (2 * n), |cos (π / (2 * n) * k)| := by
  rw [two_mul, Finset.sum_range_add]
  -- first half: the cosines are nonnegative
  have h1 : ∑ k ∈ range n, |cos (π / (2 * n) * k)| = ∑ k ∈ range n, cos (π / (2 * n) * k) := by
    refine Finset.sum_congr rfl fun k hk => abs_of_nonneg (cos_nonneg_of_mem_Icc ⟨?_, ?_⟩)
    · have : 0 ≤ π / (2 * n) * k := by positivity
      linarith [pi_pos]
    · have hk' : (k : ℝ) ≤ n := by exact_mod_cast (mem_range.mp hk).le
      calc π / (2 * n) * k ≤ π / (2 * n) * n := mul_le_mul_of_nonneg_left hk' (by positivity)
        _ = π / 2 := by field_simp
  -- second half: cos(π/2 + x) = -sin x with sin x ≥ 0
  have h2 : ∑ k ∈ range n, |cos (π / (2 * n) * ((n + k : ℕ) : ℝ))|
      = ∑ k ∈ range n, sin (π / (2 * n) * k) := by
    refine Finset.sum_congr rfl fun k hk => ?_
    have : π / (2 * n) * ((n + k : ℕ) : ℝ) = π / (2 * n) * k + π / 2 := by
      push_cast; field_simp; ring
    rw [this, cos_add_pi_div_two, abs_neg]
    refine abs_of_nonneg (sin_nonneg_of_nonneg_of_le_pi (by positivity) ?_)
    have hk' : (k : ℝ) ≤ n := by exact_mod_cast (mem_range.mp hk).le
    calc π / (2 * n) * k ≤ π / (2 * n) * n := mul_le_mul_of_nonneg_left hk' (by positivity)
      _ = π / 2 := by field_simp
      _ ≤ π := by linarith [pi_pos]
  -- shift the sine sum by one index
  have h3 : ∑ k ∈ range n, sin (π / (2 * n) * k)
      = ∑ k ∈ range n, sin (π / (2 * n) * ((k + 1 : ℕ) : ℝ)) - 1 := by
    have := Finset.sum_range_succ' (fun k => sin (π / (2 * n) * (k : ℝ))) n
    rw [Finset.sum_range_succ] at this
    have hn' : π / (2 * n) * (n : ℝ) = π / 2 := by field_simp
    simp only [hn', sin_pi_div_two, Nat.cast_zero, mul_zero, sin_zero, add_zero] at this
    linarith
  rw [h1, h2, h3]
  have := sum_cos_ge n hn
  have := sum_sin_succ_ge n hn
  have e : 4 * (n : ℝ) / π = 2 * n / π + 2 * n / π := by ring
  linarith

end SchurIdempotents
