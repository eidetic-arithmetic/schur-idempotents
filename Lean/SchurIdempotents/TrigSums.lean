import SchurIdempotents.Path
/-!
# Closed forms for the cycle norms

Telescoping identities give `κ_{2n} = cot(π/4n)/n` and `κ_{2n+1} = 2/((2n+1) sin(π/(4n+2)))`.
Hence even cycles lie strictly below `4/π` and odd cycles strictly above, with
`κ_{2n+1} < 4/π + 1/(2n+1)²`.
-/
namespace SchurIdempotents
open Real Finset

lemma two_sin_mul_sum_cos (θ : ℝ) (n : ℕ) :
    2 * sin (θ / 2) * ∑ k ∈ range n, cos (k * θ) = sin ((n - 1 / 2) * θ) + sin (θ / 2) := by
  induction n with
  | zero =>
    simp only [range_zero, sum_empty, mul_zero, Nat.cast_zero, zero_sub]
    rw [show -(1 / 2) * θ = -(θ / 2) by ring, sin_neg]; ring
  | succ n ih =>
    rw [sum_range_succ, mul_add, ih]
    push_cast
    rw [show ((n : ℝ) + 1 - 1 / 2) * θ = n * θ + θ / 2 by ring,
      show ((n : ℝ) - 1 / 2) * θ = n * θ - θ / 2 by ring, sin_add, sin_sub]
    ring

lemma two_sin_mul_sum_sin (θ : ℝ) (n : ℕ) :
    2 * sin (θ / 2) * ∑ k ∈ range n, sin (k * θ) = cos (θ / 2) - cos ((n - 1 / 2) * θ) := by
  induction n with
  | zero =>
    simp only [range_zero, sum_empty, mul_zero, Nat.cast_zero, zero_sub]
    rw [show -(1 / 2) * θ = -(θ / 2) by ring, cos_neg]; ring
  | succ n ih =>
    rw [sum_range_succ, mul_add, ih]
    push_cast
    rw [show ((n : ℝ) + 1 - 1 / 2) * θ = n * θ + θ / 2 by ring,
      show ((n : ℝ) - 1 / 2) * θ = n * θ - θ / 2 by ring, cos_add, cos_sub]
    ring

/-- The cycle norm as a cosine sum. -/
lemma kappa_eq_sum (N : ℕ) [NeZero N] :
    kappa N = (N : ℝ)⁻¹ * ∑ k ∈ range N, 2 * |cos (π / N * k)| := by
  have hneg : ∑ m : ZMod N, ‖1 + ech (-m)‖ = ∑ m : ZMod N, ‖1 + ech m‖ :=
    Fintype.sum_equiv (Equiv.neg _) _ _ fun m => rfl
  rw [kappa, hneg]
  simp_rw [norm_one_add_ech]
  rw [sum_zmod_val (fun k => 2 * |cos (π / N * k)|)]

/-- Even cycles: `∑_{k<2n} |cos(πk/2n)| = cot(π/4n)`. -/
lemma sum_abs_cos_even (n : ℕ) (hn : 0 < n) :
    ∑ k ∈ range (2 * n), |cos (π / (2 * n) * k)| = cos (π / (4 * n)) / sin (π / (4 * n)) := by
  have hnR : (0 : ℝ) < n := by exact_mod_cast hn
  have hn1 : (1 : ℝ) ≤ n := by exact_mod_cast hn
  set θ := π / (2 * n) with hθ
  have hnθ : (n : ℝ) * θ = π / 2 := by rw [hθ]; field_simp
  rw [two_mul, Finset.sum_range_add]
  have h1 : ∑ k ∈ range n, |cos (θ * k)| = ∑ k ∈ range n, cos (k * θ) := by
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [mul_comm]
    refine abs_of_nonneg (cos_nonneg_of_mem_Icc ⟨?_, ?_⟩)
    · have : 0 ≤ (k : ℝ) * θ := by positivity
      linarith [pi_pos]
    · have hk' : (k : ℝ) ≤ n := by exact_mod_cast (mem_range.mp hk).le
      nlinarith [pi_pos, show 0 ≤ θ by positivity]
  have h2 : ∑ k ∈ range n, |cos (θ * ((n + k : ℕ) : ℝ))| = ∑ k ∈ range n, sin (k * θ) := by
    refine Finset.sum_congr rfl fun k hk => ?_
    have : θ * ((n + k : ℕ) : ℝ) = k * θ + π / 2 := by push_cast; nlinarith [hnθ]
    rw [this, cos_add_pi_div_two, abs_neg]
    refine abs_of_nonneg (sin_nonneg_of_nonneg_of_le_pi (by positivity) ?_)
    have hk' : (k : ℝ) ≤ n := by exact_mod_cast (mem_range.mp hk).le
    nlinarith [pi_pos, show 0 ≤ θ by positivity]
  rw [h1, h2]
  have hs : 0 < sin (θ / 2) := by
    apply sin_pos_of_pos_of_lt_pi (by positivity)
    rw [hθ]; have : π / (2 * n) / 2 ≤ π / 4 := by
      rw [div_div, div_le_div_iff₀ (by positivity) (by norm_num)]; nlinarith [pi_pos, hn1]
    linarith [pi_pos]
  have e1 := two_sin_mul_sum_cos θ n
  have e2 := two_sin_mul_sum_sin θ n
  have hmid : ((n : ℝ) - 1 / 2) * θ = π / 2 - θ / 2 := by nlinarith [hnθ]
  rw [hmid, sin_pi_div_two_sub] at e1
  rw [hmid, cos_pi_div_two_sub] at e2
  have hθ2 : θ / 2 = π / (4 * n) := by rw [hθ]; field_simp; ring
  rw [← hθ2, eq_div_iff hs.ne']
  nlinarith [e1, e2]

/-- Odd cycles: `∑_{k<2n+1} |cos(πk/(2n+1))| = 1/sin(π/(4n+2))`. -/
lemma sum_abs_cos_odd (n : ℕ) :
    ∑ k ∈ range (2 * n + 1), |cos (π / (2 * n + 1) * k)| = 1 / sin (π / (2 * (2 * n + 1))) := by
  set N : ℝ := 2 * n + 1 with hN
  have hNpos : (0 : ℝ) < N := by positivity
  set θ := π / N with hθ
  have hnθ : ((n : ℝ) + 1 / 2) * θ = π / 2 := by rw [hθ, hN]; field_simp
  rw [show 2 * n + 1 = (n + 1) + n by ring, Finset.sum_range_add]
  have h1 : ∑ k ∈ range (n + 1), |cos (θ * k)| = ∑ k ∈ range (n + 1), cos (k * θ) := by
    refine Finset.sum_congr rfl fun k hk => ?_
    rw [mul_comm]
    refine abs_of_nonneg (cos_nonneg_of_mem_Icc ⟨?_, ?_⟩)
    · have : 0 ≤ (k : ℝ) * θ := by positivity
      linarith [pi_pos]
    · have hk' : (k : ℝ) ≤ n := by exact_mod_cast Nat.lt_succ_iff.mp (mem_range.mp hk)
      nlinarith [pi_pos, show 0 ≤ θ by positivity]
  have h2 : ∑ k ∈ range n, |cos (θ * ((n + 1 + k : ℕ) : ℝ))|
      = ∑ k ∈ range n, cos (((n - 1 - k : ℕ) + 1 : ℝ) * θ) := by
    refine Finset.sum_congr rfl fun k hk => ?_
    have hk := mem_range.mp hk
    have hcast : ((n - 1 - k : ℕ) : ℝ) = n - 1 - k := by
      rw [Nat.cast_sub (by omega), Nat.cast_sub (by omega)]; simp
    have : θ * ((n + 1 + k : ℕ) : ℝ) = π - ((n - 1 - k : ℕ) + 1 : ℝ) * θ := by
      rw [hcast]; push_cast; nlinarith [hnθ]
    rw [this, cos_pi_sub, abs_neg]
    refine abs_of_nonneg (cos_nonneg_of_mem_Icc ⟨?_, ?_⟩)
    · have : 0 ≤ ((n - 1 - k : ℕ) + 1 : ℝ) * θ := by positivity
      linarith [pi_pos]
    · rw [hcast]; have hk' : (k : ℝ) + 1 ≤ n := by exact_mod_cast hk
      nlinarith [pi_pos, show 0 ≤ θ by positivity]
  have h3 : ∑ k ∈ range n, cos (((n - 1 - k : ℕ) + 1 : ℝ) * θ)
      = ∑ k ∈ range (n + 1), cos (k * θ) - 1 := by
    have := Finset.sum_range_reflect (fun j => cos (((j : ℕ) + 1 : ℝ) * θ)) n
    rw [this, Finset.sum_range_succ' (fun k => cos ((k : ℝ) * θ))]
    simp
  rw [h1, h2, h3]
  have hs : 0 < sin (θ / 2) := by
    apply sin_pos_of_pos_of_lt_pi (by positivity)
    have : θ ≤ π := by rw [hθ, div_le_iff₀ hNpos]; nlinarith [pi_pos]
    linarith [pi_pos]
  have e1 := two_sin_mul_sum_cos θ (n + 1)
  push_cast at e1
  rw [show ((n : ℝ) + 1 - 1 / 2) * θ = π / 2 by linarith [hnθ], sin_pi_div_two] at e1
  have hθ2 : θ / 2 = π / (2 * (2 * n + 1)) := by rw [hθ, hN]; field_simp
  rw [← hθ2, eq_div_iff hs.ne']
  nlinarith [e1]

/-- Even cycle norms lie strictly below `4/π`. -/
theorem kappa_even_lt (n : ℕ) (hn : 0 < n) [NeZero (2 * n)] : kappa (2 * n) < 4 / π := by
  have hnR : (0 : ℝ) < n := by exact_mod_cast hn
  have hn1 : (1 : ℝ) ≤ n := by exact_mod_cast hn
  rw [kappa_eq_sum, ← Finset.mul_sum]
  push_cast
  rw [sum_abs_cos_even n hn]
  set x := π / (4 * n) with hx
  have hx0 : 0 < x := by positivity
  have hx1 : x < π / 2 := by
    rw [hx, div_lt_div_iff₀ (by positivity) (by norm_num)]; nlinarith [pi_pos, hn1]
  have htan := lt_tan hx0 hx1
  have hc : 0 < cos x := cos_pos_of_mem_Ioo ⟨by linarith [pi_pos], hx1⟩
  have hs : 0 < sin x := sin_pos_of_pos_of_lt_pi hx0 (by linarith [pi_pos])
  rw [tan_eq_sin_div_cos, lt_div_iff₀ hc] at htan
  -- (2n)⁻¹ * (2 * (cos x / sin x)) < 4/π  ⟺  cos x * x < sin x, with x = π/(4n)
  have hgoal : (2 * (n : ℝ))⁻¹ * (2 * (cos x / sin x)) = cos x / sin x / n := by
    field_simp
  rw [hgoal, div_div, div_lt_div_iff₀ (by positivity) pi_pos]
  have : π = 4 * n * x := by rw [hx]; field_simp
  rw [this]
  nlinarith

/-- Odd cycle norms lie strictly above `4/π`, within `1/N²`. -/
theorem kappa_odd_bounds (n : ℕ) [NeZero (2 * n + 1)] :
    4 / π < kappa (2 * n + 1) ∧ kappa (2 * n + 1) < 4 / π + 1 / ((2 * n + 1 : ℝ) ^ 2) := by
  rw [kappa_eq_sum, ← Finset.mul_sum]
  push_cast
  rw [sum_abs_cos_odd n]
  set N : ℝ := 2 * n + 1 with hN
  have hn0 : (0 : ℝ) ≤ n := by positivity
  have hN1 : (1 : ℝ) ≤ N := by rw [hN]; linarith
  set y := π / (2 * N) with hy
  have hy0 : 0 < y := by positivity
  have hs : 0 < sin y := sin_pos_of_pos_of_lt_pi hy0 (by
    rw [hy, div_lt_iff₀ (by positivity)]; nlinarith [pi_pos])
  have hpi : π = 2 * N * y := by rw [hy]; field_simp
  have hsl := sin_lt hy0
  have hsg := sin_gt_sub_cube hy0
  have hy1 : y ≤ 2 := by rw [hy, div_le_iff₀ (by positivity)]; nlinarith [pi_lt_four]
  have hval : N⁻¹ * (2 * (1 / sin y)) = 2 / (N * sin y) := by field_simp
  rw [hval]
  constructor
  · rw [div_lt_div_iff₀ pi_pos (by positivity), hpi]; nlinarith
  · -- 2/(N sin y) < 4/π + 1/N², using sin y > y - y³/6 and y ≤ 2
    have hden : 0 < N * sin y := by positivity
    rw [div_lt_iff₀ hden, hpi]
    have hy2 : y ^ 2 ≤ 4 := by nlinarith
    have hNy : 0 < N * y := by positivity
    have hNy' : N * y = π / 2 := by linarith [hpi]
    have hyb : y ≤ π / 2 := by nlinarith [pi_pos]
    have hp315 := Real.pi_lt_d2
    have h12 : 0 < 12 - 4 * (N * y) - 2 * y ^ 2 := by
      rw [hNy']; nlinarith [pi_pos, mul_le_mul hyb hyb hy0.le (by linarith [pi_pos])]
    have key : 2 < (4 / (2 * N * y) + 1 / N ^ 2) * (N * (y - y ^ 3 / 6)) := by
      field_simp
      nlinarith [mul_pos hy0 h12]
    calc 2 < (4 / (2 * N * y) + 1 / N ^ 2) * (N * (y - y ^ 3 / 6)) := key
      _ ≤ (4 / (2 * N * y) + 1 / N ^ 2) * (N * sin y) := by
          apply mul_le_mul_of_nonneg_left _ (by positivity)
          exact mul_le_mul_of_nonneg_left hsg.le (by positivity)

end SchurIdempotents
