import SchurIdempotents.Circulant
import SchurIdempotents.RiemannCos
/-!
# The path lower bound

The mask `P_N` of a path on `2N` vertices is the diagonal and superdiagonal of an `N × N` matrix.
Testing it against the real parts of the circulant with multipliers
`conj(1+ω^{-m})/|1+ω^{-m}|` on the all-ones vector gives `‖P_N‖² ≥ (1 − 1/N) κ_N²`, where
`κ_N = N⁻¹ ∑_m |1+ω^m|` is the norm of the cycle. For even `N = 2n` a Riemann sum gives
`κ_{2n} ≥ 4/π − 1/n`, so the squared norms of paths exceed every `u < (4/π)²`.
-/
namespace SchurIdempotents
open Finset Matrix Complex ComplexConjugate

/-- Diagonal and superdiagonal of an `N × N` matrix; indices mod `N` with the wraparound
entry `(-1, 0)` removed. -/
def pathMask {N : ℕ} (i j : ZMod N) : Bool := decide ((j = i ∨ j = i + 1) ∧ ¬ (i = -1 ∧ j = 0))

variable {N : ℕ} [NeZero N]

/-- The norm of the `N`-cycle, as a normalized sum. -/
noncomputable def kappa (N : ℕ) [NeZero N] : ℝ := (N : ℝ)⁻¹ * ∑ m : ZMod N, ‖1 + ech (-m)‖

/-- The test multipliers. -/
noncomputable def mult (m : ZMod N) : ℂ := conj (1 + ech (-m)) / (‖1 + ech (-m)‖ : ℂ)

lemma mult_normSq (m : ZMod N) : normSq (mult m) ≤ 1 := by
  rw [mult, normSq_div, normSq_conj, normSq_ofReal, normSq_eq_norm_sq, sq]
  exact div_self_le_one _

lemma mult_pair (m : ZMod N) : mult m * (1 + ech (-m)) = (‖1 + ech (-m)‖ : ℂ) := by
  rcases eq_or_ne ‖1 + ech (-m)‖ 0 with h | h
  · have hw : 1 + ech (-m) = 0 := norm_eq_zero.mp h
    simp [mult, hw]
  · have h' : (‖1 + ech (-m)‖ : ℂ) ≠ 0 := by exact_mod_cast h
    rw [mult, div_mul_eq_mul_div, mul_comm (conj _), mul_conj, normSq_eq_norm_sq,
      div_eq_iff h']
    push_cast; ring

/-- Each row of the masked test matrix, away from the last, sums to `κ_N`. -/
lemma path_row (hN : 2 ≤ N) (i : ZMod N) (hi : i ≠ -1) :
    ((fun i j => if pathMask i j then (circ mult i j).re else 0) *ᵥ fun _ => (1 : ℝ)) i
      = kappa N := by
  have : Fact (1 < N) := ⟨hN⟩
  have h1 : (1 : ZMod N) ≠ 0 := one_ne_zero
  have hne : i ≠ i + 1 := fun h => h1 (by simp at h)
  simp only [mulVec, dotProduct, mul_one]
  rw [Fintype.sum_eq_add i (i + 1) hne (fun j hj => by simp [pathMask, hj.1, hj.2])]
  simp only [pathMask, true_or, or_true, true_and, hi, false_and, not_false_eq_true,
    decide_true, ite_true]
  rw [← Complex.add_re, circ, circ, ← mul_add, ← Finset.sum_add_distrib]
  have hterm (m : ZMod N) : mult m * ech (m * (i - i)) + mult m * ech (m * (i - (i + 1)))
      = (‖1 + ech (-m)‖ : ℂ) := by
    rw [← mult_pair, sub_self, mul_zero, ech_zero, show i - (i + 1) = -1 by ring, mul_neg_one]
    ring
  simp_rw [hterm]
  rw [kappa, ← Complex.ofReal_natCast, ← Complex.ofReal_inv, ← Complex.ofReal_sum,
    ← Complex.ofReal_mul, Complex.ofReal_re]

/-- Squared norm of the path mask: `(N − 1) κ_N² ≤ u N`. -/
theorem path_bound (hN : 2 ≤ N) {u : ℝ} (h : SchurBound (pathMask (N := N)) u) :
    ((N : ℝ) - 1) * kappa N ^ 2 ≤ u * N := by
  have hb := h _ 1 (circ_re_opBound mult mult_normSq) (fun _ => (1 : ℝ))
  have he1 : energy (fun _ : ZMod N => (1 : ℝ)) = N := by simp [energy]
  rw [he1, mul_one] at hb
  refine le_trans ?_ hb
  rw [energy]
  calc ((N : ℝ) - 1) * kappa N ^ 2
      = ∑ i ∈ univ.erase (-1 : ZMod N), kappa N ^ 2 := by
        rw [Finset.sum_const, Finset.card_erase_of_mem (mem_univ _), card_univ, ZMod.card,
          nsmul_eq_mul, Nat.cast_sub (by have := NeZero.ne N; omega)]
        simp
    _ = ∑ i ∈ univ.erase (-1 : ZMod N),
          ((fun i j => if pathMask i j then (circ mult i j).re else 0) *ᵥ fun _ => (1 : ℝ)) i ^ 2 :=
        Finset.sum_congr rfl fun i hi => by rw [path_row hN i (ne_of_mem_erase hi)]
    _ ≤ _ := Finset.sum_le_sum_of_subset_of_nonneg (erase_subset _ _)
          (fun _ _ _ => sq_nonneg _)

lemma norm_one_add_exp (θ : ℝ) : ‖1 + exp (θ * I)‖ = 2 * |Real.cos (θ / 2)| := by
  rw [norm_def, normSq_apply]
  simp only [add_re, one_re, exp_ofReal_mul_I_re, add_im, one_im, exp_ofReal_mul_I_im, zero_add]
  have h : (1 + Real.cos θ) * (1 + Real.cos θ) + Real.sin θ * Real.sin θ
      = (2 * Real.cos (θ / 2)) ^ 2 := by
    have h1 := Real.cos_sq (θ / 2)
    rw [show 2 * (θ / 2) = θ by ring] at h1
    have h2 := Real.sin_sq_add_cos_sq θ
    nlinarith [h1, h2]
  rw [h, Real.sqrt_sq_eq_abs, abs_mul, abs_two]

lemma norm_one_add_ech (m : ZMod N) :
    ‖1 + ech m‖ = 2 * |Real.cos (Real.pi / N * m.val)| := by
  have e : (2 * ((Real.pi : ℝ) : ℂ) * I * ((m.val : ℕ) : ℂ) / ((N : ℕ) : ℂ))
      = ((2 * Real.pi * m.val / N : ℝ) : ℂ) * I := by push_cast; ring
  rw [ech, ZMod.stdAddChar_apply, ZMod.toCircle_apply, e, norm_one_add_exp,
    show 2 * Real.pi * (m.val : ℝ) / N / 2 = Real.pi / N * m.val by ring]

lemma sum_zmod_val (f : ℕ → ℝ) : ∑ m : ZMod N, f m.val = ∑ k ∈ range N, f k := by
  obtain ⟨k, rfl⟩ : ∃ k, N = k + 1 := ⟨N - 1, by have := NeZero.ne N; omega⟩
  exact Fin.sum_univ_eq_sum_range f (k + 1)

/-- The Riemann sum bound for even cycles: `κ_{2n} ≥ 4/π − 1/n`. -/
theorem kappa_even_ge (n : ℕ) (hn : 0 < n) [NeZero (2 * n)] :
    4 / Real.pi - 1 / n ≤ kappa (2 * n) := by
  have hneg : ∑ m : ZMod (2 * n), ‖1 + ech (-m)‖ = ∑ m : ZMod (2 * n), ‖1 + ech m‖ :=
    Fintype.sum_equiv (Equiv.neg _) _ _ fun m => rfl
  rw [kappa, hneg]
  simp_rw [norm_one_add_ech]
  rw [sum_zmod_val (fun k => 2 * |Real.cos (Real.pi / ((2 * n : ℕ) : ℝ) * k)|),
    ← Finset.mul_sum]
  have h := sum_abs_cos_ge n hn
  push_cast at h ⊢
  have hn' : (0 : ℝ) < n := by exact_mod_cast hn
  rw [← sub_nonneg]
  have : (2 * (n : ℝ))⁻¹ * (2 * ∑ k ∈ range (2 * n), |Real.cos (Real.pi / (2 * n) * k)|)
      - (4 / Real.pi - 1 / n)
      = (∑ k ∈ range (2 * n), |Real.cos (Real.pi / (2 * n) * k)| - (4 * n / Real.pi - 1)) / n := by
    field_simp
  rw [this]
  exact div_nonneg (by linarith) hn'.le

/-- Explicit form: if `u < (4/π)²` and `n > 8 / ((4/π)² - u)`, the path on `2n` vertices fails
the bound `u`. -/
theorem path_fails_of {u : ℝ} (hu : u < (4 / Real.pi) ^ 2) (n : ℕ)
    (hn : 8 / ((4 / Real.pi) ^ 2 - u) < n) :
    0 < n ∧ ∀ [NeZero (2 * n)], ¬ SchurBound (pathMask (N := 2 * n)) u := by
  have hpi3 := Real.pi_gt_three
  have hpi4 := Real.pi_lt_four
  have hk : 0 < 4 / Real.pi := by positivity
  have hk1 : 4 / Real.pi < 2 := by rw [div_lt_iff₀ (by linarith)]; linarith
  set g := (4 / Real.pi) ^ 2 - u with hg
  have hgpos : 0 < g := by linarith
  have hnpos : 0 < n := by
    have : (0 : ℝ) < n := lt_trans (by positivity) hn
    exact_mod_cast this
  refine ⟨hnpos, fun h => ?_⟩
  have hN : 2 ≤ 2 * n := by omega
  have hb := path_bound hN h
  have hkap := kappa_even_ge n hnpos
  have hn' : (1 : ℝ) ≤ n := by exact_mod_cast hnpos
  push_cast at hb
  -- the path bound forces `u ≥ (1 − 1/(2n)) κ²`, which exceeds `u` for this `n`
  have hκ0 : 0 ≤ 4 / Real.pi - 1 / n := by
    have : 1 / (n : ℝ) ≤ 1 := by rw [div_le_one (by linarith)]; exact hn'
    have : 1 < 4 / Real.pi := by rw [lt_div_iff₀ (by linarith)]; linarith
    linarith
  have hgn : 8 / (n : ℝ) < g := by
    rw [div_lt_iff₀ (by linarith)]; rw [div_lt_iff₀ hgpos] at hn; linarith
  have hsq : (4 / Real.pi - 1 / n) ^ 2 ≤ kappa (2 * n) ^ 2 := pow_le_pow_left₀ hκ0 hkap 2
  set k := 4 / Real.pi
  set t := 1 / (n : ℝ)
  have ht0 : 0 < t := by positivity
  have ht1 : t ≤ 1 := by simp only [t]; rw [div_le_one (by linarith)]; exact hn'
  have h8 : 8 * t < g := by have : 8 / (n : ℝ) = 8 * t := by simp [t]; ring
                            linarith
  -- (2n - 1) κ² ≤ 2 u n, i.e. (1 - t/2) κ² ≤ u
  have hmain : (1 - t / 2) * kappa (2 * n) ^ 2 ≤ u := by
    have hn2 : (0 : ℝ) < 2 * n := by linarith
    have e : (1 - t / 2) = (2 * n - 1) / (2 * n) := by simp only [t]; field_simp
    rw [e, div_mul_eq_mul_div, div_le_iff₀ hn2]
    linarith [hb]
  have hk2 : k < 2 := hk1
  have a1 : 2 * k * t ≤ 4 * t := by nlinarith
  have a2 : k ^ 2 * t / 2 ≤ 2 * t := by
    have : k ^ 2 ≤ 4 := by nlinarith
    nlinarith
  have a3 : t ^ 3 / 2 ≤ t / 2 := by
    have : t ^ 2 ≤ 1 := by nlinarith
    nlinarith
  have expand : (1 - t / 2) * (k - t) ^ 2
      = k ^ 2 - 2 * k * t + t ^ 2 - k ^ 2 * t / 2 + k * t ^ 2 - t ^ 3 / 2 := by ring
  have hlow : k ^ 2 - 8 * t ≤ (1 - t / 2) * (k - t) ^ 2 := by
    rw [expand]; nlinarith [sq_nonneg t, mul_nonneg hk.le (sq_nonneg t)]
  have : (1 - t / 2) * (k - t) ^ 2 ≤ (1 - t / 2) * kappa (2 * n) ^ 2 :=
    mul_le_mul_of_nonneg_left hsq (by linarith)
  linarith

/-- For every `u < (4/π)²` some even path has squared Schur norm above `u`. -/
theorem exists_path_gt {u : ℝ} (hu : u < (4 / Real.pi) ^ 2) :
    ∃ n : ℕ, 0 < n ∧ ∀ [NeZero (2 * n)], ¬ SchurBound (pathMask (N := 2 * n)) u := by
  obtain ⟨n, hn⟩ := exists_nat_gt (8 / ((4 / Real.pi) ^ 2 - u))
  exact ⟨n, path_fails_of hu n hn⟩

end SchurIdempotents
