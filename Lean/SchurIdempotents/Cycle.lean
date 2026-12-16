import SchurIdempotents.Path
import SchurIdempotents.Factorization
import SchurIdempotents.Finiteness
/-!
# The cycle norms

The mask `C_N` of `{0, 1} ⊆ ℤ/N` has Schur norm exactly `κ_N`. The lower bound is the circulant
test of `Path.lean` on all rows. The upper bound is a real factorization: split each Fourier
coefficient `1 + ω^m` as `(λ/√|λ|)·√|λ|` and take real and imaginary parts (Lemma 3.1(d) for
circulants).
-/
namespace SchurIdempotents
open Finset Matrix Complex ComplexConjugate

/-- The cycle mask on `ℤ/N`. -/
def cycleMask {N : ℕ} (i j : ZMod N) : Bool := decide (j = i ∨ j = i + 1)

variable {N : ℕ} [NeZero N]

lemma cycle_row (hN : 2 ≤ N) (i : ZMod N) :
    ((fun i j => if cycleMask i j then (circ mult i j).re else 0) *ᵥ fun _ => (1 : ℝ)) i
      = kappa N := by
  have : Fact (1 < N) := ⟨hN⟩
  have h1 : (1 : ZMod N) ≠ 0 := one_ne_zero
  have hne : i ≠ i + 1 := fun h => h1 (by simp at h)
  simp only [mulVec, dotProduct, mul_one]
  rw [Fintype.sum_eq_add i (i + 1) hne (fun j hj => by simp [cycleMask, hj.1, hj.2])]
  simp only [cycleMask, true_or, or_true, decide_true, ite_true]
  rw [← Complex.add_re, circ, circ, ← mul_add, ← Finset.sum_add_distrib]
  have hterm (m : ZMod N) : mult m * ech (m * (i - i)) + mult m * ech (m * (i - (i + 1)))
      = (‖1 + ech (-m)‖ : ℂ) := by
    rw [← mult_pair, sub_self, mul_zero, ech_zero, show i - (i + 1) = -1 by ring, mul_neg_one]
    ring
  simp_rw [hterm]
  rw [kappa, ← Complex.ofReal_natCast, ← Complex.ofReal_inv, ← Complex.ofReal_sum,
    ← Complex.ofReal_mul, Complex.ofReal_re]

/-- Lower bound for the cycle: `κ_N² ≤ u`. -/
theorem cycle_lower (hN : 2 ≤ N) {u : ℝ} (h : SchurBound (cycleMask (N := N)) u) :
    kappa N ^ 2 ≤ u := by
  have hb := h _ 1 (circ_re_opBound mult mult_normSq) (fun _ => (1 : ℝ))
  have he1 : energy (fun _ : ZMod N => (1 : ℝ)) = N := by simp [energy]
  have hNpos : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne N)
  rw [he1, mul_one] at hb
  have hE : energy ((fun (i j : ZMod N) => if cycleMask i j then (circ mult i j).re else 0) *ᵥ
      fun _ => (1 : ℝ)) = N * kappa N ^ 2 := by
    simp only [energy, cycle_row hN, sum_const, card_univ, ZMod.card, nsmul_eq_mul]
  rw [hE] at hb
  nlinarith

/-- The Fourier coefficients of the cycle and their factor vectors. -/
noncomputable def lam (m : ZMod N) : ℂ := 1 + ech m
noncomputable def zc (x m : ZMod N) : ℂ := lam m / (Real.sqrt ‖lam m‖ : ℂ) * ech (m * x)
noncomputable def wc (y m : ZMod N) : ℂ := (Real.sqrt ‖lam m‖ : ℂ) * ech (m * y)

lemma normSq_ech (x : ZMod N) : normSq (ech x) = 1 := by
  have := ech_mul_conj x; rw [mul_conj] at this; exact_mod_cast this

lemma normSq_zc (x m : ZMod N) : normSq (zc x m) = ‖lam m‖ := by
  rw [zc, normSq_mul, normSq_ech, mul_one, normSq_div, normSq_ofReal, normSq_eq_norm_sq]
  rcases eq_or_ne ‖lam m‖ 0 with h | h
  · simp [h]
  · rw [Real.mul_self_sqrt (norm_nonneg _)]; field_simp

lemma normSq_wc (y m : ZMod N) : normSq (wc y m) = ‖lam m‖ := by
  rw [wc, normSq_mul, normSq_ech, mul_one, normSq_ofReal, Real.mul_self_sqrt (norm_nonneg _)]

lemma zc_mul_conj_wc (x y m : ZMod N) : zc x m * conj (wc y m) = lam m * ech (m * (x - y)) := by
  rcases eq_or_ne ‖lam m‖ 0 with h | h
  · have : lam m = 0 := norm_eq_zero.mp h
    simp [zc, this]
  · have hs : (Real.sqrt ‖lam m‖ : ℂ) ≠ 0 := by
      exact_mod_cast (Real.sqrt_pos.mpr (lt_of_le_of_ne (norm_nonneg _) (Ne.symm h))).ne'
    rw [zc, wc, map_mul, Complex.conj_ofReal, conj_ech,
      show m * (x - y) = m * x + -(m * y) by ring, ech_add]
    field_simp

/-- The cycle as a circulant: `N⁻¹ ∑_m (1 + ω^m) ω^{m(x−y)}` is its indicator. -/
lemma cycle_circ (hN : 2 ≤ N) (x y : ZMod N) :
    (N : ℂ)⁻¹ * ∑ m, lam m * ech (m * (x - y)) = if cycleMask x y then 1 else 0 := by
  have : Fact (1 < N) := ⟨hN⟩
  have hNc : (N : ℂ) ≠ 0 := by exact_mod_cast NeZero.ne N
  have h10 : (1 : ZMod N) ≠ 0 := one_ne_zero
  have hsplit : ∑ m, lam m * ech (m * (x - y))
      = ∑ m, ech ((x - y) * m) + ∑ m, ech ((x - y + 1) * m) := by
    rw [← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun m _ => ?_
    rw [lam, add_mul, one_mul, ← ech_add, mul_comm m,
      show (x - y + 1) * m = m + (x - y) * m by ring]
  have hc : cycleMask x y = decide (x - y = 0 ∨ x - y + 1 = 0) := by
    unfold cycleMask
    apply decide_eq_decide.mpr
    constructor
    · rintro (h | h)
      · left; rw [h, sub_self]
      · right; rw [h]; ring
    · rintro (h | h)
      · left; exact (sub_eq_zero.mp h).symm
      · right; linear_combination -h
  rw [hsplit, sum_ech, sum_ech, hc]
  by_cases h1 : x - y = 0
  · have h2 : ¬ (x - y + 1 = 0) := by rw [h1, zero_add]; exact h10
    rw [ite_eq_left h1, ite_eq_right h2, add_zero, inv_mul_cancel₀ hNc]
    simp [h1]
  · by_cases h2 : x - y + 1 = 0
    · rw [ite_eq_right h1, ite_eq_left h2, zero_add, inv_mul_cancel₀ hNc]
      simp [h2]
    · rw [ite_eq_right h1, ite_eq_right h2, add_zero, mul_zero]
      simp [h1, h2]

/-- A real factorization of the cycle with both sides of squared length `κ_N`. -/
theorem cycle_factor (hN : 2 ≤ N) : ∃ Z W : ZMod N → ZMod N × Bool → ℝ,
    (∀ x, ∑ p, Z x p ^ 2 = kappa N) ∧ (∀ y, ∑ p, W y p ^ 2 = kappa N) ∧
    ∀ x y, (if cycleMask x y then (1 : ℝ) else 0) = ∑ p, Z x p * W y p := by
  have hNpos : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne N)
  have hkap : kappa N = (N : ℝ)⁻¹ * ∑ m : ZMod N, ‖lam m‖ := by
    have e : (∑ m : ZMod N, ‖1 + ech (-m)‖) = ∑ m : ZMod N, ‖lam m‖ :=
      Fintype.sum_equiv (Equiv.neg _) _ _ fun m => by rw [lam]; rfl
    rw [kappa, e]
  let Z : ZMod N → ZMod N × Bool → ℝ := fun x p =>
    (Real.sqrt N)⁻¹ * (if p.2 then (zc x p.1).im else (zc x p.1).re)
  let W : ZMod N → ZMod N × Bool → ℝ := fun y p =>
    (Real.sqrt N)⁻¹ * (if p.2 then (wc y p.1).im else (wc y p.1).re)
  have hsqN : Real.sqrt N ^ 2 = N := Real.sq_sqrt hNpos.le
  have hpair (x y : ZMod N) : ∑ p, Z x p * W y p
      = (N : ℝ)⁻¹ * ∑ m, (zc x m * conj (wc y m)).re := by
    rw [Fintype.sum_prod_type, Finset.mul_sum]
    refine Finset.sum_congr rfl fun m _ => ?_
    simp only [Fintype.sum_bool, Z, W, ite_true, Bool.false_eq_true, ite_false, mul_re, conj_re,
      conj_im]
    have : (Real.sqrt N)⁻¹ * (Real.sqrt N)⁻¹ = (N : ℝ)⁻¹ := by
      rw [← mul_inv, ← sq, hsqN]
    linear_combination (zc x m).im * (wc y m).im * this + (zc x m).re * (wc y m).re * this
  have hnormZ (x : ZMod N) : ∑ p, Z x p ^ 2 = (N : ℝ)⁻¹ * ∑ m : ZMod N, ‖lam m‖ := by
    rw [Fintype.sum_prod_type, Finset.mul_sum]
    refine Finset.sum_congr rfl fun m _ => ?_
    simp only [Fintype.sum_bool, Z, ite_true, Bool.false_eq_true, ite_false, mul_pow, inv_pow, hsqN]
    rw [← normSq_zc x m, normSq_apply]; ring
  have hnormW (y : ZMod N) : ∑ p, W y p ^ 2 = (N : ℝ)⁻¹ * ∑ m : ZMod N, ‖lam m‖ := by
    rw [Fintype.sum_prod_type, Finset.mul_sum]
    refine Finset.sum_congr rfl fun m _ => ?_
    simp only [Fintype.sum_bool, W, ite_true, Bool.false_eq_true, ite_false, mul_pow, inv_pow, hsqN]
    rw [← normSq_wc y m, normSq_apply]; ring
  refine ⟨Z, W, fun x => (hnormZ x).trans hkap.symm, fun y => (hnormW y).trans hkap.symm,
    fun x y => ?_⟩
  rw [hpair]
  simp_rw [zc_mul_conj_wc]
  have := congrArg Complex.re (cycle_circ hN x y)
  rw [show ((N : ℂ))⁻¹ = (((N : ℝ)⁻¹ : ℝ) : ℂ) by push_cast; rfl, Complex.re_ofReal_mul,
    Complex.re_sum] at this
  rw [this]
  split_ifs <;> simp

/-- Upper bound for the cycle: `SchurBound C_N (κ_N²)`, by a real factorization. -/
theorem cycle_upper (hN : 2 ≤ N) : SchurBound (cycleMask (N := N)) (kappa N * kappa N) := by
  obtain ⟨Z, W, hZ, hW, hA⟩ := cycle_factor hN
  exact SchurBound.of_factorization Z W (by rw [← hZ 0]; positivity) (fun x => (hZ x).le)
    (fun y => (hW y).le) hA

/-- For finite masks, `rnorm` is determined by the bounds. -/
lemma rnorm_eq_of_bounds {I J : Type} [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J]
    {A : I → J → Bool} {κ : ℝ} (hκ : 0 ≤ κ) (hup : SchurBound A (κ * κ))
    (hlow : ∀ u, SchurBound A u → κ ^ 2 ≤ u) : rnorm A = κ := by
  have hset : {t : ℝ | 0 ≤ t ∧ RectBound A (t ^ 2)} = Set.Ici κ := by
    ext t
    simp only [Set.mem_ofPred_eq, Set.mem_Ici]
    constructor
    · rintro ⟨ht, hA⟩
      have := hlow _ (hA id id Function.injective_id Function.injective_id)
      nlinarith
    · intro ht
      refine ⟨hκ.trans ht, (hup.mono ?_).rect⟩
      nlinarith
  rw [rnorm, hset, csInf_Ici]

/-- The Schur norm of the `N`-cycle is `κ_N`. -/
theorem rnorm_cycle (hN : 2 ≤ N) : rnorm (cycleMask (N := N)) = kappa N := by
  have hk : 0 ≤ kappa N := by rw [kappa]; positivity
  exact rnorm_eq_of_bounds hk (cycle_upper hN) fun u h => cycle_lower hN h

end SchurIdempotents
