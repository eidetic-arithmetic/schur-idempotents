import SchurIdempotents.WalkCount
/-!
# A lower bound for the norm of the high-girth graphs

The sign of the adjacency matrix is a contraction. Testing with it bounds the Schur norm below by a
normalized sum of absolute eigenvalues, and a polynomial minorant of the square root turns this
into a finite combination of closed walk counts.
-/
namespace SchurIdempotents
set_option linter.unusedSectionVars false
open Finset SimpleGraph Matrix

/-! ### A polynomial minorant of the square root -/

/-- Coefficients of `(1 - z)^(-1/2)`. -/
noncomputable def ec (i : ℕ) : ℝ := (i.centralBinom : ℝ) / 4 ^ i

lemma ec_pos (i : ℕ) : 0 < ec i := by
  have : (0 : ℝ) < i.centralBinom := by exact_mod_cast i.centralBinom_pos
  rw [ec]; positivity

lemma ec_succ (i : ℕ) : ((i : ℝ) + 1) * ec (i + 1) = (i + 1 / 2) * ec i := by
  have h := Nat.succ_mul_centralBinom_succ i
  have h' : ((i : ℝ) + 1) * ((i + 1).centralBinom : ℝ) = 2 * (2 * i + 1) * i.centralBinom := by
    exact_mod_cast h
  rw [ec, ec, pow_succ]
  field_simp
  linarith

/-- The partial sums. -/
noncomputable def eS (J : ℕ) (z : ℝ) : ℝ := ∑ i ∈ range (J + 1), ec i * z ^ i

lemma eS_nonneg (J : ℕ) {z : ℝ} (hz : 0 ≤ z) : 0 ≤ eS J z :=
  sum_nonneg fun i _ => mul_nonneg (ec_pos i).le (pow_nonneg hz i)

/-- The derivative of the partial sum. -/
noncomputable def eS' (J : ℕ) (z : ℝ) : ℝ := ∑ i ∈ range (J + 1), ec i * (i * z ^ (i - 1))

lemma eS_hasDerivAt (J : ℕ) (z : ℝ) : HasDerivAt (eS J) (eS' J z) z := by
  have : HasDerivAt (fun z => ∑ i ∈ range (J + 1), ec i * z ^ i)
      (∑ i ∈ range (J + 1), ec i * (i * z ^ (i - 1))) z :=
    HasDerivAt.fun_sum fun i _ => (hasDerivAt_pow i z).const_mul (ec i)
  exact this

lemma eS_ode (J : ℕ) (z : ℝ) : (1 - z) * eS' J z = eS J z / 2 - (J + 1 / 2) * ec J * z ^ J := by
  induction J with
  | zero => simp [eS, eS']; ring
  | succ J ih =>
    have h1 : eS' (J + 1) z = eS' J z + ec (J + 1) * ((J + 1 : ℕ) * z ^ J) := by
      rw [eS', sum_range_succ]; rfl
    have h2 : eS (J + 1) z = eS J z + ec (J + 1) * z ^ (J + 1) := by rw [eS, sum_range_succ]; rfl
    have h3 := ec_succ J
    rw [h1, h2, mul_add, ih, pow_succ]
    push_cast
    linear_combination z ^ J * h3

lemma eS_sq_le (J : ℕ) {z : ℝ} (h0 : 0 ≤ z) (h1 : z ≤ 1) : (1 - z) * eS J z ^ 2 ≤ 1 := by
  have hd : ∀ x, HasDerivAt (fun z => (1 - z) * eS J z ^ 2)
      (-(2 * J + 1) * ec J * x ^ J * eS J x) x := by
    intro x
    have h := ((hasDerivAt_id x).const_sub 1).mul ((eS_hasDerivAt J x).pow 2)
    refine h.congr_deriv ?_
    have := eS_ode J x
    simp only [id, Pi.pow_apply]
    push_cast
    linear_combination 2 * eS J x * this
  have hanti : AntitoneOn (fun z => (1 - z) * eS J z ^ 2) (Set.Icc 0 1) := by
    refine antitoneOn_of_deriv_nonpos (convex_Icc 0 1)
      (fun x _ => (hd x).continuousAt.continuousWithinAt)
      (fun x _ => (hd x).differentiableAt.differentiableWithinAt) fun x hx => ?_
    rw [interior_Icc] at hx
    rw [(hd x).deriv]
    have h2 := eS_nonneg J hx.1.le
    have h3 := (ec_pos J).le
    have h4 := pow_nonneg hx.1.le J
    have : 0 ≤ (2 * (J : ℝ) + 1) * ec J * x ^ J * eS J x := by positivity
    linarith
  have h := hanti (Set.left_mem_Icc.mpr zero_le_one) ⟨h0, h1⟩ h0
  have e : eS J 0 = 1 := by
    rw [eS, sum_eq_single 0]
    · simp [ec]
    · intro i _ hi; simp [hi]
    · simp
  simpa [e] using h

/-- The minorant. -/
lemma minorant (J : ℕ) {y : ℝ} (h0 : 0 ≤ y) (h1 : y ≤ 1) : y * eS J (1 - y) ≤ √y := by
  have h := eS_sq_le J (z := 1 - y) (by linarith) (by linarith)
  have h2 := eS_nonneg J (z := 1 - y) (by linarith)
  apply Real.le_sqrt_of_sq_le
  have : (1 - (1 - y)) = y := by ring
  rw [this] at h
  nlinarith

lemma minorant_expand (J : ℕ) (y : ℝ) :
    y * eS J (1 - y) = ∑ k ∈ range (J + 1), ec k * ((1 - y) ^ k - (1 - y) ^ (k + 1)) := by
  rw [eS, mul_sum]
  exact sum_congr rfl fun k _ => by ring

/-! ### The sign of a symmetric matrix -/

section Sign
variable {V : Type} [Fintype V] [DecidableEq V]

lemma energy_eq_dot {J : Type} [Fintype J] (x : J → ℝ) : energy x = x ⬝ᵥ x := by
  simp [energy, dotProduct, sq]

/-- Diagonalization of a real symmetric matrix. -/
lemma exists_diag (M : Matrix V V ℝ) (hM : M.IsHermitian) :
    ∃ (U : Matrix V V ℝ) (l : V → ℝ), Uᵀ * U = 1 ∧ M = U * diagonal l * Uᵀ := by
  refine ⟨hM.eigenvectorUnitary, hM.eigenvalues, ?_, ?_⟩
  · have := UnitaryGroup.star_mul_self hM.eigenvectorUnitary
    simpa [star_eq_conjTranspose] using this
  · have := hM.spectral_theorem
    rw [Unitary.conjStarAlgAut_apply] at this
    simpa [star_eq_conjTranspose, Function.comp_def] using this

lemma energy_orth {U : Matrix V V ℝ} (hU : Uᵀ * U = 1) (x : V → ℝ) : energy (U *ᵥ x) = energy x := by
  rw [energy_eq_dot, energy_eq_dot, dotProduct_mulVec, vecMul_mulVec, hU, vecMul_one]

/-- Testing with the sign of a symmetric matrix. -/
theorem sign_test (M : Matrix V V ℝ) (hM : M.IsHermitian) {K : ℝ} (hK : OpBound M K) :
    ∃ (T : Matrix V V ℝ) (l : V → ℝ), OpBound T 1 ∧ ∑ u, ∑ v, M u v * T u v = ∑ i, |l i| ∧
      (∀ n, ∑ i, l i ^ n = (M ^ n).trace) ∧ ∀ i, l i ^ 2 ≤ K := by
  obtain ⟨U, l, hU, hMU⟩ := exists_diag M hM
  have hU' : U * Uᵀ = 1 := mul_eq_one_comm.mp hU
  let s : V → ℝ := fun i => if 0 ≤ l i then 1 else -1
  refine ⟨U * diagonal s * Uᵀ, l, fun x => ?_, ?_, fun n => ?_, fun i => ?_⟩
  · rw [one_mul, ← mulVec_mulVec, ← mulVec_mulVec, energy_orth hU]
    have h1 : energy (Uᵀ *ᵥ x) = energy x := energy_orth (by rw [transpose_transpose]; exact hU') x
    have h2 : energy (diagonal s *ᵥ (Uᵀ *ᵥ x)) = energy (Uᵀ *ᵥ x) := by
      simp only [energy, mulVec_diagonal]
      refine sum_congr rfl fun i _ => ?_
      simp only [s]; split_ifs <;> ring
    rw [h2, h1]
  · have e1 : ∑ u, ∑ v, M u v * (U * diagonal s * Uᵀ) u v = (M * (U * diagonal s * Uᵀ)ᵀ).trace := by
      rw [Matrix.trace]
      refine sum_congr rfl fun u _ => ?_
      rw [Matrix.diag_apply, Matrix.mul_apply]; rfl
    have e2 : M * (U * diagonal s * Uᵀ)ᵀ = U * diagonal (fun i => l i * s i) * Uᵀ := by
      rw [hMU]
      simp only [transpose_mul, transpose_transpose, diagonal_transpose]
      calc U * diagonal l * Uᵀ * (U * (diagonal s * Uᵀ))
          = U * diagonal l * (Uᵀ * U) * diagonal s * Uᵀ := by simp only [Matrix.mul_assoc]
        _ = _ := by rw [hU, Matrix.mul_one, Matrix.mul_assoc U, diagonal_mul_diagonal]
    rw [e1, e2, trace_mul_cycle, hU, Matrix.one_mul, trace_diagonal]
    refine sum_congr rfl fun i _ => ?_
    simp only [s]
    split_ifs with h
    · rw [abs_of_nonneg h, mul_one]
    · rw [abs_of_neg (not_le.mp h)]; ring
  · have e : M ^ n = U * diagonal (fun i => l i ^ n) * Uᵀ := by
      induction n with
      | zero => simp [hU']
      | succ n ih =>
        rw [pow_succ, ih]
        nth_rewrite 1 [hMU]
        calc U * diagonal (fun i => l i ^ n) * Uᵀ * (U * diagonal l * Uᵀ)
            = U * diagonal (fun i => l i ^ n) * (Uᵀ * U) * diagonal l * Uᵀ := by
              simp only [Matrix.mul_assoc]
          _ = _ := by
              rw [hU, Matrix.mul_one, Matrix.mul_assoc U, diagonal_mul_diagonal]
              simp only [pow_succ]
    rw [e, trace_mul_cycle, hU, Matrix.one_mul, trace_diagonal]
  · have h := hK (U *ᵥ Pi.single i 1)
    have e : M *ᵥ (U *ᵥ Pi.single i 1) = U *ᵥ (l i • Pi.single i 1) := by
      rw [hMU, mulVec_mulVec, Matrix.mul_assoc, hU, Matrix.mul_one, ← mulVec_mulVec]
      congr 1
      ext j
      rw [mulVec_diagonal]
      by_cases hj : j = i
      · subst hj; simp
      · simp [hj]
    rw [e, energy_orth hU, energy_orth hU] at h
    have e2 : energy (Pi.single i (1 : ℝ)) = 1 := by
      simp [energy, Pi.single_apply, ite_pow]
    have e3 : energy (l i • Pi.single i (1 : ℝ)) = l i ^ 2 := by
      simp [energy, Pi.single_apply, ite_pow]
    rw [e2, e3] at h
    linarith

end Sign

/-! ### The bound -/

section Bulk
variable {a b N : ℕ} [NeZero a] [NeZero b]

/-- The real adjacency matrix. -/
noncomputable def adR (a b N : ℕ) [NeZero a] [NeZero b] : Matrix (LV a b N) (LV a b N) ℝ :=
  fun u v => if symMask (liftMask a b N) u v then 1 else 0

lemma adR_eq (u v : LV a b N) : adR a b N u v = (adN a b N u v : ℝ) := by
  rw [adR, adN]
  by_cases h : symMask (liftMask a b N) u v = true
  · have h' : (LG a b N).Adj u v := h
    simp [h, h']
  · have h' : ¬ (LG a b N).Adj u v := h
    simp [h, h']

lemma adR_pow (n : ℕ) (u v : LV a b N) : (adR a b N ^ n) u v = ((adN a b N ^ n) u v : ℝ) := by
  induction n generalizing v with
  | zero => rw [pow_zero, pow_zero, Matrix.one_apply, Matrix.one_apply]; split_ifs <;> simp
  | succ n ih =>
    rw [pow_succ, pow_succ, Matrix.mul_apply, Matrix.mul_apply]
    push_cast
    exact sum_congr rfl fun w _ => by rw [ih, adR_eq]

lemma adR_herm : (adR a b N).IsHermitian := by
  ext u v
  rw [conjTranspose_apply, adR, adR, symMask_comm]; simp

lemma adR_row_sum (u : LV a b N) : ∑ v, adR a b N u v = dg a b (side u) := by
  have h := LG_degree u
  have e : ∀ v, adR a b N u v = if v ∈ (LG a b N).neighborFinset u then 1 else 0 := by
    intro v
    rw [adR]
    by_cases h : symMask (liftMask a b N) u v = true
    · have h' : v ∈ (LG a b N).neighborFinset u := (mem_neighborFinset _ _ _).mpr h
      simp only [h, h', ite_true]
    · have h' : v ∉ (LG a b N).neighborFinset u := fun h1 => h ((mem_neighborFinset _ _ _).mp h1)
      simp [h, h']
  simp only [e]
  rw [sum_ite_mem, univ_inter, sum_const, nsmul_eq_mul, mul_one, h]
  rw [dg]

lemma adR_op : OpBound (adR a b N) (a * b) := by
  intro x
  have h1 : ∀ u, (adR a b N *ᵥ x) u ^ 2 ≤ (dg a b (side u) : ℝ) * ∑ v, adR a b N u v * x v ^ 2 := by
    intro u
    have h := Finset.sum_mul_sq_le_sq_mul_sq univ (fun v => adR a b N u v) (fun v => adR a b N u v * x v)
    have e1 : ∀ v, adR a b N u v * (adR a b N u v * x v) = adR a b N u v * x v := fun v => by
      rw [adR]; split_ifs <;> ring
    have e2 : ∀ v, adR a b N u v ^ 2 = adR a b N u v := fun v => by rw [adR]; split_ifs <;> ring
    have e3 : ∀ v, (adR a b N u v * x v) ^ 2 = adR a b N u v * x v ^ 2 := fun v => by rw [mul_pow, e2]
    simp only [e1, e2, e3, adR_row_sum] at h
    exact h
  have h2 : ∀ u v, (dg a b (side u) : ℝ) * (adR a b N u v * x v ^ 2)
      = dg a b (!side v) * (adR a b N u v * x v ^ 2) := by
    intro u v
    by_cases h : symMask (liftMask a b N) u v = true
    · have h3 := suppG_bip (liftMask a b N) u v h
      have h4 : side u = !side v := by
        revert h3; cases side u <;> cases side v <;> simp
      rw [h4]
    · have : adR a b N u v = 0 := by rw [adR]; simp [h]
      rw [this]; ring
  calc energy (adR a b N *ᵥ x) ≤ ∑ u, (dg a b (side u) : ℝ) * ∑ v, adR a b N u v * x v ^ 2 :=
        sum_le_sum fun u _ => h1 u
    _ = ∑ v, ∑ u, dg a b (!side v) * (adR a b N u v * x v ^ 2) := by
        simp only [mul_sum, h2]; exact sum_comm
    _ = ∑ v, (a * b : ℝ) * x v ^ 2 := by
        refine sum_congr rfl fun v _ => ?_
        have : ∀ u, adR a b N u v = adR a b N v u := fun u => by rw [adR, adR, symMask_comm]
        simp only [this]
        rw [← mul_sum, ← sum_mul, adR_row_sum, ← mul_assoc]
        congr 1
        simp only [dg]; cases side v <;> simp [mul_comm]
    _ = a * b * energy x := by rw [energy, mul_sum]

/-- Normalized moments: closed walks of length `2j`, averaged over the two sides. -/
noncomputable def mom (a b j : ℕ) : ℝ :=
  (b * ((walkL a b (2 * j)).getD 0 0 : ℕ) + a * ((walkL b a (2 * j)).getD 0 0 : ℕ)) / (a * b : ℝ) ^ j

/-- The moments of `1 - y`. -/
noncomputable def momQ (a b k : ℕ) : ℝ := ∑ j ∈ range (k + 1), (-1) ^ j * k.choose j * mom a b j

/-- The lower bound. -/
noncomputable def low (a b J : ℕ) : ℝ :=
  (∑ k ∈ range (J + 1), ec k * (momQ a b k - momQ a b (k + 1))) / 2

lemma trace_pow {ρ : ℕ} (hN : 2 * ρ ≤ N) {n : ℕ} (hn : n ≤ ρ) : (adR a b N ^ n).trace =
    Fintype.card (LK a b N) * (b * ((walkL a b n).getD 0 0 : ℕ) + a * ((walkL b a n).getD 0 0 : ℕ)) := by
  rw [trace]
  have h : ∀ x, (adR a b N ^ n).diag x
      = ((walkL (dg a b (side x)) (dg a b (!side x)) n).getD 0 0 : ℕ) := fun x => by
    rw [diag_apply, adR_pow, closed_walks hN x hn]
  simp only [h]
  rw [Fintype.sum_sum_type]
  simp only [side, Sum.elim_inl, Sum.elim_inr, dg, Bool.not_true, Bool.not_false, ite_true,
    Bool.false_eq_true, ite_false, sum_const, card_univ, Fintype.card_prod, Fintype.card_fin, nsmul_eq_mul]
  push_cast; ring

/-- The normalized squared eigenvalues `y` of the graph lie in `[0, 1]`, their power sums are walk
counts, and the sum of their square roots bounds the Schur norm below. -/
theorem bulk_core {ρ : ℕ} (hN : 2 * ρ ≤ N) {s : ℝ} (hs : 0 ≤ s)
    (h : SchurBound (liftMask a b N) s) : ∃ y : LV a b N → ℝ, (∀ i, 0 ≤ y i) ∧ (∀ i, y i ≤ 1) ∧
      (∀ j, 2 * j ≤ ρ → ∑ i, y i ^ j = Fintype.card (LK a b N) * mom a b j) ∧
      ∑ i, √(y i) ≤ 2 * Fintype.card (LK a b N) * √s := by
  have ha : (0 : ℝ) < a := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne a)
  have hb : (0 : ℝ) < b := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne b)
  have hab : (0 : ℝ) < a * b := mul_pos ha hb
  set κ : ℝ := (Fintype.card (LK a b N) : ℝ) with hκ
  have hκ0 : 0 < κ := by rw [hκ]; exact_mod_cast Fintype.card_pos
  obtain ⟨T, l, hT, hMT, hpow, hl⟩ := sign_test (adR a b N) adR_herm adR_op
  -- power sums of the normalized squared eigenvalues
  set y : LV a b N → ℝ := fun i => l i ^ 2 / (a * b) with hy
  have hy0 : ∀ i, 0 ≤ y i := fun i => by positivity
  have hy1 : ∀ i, y i ≤ 1 := fun i => by rw [hy, div_le_one hab]; exact hl i
  have hp : ∀ j, 2 * j ≤ ρ → ∑ i, y i ^ j = κ * mom a b j := by
    intro j hj
    have e : ∀ i, y i ^ j = l i ^ (2 * j) / (a * b : ℝ) ^ j := fun i => by
      rw [hy, div_pow, pow_mul]
    simp only [e]
    rw [← sum_div, hpow, trace_pow hN hj, mom]
    ring
  have habs : ∑ i, |l i| = √(a * b) * ∑ i, √(y i) := by
    rw [mul_sum]
    refine sum_congr rfl fun i _ => ?_
    rw [hy, ← Real.sqrt_mul hab.le, mul_div_cancel₀ _ hab.ne', Real.sqrt_sq_eq_abs]
  -- the test vector
  let ξ : LV a b N → ℝ := Sum.elim (fun _ => √a) fun _ => √b
  have hE : energy ξ = 2 * (a * b) * κ := by
    rw [energy, Fintype.sum_sum_type]
    simp only [ξ, Sum.elim_inl, Sum.elim_inr, Real.sq_sqrt ha.le, Real.sq_sqrt hb.le, sum_const,
      card_univ, Fintype.card_prod, Fintype.card_fin, nsmul_eq_mul]
    push_cast; rw [← hκ]; ring
  have hsym := (schurBound_symMask_iff (liftMask a b N) hs).mpr h
  have h1 := hsym T 1 hT ξ
  rw [mul_one] at h1
  set z := (fun u v => if symMask (liftMask a b N) u v then T u v else 0) *ᵥ ξ with hz
  have hpair : ∑ u, ξ u * z u = √(a * b) * ∑ i, |l i| := by
    rw [← hMT, mul_sum]
    refine sum_congr rfl fun u _ => ?_
    have hzu : z u = ∑ v, (if symMask (liftMask a b N) u v then T u v else 0) * ξ v := rfl
    rw [hzu, mul_sum, mul_sum]
    refine sum_congr rfl fun v _ => ?_
    rw [adR]
    rcases u with x | x <;> rcases v with w | w
    · simp [symMask]
    · simp only [ξ, Sum.elim_inl, Sum.elim_inr, Real.sqrt_mul ha.le]; split_ifs <;> ring
    · simp only [ξ, Sum.elim_inl, Sum.elim_inr, Real.sqrt_mul ha.le]; split_ifs <;> ring
    · simp [symMask]
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq univ ξ z
  have h2 : (∑ u, ξ u * z u) ^ 2 ≤ (√s * energy ξ) ^ 2 := by
    rw [mul_pow, Real.sq_sqrt hs]
    have h3 : 0 ≤ energy ξ := sum_nonneg fun _ _ => sq_nonneg _
    calc _ ≤ energy ξ * energy z := hcs
      _ ≤ energy ξ * (s * energy ξ) := mul_le_mul_of_nonneg_left h1 h3
      _ = _ := by ring
  have h3 : ∑ u, ξ u * z u ≤ √s * energy ξ :=
    abs_le_of_sq_le_sq' h2 (by rw [hE]; positivity) |>.2
  rw [hpair, habs, hE, ← mul_assoc, Real.mul_self_sqrt hab.le] at h3
  refine ⟨y, hy0, hy1, hp, ?_⟩
  have h5 : (0 : ℝ) < a * b := hab
  have h6 : (a * b) * ∑ i, √(y i) ≤ (a * b) * (2 * κ * √s) := by linarith
  exact le_of_mul_le_mul_left h6 hab

/-- **The bulk bound.** -/
theorem bulk_bound {ρ J : ℕ} (hN : 2 * ρ ≤ N) (hJ : 2 * J + 2 ≤ ρ) {s : ℝ} (hs : 0 ≤ s)
    (h : SchurBound (liftMask a b N) s) : low a b J ≤ √s := by
  obtain ⟨y, hy0, hy1, hp, hle⟩ := bulk_core hN hs h
  set κ : ℝ := (Fintype.card (LK a b N) : ℝ) with hκ
  have hκ0 : 0 < κ := by rw [hκ]; exact_mod_cast Fintype.card_pos
  have hq : ∀ k, 2 * k ≤ ρ → ∑ i, (1 - y i) ^ k = κ * momQ a b k := by
    intro k hk
    have e : ∀ i, (1 - y i) ^ k = ∑ j ∈ range (k + 1), (-1) ^ j * k.choose j * y i ^ j := by
      intro i
      rw [show 1 - y i = -y i + 1 by ring, add_pow]
      refine sum_congr rfl fun j _ => ?_
      rw [neg_pow]; ring
    simp only [e]
    rw [sum_comm, momQ, mul_sum]
    refine sum_congr rfl fun j hj => ?_
    rw [← mul_sum, hp j (by have := mem_range.mp hj; omega)]
    ring
  have hsum : κ * (2 * low a b J) ≤ ∑ i, √(y i) := by
    have e : κ * (2 * low a b J) = ∑ i, y i * eS J (1 - y i) := by
      simp only [minorant_expand]
      rw [sum_comm, low, mul_div_cancel₀ _ two_ne_zero, mul_sum]
      refine sum_congr rfl fun k hk => ?_
      have hk' := mem_range.mp hk
      rw [← mul_sum, sum_sub_distrib, hq k (by omega), hq (k + 1) (by omega)]
      ring
    rw [e]
    exact sum_le_sum fun i _ => minorant J (hy0 i) (hy1 i)
  have h4 : κ * (2 * low a b J) ≤ κ * (2 * √s) := by linarith
  have := le_of_mul_le_mul_left h4 hκ0
  linarith

/-- A bound from the second and fourth moments only. -/
theorem bulk_quad {ρ : ℕ} (hN : 2 * ρ ≤ N) (hρ : 4 ≤ ρ) (ha2 : 2 ≤ a) (hb2 : 2 ≤ b) {s : ℝ}
    (hs : 0 ≤ s) (h : SchurBound (liftMask a b N) s) :
    √a * (1 - (a - 1) / (2 * b)) ≤ √s := by
  have ha : (0 : ℝ) < a := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne a)
  have hb : (0 : ℝ) < b := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne b)
  obtain ⟨y, hy0, hy1, hp, hle⟩ := bulk_core hN hs h
  set κ : ℝ := (Fintype.card (LK a b N) : ℝ) with hκ
  have hκ0 : 0 < κ := by rw [hκ]; exact_mod_cast Fintype.card_pos
  have hsa : √(a : ℝ) ^ 2 = a := Real.sq_sqrt ha.le
  have hsa0 : 0 < √(a : ℝ) := Real.sqrt_pos.mpr ha
  -- tangent inequality
  have ht : ∀ i, √a * (3 * y i - a * y i ^ 2) / 2 ≤ √(y i) := by
    intro i
    set w := √(y i) with hw
    have hw0 : 0 ≤ w := Real.sqrt_nonneg _
    have hwy : y i = w ^ 2 := (Real.sq_sqrt (hy0 i)).symm
    rw [hwy]
    set q := √(a : ℝ) with hq
    rw [← hsa]
    have : w - q * (3 * w ^ 2 - q ^ 2 * (w ^ 2) ^ 2) / 2 = w * (q * w - 1) ^ 2 * (q * w + 2) / 2 := by ring
    have h2 : 0 ≤ w * (q * w - 1) ^ 2 * (q * w + 2) / 2 := by positivity
    linarith
  have hsum := sum_le_sum fun i (_ : i ∈ univ) => ht i
  have e1 : ∑ i, √a * (3 * y i - a * y i ^ 2) / 2 = √a * (3 * (∑ i, y i ^ 1) - a * ∑ i, y i ^ 2) / 2 := by
    simp only [pow_one]
    rw [mul_sum, mul_sum, ← sum_sub_distrib, mul_sum, sum_div]
  have m1 : mom a b 1 = 2 := by
    have e : ∀ d e : ℕ, (walkL d e (2 * 1)).getD 0 0 = d := fun d e => by
      simp [walkL, stepL, outDeg, List.range_succ]
    rw [mom, e, e, pow_one]; field_simp; ring
  have m2 : mom a b 2 = 2 * (a + b - 1) / (a * b) := by
    have e : ∀ d e : ℕ, (walkL d e (2 * 2)).getD 0 0 = d * d + d * (e - 1) := fun d e => by
      simp [walkL, stepL, outDeg, List.range_succ]; ring
    rw [mom, e, e]
    have h1 : ((b - 1 : ℕ) : ℝ) = b - 1 := by rw [Nat.cast_sub (by omega)]; simp
    have h2 : ((a - 1 : ℕ) : ℝ) = a - 1 := by rw [Nat.cast_sub (by omega)]; simp
    push_cast [h1, h2]
    field_simp; ring
  rw [e1, hp 1 (by omega), hp 2 (by omega), m1, m2] at hsum
  have h3 : √a * (3 * (κ * 2) - a * (κ * (2 * (a + b - 1) / (a * b)))) / 2
      = 2 * κ * (√a * (1 - (a - 1) / (2 * b))) := by field_simp; ring
  rw [h3] at hsum
  exact le_of_mul_le_mul_left (hsum.trans hle) (by positivity)

end Bulk

end SchurIdempotents
