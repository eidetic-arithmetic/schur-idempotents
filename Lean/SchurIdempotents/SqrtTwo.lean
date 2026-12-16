import SchurIdempotents.HalfLine
/-!
# Two ones per row: the norms from `1.407` to `√2`

The graphs with `a` ones per row and two ones per column give an interval of norms for every `a`.
For `a ≥ 26` consecutive intervals overlap, and they approach `√2`. Both bounds are in closed form.
-/
namespace SchurIdempotents
open Finset Matrix

/-! ### The upper bound -/

/-- The upper bound divided by `√2`, with `d = 1 / (a - 1)`. -/
noncomputable def upTwo (d : ℝ) : ℝ :=
  (1 - d) * (1 + 8661 / 10000 * d + (1 / 8 + 8166 / 10000) * d ^ 2 + 4 / 10 * d ^ 3)
    + 14143 / 10000 * d ^ 3

set_option maxHeartbeats 2000000 in
/-- The factorization obtained from the rows of the coefficient matrix by orthogonalization. -/
theorem factor_col_two {a : ℕ} (ha : 26 ≤ a) : HasFactor a 2 (√2 * upTwo ((a : ℝ) - 1)⁻¹) := by
  have ha' : (26 : ℝ) ≤ a := by exact_mod_cast ha
  obtain ⟨d, hd⟩ : ∃ d, d = ((a : ℝ) - 1)⁻¹ := ⟨_, rfl⟩
  have hd0 : 0 < d := by rw [hd]; exact inv_pos.mpr (by linarith)
  have hd1 : d ≤ 1 / 25 := by
    rw [hd, inv_le_comm₀ (by linarith) (by norm_num)]; linarith
  have h2 : √2 ^ 2 = (2 : ℝ) := Real.sq_sqrt (by norm_num)
  have hs0 : 0 < √(2 : ℝ) := by positivity
  have hs1 : √(2 : ℝ) < 14143 / 10000 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  have e0 : ∀ i, coR a 2 (2 * i) = 1 := fun i => by simp [coR]; norm_num
  have e1 : ∀ i, coR a 2 (2 * i + 1) = d := fun i => by simp [coR, hd]
  have f0 : ∀ i, coR 2 a (2 * i) = d := fun i => by simp [coR, hd]
  have f1 : ∀ i, coR 2 a (2 * i + 1) = 1 := fun i => by simp [coR]; norm_num
  have c0 := e0 0; have c1 := e1 0; have c2 := e0 1; have c3 := e1 1; have c4 := e0 2
  have c5 := e1 2; have c6 := e0 3
  have g0 := f0 0; have g1 := f1 0; have g2 := f0 1; have g3 := f1 1; have g4 := f0 2
  have g5 := f1 2; have g6 := f0 3
  norm_num at c0 c1 c2 c3 c4 c5 c6 g0 g1 g2 g3 g4 g5 g6
  set x0 := 1 + d ^ 2 / 8 with hx0
  obtain ⟨t0, ht0, hT0⟩ : ∃ t : ℝ, 0 < t ∧ t ^ 2 = √2 / 2 * x0 :=
    ⟨√(√2 / 2 * x0), by positivity, Real.sq_sqrt (by positivity)⟩
  obtain ⟨t1, ht1, hT1⟩ : ∃ t : ℝ, 0 < t ∧ t ^ 2 = √2 / 6 * (8661 / 10000 * d) :=
    ⟨√(√2 / 6 * (8661 / 10000 * d)), by positivity, Real.sq_sqrt (by positivity)⟩
  obtain ⟨t2, ht2, hT2⟩ : ∃ t : ℝ, 0 < t ∧ t ^ 2 = √2 / 12 * (8165 / 10000 * d ^ 2) :=
    ⟨√(√2 / 12 * (8165 / 10000 * d ^ 2)), by positivity, Real.sq_sqrt (by positivity)⟩
  let P : ℕ → Fin 3 ⊕ Fin 4 → ℝ := fun i => match i with
    | 0 => Sum.elim ![0, 0, 0] ![1, 0, 0, 0]
    | 1 => Sum.elim ![1 / t0, 0, 0] ![0, 0, 0, 0]
    | 2 => Sum.elim ![0, 0, 0] ![0, 1, 0, 0]
    | 3 => Sum.elim ![d / 2 / t0, d / 2 / t1, 0] ![0, 0, 0, 0]
    | 4 => Sum.elim ![0, 0, 0] ![0, 0, 1, 0]
    | 5 => Sum.elim ![0, d ^ 2 / 3 / t1, d ^ 2 / 3 / t2] ![0, 0, 0, 0]
    | _ => Sum.elim ![0, 0, 0] ![0, 0, 0, 1]
  let Q : ℕ → Fin 3 ⊕ Fin 4 → ℝ := fun i => match i with
    | 0 => Sum.elim ![t0, -t1, t2] ![0, 0, 0, 0]
    | 1 => Sum.elim ![0, 0, 0] ![1, d, 0, 0]
    | 2 => Sum.elim ![t0, t1, -t2] ![0, 0, 0, 0]
    | 3 => Sum.elim ![0, 0, 0] ![0, d, d ^ 2, 0]
    | 4 => Sum.elim ![0, 2 * t1, t2] ![0, 0, 0, 0]
    | 5 => Sum.elim ![0, 0, 0] ![0, 0, d ^ 2, d ^ 3]
    | _ => Sum.elim ![0, 0, 3 * t2] ![0, 0, 0, 0]
  have hmain : ∀ {x : ℝ}, x ≤ upTwo d → √2 * x ≤ √2 * upTwo d := fun h =>
    mul_le_mul_of_nonneg_left h hs0.le
  have htail : 2 * d ^ 3 ≤ √2 * (14143 / 10000 * d ^ 3) := by
    have : 0 < d ^ 3 := by positivity
    nlinarith
  rw [← hd]
  refine ⟨6, Fin 3 ⊕ Fin 4, inferInstance, P, Q, ?_, ?_, ?_⟩
  · intro i hi j hj
    interval_cases i <;> interval_cases j <;>
      simp [P, Q, Fin.sum_univ_succ, coefM, pprod, prod_range_succ, c0, c1, c2, c3, c4, c5,
        g0, g1, g2, g3, g4, g5] <;> (try field_simp) <;> (try ring)
  · have e : (∑ i ∈ range (6 + 1), (1 - coR a 2 i) * ∑ k, P i k ^ 2)
        + pprod (coR a 2) 6 + pprod (coR 2 a) 6
        = (1 - d) * ((1 + d ^ 2 / 4) / t0 ^ 2 + (d ^ 2 / 4 + d ^ 4 / 9) / t1 ^ 2
          + d ^ 4 / 9 / t2 ^ 2) + 2 * d ^ 3 := by
      simp [P, Fin.sum_univ_succ, sum_range_succ, pprod, prod_range_succ, c0, c1, c2, c3, c4, c5, c6,
        g0, g1, g2, g3, g4, g5]
      field_simp; ring
    rw [e, hT0, hT1, hT2]
    have k0 : (1 + d ^ 2 / 4) / (√2 / 2 * x0) ≤ √2 * x0 := by
      rw [div_le_iff₀ (by positivity)]
      have : √2 * x0 * (√2 / 2 * x0) = x0 ^ 2 := by linear_combination (x0 ^ 2 / 2) * h2
      rw [this, hx0]; nlinarith [sq_nonneg (d ^ 2)]
    have k1 : (d ^ 2 / 4 + d ^ 4 / 9) / (√2 / 6 * (8661 / 10000 * d))
        ≤ √2 * (8661 / 10000 * d + 4 / 10 * d ^ 3) := by
      rw [div_le_iff₀ (by positivity)]
      have : √2 * (8661 / 10000 * d + 4 / 10 * d ^ 3) * (√2 / 6 * (8661 / 10000 * d))
          = (8661 / 10000 * d + 4 / 10 * d ^ 3) * (8661 / 10000 * d) / 3 := by
        linear_combination ((8661 / 10000 * d + 4 / 10 * d ^ 3) * (8661 / 10000 * d) / 6) * h2
      rw [this]; nlinarith [sq_nonneg d, sq_nonneg (d ^ 2)]
    have k2 : d ^ 4 / 9 / (√2 / 12 * (8165 / 10000 * d ^ 2)) ≤ √2 * (8166 / 10000 * d ^ 2) := by
      rw [div_le_iff₀ (by positivity)]
      have : √2 * (8166 / 10000 * d ^ 2) * (√2 / 12 * (8165 / 10000 * d ^ 2))
          = (8166 / 10000 * (8165 / 10000)) / 6 * d ^ 4 := by
        linear_combination ((8166 / 10000 * (8165 / 10000)) / 12 * d ^ 4) * h2
      rw [this]; nlinarith [sq_nonneg (d ^ 2)]
    have h1d : 0 ≤ 1 - d := by linarith
    have := mul_le_mul_of_nonneg_left (add_le_add (add_le_add k0 k1) k2) h1d
    refine (add_le_add this htail).trans (le_of_eq ?_)
    rw [upTwo, hx0]; ring
  · have e : (∑ i ∈ range (6 + 1), (1 - coR 2 a i) * ∑ k, Q i k ^ 2)
        + pprod (coR a 2) 6 + pprod (coR 2 a) 6
        = (1 - d) * (2 * t0 ^ 2 + 6 * t1 ^ 2 + 12 * t2 ^ 2) + 2 * d ^ 3 := by
      simp [Q, Fin.sum_univ_succ, sum_range_succ, pprod, prod_range_succ, c0, c1, c2, c3, c4, c5,
        g0, g1, g2, g3, g4, g5, g6]
      ring
    rw [e, hT0, hT1, hT2]
    have h1d : 0 ≤ 1 - d := by linarith
    have : (1 - d) * (2 * (√2 / 2 * x0) + 6 * (√2 / 6 * (8661 / 10000 * d))
        + 12 * (√2 / 12 * (8165 / 10000 * d ^ 2)))
        ≤ √2 * ((1 - d) * (1 + 8661 / 10000 * d + (1 / 8 + 8166 / 10000) * d ^ 2 + 4 / 10 * d ^ 3)) := by
      rw [show √2 * ((1 - d) * (1 + 8661 / 10000 * d + (1 / 8 + 8166 / 10000) * d ^ 2
        + 4 / 10 * d ^ 3)) = (1 - d) * (√2 * (1 + 8661 / 10000 * d + (1 / 8 + 8166 / 10000) * d ^ 2
        + 4 / 10 * d ^ 3)) by ring]
      refine mul_le_mul_of_nonneg_left ?_ h1d
      rw [show 2 * (√2 / 2 * x0) + 6 * (√2 / 6 * (8661 / 10000 * d))
        + 12 * (√2 / 12 * (8165 / 10000 * d ^ 2))
        = √2 * (x0 + 8661 / 10000 * d + 8165 / 10000 * d ^ 2) by ring]
      refine mul_le_mul_of_nonneg_left ?_ hs0.le
      rw [hx0]; nlinarith [pow_pos hd0 2, pow_pos hd0 3]
    refine (add_le_add this htail).trans (le_of_eq ?_)
    rw [upTwo]; ring

/-! ### The lower bound -/

/-- A polynomial below `√(2y)` without constant term. -/
noncomputable def minTwo (y : ℝ) : ℝ :=
  693 / 128 * y - 1155 / 64 * y ^ 2 + 693 / 16 * y ^ 3 - 495 / 8 * y ^ 4 + 385 / 8 * y ^ 5
    - 63 / 4 * y ^ 6

lemma minTwo_le {y : ℝ} (hy : 0 ≤ y) : minTwo y ≤ √2 * √y := by
  set w := √2 * √y with hw
  have hw0 : 0 ≤ w := by positivity
  have h1 : y = w ^ 2 / 2 := by
    rw [hw, mul_pow, Real.sq_sqrt (by norm_num), Real.sq_sqrt hy]; ring
  have h2 : w - minTwo y = w * (w - 1) ^ 6 *
      (256 + 843 * w + 1218 * w ^ 2 + 938 * w ^ 3 + 378 * w ^ 4 + 63 * w ^ 5) / 256 := by
    rw [minTwo, h1]; ring
  have h3 : 0 ≤ w * (w - 1) ^ 6 *
      (256 + 843 * w + 1218 * w ^ 2 + 938 * w ^ 3 + 378 * w ^ 4 + 63 * w ^ 5) / 256 := by
    have : 0 ≤ (w - 1) ^ 6 := by positivity
    positivity
  linarith

/-- The lower bound divided by `√2`, with `d = 1 / a`. -/
noncomputable def lowTwo (d : ℝ) : ℝ :=
  1 - d / 8 - 5 / 128 * (2 - d) * d ^ 2 - 63 / 256 * (5 - 6 * d + 2 * d ^ 2) * d ^ 3

lemma mom_two {a : ℕ} (ha : 1 ≤ a) :
    693 / 128 * mom a 2 1 - 1155 / 64 * mom a 2 2 + 693 / 16 * mom a 2 3 - 495 / 8 * mom a 2 4
      + 385 / 8 * mom a 2 5 - 63 / 4 * mom a 2 6 = 4 * lowTwo (a : ℝ)⁻¹ := by
  obtain ⟨p, rfl⟩ : ∃ p, a = p + 1 := ⟨a - 1, by omega⟩
  have hp : ((p : ℝ) + 1) ≠ 0 := by positivity
  simp [mom, walkL, stepL, outDeg, List.range_succ, lowTwo]
  field_simp
  ring

theorem bulk_two {a N : ℕ} [NeZero a] (ha : 2 ≤ a) (hN : 24 ≤ N) {s : ℝ} (hs : 0 ≤ s)
    (h : SchurBound (liftMask a 2 N) s) : √2 * lowTwo (a : ℝ)⁻¹ ≤ √s := by
  obtain ⟨y, hy0, hy1, hp, hle⟩ := bulk_core (ρ := 12) (by omega) hs h
  set κ : ℝ := (Fintype.card (LK a 2 N) : ℝ) with hκ
  have hκ0 : 0 < κ := by rw [hκ]; exact_mod_cast Fintype.card_pos
  have h1 : ∑ i, minTwo (y i) ≤ √2 * ∑ i, √(y i) := by
    rw [mul_sum]; exact sum_le_sum fun i _ => minTwo_le (hy0 i)
  have h2 : ∑ i, minTwo (y i) = κ * (4 * lowTwo (a : ℝ)⁻¹) := by
    rw [← mom_two (by omega : 1 ≤ a)]
    have e : ∑ i, minTwo (y i) = 693 / 128 * ∑ i, y i ^ 1 - 1155 / 64 * ∑ i, y i ^ 2
        + 693 / 16 * ∑ i, y i ^ 3 - 495 / 8 * ∑ i, y i ^ 4 + 385 / 8 * ∑ i, y i ^ 5
        - 63 / 4 * ∑ i, y i ^ 6 := by
      simp only [minTwo, mul_sum, sum_add_distrib, sum_sub_distrib, pow_one]
    rw [e, hp 1 (by omega), hp 2 (by omega), hp 3 (by omega), hp 4 (by omega), hp 5 (by omega),
      hp 6 (by omega)]
    ring
  have h3 : √2 ^ 2 = (2 : ℝ) := Real.sq_sqrt (by norm_num)
  have hs0 : 0 < √(2 : ℝ) := by positivity
  have h4 : κ * (4 * lowTwo (a : ℝ)⁻¹) ≤ √2 * (2 * κ * √s) := by
    rw [← h2]; exact h1.trans (mul_le_mul_of_nonneg_left hle hs0.le)
  have h5 : κ * (2 * √2) * (√2 * lowTwo (a : ℝ)⁻¹) ≤ κ * (2 * √2) * √s := by
    calc κ * (2 * √2) * (√2 * lowTwo (a : ℝ)⁻¹) = κ * (4 * lowTwo (a : ℝ)⁻¹) := by
          linear_combination (2 * κ * lowTwo (a : ℝ)⁻¹) * h3
      _ ≤ √2 * (2 * κ * √s) := h4
      _ = _ := by ring
  exact le_of_mul_le_mul_left h5 (by positivity)

/-! ### Overlap -/

lemma overlap {d : ℝ} (h0 : 0 < d) (h1 : d ≤ 1 / 26) : upTwo d < lowTwo d := by
  have e : lowTwo d - upTwo d = d * ((-(1 / 8) - (8661 / 10000 - 1))
      + d * (-(10 / 128) - (1 / 8 + 8166 / 10000 - 8661 / 10000))
      + d ^ 2 * (5 / 128 - 315 / 256 - (4 / 10 - (1 / 8 + 8166 / 10000)) - 14143 / 10000)
      + d ^ 3 * (378 / 256 + 4 / 10) - d ^ 4 * (126 / 256)) := by
    rw [upTwo, lowTwo]; ring
  have : 0 < lowTwo d - upTwo d := by
    rw [e]
    refine mul_pos h0 ?_
    nlinarith [mul_nonneg h0.le (sub_nonneg.mpr h1), pow_pos h0 2, pow_pos h0 3,
      mul_nonneg (pow_pos h0 2).le (sub_nonneg.mpr h1), mul_nonneg (pow_pos h0 3).le (sub_nonneg.mpr h1)]
  linarith

/-- Masks with at most two ones in each column. -/
def ColTwo {X Y : Type} (A : X → Y → Bool) : Prop := RowSparse 2 fun y x => A x y

lemma colTwo_stable : StableClass fun {X Y : Type} (A : X → Y → Bool) => ColTwo A where
  restrict φ ψ h1 h2 h := (rowSparse_stable 2).restrict ψ φ h2 h1 h
  blockSum {X Y A} h := by
    have h' := (rowSparse_stable 2).blockSum (X := Y) (Y := X) (A := fun n y x => A n x y) h
    rintro ⟨k, y⟩ s hs
    refine h' ⟨k, y⟩ s ?_
    rintro ⟨n, x⟩ hx
    have := hs _ hx
    by_cases e : n = k
    · subst e; simpa only [blockSum_same] using this
    · simp [SchurIdempotents.blockSum, e] at this

lemma liftMask_colTwo (a N : ℕ) : ColTwo (liftMask a 2 N) := by
  classical
  intro y s hs
  exact (card_le_card fun x hx => mem_filter.mpr ⟨mem_univ _, hs x hx⟩).trans (liftMask_col y).le

theorem upTwo_interval {a : ℕ} (ha : 26 ≤ a) {x : ℝ} (h1 : √2 * upTwo ((a : ℝ) - 1)⁻¹ ≤ x)
    (h2 : x < √2 * upTwo ((a + 1 : ℕ) - 1 : ℝ)⁻¹) :
    x ∈ normSetOf fun {X Y : Type} (A : X → Y → Bool) => ColTwo A := by
  have : NeZero a := ⟨by omega⟩
  have ha' : (26 : ℝ) ≤ a := by exact_mod_cast ha
  have hd0 : 0 < (a : ℝ)⁻¹ := by positivity
  have hd1 : (a : ℝ)⁻¹ ≤ 1 / 26 := by rw [inv_le_comm₀ (by linarith) (by norm_num)]; linarith
  have hs0 : 0 < √(2 : ℝ) := by positivity
  have h3 := overlap hd0 hd1
  have h4 : x < √2 * lowTwo (a : ℝ)⁻¹ := by
    refine h2.trans_le ?_
    rw [show ((a + 1 : ℕ) - 1 : ℝ) = a by push_cast; ring]
    exact mul_le_mul_of_nonneg_left h3.le hs0.le
  have hd2 : 0 < ((a : ℝ) - 1)⁻¹ := inv_pos.mpr (by linarith)
  have hd3 : ((a : ℝ) - 1)⁻¹ ≤ 1 / 25 := by
    rw [inv_le_comm₀ (by linarith) (by norm_num)]; linarith
  have hU0 : 0 ≤ √2 * upTwo ((a : ℝ) - 1)⁻¹ := by
    have : 0 ≤ 1 - ((a : ℝ) - 1)⁻¹ := by linarith
    rw [upTwo]; positivity
  exact interpolation_class colTwo_stable (by omega) (by norm_num) hU0 (factor_col_two ha)
    ⟨24, fun N hN s hs h => bulk_two (by omega) hN hs h⟩ (liftMask_colTwo a) h1 h4

theorem interval_colTwo : Set.Icc (1407 / 1000) (√2) ⊆
    normSetOf fun {X Y : Type} (A : X → Y → Bool) => ColTwo A := by
  have hs0 : 0 < √(2 : ℝ) := by positivity
  have hs1 : √(2 : ℝ) < 1414214 / 1000000 := by rw [Real.sqrt_lt' (by norm_num)]; norm_num
  have hs2 : (1414 / 1000 : ℝ) < √2 := Real.lt_sqrt_of_sq_lt (by norm_num)
  have h : Set.Ico (1407 / 1000) (√2) ⊆
      normSetOf fun {X Y : Type} (A : X → Y → Bool) => ColTwo A := by
    rintro x ⟨h1, h2⟩
    have hex : ∃ a : ℕ, x < √2 * upTwo ((a + 26 + 1 : ℕ) - 1 : ℝ)⁻¹ := by
      obtain ⟨n, hn⟩ := exists_nat_gt (√2 / (√2 - x))
      refine ⟨n, ?_⟩
      have hx : 0 < √2 - x := by linarith
      have hn' : (n : ℝ) < ((n + 26 + 1 : ℕ) - 1 : ℝ) := by push_cast; linarith
      have hn0 : (0 : ℝ) ≤ n := Nat.cast_nonneg n
      generalize ((n + 26 + 1 : ℕ) - 1 : ℝ) = m at hn' ⊢
      have hm : 0 < m := by linarith
      have hm1 : √2 * m⁻¹ < √2 - x := by
        rw [div_lt_iff₀ hx] at hn
        rw [← div_eq_mul_inv, div_lt_iff₀ hm]
        nlinarith
      have hmi : 0 < m⁻¹ := inv_pos.mpr hm
      have hm2 : m⁻¹ < 1 := by
        by_contra hc; push Not at hc
        nlinarith
      have : 1 - m⁻¹ ≤ upTwo m⁻¹ := by
        rw [upTwo]
        have h5 : 0 ≤ 1 - m⁻¹ := by linarith
        have h6 : 0 ≤ (1 - m⁻¹) * (8661 / 10000 * m⁻¹ + (1 / 8 + 8166 / 10000) * m⁻¹ ^ 2
          + 4 / 10 * m⁻¹ ^ 3) := by positivity
        have h7 : 0 ≤ 14143 / 10000 * m⁻¹ ^ 3 := by positivity
        linarith
      nlinarith
    classical
    obtain ⟨a, ha, hmin⟩ : ∃ a, x < √2 * upTwo ((a + 26 + 1 : ℕ) - 1 : ℝ)⁻¹ ∧
        ∀ b < a, ¬ x < √2 * upTwo ((b + 26 + 1 : ℕ) - 1 : ℝ)⁻¹ :=
      ⟨Nat.find hex, Nat.find_spec hex, fun b hb => Nat.find_min hex hb⟩
    refine upTwo_interval (a := a + 26) (by omega) ?_ ha
    rcases a with _ | a
    · refine le_trans ?_ h1
      have : upTwo (((0 + 26 : ℕ) : ℝ) - 1)⁻¹ ≤ 99482 / 100000 := by
        rw [upTwo]; norm_num
      nlinarith
    · have := not_lt.mp (hmin a (by omega))
      rwa [show a + 1 + 26 = a + 26 + 1 by omega]
  rw [← closure_Ico (by linarith)]
  exact (normSetOf_isClosed colTwo_stable).closure_subset_iff.mpr h

/-- **Two ones per row.** Every number from `1.407` to `√2` is the norm of a mask with at most two
ones in each row. -/
theorem interval_two : Set.Icc (1407 / 1000) (√2) ⊆ rowNorms 2 := by
  intro x hx
  obtain ⟨X, Y, A, hA, hb, e⟩ := interval_colTwo hx
  have hb' : Bdd fun y x => A x y := by
    obtain ⟨t, ht, h⟩ := hb; exact ⟨t, ht, h.transpose (sq_nonneg t)⟩
  exact ⟨Y, X, fun y x => A x y, hA, hb', by rw [rnorm_transpose hb, e]⟩

end SchurIdempotents
