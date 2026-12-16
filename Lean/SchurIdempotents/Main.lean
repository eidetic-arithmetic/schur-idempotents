import SchurIdempotents.Ladder
import SchurIdempotents.Operator
/-!
# The main theorems, in terms of operators on `ℓ²`

`IsMultiplierNorm A x` says that `T ↦ A ∘ T` is a bounded map on the bounded operators from `ℓ²(Y)`
to `ℓ²(X)`, of norm `x`. `leveneSet` is the set of these norms for masks on `ℕ × ℕ`. All statements
in this file use only these two definitions, the elementary conditions `RowSparse` and
`IsBlockySum`, and notions of Mathlib.
-/
namespace SchurIdempotents
open Finset Topology Filter

open Classical in
/-- The mask `A` defines a bounded Schur multiplier of norm `x`. -/
def IsMultiplierNorm {X Y : Type} (A : X → Y → Bool) (x : ℝ) : Prop :=
  ∃ Φ : (L2 Y →L[ℂ] L2 X) →L[ℂ] (L2 Y →L[ℂ] L2 X), (∀ T, IsMasked A T (Φ T)) ∧ ‖Φ‖ = x

theorem isMultiplierNorm_iff {X Y : Type} (A : X → Y → Bool) (x : ℝ) :
    IsMultiplierNorm A x ↔ Bdd A ∧ rnorm A = x := by
  classical
  constructor
  · rintro ⟨Φ, hΦ, rfl⟩
    have hb := bdd_of_schurMultiplier A Φ hΦ
    obtain ⟨Ψ, hΨ, hn⟩ := exists_schurMultiplier A hb
    have e : Φ = Ψ := ContinuousLinearMap.ext fun T => ext_entry fun x y => by rw [hΦ, hΨ]
    exact ⟨hb, by rw [e, hn, crnorm_eq_rnorm]⟩
  · rintro ⟨hb, rfl⟩
    obtain ⟨Φ, hΦ, hn⟩ := exists_schurMultiplier A hb
    exact ⟨Φ, hΦ, by rw [hn, crnorm_eq_rnorm]⟩

open Classical in
/-- The idempotent Schur multipliers are exactly those with symbol in `{0, 1}`. -/
theorem idempotent_iff_mask {X Y : Type} (φ : X → Y → ℂ)
    (Φ : (L2 Y →L[ℂ] L2 X) →L[ℂ] (L2 Y →L[ℂ] L2 X))
    (hΦ : ∀ T x y, entry (Φ T) x y = φ x y * entry T x y) :
    Φ.comp Φ = Φ ↔ ∃ A : X → Y → Bool, ∀ T, IsMasked A T (Φ T) := by
  constructor
  · intro h
    have h01 : ∀ x y, φ x y = 0 ∨ φ x y = 1 := by
      intro x y
      let T : L2 Y →L[ℂ] L2 X := (innerSL ℂ (ev y)).smulRight (ev x)
      have hT : entry T x y = 1 := by
        have h1 : T (ev y) = ev x := by
          have h2 : (inner ℂ (ev y) (ev y) : ℂ) = 1 := by
            rw [inner_self_eq_norm_sq_to_K, ev, lp.norm_single (by norm_num)]; simp
          change (inner ℂ (ev y) (ev y) : ℂ) • ev x = ev x
          rw [h2, one_smul]
        change T (ev y) x = 1
        rw [h1, ev_apply]; simp
      have h3 := congrArg (fun Ψ : (L2 Y →L[ℂ] L2 X) →L[ℂ] (L2 Y →L[ℂ] L2 X) => entry (Ψ T) x y) h
      simp only [ContinuousLinearMap.comp_apply, hΦ, hT, mul_one] at h3
      have h4 : φ x y * (φ x y - 1) = 0 := by rw [mul_sub, h3]; ring
      rcases mul_eq_zero.mp h4 with h5 | h5
      · exact Or.inl h5
      · exact Or.inr (sub_eq_zero.mp h5)
    refine ⟨fun x y => decide (φ x y = 1), fun T x y => ?_⟩
    rw [hΦ]
    rcases h01 x y with h | h <;> simp [h]
  · rintro ⟨A, hA⟩
    refine ContinuousLinearMap.ext fun T => ext_entry fun x y => ?_
    rw [ContinuousLinearMap.comp_apply, hA, hA]
    split_ifs <;> rfl

/-- Arbitrary index sets give no further norms. -/
theorem mem_leveneSet_iff (x : ℝ) :
    x ∈ leveneSet ↔ ∃ (X Y : Type) (A : X → Y → Bool), IsMultiplierNorm A x := by
  rw [leveneSet_eq]
  simp only [isMultiplierNorm_iff]; rfl

/-- **Degree four.** A mask with distinct columns and multiplier norm less than `9/7` has at most
four ones in each row. -/
theorem main_row_degree {X Y : Type} {A : X → Y → Bool} {x : ℝ} (h : IsMultiplierNorm A x)
    (hx : x < 9 / 7) (hsep : ∀ y y' : Y, y ≠ y' → ∃ r, A r y ≠ A r y') : RowSparse 4 A := by
  obtain ⟨hb, rfl⟩ := (isMultiplierNorm_iff A x).mp h
  exact fun r s hs => row_degree_le_four' hb hx hsep r s hs

/-- The same for columns. -/
theorem main_col_degree {X Y : Type} {A : X → Y → Bool} {x : ℝ} (h : IsMultiplierNorm A x)
    (hx : x < 9 / 7) (hsep : ∀ r r' : X, r ≠ r' → ∃ y, A r y ≠ A r' y) :
    RowSparse 4 fun y r => A r y := by
  obtain ⟨hb, rfl⟩ := (isMultiplierNorm_iff A x).mp h
  have hb' : Bdd fun y r => A r y := by
    obtain ⟨t, ht, h⟩ := hb; exact ⟨t, ht, h.transpose (sq_nonneg t)⟩
  exact main_row_degree ((isMultiplierNorm_iff _ _).mpr ⟨hb', rnorm_transpose hb⟩) hx hsep

/-- **Sharpness.** Norm `9/7` allows five ones in a row, and four ones occur below `4/π`. -/
theorem main_degree_sharp :
    (∃ A : Fin 5 → Fin 5 → Bool, IsMultiplierNorm A (9 / 7) ∧ (∀ y, A 0 y = true) ∧
      ∀ y y', y ≠ y' → ∃ r, A r y ≠ A r y') ∧
    ∃ (A : Fin 5 → Fin 4 → Bool) (x : ℝ), IsMultiplierNorm A x ∧ x < 4 / Real.pi ∧
      (∀ y, A 0 y = true) ∧ ∀ y y', y ≠ y' → ∃ r, A r y ≠ A r y' :=
  ⟨⟨fiveStar, (isMultiplierNorm_iff _ _).mpr ⟨bdd_of_fintype _, rnorm_fiveStar⟩, by decide, by decide⟩,
    fanFour, _, (isMultiplierNorm_iff _ _).mpr ⟨bdd_of_fintype _, rfl⟩, rnorm_fanFour_lt,
      by decide, by decide⟩

/-- **The first accumulation point.** -/
theorem main_least_accumulation : 4 / Real.pi ∈ leveneSet ∧ AccPt (4 / Real.pi) (𝓟 leveneSet) ∧
    ∀ x < 4 / Real.pi, ¬ AccPt x (𝓟 leveneSet) := by
  rw [leveneSet_eq]; exact ⟨four_div_pi_mem, least_accumulation⟩

/-- The norms below `4/π` form a strictly increasing sequence with limit `4/π`. -/
theorem main_order_type : ∃ f : ℕ → ℝ, StrictMono f ∧
    Set.range f = leveneSet ∩ Set.Iio (4 / Real.pi) ∧ Tendsto f atTop (𝓝 (4 / Real.pi)) := by
  rw [leveneSet_eq]; exact exists_enumeration

/-- **The number of norms up to `4/π - δ`** has order `δ^(-1/2)`. -/
theorem main_count : ∃ C : ℝ, 0 < C ∧ ∀ M : ℝ, 0 ≤ M → M < 4 / Real.pi →
    (leveneSet ∩ Set.Iic M).Finite ∧
    ⌊√(Real.pi / (32 * (4 / Real.pi - M)))⌋₊ ≤ (leveneSet ∩ Set.Iic M).ncard ∧
    ((leveneSet ∩ Set.Iic M).ncard : ℝ) ≤ C / √(4 / Real.pi - M) := by
  rw [leveneSet_eq]
  obtain ⟨C, hC, h⟩ := count_le_sharp
  exact ⟨C, hC, fun M h0 hM => ⟨(h M h0 hM).1, count_ge_sqrt hM, (h M h0 hM).2⟩⟩

/-- **Structure below `4/π`.** A finite mask with distinct rows, distinct columns, connected support
graph and norm at most `4/π` is a cycle, or all but at most `4 ^ 115` of its vertices lie in the
interior of a geodesic and have no neighbors outside it. -/
theorem main_structure {I J : Type} [Fintype I] [Fintype J] {A : I → J → Bool} {x : ℝ}
    (hx : IsMultiplierNorm A x) (hx4 : x ≤ 4 / Real.pi) (hconn : (suppG A).Connected)
    (hrow : ∀ i i' : I, i ≠ i' → ∃ j, A i j ≠ A i' j)
    (hcol : ∀ j j' : J, j ≠ j' → ∃ i, A i j ≠ A i j') :
    (∃ (n : ℕ) (y : ℕ → I ⊕ J), 3 ≤ n ∧ (∀ v, ∃ i < n, y i = v) ∧
      (∀ i j, i < n → j < n → y i = y j → i = j) ∧
      ∀ i j, i < n → j < n → ((suppG A).Adj (y i) (y j) ↔ CycAdj n i j)) ∨
    ∃ (L : ℕ) (p : ℕ → I ⊕ J) (E : Finset (I ⊕ J)), Geo (suppG A) L p ∧ E.card ≤ 4 ^ 115 ∧
      ∀ v ∉ E, ∃ i, 1 ≤ i ∧ i + 1 ≤ L ∧ v = p i ∧
        ∀ w, (suppG A).Adj v w → w = p (i - 1) ∨ w = p (i + 1) := by
  classical
  obtain ⟨hb, rfl⟩ := (isMultiplierNorm_iff A x).mp hx
  exact structure_below (sq_nonneg _) (pow_le_pow_left₀ (rnorm_nonneg A) hx4 2)
    ((rectBound_iff_schurBound A _).mp (rectBound_rnorm hb)) hconn hrow hcol

/-- The threshold `σ` is the multiplier norm of the two-sided infinite path with one further vertex
attached to it. It lies above `4/π`. -/
theorem main_sigma : IsMultiplierNorm pendInf sigma ∧ 4 / Real.pi < 12746 / 10000 ∧
    12746 / 10000 < sigma ∧ sigma ≤ √2 := by
  refine ⟨(isMultiplierNorm_iff _ _).mpr ⟨pendInf_bdd, rfl⟩, ?_, sigma_gt, sigma_le⟩
  rw [div_lt_iff₀ Real.pi_pos]
  nlinarith [Real.pi_gt_d4]

/-- **Below `σ`.** For every `t < σ` there are only finitely many accumulation points up to `t`. -/
theorem main_finite_accPt {t : ℝ} (ht : t < sigma) :
    {x : ℝ | x ≤ t ∧ AccPt x (𝓟 leveneSet)}.Finite := by
  rw [leveneSet_eq]; exact finite_accPt ht

/-- An accumulation point below `σ` is the norm of a one-sided infinite path (`rayMask`), or of a
finite piece `f` with such a path attached (`halfMask f`). -/
theorem main_accPt_below {x : ℝ} (hx : x < sigma) (h : AccPt x (𝓟 leveneSet)) :
    IsMultiplierNorm rayMask x ∨
      ∃ (c W : ℕ) (f : Fin c → Fin W → Fin W → Bool), IsMultiplierNorm (halfMask f) x := by
  have hx0 : 0 < x := lt_of_lt_of_le (by positivity)
    (not_lt.mp fun hlt => main_least_accumulation.2.2 x hlt h)
  have key : ∀ {X Y : Type} (A : X → Y → Bool), x = rnorm A → IsMultiplierNorm A x := by
    intro X Y A e
    refine (isMultiplierNorm_iff A x).mpr ⟨?_, e.symm⟩
    by_contra hb
    have : {t : ℝ | 0 ≤ t ∧ RectBound A (t ^ 2)} = ∅ :=
      Set.eq_empty_iff_forall_notMem.mpr fun t ht => hb (Bdd.intro ht.1 ht.2)
    rw [rnorm, this, Real.sInf_empty] at e
    exact hx0.ne' e
  rw [leveneSet_eq] at h
  obtain ⟨c, W, hs⟩ := accPt_subset_limits hx
  rcases Finset.mem_insert.mp (hs ⟨le_rfl, h⟩) with e | e
  · exact Or.inl (key _ e)
  · obtain ⟨f, -, e⟩ := Finset.mem_image.mp e
    exact Or.inr ⟨c, W, f, key _ e.symm⟩

/-- No interval of norms starts below `σ`. -/
theorem main_no_interval {a b : ℝ} (hab : a < b) (h : Set.Icc a b ⊆ leveneSet) : sigma ≤ a :=
  no_interval hab (leveneSet_eq ▸ h)

/-- **Closedness.** -/
theorem main_closed : IsClosed leveneSet := leveneSet_eq ▸ normSet_isClosed

/-- Closedness with at most `k` ones in each row. -/
theorem main_closed_row (k : ℕ) : IsClosed {x | ∃ (X Y : Type) (A : X → Y → Bool),
    RowSparse k A ∧ IsMultiplierNorm A x} := by
  simp only [isMultiplierNorm_iff]; exact rowSparse_isClosed k

/-- Closedness for signed sums of `L` blocky masks. -/
theorem main_closed_blocky (L : ℕ) : IsClosed {x | ∃ ε : Fin L → Bool,
    ∃ (X Y : Type) (A : X → Y → Bool), IsBlockySum (fun l => if ε l then 1 else -1) A ∧
      IsMultiplierNorm A x} := by
  simp only [isMultiplierNorm_iff]; exact blockyNormSet_isClosed L

/-- **Finite witnesses.** If `t` is a norm and no norm lies in `(a, t)`, then `t` is attained by a
finite mask with at most `t² / (t² - a²)` rows and columns. -/
theorem main_witness {a t : ℝ} (ha : 0 ≤ a) (hat : a < t) (ht : t ∈ leveneSet)
    (hgap : ∀ x ∈ leveneSet, x < t → x ≤ a) :
    ∃ (p q : ℕ) (A : Fin p → Fin q → Bool), (p : ℝ) ≤ t ^ 2 / (t ^ 2 - a ^ 2) ∧
      (q : ℝ) ≤ t ^ 2 / (t ^ 2 - a ^ 2) ∧ IsMultiplierNorm A t := by
  rw [leveneSet_eq] at ht hgap
  obtain ⟨p, q, A, hp, hq, h⟩ := attained_of_gap ha hat ht hgap
  exact ⟨p, q, A, hp, hq, (isMultiplierNorm_iff A t).mpr ⟨bdd_of_fintype A, h⟩⟩

/-- **The main theorem.** Let `1.407 ≤ x ≤ √2` or `x ≥ 1.4645`. There is a mask with at most `k` ones
in each row and multiplier norm `x` if and only if `x² ≤ k`. -/
theorem main_half_line {x : ℝ} (hx : x ∈ Set.Icc (1407 / 1000) (√2) ∪ Set.Ici (2929 / 2000)) (k : ℕ) :
    (∃ (X Y : Type) (A : X → Y → Bool), RowSparse k A ∧ IsMultiplierNorm A x) ↔ x ^ 2 ≤ k := by
  simp only [isMultiplierNorm_iff]
  rcases hx with hx | hx
  · constructor
    · rintro ⟨X, Y, A, hA, -, rfl⟩
      calc rnorm A ^ 2 ≤ √k ^ 2 := pow_le_pow_left₀ (rnorm_nonneg A) (rowSparse_rnorm_le hA) 2
        _ = k := Real.sq_sqrt (Nat.cast_nonneg k)
    · intro h
      have hk : 2 ≤ k := by
        have : (1 : ℝ) < k := by nlinarith [hx.1]
        exact_mod_cast this
      obtain ⟨X, Y, A, hA, hb⟩ := interval_two hx
      exact ⟨X, Y, A, fun i s hs => (hA i s hs).trans hk, hb⟩
  · exact mem_rowNorms_iff hx k

theorem main_half_line_subset :
    Set.Icc (1407 / 1000) (√2) ∪ Set.Ici (2929 / 2000) ⊆ leveneSet := by
  rw [leveneSet_eq]
  rintro x (hx | hx)
  · obtain ⟨X, Y, A, -, hb⟩ := interval_two hx; exact ⟨X, Y, A, hb⟩
  · exact half_line_subset hx

/-- Each of these numbers is the norm of a sum of `⌈x²⌉` blocky masks. -/
theorem main_blocky {x : ℝ} (hx : x ∈ Set.Icc (1407 / 1000) (√2) ∪ Set.Ici (2929 / 2000)) :
    ∃ (X Y : Type) (A : X → Y → Bool), IsBlockySum (fun _ : Fin ⌈x ^ 2⌉₊ => 1) A ∧
      IsMultiplierNorm A x := by
  obtain ⟨X, Y, A, hA, h⟩ := (main_half_line hx ⌈x ^ 2⌉₊).mpr (Nat.le_ceil _)
  exact ⟨X, Y, A, hA.isBlockySum, h⟩

/-- **An interval below `√2`**, realized by sums of two blocky masks with at most three ones in each
row. -/
theorem main_interval {x : ℝ} (hx : x ∈ Set.Icc (3343 / 2500) (6689 / 5000)) :
    ∃ (X Y : Type) (A : X → Y → Bool), RowSparse 3 A ∧ IsBlockySum (fun _ : Fin 2 => 1) A ∧
      IsMultiplierNorm A x := by
  obtain ⟨X, Y, A, hA, h⟩ := interval_below_sqrt_two hx
  exact ⟨X, Y, A, hA.1, hA.2, (isMultiplierNorm_iff A x).mpr h⟩

/-- **The endpoint `√k` needs infinite masks.** -/
theorem main_finite_lt {I J : Type} [Fintype I] [Fintype J] {A : I → J → Bool} {k : ℕ} {x : ℝ}
    (hk : 2 ≤ k) (h : RowSparse k A) (hx : IsMultiplierNorm A x) : x < √k := by
  obtain ⟨-, rfl⟩ := (isMultiplierNorm_iff A x).mp hx
  exact finite_rnorm_lt hk h

end SchurIdempotents
