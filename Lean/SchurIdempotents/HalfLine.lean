import SchurIdempotents.Certificates
import SchurIdempotents.LocalBound
/-!
# Every number from 1.4645 on is a norm

If the set of norms of masks with at most `a` ones per row misses a point `x`, then it misses an
interval around `x`, and the size bound for witnesses applies at the right end of the interval: a
mask of larger norm has a restriction of bounded size whose norm is still larger than `x`. The
graphs of `HighGirth.lean` contradict this whenever `U ≤ x < L`, where `U` bounds the norms of their
small restrictions and `L` bounds the norms of the whole graphs from below.
-/
namespace SchurIdempotents
open Finset Matrix

/-- The norms of bounded masks with at most `k` ones in each row. -/
abbrev rowNorms (k : ℕ) : Set ℝ := normSetOf fun {X Y : Type} (A : X → Y → Bool) => RowSparse k A

/-- The graphs with row degree `a` and column degree `b` have norm at least `L` once the girth is
large. -/
def HasBulk (a b : ℕ) [NeZero a] [NeZero b] (L : ℝ) : Prop :=
  ∃ N0, ∀ N, N0 ≤ N → ∀ s, 0 ≤ s → SchurBound (liftMask a b N) s → L ≤ √s

lemma liftMask_rowSparse (a b N : ℕ) : RowSparse a (liftMask a b N) := by
  classical
  intro x s hs
  exact (card_le_card fun y hy => mem_filter.mpr ⟨mem_univ _, hs y hy⟩).trans (liftMask_row x).le

/-- **Interpolation** in a class of masks that contains the graphs. -/
theorem interpolation_class {P₀ : ∀ {X Y : Type}, (X → Y → Bool) → Prop} (hP₀ : StableClass P₀) {a b : ℕ} [NeZero a] [NeZero b] (ha : 2 ≤ a) (hb : 2 ≤ b) {U L x : ℝ}
    (hU0 : 0 ≤ U) (hU : HasFactor a b U) (hL : HasBulk a b L)
    (hA : ∀ N, P₀ (liftMask a b N)) (h1 : U ≤ x) (h2 : x < L) : x ∈ normSetOf P₀ := by
  by_contra hx
  have hx0 : 0 ≤ x := hU0.trans h1
  obtain ⟨ε, hε, hball⟩ := Metric.isOpen_iff.mp (normSetOf_isClosed hP₀).isOpen_compl x hx
  obtain ⟨n, κ, _, P, Q, hPQ, hP, hQ⟩ := hU
  obtain ⟨N0, hN0⟩ := hL
  set t := min (x + ε / 2) L with ht
  have hxt : x < t := lt_min (by linarith) h2
  have htε : t ≤ x + ε / 2 := min_le_left _ _
  have htL : t ≤ L := min_le_right _ _
  set y := max (x - ε / 2) 0 with hy
  have hy0 : 0 ≤ y := le_max_right _ _
  have hyt : y < t := max_lt (by linarith) (by linarith)
  have hgap : ∀ z ∈ normSetOf P₀, z < t → z ≤ y := by
    intro z hz hzt
    by_contra hc
    push Not at hc
    have h3 : x - ε / 2 < z := (le_max_left _ _).trans_lt hc
    refine hball (Metric.mem_ball.mpr ?_) hz
    rw [Real.dist_eq, abs_lt]; constructor <;> linarith
  set B := t ^ 2 / (t ^ 2 - y ^ 2) with hB
  have hB0 : 0 ≤ B := div_nonneg (sq_nonneg _) (by nlinarith)
  set m := 2 * ⌊B⌋₊ with hm
  set N := max N0 (2 * (2 * m + n + 4)) with hN
  have hnorm : t ≤ rnorm (liftMask a b N) := by
    have hb' := (rectBound_iff_schurBound (liftMask a b N) _).mp
      (rectBound_rnorm (bdd_of_fintype (liftMask a b N)))
    have := hN0 N (le_max_left _ _) _ (sq_nonneg _) hb'
    rw [Real.sqrt_sq (rnorm_nonneg _)] at this
    exact htL.trans this
  obtain ⟨p, q, r, c, -, -, hp, hq, hrc⟩ := exists_witness hP₀ hy0 hyt hgap _ _ _
    (liftMask a b N) (hA N) le_rfl hnorm
  have hp' : p ≤ ⌊B⌋₊ := Nat.le_floor hp
  have hq' : q ≤ ⌊B⌋₊ := Nat.le_floor hq
  have hs := small_bound ha hb (N := N) (m := m) (le_max_right _ _) P Q hPQ hP hQ hU0
    (by rw [Fintype.card_fin, Fintype.card_fin]; omega) r c
  have := rnorm_le_of_schurBound (t := U) hU0 (by rw [sq]; exact hs)
  linarith

/-- **Interpolation.** -/
theorem interpolation {a b : ℕ} [NeZero a] [NeZero b] (ha : 2 ≤ a) (hb : 2 ≤ b) {U L x : ℝ}
    (hU0 : 0 ≤ U) (hU : HasFactor a b U) (hL : HasBulk a b L) (h1 : U ≤ x) (h2 : x < L) :
    x ∈ rowNorms a :=
  interpolation_class (rowSparse_stable a) ha hb hU0 hU hL (liftMask_rowSparse a b) h1 h2

/-! ### Upper bounds for small restrictions -/

/-- The trivial factorization bounds every forest by `2`. -/
theorem factor_two (a b : ℕ) : HasFactor a b 2 := by
  refine ⟨0, Fin 0, inferInstance, fun _ _ => 0, fun _ _ => 0, ?_, ?_, ?_⟩
  · intro i hi j hj
    obtain rfl : i = 0 := by omega
    obtain rfl : j = 0 := by omega
    simp [coefM]
  · simp [pprod]; norm_num
  · simp [pprod]; norm_num

/-- Three levels suffice when the columns are long. -/
theorem factor_long {a b : ℕ} {τ U d c : ℝ} (hτ : 0 < τ) (hd : ((a : ℝ) - 1)⁻¹ = d)
    (hc : ((b : ℝ) - 1)⁻¹ = c)
    (h1 : (1 - c) * ((1 + d ^ 2) / τ ^ 2) + (1 - d) + 2 * (c * d) ≤ U)
    (h2 : (1 - c) * τ ^ 2 + (1 - d) * (1 + c ^ 2) + 2 * (c * d) ≤ U) : HasFactor a b U := by
  have e0 : coR a b 0 = c := by simp [coR, hc]
  have e1 : coR a b 1 = d := by simp [coR, hd]
  have e2 : coR a b 2 = c := by simp [coR, hc]
  have f0 : coR b a 0 = d := by simp [coR, hd]
  have f1 : coR b a 1 = c := by simp [coR, hc]
  have f2 : coR b a 2 = d := by simp [coR, hd]
  refine ⟨2, Fin 2, inferInstance,
    fun i => if i = 0 then ![1 / τ, 0] else if i = 1 then ![0, 1] else ![d / τ, 0],
    fun j => if j = 0 then ![0, 1] else if j = 1 then ![τ, 0] else ![0, c], ?_, ?_, ?_⟩
  · intro i hi j hj
    interval_cases i <;> interval_cases j <;>
      simp [coefM, pprod, e0, f0, hτ.ne']
  · refine le_trans (le_of_eq ?_) h1
    simp [pprod, prod_range_succ, sum_range_succ, e0, e1, e2, f0, f1]
    field_simp; ring
  · refine le_trans (le_of_eq ?_) h2
    simp [pprod, prod_range_succ, sum_range_succ, e0, e1, f0, f1, f2]
    ring

lemma inv_small {b : ℕ} (hb : 11 ≤ b) : 0 ≤ ((b : ℝ) - 1)⁻¹ ∧ ((b : ℝ) - 1)⁻¹ ≤ 1 / 10 := by
  have h : (11 : ℝ) ≤ b := by exact_mod_cast hb
  refine ⟨inv_nonneg.mpr (by linarith), ?_⟩
  rw [inv_le_comm₀ (by linarith) (by norm_num)]; linarith

theorem factor_three {b : ℕ} (hb : 11 ≤ b) : HasFactor 3 b (1619 / 1000) := by
  obtain ⟨h0, h1⟩ := inv_small hb
  refine factor_long (τ := 10573 / 10000) (d := 1 / 2) (by norm_num) (by norm_num) rfl ?_ ?_ <;>
    nlinarith

theorem factor_four {b : ℕ} (hb : 11 ≤ b) : HasFactor 4 b (1722 / 1000) := by
  obtain ⟨h0, h1⟩ := inv_small hb
  refine factor_long (τ := 10266 / 10000) (d := 1 / 3) (by norm_num) (by norm_num) rfl ?_ ?_ <;>
    nlinarith

/-! ### Lower bounds for the whole graphs -/

theorem hasBulk_low {a b J : ℕ} [NeZero a] [NeZero b] : HasBulk a b (low a b J) :=
  ⟨2 * (2 * J + 2), fun _ hN _ hs h => bulk_bound hN le_rfl hs h⟩

theorem HasBulk.mono {a b : ℕ} [NeZero a] [NeZero b] {L L' : ℝ} (h : HasBulk a b L) (hL : L' ≤ L) :
    HasBulk a b L' := by
  obtain ⟨N0, h⟩ := h
  exact ⟨N0, fun N hN s hs hB => hL.trans (h N hN s hs hB)⟩

/-- Long columns bring the norm close to `√a`. -/
theorem exists_bulk {a : ℕ} [NeZero a] (ha : 2 ≤ a) {x : ℝ} (hx : x < √a) :
    ∃ b, ∃ _ : NeZero b, 11 ≤ b ∧ ∃ L, x < L ∧ HasBulk a b L := by
  have ha' : (2 : ℝ) ≤ a := by exact_mod_cast ha
  have hs0 : 0 < √(a : ℝ) := Real.sqrt_pos.mpr (by linarith)
  obtain ⟨b0, hb0⟩ := exists_nat_gt (√a * a / (√a - x))
  have hd : 0 < √(a : ℝ) - x := by linarith
  set b := max b0 11 with hb
  have hb11 : 11 ≤ b := le_max_right _ _
  have hbp : (0 : ℝ) < b := by exact_mod_cast (show 0 < b by omega)
  have hbb : (b0 : ℝ) ≤ b := by exact_mod_cast le_max_left b0 11
  have : NeZero b := ⟨by omega⟩
  refine ⟨b, inferInstance, hb11, √a * (1 - (a - 1) / (2 * b)), ?_,
    ⟨8, fun N hN s hs h => bulk_quad (ρ := 4) hN le_rfl ha (by omega) hs h⟩⟩
  have h1 : √a * a < b * (√a - x) := by
    rw [div_lt_iff₀ hd] at hb0
    nlinarith
  have h2 : √a * (1 - (a - 1) / (2 * b)) - x = ((√a - x) * b - √a * ((a - 1) / 2)) / b := by
    field_simp; ring
  have h3 : 0 < ((√a - x) * b - √a * ((a - 1) / 2)) / b := by
    apply div_pos _ hbp
    nlinarith
  linarith

/-- Interpolation up to `√a`, the endpoint included. -/
theorem interval_to_sqrt {a : ℕ} (ha : 2 ≤ a) {U : ℝ} (hU0 : 0 ≤ U)
    (hU : ∀ b, 11 ≤ b → HasFactor a b U) (hUa : U < √a) : Set.Icc U (√a) ⊆ rowNorms a := by
  have : NeZero a := ⟨by omega⟩
  have h : Set.Ico U (√a) ⊆ rowNorms a := by
    rintro x ⟨h1, h2⟩
    obtain ⟨b, hbz, hb, L, hL, hB⟩ := exists_bulk ha h2
    exact interpolation ha (by omega) hU0 (hU b hb) hB h1 hL
  rw [← closure_Ico hUa.ne]
  exact (rowSparse_isClosed a).closure_subset_iff.mpr h

/-! ### The half-line -/

lemma sqrt_three_gt : (173 / 100 : ℝ) < √3 := Real.lt_sqrt_of_sq_lt (by norm_num)

set_option maxRecDepth 20000 in
/-- Three ones per row reach every number from `1.4645` to `√3`. -/
theorem interval_three : Set.Icc (2929 / 2000) (√3) ⊆ rowNorms 3 := by
  rintro x ⟨h1, h2⟩
  by_cases c1 : x < 15144 / 10000
  · exact interpolation (a := 3) (b := 3) (by norm_num) (by norm_num) (by norm_num) factor33
      (hasBulk_low (J := 60)) (by linarith) (c1.trans low33)
  by_cases c2 : x < 1562 / 1000
  · exact interpolation (a := 3) (b := 4) (by norm_num) (by norm_num) (by norm_num) factor34
      (hasBulk_low (J := 16)) (by linarith) (c2.trans low34)
  by_cases c3 : x < 1634 / 1000
  · exact interpolation (a := 3) (b := 6) (by norm_num) (by norm_num) (by norm_num) factor36
      (hasBulk_low (J := 18)) (by linarith) (c3.trans low36)
  · have := interval_to_sqrt (a := 3) (U := 1619 / 1000) (by norm_num) (by norm_num)
      (fun b hb => factor_three hb) (by push_cast; linarith [sqrt_three_gt])
    exact this ⟨by linarith, by exact_mod_cast h2⟩

/-- **The half-line.** Every real number `x ≥ 1.4645` is the norm of a mask with at most `⌈x²⌉`
ones in each row. -/
theorem half_line {x : ℝ} (hx : 2929 / 2000 ≤ x) : x ∈ rowNorms ⌈x ^ 2⌉₊ := by
  set k := ⌈x ^ 2⌉₊ with hk
  have hx0 : 0 ≤ x := by linarith
  have h1 : x ^ 2 ≤ k := Nat.le_ceil _
  have h2 : (k : ℝ) < x ^ 2 + 1 := Nat.ceil_lt_add_one (sq_nonneg x)
  have h3 : x ≤ √k := Real.le_sqrt_of_sq_le h1
  have hk3 : 3 ≤ k := by
    have : (2 : ℝ) < k := by nlinarith
    exact_mod_cast this
  rcases (show k = 3 ∨ k = 4 ∨ 5 ≤ k by omega) with h | h | h
  · rw [h] at h3 ⊢
    exact interval_three ⟨hx, by exact_mod_cast h3⟩
  · rw [h] at h2 h3 ⊢
    push_cast at h2
    refine interval_to_sqrt (a := 4) (U := 1722 / 1000) (by norm_num) (by norm_num)
      (fun b hb => factor_four hb) ?_ ⟨?_, h3⟩
    · exact Real.lt_sqrt_of_sq_lt (by norm_num)
    · by_contra hc; push Not at hc; nlinarith
  · have h5 : (5 : ℝ) ≤ k := by exact_mod_cast h
    refine interval_to_sqrt (a := k) (U := 2) (by omega) (by norm_num)
      (fun b _ => factor_two k b) ?_ ⟨?_, h3⟩
    · exact Real.lt_sqrt_of_sq_lt (by linarith)
    · by_contra hc; push Not at hc; nlinarith

/-- Masks with at most `k` ones per row have norm at most `√k`. -/
theorem rowSparse_bound {X Y : Type} {A : X → Y → Bool} {k : ℕ} (h : RowSparse k A) :
    RectBound A k := by
  classical
  intro I J _ _ r c _ hc
  have := SchurBound.of_factorization (A := fun i j => A (r i) (c j)) (p := k) (q := 1)
    (fun i j => if A (r i) (c j) then (1 : ℝ) else 0) (fun j l => if l = j then (1 : ℝ) else 0)
    (Nat.cast_nonneg k) (fun i => ?_) (fun j => ?_) (fun i j => ?_)
  · rw [mul_one] at this; exact this
  · simp only [ite_pow, one_pow, zero_pow two_ne_zero, sum_boole]
    have := h (r i) ((univ.filter fun j => A (r i) (c j) = true).map ⟨c, hc⟩) (by
      intro y hy
      obtain ⟨j, hj, rfl⟩ := mem_map.mp hy
      exact (mem_filter.mp hj).2)
    rw [card_map] at this
    exact_mod_cast this
  · simp
  · simp

theorem rowSparse_bdd {X Y : Type} {A : X → Y → Bool} {k : ℕ} (h : RowSparse k A) : Bdd A := by
  have h1 : RectBound A (√(k : ℝ) ^ 2) := by
    rw [Real.sq_sqrt (Nat.cast_nonneg k)]; exact rowSparse_bound h
  exact Bdd.intro (Real.sqrt_nonneg _) h1

theorem rowSparse_rnorm_le {X Y : Type} {A : X → Y → Bool} {k : ℕ} (h : RowSparse k A) :
    rnorm A ≤ √k := by
  have h1 : RectBound A (√(k : ℝ) ^ 2) := by
    rw [Real.sq_sqrt (Nat.cast_nonneg k)]; exact rowSparse_bound h
  exact rnorm_le (Real.sqrt_nonneg _) h1

/-- **The half-line, with the least possible row degree.** For `x ≥ 1.4645`, the number `x` is the
norm of a mask with at most `k` ones in each row exactly when `x² ≤ k`. -/
theorem mem_rowNorms_iff {x : ℝ} (hx : 2929 / 2000 ≤ x) (k : ℕ) : x ∈ rowNorms k ↔ x ^ 2 ≤ k := by
  constructor
  · rintro ⟨X, Y, A, hA, -, rfl⟩
    have := rowSparse_rnorm_le hA
    calc rnorm A ^ 2 ≤ √k ^ 2 := pow_le_pow_left₀ (rnorm_nonneg A) this 2
      _ = k := Real.sq_sqrt (Nat.cast_nonneg k)
  · intro h
    obtain ⟨X, Y, A, hA, hb, e⟩ := half_line hx
    exact ⟨X, Y, A, fun i s hs => (hA i s hs).trans (Nat.ceil_le.mpr h), hb, e⟩

theorem half_line_subset : Set.Ici (2929 / 2000) ⊆ normSet := by
  intro x hx
  obtain ⟨X, Y, A, -, hb, e⟩ := half_line hx
  exact ⟨X, Y, A, hb, e⟩

/-! ### Blocky masks -/

/-- A mask with at most `k` ones in each row is a sum of `k` blocky masks. -/
theorem RowSparse.isBlockySum {X Y : Type} {A : X → Y → Bool} {k : ℕ} (h : RowSparse k A) :
    IsBlockySum (fun _ : Fin k => 1) A := by
  classical
  have hf : ∀ x, {y | A x y = true}.Finite := fun x => by
    by_contra hinf
    obtain ⟨s, hs, hc⟩ := Set.Infinite.exists_subset_card_eq (s := {y | A x y = true}) hinf (k + 1)
    have := h x s fun y hy => hs hy
    omega
  have hg : ∀ x, ∃ g : {y // A x y = true} → Fin k, Function.Injective g := fun x => by
    have : Fintype {y // A x y = true} := (hf x).fintype
    have hc : Fintype.card {y // A x y = true} ≤ k := by
      rw [← card_univ, ← card_map (Function.Embedding.subtype _)]
      refine h x _ fun y hy => ?_
      obtain ⟨z, -, rfl⟩ := mem_map.mp hy
      exact z.2
    obtain ⟨g⟩ := Function.Embedding.nonempty_of_card_le (α := {y // A x y = true})
      (β := Fin k) (by rw [Fintype.card_fin]; exact hc)
    exact ⟨g, g.injective⟩
  choose g hg using hg
  refine ⟨fun l x y => decide (∃ h : A x y = true, g x ⟨y, h⟩ = l), fun l x x' y y' h1 h2 h3 => ?_,
    fun x y => ?_⟩
  · obtain ⟨p1, q1⟩ := of_decide_eq_true h1
    obtain ⟨p3, q3⟩ := of_decide_eq_true h3
    have := hg x (q1.trans q3.symm)
    obtain rfl : y = y' := congrArg Subtype.val this
    exact h2
  · by_cases hA : A x y = true
    · simp [hA]
    · simp [hA]

lemma Blocky.transpose {X Y : Type} {B : X → Y → Bool} (h : Blocky B) : Blocky fun y x => B x y :=
  fun y y' x x' h1 h2 h3 => h x x' y y' h1 h3 h2

/-- The graphs with column degree two are sums of two blocky masks. -/
lemma liftMask_two_blocky (a N : ℕ) : IsBlockySum (fun _ : Fin 2 => 1) (liftMask a 2 N) := by
  classical
  have h : RowSparse 2 fun y x => liftMask a 2 N x y := by
    intro y s hs
    exact (card_le_card fun x hx => mem_filter.mpr ⟨mem_univ _, hs x hx⟩).trans (liftMask_col y).le
  obtain ⟨B, hB, e⟩ := h.isBlockySum
  exact ⟨fun l x y => B l y x, fun l => (hB l).transpose, fun x y => e y x⟩

/-- **The half-line for blocky masks.** Every `x ≥ 1.4645` is the norm of a mask that is the sum of
`⌈x²⌉` blocky masks. -/
theorem half_line_blocky {x : ℝ} (hx : 2929 / 2000 ≤ x) : x ∈ blockyNormSet ⌈x ^ 2⌉₊ := by
  obtain ⟨X, Y, A, hA, hb, e⟩ := half_line hx
  exact ⟨fun _ => true, X, Y, A, by simpa using hA.isBlockySum, hb, e⟩

/-- Masks with at most three ones per row that are sums of two blocky masks. -/
def TwoBlocky {X Y : Type} (A : X → Y → Bool) : Prop :=
  RowSparse 3 A ∧ IsBlockySum (fun _ : Fin 2 => 1) A

lemma twoBlocky_stable : StableClass fun {X Y : Type} (A : X → Y → Bool) => TwoBlocky A where
  restrict φ ψ h1 h2 h :=
    ⟨(rowSparse_stable 3).restrict φ ψ h1 h2 h.1, (isBlockySum_stable _).restrict φ ψ h1 h2 h.2⟩
  blockSum h :=
    ⟨(rowSparse_stable 3).blockSum fun n => (h n).1, (isBlockySum_stable _).blockSum fun n => (h n).2⟩

set_option maxRecDepth 20000 in
/-- **An interval of norms below `√2`**, realized by sums of two blocky masks with at most three
ones per row. -/
theorem interval_below_sqrt_two : Set.Icc (3343 / 2500) (6689 / 5000) ⊆
    normSetOf fun {X Y : Type} (A : X → Y → Bool) => TwoBlocky A := by
  have h : Set.Ico (3343 / 2500 : ℝ) (6689 / 5000) ⊆
      normSetOf fun {X Y : Type} (A : X → Y → Bool) => TwoBlocky A := by
    rintro x ⟨h1, h2⟩
    exact interpolation_class twoBlocky_stable (a := 3) (b := 2) (by norm_num) (by norm_num)
      (by norm_num) factor32 (hasBulk_low (J := 72))
      (fun N => ⟨liftMask_rowSparse 3 2 N, liftMask_two_blocky 3 N⟩) (by linarith)
      (lt_trans (by linarith) low32)
  rw [← closure_Ico (by norm_num)]
  exact (normSetOf_isClosed twoBlocky_stable).closure_subset_iff.mpr h

theorem interval_below_sqrt_two_blocky :
    Set.Icc (3343 / 2500) (6689 / 5000) ⊆ blockyNormSet 2 := by
  intro x hx
  obtain ⟨X, Y, A, hA, hb, e⟩ := interval_below_sqrt_two hx
  exact ⟨fun _ => true, X, Y, A, by simpa using hA.2, hb, e⟩

end SchurIdempotents
