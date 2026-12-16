import SchurIdempotents.HalfLine
import SchurIdempotents.SharpCount
import SchurIdempotents.SqrtTwo
import SchurIdempotents.CountLower
import Mathlib.Order.SuccPred.LinearLocallyFinite
/-!
# Supplementary statements

The order type of the norms below `4/π`, the lower bound for their number, strictness of the row
degree bound for finite masks, and the elementary lemmas for infinite index sets.
-/
namespace SchurIdempotents
open Finset Matrix

/-! ### Infinite index sets -/

/-- A mask whose support splits into blocks is bounded as soon as each block is. -/
theorem RectBound.of_components {X Y C : Type} {A : X → Y → Bool} {u : ℝ} (ci : X → C) (cj : Y → C)
    (hA : ∀ x y, A x y = true → ci x = cj y)
    (hb : ∀ c, RectBound (fun (x : {x // ci x = c}) (y : {y // cj y = c}) => A x y) u) :
    RectBound A u := by
  classical
  intro I J _ _ r c hr hc
  obtain ⟨S, hS1, hS2⟩ : ∃ S : Finset C, (∀ i, ci (r i) ∈ S) ∧ ∀ j, cj (c j) ∈ S :=
    ⟨univ.image (fun i => ci (r i)) ∪ univ.image fun j => cj (c j),
      fun i => mem_union_left _ (mem_image_of_mem (fun i => ci (r i)) (mem_univ i)),
      fun j => mem_union_right _ (mem_image_of_mem (fun j => cj (c j)) (mem_univ j))⟩
  refine SchurBound.of_components (C := {k // k ∈ S}) (fun i => ⟨ci (r i), hS1 i⟩)
    (fun j => ⟨cj (c j), hS2 j⟩) (fun i j h => Subtype.ext (hA _ _ h)) fun k => ?_
  have hi : ∀ i : {i // (⟨ci (r i), hS1 i⟩ : {k // k ∈ S}) = k}, ci (r i.1) = k.1 :=
    fun i => congrArg Subtype.val i.2
  have hj : ∀ j : {j // (⟨cj (c j), hS2 j⟩ : {k // k ∈ S}) = k}, cj (c j.1) = k.1 :=
    fun j => congrArg Subtype.val j.2
  have hk : RectBound (fun (x : {x // ci x = k.1}) (y : {y // cj y = k.1}) => A x y) u := hb k.1
  let r' : {i // (⟨ci (r i), hS1 i⟩ : {k // k ∈ S}) = k} → {x // ci x = k.1} := fun i => ⟨r i.1, hi i⟩
  let c' : {j // (⟨cj (c j), hS2 j⟩ : {k // k ∈ S}) = k} → {y // cj y = k.1} := fun j => ⟨c j.1, hj j⟩
  exact hk r' c'
    (fun i i' h => Subtype.ext (hr (congrArg Subtype.val h)))
    (fun j j' h => Subtype.ext (hc (congrArg Subtype.val h)))

/-- Bounded vectors in any inner product space bound a mask. -/
theorem RectBound.of_vectors {X Y H : Type} [NormedAddCommGroup H] [InnerProductSpace ℝ H]
    {A : X → Y → Bool} (z : X → H) (w : Y → H) {p q : ℝ} (hz : ∀ x, ‖z x‖ ≤ p)
    (hw : ∀ y, ‖w y‖ ≤ q) (hA : ∀ x y, (if A x y then (1 : ℝ) else 0) = inner ℝ (z x) (w y)) :
    RectBound A ((p * q) ^ 2) := by
  classical
  intro I J _ _ r c _ _
  let F : Submodule ℝ H :=
    Submodule.span ℝ (Set.range (fun i => z (r i)) ∪ Set.range (fun j => w (c j)))
  have : FiniteDimensional ℝ F := FiniteDimensional.span_of_finite ℝ
    ((Set.finite_range _).union (Set.finite_range _))
  let z' : I → F := fun i => ⟨z (r i), Submodule.subset_span (Or.inl ⟨i, rfl⟩)⟩
  let w' : J → F := fun j => ⟨w (c j), Submodule.subset_span (Or.inr ⟨j, rfl⟩)⟩
  let b := stdOrthonormalBasis ℝ F
  have hsq : ∀ v : F, ∑ k, (inner ℝ (b k) v) ^ 2 = ‖v‖ ^ 2 := fun v => by
    rw [← b.sum_sq_norm_inner_right v]
    exact sum_congr rfl fun k _ => by rw [Real.norm_eq_abs, sq_abs]
  rw [mul_pow]
  refine SchurBound.of_factorization (fun i k => inner ℝ (b k) (z' i)) (fun j k => inner ℝ (b k) (w' j))
    (sq_nonneg p) (fun i => ?_) (fun j => ?_) (fun i j => ?_)
  · rw [hsq]; exact pow_le_pow_left₀ (norm_nonneg _) (hz _) 2
  · rw [hsq]; exact pow_le_pow_left₀ (norm_nonneg _) (hw _) 2
  · rw [hA]
    change inner ℝ (z' i) (w' j) = _
    rw [← b.sum_inner_mul_inner (z' i) (w' j)]
    exact sum_congr rfl fun k _ => by rw [real_inner_comm]

/-! ### Order type -/

/-- **Order type `ω`.** The norms below `4/π` form a strictly increasing sequence with limit
`4/π`. -/
theorem exists_enumeration : ∃ f : ℕ → ℝ, StrictMono f ∧
    Set.range f = normSet ∩ Set.Iio (4 / Real.pi) ∧
    Filter.Tendsto f Filter.atTop (nhds (4 / Real.pi)) := by
  classical
  set S := normSet ∩ Set.Iio (4 / Real.pi) with hS
  have hfin : ∀ x < 4 / Real.pi, (normSet ∩ Set.Iic x).Finite := order_type_omega.2
  have hnext : ∀ x < 4 / Real.pi, ∃ y ∈ S, x < y := fun x hx => by
    obtain ⟨y, hy, h1, h2⟩ := approach_below (sub_pos.mpr hx)
    exact ⟨y, ⟨hy, h2⟩, by linarith⟩
  have hI : ∀ a b : S, (Set.Icc a b).Finite := fun a b => by
    refine Set.Finite.of_finite_image (f := Subtype.val) ((hfin b b.2.2).subset ?_)
      Subtype.val_injective.injOn
    rintro _ ⟨c, hc, rfl⟩
    exact ⟨c.2.1, hc.2⟩
  obtain ⟨x0, hx0, hmin⟩ : ∃ x0 ∈ S, ∀ y ∈ S, x0 ≤ y := by
    obtain ⟨y, hy, -⟩ := hnext 0 (by positivity)
    obtain ⟨x0, ⟨h1, h2⟩, h3⟩ := Set.exists_min_image (normSet ∩ Set.Iic y) id (hfin y hy.2)
      ⟨y, hy.1, le_refl y⟩
    refine ⟨x0, ⟨h1, show x0 < _ from lt_of_le_of_lt h2 hy.2⟩, fun z hz => ?_⟩
    rcases le_total z y with h | h
    · exact h3 z ⟨hz.1, h⟩
    · exact le_trans h2 h
  let _ : LocallyFiniteOrder S := LocallyFiniteOrder.ofFiniteIcc hI
  let _ : OrderBot S := { bot := ⟨x0, hx0⟩, bot_le := fun y => hmin y y.2 }
  have : NoMaxOrder S := ⟨fun a => by
    obtain ⟨y, hy, h⟩ := hnext a a.2.2
    exact ⟨⟨y, hy⟩, h⟩⟩
  let _ : SuccOrder S := LinearLocallyFiniteOrder.succOrder S
  let _ : PredOrder S := LinearLocallyFiniteOrder.predOrder S
  let e : S ≃o ℕ := orderIsoNatOfLinearSuccPredArch
  have hmono : StrictMono fun n => ((e.symm n : S) : ℝ) := fun m n h => e.symm.strictMono h
  refine ⟨fun n => (e.symm n : S), hmono, ?_, ?_⟩
  · ext y; constructor
    · rintro ⟨n, rfl⟩; exact (e.symm n).2
    · intro hy; exact ⟨e ⟨y, hy⟩, by simp⟩
  · refine tendsto_order.mpr ⟨fun a ha => ?_, fun a ha => Filter.Eventually.of_forall fun n =>
      lt_trans (e.symm n).2.2 ha⟩
    obtain ⟨y, hy, h⟩ := hnext a ha
    filter_upwards [Filter.eventually_ge_atTop (e ⟨y, hy⟩)] with n hn
    have := hmono.monotone hn
    simp only [OrderIso.symm_apply_apply] at this
    exact h.trans_le this

/-! ### The count -/

/-- At least `⌊(π / 32δ)^{1/2}⌋` norms. -/
theorem count_ge_sqrt {M : ℝ} (hM : M < 4 / Real.pi) :
    ⌊√(Real.pi / (32 * (4 / Real.pi - M)))⌋₊ ≤ (normSet ∩ Set.Iic M).ncard := by
  set δ := 4 / Real.pi - M with hδ
  have hd : 0 < δ := sub_pos.mpr hM
  set K := ⌊√(Real.pi / (32 * δ))⌋₊ with hK
  rcases Nat.eq_zero_or_pos K with h | h
  · rw [h]; exact Nat.zero_le _
  have hKp : (0 : ℝ) < K := by exact_mod_cast h
  have h1 : (K : ℝ) ^ 2 ≤ Real.pi / (32 * δ) := by
    rw [← Real.sq_sqrt (show 0 ≤ Real.pi / (32 * δ) by have := Real.pi_pos; positivity)]
    exact pow_le_pow_left₀ hKp.le (Nat.floor_le (Real.sqrt_nonneg _)) 2
  have h2 : 4 / Real.pi - Real.pi / (32 * (K : ℝ) ^ 2) ≤ M := by
    rw [le_div_iff₀ (by positivity)] at h1
    have : δ ≤ Real.pi / (32 * (K : ℝ) ^ 2) := by rw [le_div_iff₀ (by positivity)]; linarith
    linarith
  have h3 := count_ge hM K h h2
  have e : {x : ℝ | ∃ (X Y : Type) (A : X → Y → Bool),
      (∃ t, 0 ≤ t ∧ RectBound A (t ^ 2)) ∧ rnorm A = x ∧ x ≤ M} = normSet ∩ Set.Iic M := by
    ext x; constructor
    · rintro ⟨X, Y, A, hb, e, hx⟩; exact ⟨⟨X, Y, A, hb, e⟩, hx⟩
    · rintro ⟨⟨X, Y, A, hb, e⟩, hx⟩; exact ⟨X, Y, A, hb, e, hx⟩
  rwa [e] at h3

/-! ### Finite masks do not attain `√k` -/

section Strict
variable {I J : Type} [Fintype I] [Fintype J]

lemma OpBound.col {T : Matrix I J ℝ} {K : ℝ} (h : OpBound T K) (j : J) : ∑ i, T i j ^ 2 ≤ K := by
  classical
  have h1 := h (Pi.single j 1)
  simpa [energy, Pi.single_apply, ite_pow] using h1

lemma masked_lt {A : I → J → Bool} {k : ℕ} (hk : 2 ≤ k) (h : RowSparse k A) {T : Matrix I J ℝ}
    (hT : OpBound T 1) {x : J → ℝ} (hx : energy x = 1) :
    energy ((fun i j => if A i j then T i j else 0) *ᵥ x) < k := by
  classical
  have hk' : (2 : ℝ) ≤ k := by exact_mod_cast hk
  set y := (fun i j => if A i j then T i j else 0) *ᵥ x with hy
  have hyi : ∀ i, y i = ∑ j ∈ univ.filter (fun j => A i j = true), T i j * x j := fun i => by
    rw [hy, sum_filter]; simp [mulVec, dotProduct, ite_mul]
  have h1 : ∀ i, y i ^ 2 ≤ k * ∑ j ∈ univ.filter (fun j => A i j = true), (T i j * x j) ^ 2 := by
    intro i
    rw [hyi]
    refine (sq_sum_le_card_mul_sum_sq).trans ?_
    have : ((univ.filter fun j => A i j = true).card : ℝ) ≤ k := by
      exact_mod_cast h i _ fun j hj => (mem_filter.mp hj).2
    gcongr
  have h2 : ∑ i, ∑ j, (T i j * x j) ^ 2 ≤ 1 := by
    rw [sum_comm, ← hx]
    refine sum_le_sum fun j _ => ?_
    simp only [mul_pow]
    rw [← sum_mul]
    nlinarith [hT.col j, sq_nonneg (x j)]
  have h3 : ∀ i, ∑ j ∈ univ.filter (fun j => A i j = true), (T i j * x j) ^ 2 ≤ ∑ j, (T i j * x j) ^ 2 :=
    fun i => sum_le_sum_of_subset_of_nonneg (filter_subset _ _) fun _ _ _ => sq_nonneg _
  by_contra hcon
  push Not at hcon
  have h4 : (k : ℝ) ≤ k * ∑ i, ∑ j ∈ univ.filter (fun j => A i j = true), (T i j * x j) ^ 2 := by
    rw [mul_sum]; exact hcon.trans (sum_le_sum fun i _ => h1 i)
  have h5 : 1 ≤ ∑ i, ∑ j ∈ univ.filter (fun j => A i j = true), (T i j * x j) ^ 2 := by
    by_contra hc; push Not at hc; nlinarith
  have h6 := (sum_eq_sum_iff_of_le fun i (_ : i ∈ univ) => h3 i).mp
    (le_antisymm (sum_le_sum fun i _ => h3 i) (h2.trans h5))
  have h7 : y = T *ᵥ x := by
    funext i
    rw [hyi, mulVec, dotProduct]
    refine sum_subset (filter_subset _ _) fun j _ hj => ?_
    have e := h6 i (mem_univ i)
    rw [← sum_filter_add_sum_filter_not univ (fun j => A i j = true)] at e
    have e0 : ∑ j ∈ univ.filter (fun j => ¬ A i j = true), (T i j * x j) ^ 2 = 0 := by linarith
    have := (sum_eq_zero_iff_of_nonneg fun _ _ => sq_nonneg _).mp e0 j
      (mem_filter.mpr ⟨mem_univ _, fun h => hj (mem_filter.mpr ⟨mem_univ _, h⟩)⟩)
    exact pow_eq_zero_iff two_ne_zero |>.mp this
  have h8 := hT x
  rw [← h7, hx] at h8
  linarith

/-- The masked matrix. -/
def mk (A : I → J → Bool) (T : Matrix I J ℝ) : Matrix I J ℝ := fun i j => if A i j then T i j else 0

omit [Fintype I] [Fintype J] in
lemma mk_smul (A : I → J → Bool) (c : ℝ) (T : Matrix I J ℝ) : mk A (c • T) = c • mk A T := by
  funext i j
  change (if A i j then c * T i j else 0) = c * (if A i j then T i j else 0)
  split_ifs <;> simp

lemma energy_smul (c : ℝ) (x : J → ℝ) : energy (c • x) = c ^ 2 * energy x := by
  simp [energy, mul_pow, mul_sum]

lemma compact_unit : IsCompact {T : Matrix I J ℝ | OpBound T 1} := by
  classical
  refine IsCompact.of_isClosed_subset (s := Set.Icc (fun _ _ => (-1 : ℝ)) fun _ _ => 1)
    isCompact_Icc ?_ ?_
  · have e : {T : Matrix I J ℝ | OpBound T 1} = ⋂ x, {T | energy (T *ᵥ x) ≤ 1 * energy x} := by
      ext T; simp [OpBound]
    rw [e]
    refine isClosed_iInter fun x => isClosed_le ?_ continuous_const
    simp only [energy, mulVec, dotProduct]
    fun_prop
  · intro T hT
    have hb : ∀ i j, |T i j| ≤ 1 := fun i j => by
      have h1 := OpBound.col hT j
      have h2 := single_le_sum (f := fun i => T i j ^ 2) (fun _ _ => sq_nonneg _) (mem_univ i)
      exact (sq_le_one_iff_abs_le_one _).mp (h2.trans h1)
    exact ⟨fun i j => (abs_le.mp (hb i j)).1, fun i j => (abs_le.mp (hb i j)).2⟩

lemma compact_sphere : IsCompact {x : J → ℝ | energy x = 1} := by
  refine IsCompact.of_isClosed_subset (s := Set.Icc (fun _ => (-1 : ℝ)) fun _ => 1)
    isCompact_Icc ?_ ?_
  · refine isClosed_eq ?_ continuous_const
    unfold energy; fun_prop
  · intro x hx
    have hb : ∀ j, |x j| ≤ 1 := fun j => by
      have h2 := single_le_sum (f := fun j => x j ^ 2) (fun _ _ => sq_nonneg _) (mem_univ j)
      exact (sq_le_one_iff_abs_le_one _).mp (h2.trans hx.le)
    exact ⟨fun j => (abs_le.mp (hb j)).1, fun j => (abs_le.mp (hb j)).2⟩

lemma energy_eq_zero {x : J → ℝ} (h : energy x = 0) : x = 0 := by
  funext j
  have := (sum_eq_zero_iff_of_nonneg fun j _ => sq_nonneg (x j)).mp h j (mem_univ j)
  exact pow_eq_zero_iff two_ne_zero |>.mp this

/-- A bound on unit matrices and unit vectors is a Schur bound. -/
lemma schurBound_of_unit {A : I → J → Bool} {v : ℝ}
    (hv : ∀ T : Matrix I J ℝ, OpBound T 1 → ∀ x, energy x = 1 → energy (mk A T *ᵥ x) ≤ v) :
    SchurBound A v := by
  classical
  intro T K hT x
  change energy (mk A T *ᵥ x) ≤ _
  rcases lt_trichotomy K 0 with hK | hK | hK
  · have := hT.isEmpty_of_neg hK
    simp [energy, mulVec, dotProduct]
  · have h0 : mk A T = 0 := by
      funext i j
      have h1 := OpBound.col hT j
      have h2 := single_le_sum (f := fun i => T i j ^ 2) (fun _ _ => sq_nonneg _) (mem_univ i)
      have h3 : T i j ^ 2 ≤ 0 := h2.trans (h1.trans hK.le)
      have h4 : T i j = 0 := pow_eq_zero_iff two_ne_zero |>.mp (le_antisymm h3 (sq_nonneg _))
      simp [mk, h4]
    rw [h0, zero_mulVec, hK]; simp [energy]
  · have hE : 0 ≤ energy x := sum_nonneg fun _ _ => sq_nonneg _
    rcases hE.eq_or_lt with hx | hx
    · rw [← hx, energy_eq_zero hx.symm, mulVec_zero]; simp [energy]
    · have hs : (√K)⁻¹ ^ 2 = K⁻¹ := by rw [inv_pow, Real.sq_sqrt hK.le]
      have ht : (√(energy x))⁻¹ ^ 2 = (energy x)⁻¹ := by rw [inv_pow, Real.sq_sqrt hx.le]
      have h1 := hv ((√K)⁻¹ • T) (fun z => by
          rw [smul_mulVec, energy_smul, hs, one_mul, inv_mul_le_iff₀ hK]; exact hT z)
        ((√(energy x))⁻¹ • x) (by rw [energy_smul, ht, inv_mul_cancel₀ hx.ne'])
      rw [mk_smul, smul_mulVec, mulVec_smul, energy_smul, energy_smul, hs, ht, ← mul_assoc,
        ← mul_inv, inv_mul_le_iff₀ (by positivity)] at h1
      linarith

/-- **Finite masks with at most `k ≥ 2` ones per row have norm less than `√k`.** -/
theorem finite_rnorm_lt {A : I → J → Bool} {k : ℕ} (hk : 2 ≤ k) (h : RowSparse k A) :
    rnorm A < √k := by
  classical
  have hk' : (2 : ℝ) ≤ k := by exact_mod_cast hk
  let f : Matrix I J ℝ × (J → ℝ) → ℝ := fun p => energy (mk A p.1 *ᵥ p.2)
  have hf : Continuous f := by
    unfold f energy mulVec dotProduct
    refine continuous_finsetSum _ fun i _ => (continuous_finsetSum _ fun j _ => ?_).pow 2
    by_cases hA : A i j = true
    · simp only [mk, hA, ite_true]; fun_prop
    · simp only [mk, hA]; simpa using continuous_const
  have hC := (compact_unit (I := I) (J := J)).prod (compact_sphere (J := J))
  obtain ⟨v, hv0, hvk, hv⟩ : ∃ v : ℝ, 0 ≤ v ∧ v < k ∧
      ∀ p ∈ {T : Matrix I J ℝ | OpBound T 1} ×ˢ {x : J → ℝ | energy x = 1}, f p ≤ v := by
    rcases ({T : Matrix I J ℝ | OpBound T 1} ×ˢ {x : J → ℝ | energy x = 1}).eq_empty_or_nonempty
      with he | hne
    · exact ⟨0, le_rfl, by linarith, fun p hp => absurd (he ▸ hp) (Set.notMem_empty p)⟩
    · obtain ⟨p, hp, hmax⟩ := hC.exists_isMaxOn hne hf.continuousOn
      exact ⟨f p, sum_nonneg fun _ _ => sq_nonneg _, masked_lt hk h hp.1 hp.2, fun q hq => hmax hq⟩
  have hB : SchurBound A v := schurBound_of_unit fun T hT x hx => hv (T, x) ⟨hT, hx⟩
  have h1 : rnorm A ≤ √v :=
    rnorm_le_of_schurBound (Real.sqrt_nonneg _) (by rw [Real.sq_sqrt hv0]; exact hB)
  exact h1.trans_lt (Real.sqrt_lt_sqrt hv0 hvk)

end Strict

/-! ### Norms isolated from below -/

/-- A norm that is not a limit of smaller norms is attained by a finite mask, of size bounded by
the gap. -/
theorem attained_of_gap {a t : ℝ} (ha : 0 ≤ a) (hat : a < t) (ht : t ∈ normSet)
    (hgap : ∀ x ∈ normSet, x < t → x ≤ a) :
    ∃ (p q : ℕ) (A : Fin p → Fin q → Bool), (p : ℝ) ≤ t ^ 2 / (t ^ 2 - a ^ 2) ∧
      (q : ℝ) ≤ t ^ 2 / (t ^ 2 - a ^ 2) ∧ rnorm A = t := by
  classical
  obtain ⟨X, Y, A, hb, e⟩ := ht
  obtain ⟨I, J, _, _, r, c, hr, hc, h⟩ := exists_finite_gt (A := A) ha (by rw [e]; exact hat)
  have hle : ∀ {I J : Type} [Fintype I] [Fintype J] (r : I → X) (c : J → Y), Function.Injective r →
      Function.Injective c → rnorm (fun i j => A (r i) (c j)) ≤ t := by
    intro I J _ _ r c hr hc
    have hB : RectBound A (t ^ 2) := e ▸ rectBound_rnorm hb
    exact rnorm_le_of_schurBound (ha.trans hat.le) (hB r c hr hc)
  have h1 : t ≤ rnorm fun i j => A (r i) (c j) := by
    by_contra hc'
    push Not at hc'
    exact absurd (hgap _ ⟨I, J, _, bdd_of_fintype _, rfl⟩ hc') (not_le.mpr h)
  have hP : StableClass fun {X Y : Type} (_ : X → Y → Bool) => True :=
    ⟨fun _ _ _ _ _ => trivial, fun _ => trivial⟩
  obtain ⟨p, q, r', c', hr', hc', hp, hq, h2⟩ := exists_witness hP ha hat
    (fun x ⟨X, Y, A, _, hb, e⟩ => hgap x ⟨X, Y, A, hb, e⟩) _ I J _ trivial le_rfl h1
  exact ⟨p, q, _, hp, hq, le_antisymm (hle (r ∘ r') (c ∘ c') (hr.comp hr') (hc.comp hc')) h2⟩

end SchurIdempotents
