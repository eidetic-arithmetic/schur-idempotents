import SchurIdempotents.Supplement
/-!
# No interval of norms below `σ`

Let `σ` be the norm of the two-sided infinite path with one further vertex attached to it. For every
`t < σ` the set of norms has only finitely many accumulation points up to `t`.
-/
namespace SchurIdempotents
set_option linter.unusedSectionVars false
open Finset Matrix SimpleGraph

/-! ### Deleting sets of rows -/

/-- Averaging over the deletion of disjoint sets of rows. -/
theorem light_sets {I J : Type} [Fintype I] [Fintype J] {A : I → J → Bool} {u : ℝ} (ρ : I → ℕ) {m : ℕ}
    (hm : 2 ≤ m) (h : ∀ k < m, SchurBound (fun (i : {i // ρ i ≠ k}) j => A i.1 j) u) :
    SchurBound A (u * (m / (m - 1))) := by
  classical
  intro T K hT x
  have hm2 : (2 : ℝ) ≤ m := by exact_mod_cast hm
  set y : I → ℝ := (fun i j => if A i j then T i j else 0) *ᵥ x with hy
  have key : ∀ k < m, energy y - ∑ i ∈ univ.filter (fun i => ρ i = k), y i ^ 2 ≤ u * K * energy x := by
    intro k hk
    have hT' : OpBound (fun (i : {i // ρ i ≠ k}) j => T i.1 j) K := by
      intro z
      refine le_trans ?_ (hT z)
      have := Fintype.sum_subtype_add_sum_subtype (fun i => ρ i ≠ k) (fun i => (T *ᵥ z) i ^ 2)
      have h0 : 0 ≤ ∑ i : {i // ¬ ρ i ≠ k}, (T *ᵥ z) i ^ 2 := sum_nonneg fun _ _ => sq_nonneg _
      change ∑ i : {i // ρ i ≠ k}, (T *ᵥ z) i ^ 2 ≤ ∑ i, (T *ᵥ z) i ^ 2
      linarith
    have h1 := h k hk _ K hT' x
    have h2 : energy ((fun (i : {i // ρ i ≠ k}) j => if A i.1 j then T i.1 j else 0) *ᵥ x)
        = ∑ i : {i // ρ i ≠ k}, y i ^ 2 := rfl
    rw [h2] at h1
    have h3 : ∑ i : {i // ρ i ≠ k}, y i ^ 2 = ∑ i ∈ univ.filter (fun i => ρ i ≠ k), y i ^ 2 :=
      (Finset.sum_subtype (univ.filter fun i => ρ i ≠ k) (fun x => by simp) (fun i => y i ^ 2)).symm
    have h4 := sum_filter_add_sum_filter_not univ (fun i => ρ i = k) (fun i => y i ^ 2)
    rw [h3] at h1
    simp only [energy] at *
    linarith
  have hsum := sum_le_sum fun k (hk : k ∈ range m) => key k (mem_range.mp hk)
  rw [sum_sub_distrib] at hsum
  simp only [sum_const, card_range, nsmul_eq_mul] at hsum
  have hdis : ∑ k ∈ range m, ∑ i ∈ univ.filter (fun i => ρ i = k), y i ^ 2 ≤ energy y := by
    rw [← sum_biUnion]
    · exact sum_le_sum_of_subset_of_nonneg (subset_univ _) fun _ _ _ => sq_nonneg _
    · intro a _ b _ hab
      refine disjoint_left.mpr fun i hi hi' => hab ?_
      rw [← (mem_filter.mp hi).2, ← (mem_filter.mp hi').2]
  change energy y ≤ _
  have h5 : ((m : ℝ) - 1) * energy y ≤ m * (u * K * energy x) := by linarith
  have hd : (0 : ℝ) < m - 1 := by linarith
  calc energy y = (((m : ℝ) - 1) * energy y) / (m - 1) := by field_simp
    _ ≤ (m * (u * K * energy x)) / (m - 1) := by gcongr
    _ = _ := by ring

/-- Pulling a bound back to a finite mask, possibly with repetitions. -/
lemma RectBound.pullEq {X Y I J : Type} [Fintype I] [Fintype J] {A : X → Y → Bool} {u : ℝ}
    (h : RectBound A u) (r : I → X) (c : J → Y) {B : I → J → Bool} (hB : ∀ i j, B i j = A (r i) (c j)) :
    SchurBound B u := by
  classical
  have e : B = fun i j => A (r i) (c j) := funext₂ hB
  have h1 : RectBound (fun i j => A (r i) (c j)) u := h.reindex r c
  rw [e]
  exact (rectBound_iff_schurBound (fun i j => A (r i) (c j)) u).mp h1

/-- A mask that violates a bound has a finite restriction that does. -/
lemma exists_finite_of_not {X Y : Type} {A : X → Y → Bool} {t : ℝ} (ht : 0 ≤ t)
    (h : ¬ RectBound A (t ^ 2)) : ∃ (I J : Type) (_ : Fintype I) (_ : Fintype J) (r : I → X) (c : J → Y),
      t < rnorm fun i j => A (r i) (c j) := by
  classical
  by_contra hcon
  push Not at hcon
  refine h ?_
  intro I J _ _ r c _ _
  have := hcon I J inferInstance inferInstance r c
  exact (rectBound_iff_schurBound _ _).mp ((rnorm_le_iff (bdd_of_fintype _) ht).mp this)

/-! ### One-sided graphs -/

section Half
variable {c W N : ℕ}

/-- The edges between the layers `k` and `k + 1`: given by `f` at the beginning, then a path. -/
def ext (f : Fin c → Fin W → Fin W → Bool) (k : ℕ) (i j : Fin W) : Bool :=
  if h : k < c then f ⟨k, h⟩ i j else decide (i.val = 0 ∧ j.val = 0)

/-- The piece `f` with an infinite path attached. -/
def halfMask (f : Fin c → Fin W → Fin W → Bool) (p q : ℕ × Fin W) : Bool :=
  if p.1 + 1 = q.1 then ext f p.1 p.2 q.2 else if q.1 + 1 = p.1 then ext f q.1 q.2 p.2 else false

/-- The piece at the beginning of a thin mask. -/
def front (c : ℕ) (g : Fin N → Fin W → Fin W → Bool) (k : Fin c) (i j : Fin W) : Bool :=
  if h : k.val < N then g ⟨k, h⟩ i j else false

/-- The piece at the end, read backwards. -/
def back (c : ℕ) (g : Fin N → Fin W → Fin W → Bool) (k : Fin c) (i j : Fin W) : Bool :=
  if h : k.val + 2 ≤ N then g ⟨N - 2 - k, by omega⟩ j i else false

lemma ext_front {g : Fin N → Fin W → Fin W → Bool} (hg : Thin c g) {k : ℕ} (hk : k + c < N)
    (i j : Fin W) : ext (front c g) k i j = g ⟨k, by omega⟩ i j := by
  by_cases h : k < c
  · simp [ext, front, h, show k < N by omega]
  · rw [ext, dite_eq_right h, Bool.eq_iff_iff, decide_eq_true_iff]
    exact (hg ⟨k, by omega⟩ i j (by simpa using h) hk).symm

lemma ext_back {g : Fin N → Fin W → Fin W → Bool} (hg : Thin c g) {k : ℕ} (hk : k + c + 2 ≤ N)
    (i j : Fin W) : ext (back c g) k i j = g ⟨N - 2 - k, by omega⟩ j i := by
  by_cases h : k < c
  · simp [ext, back, h, show k + 2 ≤ N by omega]
  · rw [ext, dite_eq_right h, Bool.eq_iff_iff, decide_eq_true_iff]
    rw [hg ⟨N - 2 - k, by omega⟩ j i (by simp only; omega) (by simp only; omega)]
    exact and_comm

lemma band_left {g : Fin N → Fin W → Fin W → Bool} (hg : Thin c g) (p q : Lay N W)
    (hp : p.1.val + c ≤ N) (hq : q.1.val + c ≤ N) :
    bandMask g p q = halfMask (front c g) (p.1.val, p.2) (q.1.val, q.2) := by
  simp only [bandMask, halfMask]
  split_ifs with h1 h2
  · rw [ext_front hg (by omega)]
  · rw [ext_front hg (by omega)]
  · rfl

lemma band_right {g : Fin N → Fin W → Fin W → Bool} (hg : Thin c g) (p q : Lay N W)
    (hp : c ≤ p.1.val) (hq : c ≤ q.1.val) :
    bandMask g p q = halfMask (back c g) (N - 1 - p.1.val, p.2) (N - 1 - q.1.val, q.2) := by
  have h1 := p.1.2; have h2 := q.1.2
  simp only [bandMask, halfMask]
  by_cases h3 : p.1.val + 1 = q.1.val
  · rw [ite_eq_left h3, ite_eq_right (by omega), ite_eq_left (by omega), ext_back hg (by omega)]
    exact congrFun (congrFun (congrArg g (Fin.ext (by simp only; omega))) _) _
  · by_cases h4 : q.1.val + 1 = p.1.val
    · rw [ite_eq_right h3, ite_eq_left h4, ite_eq_left (by omega), ext_back hg (by omega)]
      exact congrFun (congrFun (congrArg g (Fin.ext (by simp only; omega))) _) _
    · rw [ite_eq_right h3, ite_eq_right h4, ite_eq_right (by omega), ite_eq_right (by omega)]

/-- **Upper bound.** A long thin mask is hardly larger than the larger of its two one-sided graphs. -/
theorem thin_upper {g : Fin N → Fin W → Fin W → Bool} (hg : Thin c g) {u : ℝ} {m : ℕ} (hm : 2 ≤ m)
    (hN : 2 * c + 2 * m + 2 ≤ N) (h1 : RectBound (halfMask (front c g)) u)
    (h2 : RectBound (halfMask (back c g)) u) : SchurBound (bandMask g) (u * (m / (m - 1))) := by
  classical
  refine light_sets (fun p => if p.1.val < c then m else (p.1.val - c) / 2) hm fun k hk => ?_
  have hrow : ∀ p : {p : Lay N W // (if p.1.val < c then m else (p.1.val - c) / 2) ≠ k},
      p.1.1.val < c + 2 * k ∨ c + 2 * k + 1 < p.1.1.val := by
    rintro ⟨p, hp⟩
    by_contra hcon
    apply hp
    simp only at hcon
    rw [ite_eq_right (by omega)]; omega
  refine SchurBound.of_components (C := Bool) (fun p => decide (p.1.1.val < c + 2 * k))
    (fun q => decide (q.1.val ≤ c + 2 * k)) (fun p q hpq => ?_) fun b => ?_
  · have h3 := hrow p
    simp only [bandMask] at hpq
    rw [decide_eq_decide]
    split_ifs at hpq with h4 h5 <;> omega
  · cases b
    · refine h2.pullEq (fun p => (N - 1 - p.1.1.1.val, p.1.1.2)) (fun q => (N - 1 - q.1.1.val, q.1.2))
        fun p q => ?_
      have hp := of_decide_eq_false p.2
      have hq := of_decide_eq_false q.2
      exact band_right hg _ _ (by omega) (by omega)
    · refine h1.pullEq (fun p => (p.1.1.1.val, p.1.1.2)) (fun q => (q.1.1.val, q.1.2)) fun p q => ?_
      have hp := of_decide_eq_true p.2
      have hq := of_decide_eq_true q.2
      exact band_left hg _ _ (by omega) (by omega)

/-- **Lower bound.** Long thin masks contain long parts of their one-sided graphs. -/
theorem thin_lower (f : Fin c → Fin W → Fin W → Bool) {t : ℝ} (ht : 0 ≤ t)
    (h : ¬ RectBound (halfMask f) (t ^ 2)) : ∃ n0, ∀ (N : ℕ) (g : Fin N → Fin W → Fin W → Bool), n0 ≤ N →
      Thin c g → (front c g = f ∨ back c g = f) → t < rnorm (bandMask g) := by
  classical
  obtain ⟨I, J, _, _, r, s, hrs⟩ := exists_finite_of_not ht h
  refine ⟨∑ i, (r i).1 + ∑ j, (s j).1 + c + 1, fun N g hN hg hf => ?_⟩
  have hr : ∀ i, (r i).1 + c + 1 ≤ N := fun i => by
    have := single_le_sum (f := fun i => (r i).1) (fun _ _ => Nat.zero_le _) (mem_univ i); omega
  have hs : ∀ j, (s j).1 + c + 1 ≤ N := fun j => by
    have := single_le_sum (f := fun j => (s j).1) (fun _ _ => Nat.zero_le _) (mem_univ j); omega
  refine hrs.trans_le ?_
  rcases hf with rfl | rfl
  · have := rnorm_reindex_le (bdd_of_fintype (bandMask g))
      (fun i => ((⟨(r i).1, by have := hr i; omega⟩, (r i).2) : Lay N W))
      (fun j => ((⟨(s j).1, by have := hs j; omega⟩, (s j).2) : Lay N W))
    refine le_trans (le_of_eq (congrArg rnorm (funext₂ fun i j => ?_))) this
    have h1 := hr i; have h2 := hs j
    rw [band_left hg _ _ (show (r i).1 + c ≤ N by omega) (show (s j).1 + c ≤ N by omega)]
  · have := rnorm_reindex_le (bdd_of_fintype (bandMask g))
      (fun i => ((⟨N - 1 - (r i).1, by have := hr i; omega⟩, (r i).2) : Lay N W))
      (fun j => ((⟨N - 1 - (s j).1, by have := hs j; omega⟩, (s j).2) : Lay N W))
    refine le_trans (le_of_eq (congrArg rnorm (funext₂ fun i j => ?_))) this
    have h1 := hr i; have h2 := hs j
    rw [band_right hg _ _ (show c ≤ N - 1 - (r i).1 by omega) (show c ≤ N - 1 - (s j).1 by omega)]
    simp only [show N - 1 - (N - 1 - (r i).1) = (r i).1 by omega,
      show N - 1 - (N - 1 - (s j).1) = (s j).1 by omega]

end Half

/-! ### Cycles -/

/-- The infinite path, as a symmetric mask. -/
def rayMask (i j : ℕ) : Bool := decide (i + 1 = j ∨ j + 1 = i)

theorem cycle_upper_ray {n m : ℕ} {u : ℝ} (hm : 2 ≤ m) (hn : 2 * m ≤ n) (h : RectBound rayMask u) :
    SchurBound (cycMask n) (u * (m / (m - 1))) := by
  classical
  refine light_sets (fun i => i.val / 2) hm fun k hk => ?_
  refine h.pullEq (fun i => if 2 * k + 1 < i.1.val then i.1.val else i.1.val + n)
    (fun j => if 2 * k < j.val then j.val else j.val + n) fun i j => ?_
  have hi := i.2; have hi' := i.1.2; have hj := j.2
  rw [Bool.eq_iff_iff, cycMask, rayMask, decide_eq_true_iff, decide_eq_true_iff]
  split_ifs <;> omega

theorem cycle_lower_ray {t : ℝ} (ht : 0 ≤ t) (h : ¬ RectBound rayMask (t ^ 2)) :
    ∃ n0, ∀ n, n0 ≤ n → t < rnorm (cycMask n) := by
  classical
  obtain ⟨I, J, _, _, r, s, hrs⟩ := exists_finite_of_not ht h
  refine ⟨∑ i, r i + ∑ j, s j + 3, fun n hn => ?_⟩
  have hr : ∀ i, r i + 3 ≤ n := fun i => by
    have := single_le_sum (f := r) (fun _ _ => Nat.zero_le _) (mem_univ i); omega
  have hs : ∀ j, s j + 3 ≤ n := fun j => by
    have := single_le_sum (f := s) (fun _ _ => Nat.zero_le _) (mem_univ j); omega
  have := rnorm_reindex_le (bdd_of_fintype (cycMask n))
    (fun i => (⟨r i, by have := hr i; omega⟩ : Fin n)) (fun j => (⟨s j, by have := hs j; omega⟩ : Fin n))
  refine hrs.trans_le (le_trans (le_of_eq (congrArg rnorm (funext₂ fun i j => ?_))) this)
  have h1 := hr i; have h2 := hs j
  rw [Bool.eq_iff_iff, cycMask, rayMask, decide_eq_true_iff, decide_eq_true_iff]
  simp only; omega

lemma rayMask_sparse : RowSparse 2 rayMask := by
  intro i s hs
  have : s ⊆ {i + 1, i - 1} := fun j hj => by
    have := of_decide_eq_true (hs j hj)
    simp only [mem_insert, mem_singleton]; omega
  exact (card_le_card this).trans card_le_two

/-! ### The limits -/

/-- The possible limits. -/
noncomputable def limits (c W : ℕ) : Finset ℝ :=
  insert (rnorm rayMask) (univ.image fun f : Fin c → Fin W → Fin W → Bool => rnorm (halfMask f))

/-- If `√(m / (m - 1))` is close enough to one, the upper bounds are close to the limits. -/
lemma close_of_bound {B ε x a : ℝ} (hε : 0 < ε) (ha : 0 ≤ a) (haB : a ≤ B) {m : ℕ} (hm : 2 ≤ m)
    (hmB : B ^ 2 / ε ^ 2 + 1 < m) (h : x ^ 2 ≤ a ^ 2 * (m / (m - 1))) : x < a + ε := by
  have hm2 : (2 : ℝ) ≤ m := by exact_mod_cast hm
  have hd : (0 : ℝ) < m - 1 := by linarith
  have h1 : B ^ 2 < ε ^ 2 * (m - 1) := by
    have : B ^ 2 / ε ^ 2 < m - 1 := by linarith
    rw [div_lt_iff₀ (by positivity)] at this; linarith
  have h2 : a ^ 2 * ((m : ℝ) / (m - 1)) = a ^ 2 + a ^ 2 / (m - 1) := by field_simp; ring
  have h3 : a ^ 2 / ((m : ℝ) - 1) < ε ^ 2 := by
    rw [div_lt_iff₀ hd]
    exact lt_of_le_of_lt (pow_le_pow_left₀ ha haB 2) h1
  by_contra hcon
  push Not at hcon
  have := pow_le_pow_left₀ (by positivity) hcon 2
  nlinarith [mul_nonneg ha hε.le]

/-- **Long components have norms near the limits.** -/
theorem near_limits (c W : ℕ) {t ε : ℝ} (ht : 0 ≤ t) (hε : 0 < ε) : ∃ N0 : ℕ,
    (∀ n, N0 ≤ n → ∃ l ∈ limits c W, |rnorm (cycMask n) - l| < ε) ∧
    ∀ (N : ℕ) (g : Fin N → Fin W → Fin W → Bool), N0 ≤ N → Thin c g → rnorm (bandMask g) ≤ t →
      ∃ l ∈ limits c W, |rnorm (bandMask g) - l| < ε := by
  classical
  -- a bound for the limits
  obtain ⟨B, hB⟩ : ∃ B : ℝ, ∀ l ∈ limits c W, l ≤ B := by
    obtain ⟨b, -, hb⟩ := Finset.exists_max_image (limits c W) id ⟨_, mem_insert_self _ _⟩
    exact ⟨b, hb⟩
  obtain ⟨m, hm⟩ := exists_nat_gt (B ^ 2 / ε ^ 2 + 2)
  have hm0 : 0 ≤ B ^ 2 / ε ^ 2 := by positivity
  have hm2 : 2 ≤ m := by
    have : (2 : ℝ) < m := by linarith
    exact_mod_cast this.le
  have hmB : B ^ 2 / ε ^ 2 + 1 < m := by linarith
  -- lower bounds
  have hlow : ∀ {X Y : Type} (A : X → Y → Bool), Bdd A → 0 < rnorm A - ε / 2 →
      ¬ RectBound A ((rnorm A - ε / 2) ^ 2) := fun A hA h0 h => by
    have := rnorm_le h0.le h; linarith
  have hf : ∀ f : Fin c → Fin W → Fin W → Bool, ∃ n0, ∀ (N : ℕ) (g : Fin N → Fin W → Fin W → Bool),
      n0 ≤ N → Thin c g → (front c g = f ∨ back c g = f) → rnorm (bandMask g) ≤ t →
        Bdd (halfMask f) ∧ rnorm (halfMask f) - ε < rnorm (bandMask g) := by
    intro f
    by_cases hb : Bdd (halfMask f)
    · by_cases h0 : 0 < rnorm (halfMask f) - ε / 2
      · obtain ⟨n0, h⟩ := thin_lower f h0.le (hlow _ hb h0)
        exact ⟨n0, fun N g hN hg hf _ => ⟨hb, by have := h N g hN hg hf; linarith⟩⟩
      · exact ⟨0, fun N g _ _ _ _ => ⟨hb, by have := rnorm_nonneg (bandMask g); linarith⟩⟩
    · obtain ⟨n0, h⟩ := thin_lower f ht fun h => hb (Bdd.intro ht h)
      exact ⟨n0, fun N g hN hg hf hle => absurd (h N g hN hg hf) (not_lt.mpr hle)⟩
  choose nf hnf using hf
  have hrb : Bdd rayMask := rowSparse_bdd rayMask_sparse
  obtain ⟨n1, hn1⟩ : ∃ n1, ∀ n, n1 ≤ n → rnorm rayMask - ε < rnorm (cycMask n) := by
    by_cases h0 : 0 < rnorm rayMask - ε / 2
    · obtain ⟨n0, h⟩ := cycle_lower_ray h0.le (hlow _ hrb h0)
      exact ⟨n0, fun n hn => by have := h n hn; linarith⟩
    · exact ⟨0, fun n _ => by have := rnorm_nonneg (cycMask n); linarith⟩
  refine ⟨∑ f, nf f + n1 + 2 * c + 2 * m + 2, fun n hn => ?_, fun N g hN hg hle => ?_⟩
  · have hmem : rnorm rayMask ∈ limits c W := mem_insert_self _ _
    refine ⟨_, hmem, ?_⟩
    have h1 := hn1 n (by omega)
    have h2 := cycle_upper_ray (n := n) hm2 (by omega) (rectBound_rnorm hrb)
    have h3 : RectBound (cycMask n) (rnorm (cycMask n) ^ 2) := rectBound_rnorm (bdd_of_fintype _)
    have h4 : rnorm (cycMask n) ^ 2 ≤ rnorm rayMask ^ 2 * (m / (m - 1)) := by
      have hd : (0 : ℝ) < m - 1 := by have : (2 : ℝ) ≤ m := by exact_mod_cast hm2
                                      linarith
      have hp : 0 ≤ rnorm rayMask ^ 2 * ((m : ℝ) / (m - 1)) := by positivity
      have := rnorm_le_of_schurBound (Real.sqrt_nonneg _) (by rw [Real.sq_sqrt hp]; exact h2)
      calc _ ≤ √(rnorm rayMask ^ 2 * ((m : ℝ) / (m - 1))) ^ 2 :=
            pow_le_pow_left₀ (rnorm_nonneg _) this 2
        _ = _ := Real.sq_sqrt hp
    have h5 := close_of_bound hε (rnorm_nonneg _) (hB _ hmem) hm2 hmB h4
    rw [abs_lt]; constructor <;> linarith
  · have hs : ∀ f, nf f ≤ N := fun f => by
      have := single_le_sum (f := nf) (fun _ _ => Nat.zero_le _) (mem_univ f); omega
    obtain ⟨b1, l1⟩ := hnf (front c g) N g (hs _) hg (Or.inl rfl) hle
    obtain ⟨b2, l2⟩ := hnf (back c g) N g (hs _) hg (Or.inr rfl) hle
    have hmem : ∀ f : Fin c → Fin W → Fin W → Bool, rnorm (halfMask f) ∈ limits c W := fun f =>
      mem_insert_of_mem (mem_image_of_mem _ (mem_univ f))
    set a := max (rnorm (halfMask (front c g))) (rnorm (halfMask (back c g))) with ha
    have ha0 : 0 ≤ a := (rnorm_nonneg _).trans (le_max_left _ _)
    have haL : a ∈ limits c W := by
      rcases max_choice (rnorm (halfMask (front c g))) (rnorm (halfMask (back c g))) with h | h <;>
        rw [ha, h] <;> exact hmem _
    refine ⟨a, haL, ?_⟩
    have h2 := thin_upper hg hm2 (by omega) ((rnorm_le_iff b1 ha0).mp (le_max_left _ _))
      ((rnorm_le_iff b2 ha0).mp (le_max_right _ _))
    have h4 : rnorm (bandMask g) ^ 2 ≤ a ^ 2 * (m / (m - 1)) := by
      have hd : (0 : ℝ) < m - 1 := by have : (2 : ℝ) ≤ m := by exact_mod_cast hm2
                                      linarith
      have hp : 0 ≤ a ^ 2 * ((m : ℝ) / (m - 1)) := by positivity
      have := rnorm_le_of_schurBound (Real.sqrt_nonneg _) (by rw [Real.sq_sqrt hp]; exact h2)
      calc _ ≤ √(a ^ 2 * ((m : ℝ) / (m - 1))) ^ 2 := pow_le_pow_left₀ (rnorm_nonneg _) this 2
        _ = _ := Real.sq_sqrt hp
    have h5 := close_of_bound hε ha0 (hB _ haL) hm2 hmB h4
    have h6 : a - ε < rnorm (bandMask g) := by
      have := max_lt (show rnorm (halfMask (front c g)) < rnorm (bandMask g) + ε by linarith)
        (show rnorm (halfMask (back c g)) < rnorm (bandMask g) + ε by linarith)
      linarith
    rw [abs_lt]; constructor <;> linarith

/-! ### The threshold -/

/-- The two-sided infinite path with a vertex `none` attached to `0`, as a symmetric mask. -/
def pendInf : Option ℤ → Option ℤ → Bool
  | some i, some j => decide (i + 1 = j ∨ j + 1 = i)
  | some i, none => decide (i = 0)
  | none, some j => decide (j = 0)
  | none, none => false

/-- The threshold `σ`. -/
noncomputable def sigma : ℝ := rnorm pendInf

/-- The side of a vertex. -/
def pendSide : Option ℤ → Bool
  | some i => decide (i % 2 = 0)
  | none => false

lemma pendInf_bound : RectBound pendInf 2 := by
  classical
  have key : ∀ (y : Option ℤ), pendSide y = false → ∀ s : Finset (Option ℤ),
      (∀ x ∈ s, pendInf y x = true) → s.card ≤ 2 := by
    intro y hy s hs
    rcases y with _ | j
    · have : s ⊆ {some 0} := fun x hx => by
        have := hs x hx
        rcases x with _ | i
        · simp [pendInf] at this
        · simpa [pendInf] using this
      exact (card_le_card this).trans (by simp)
    · have hj : j ≠ 0 := by rintro rfl; simp [pendSide] at hy
      have : s ⊆ {some (j - 1), some (j + 1)} := fun x hx => by
        have := hs x hx
        rcases x with _ | i
        · simp [pendInf, hj] at this
        · have := of_decide_eq_true this
          simp only [mem_insert, mem_singleton, Option.some.injEq]; omega
      exact (card_le_card this).trans card_le_two
  have hsym : ∀ x y, pendInf x y = pendInf y x := by
    rintro (_ | i) (_ | j) <;> simp [pendInf, or_comm]
  have hA : ∀ x y, pendInf x y = true → pendSide x = !pendSide y := by
    rintro (_ | i) (_ | j) h
    · simp [pendInf] at h
    · have := of_decide_eq_true h; subst this; simp [pendSide]
    · have := of_decide_eq_true h; subst this; simp [pendSide]
    · have := of_decide_eq_true h
      simp only [pendSide]
      rw [Bool.eq_iff_iff, Bool.not_eq_true', decide_eq_true_iff, decide_eq_false_iff_not]; omega
  have hb : ∀ b : Bool, RectBound (fun (x : {x // pendSide x = b}) (y : {y // (!pendSide y) = b}) =>
      pendInf x.1 y.1) 2 := by
    intro b
    have e2 : ((2 : ℕ) : ℝ) = 2 := by norm_num
    cases b
    · have h : RowSparse 2 (fun (x : {x // pendSide x = false}) (y : {y // (!pendSide y) = false}) =>
          pendInf x.1 y.1) := fun x s hs => by
        rw [← card_map (Function.Embedding.subtype _)]
        refine key x.1 x.2 _ fun y hy => ?_
        obtain ⟨z, hz, rfl⟩ := mem_map.mp hy
        exact hs z hz
      rw [← e2]
      exact @rowSparse_bound _ _ _ _ h
    · have h : RowSparse 2 (fun (y : {y // (!pendSide y) = true}) (x : {x // pendSide x = true}) =>
          pendInf x.1 y.1) := fun y s hs => by
        rw [← card_map (Function.Embedding.subtype _)]
        refine key y.1 (by simpa using y.2) _ fun x hx => ?_
        obtain ⟨z, hz, rfl⟩ := mem_map.mp hx
        rw [hsym]; exact hs z hz
      rw [← e2]
      exact @RectBound.transpose _ _ _ _ (@rowSparse_bound _ _ _ _ h) (by norm_num)
  exact @RectBound.of_components _ _ _ pendInf 2 pendSide (fun y => !pendSide y) hA hb

lemma pendInf_bdd : Bdd pendInf := by
  have h : RectBound pendInf (√2 ^ 2) := by rw [Real.sq_sqrt (by norm_num)]; exact pendInf_bound
  exact Bdd.intro (Real.sqrt_nonneg _) h

theorem sigma_le : sigma ≤ √2 := by
  have h0 : RectBound pendInf 2 := pendInf_bound
  have h : RectBound pendInf (√2 ^ 2) := by rw [Real.sq_sqrt (by norm_num)]; exact h0
  exact rnorm_le (Real.sqrt_nonneg _) h

/-- Below `σ`, the obstruction with long arms does not occur. -/
lemma exists_arm {t : ℝ} (ht : 0 ≤ t) (h : t < sigma) : ∃ K : ℕ, ∀ {I J : Type} [Fintype I] [Fintype J]
    [DecidableEq I] [DecidableEq J] (A : I → J → Bool), SchurBound (symMask A) (t ^ 2) →
      ¬ HasY (suppG A) K := by
  classical
  obtain ⟨I0, J0, _, _, r, c, -, -, hrc⟩ := exists_finite_gt ht h
  let sz : Option ℤ → ℕ := fun x => match x with | some i => i.natAbs | none => 0
  refine ⟨∑ i, sz (r i) + ∑ j, sz (c j), fun {I J} _ _ _ _ A hA ⟨x, w, hx, hw⟩ => ?_⟩
  set K := ∑ i, sz (r i) + ∑ j, sz (c j) with hK
  have hr : ∀ i, sz (r i) ≤ K := fun i => by
    have := single_le_sum (f := fun i => sz (r i)) (fun _ _ => Nat.zero_le _) (mem_univ i); omega
  have hc : ∀ j, sz (c j) ≤ K := fun j => by
    have := single_le_sum (f := fun j => sz (c j)) (fun _ _ => Nat.zero_le _) (mem_univ j); omega
  let φ : Option ℤ → I ⊕ J := fun v => match v with | some i => x (i + K).toNat | none => w
  have key : ∀ u v, sz u ≤ K → sz v ≤ K → symMask A (φ u) (φ v) = pendInf u v := by
    rintro (_ | i) (_ | j) hu hv
    · exact symMask_self A w
    · rw [Bool.eq_iff_iff]
      simp only [φ, pendInf, decide_eq_true_iff, sz] at *
      exact (hw _ (by omega)).trans (by omega)
    · rw [Bool.eq_iff_iff, symMask_comm]
      simp only [φ, pendInf, decide_eq_true_iff, sz] at *
      exact (hw _ (by omega)).trans (by omega)
    · rw [Bool.eq_iff_iff]
      simp only [φ, pendInf, decide_eq_true_iff, sz] at *
      exact (hx _ _ (by omega) (by omega)).trans (by omega)
  have h1 := hA.reindex (fun i => φ (r i)) (fun j => φ (c j))
  have h2 : SchurBound (fun i j => pendInf (r i) (c j)) (t ^ 2) :=
    (congrArg (fun B => SchurBound B (t ^ 2)) (funext₂ fun i j => key _ _ (hr i) (hc j))).mp h1
  exact absurd hrc (not_lt.mpr (rnorm_le_of_schurBound ht h2))

/-! ### A lower bound for `σ` -/

/-- Test matrix for the obstruction with arms of length `36`. -/
def pendT' : Fin 37 → Fin 37 → ℤ :=
  ![![848096, -352404, 233233, -175016, 139279, -114648, 96433, -82315, 71003, -61716, 53951, -47368, 41726, -36852, 32613, -28910, 25668, -22845, 92, -103, 116, -130, 146, -164, 185, -209, 236, -267, 303, -345, 393, -451, 519, -598, 688, -754, 52081],
    ![512050, 734751, -291454, 193544, -146949, 118363, -98463, 83545, -71821, 62304, -54401, 47728, -42025, 37105, -32832, 29101, -25835, 22993, -232, 260, -291, 326, -364, 408, -456, 509, -567, 631, -699, 773, -848, 923, -990, 1034, -1023, 879, -52096],
    ![-120377, 555617, 707426, -273710, 181169, -138046, 111813, -93551, 79796, -68911, 60010, -52564, 46237, -40799, 36086, -31978, 28385, -25260, 432, -482, 538, -599, 667, -740, 819, -903, 991, -1081, 1170, -1253, 1322, -1367, 1372, -1314, 1161, -853, 56822],
    ![52870, -143243, 572580, 695060, -264850, 174634, -133185, 108177, -90814, 77723, -67327, 58787, -51611, 45487, -40202, 35608, -31598, 28113, -717, 797, -884, 980, -1082, 1190, -1302, 1415, -1526, 1628, -1714, 1774, -1796, 1765, -1665, 1480, -1194, 788, -62693],
    ![-28145, 66800, -154241, 581529, 688056, -259529, 170551, -130061, 105793, -88997, 76337, -66267, 57974, -50983, 44999, -39823, 35319, -31413, 1118, -1236, 1365, -1501, 1643, -1787, 1928, -2061, 2177, -2266, 2315, -2312, 2243, -2098, 1869, -1558, 1169, -713, 69311],
    ![16487, -37123, 74358, -160665, 586990, 683600, -256010, 167773, -127886, 104104, -87694, 75334, -65496, 57381, -50527, 44650, -39563, 35167, -1677, 1844, -2021, 2203, -2385, 2560, -2719, 2851, -2942, 2978, -2946, 2834, -2636, 2351, -1990, 1570, -1113, 641, -76590],
    ![-10225, 22455, -42417, 79081, -164826, 590622, 680554, -253541, 165783, -126302, 102857, -86720, 74579, -64914, 56934, -50187, 44401, -39430, 2450, -2675, 2906, -3135, 3350, -3539, 3689, -3782, 3802, -3736, 3572, -3309, 2953, -2522, 2040, -1537, 1041, -573, 84515],
    ![6586, -14274, 26199, -45899, 82274, -167700, 593175, 678373, -251742, 164313, -125120, 101919, -85986, 74010, -64477, 56605, -49953, 44290, -3512, 3801, -4085, 4349, -4575, 4745, -4839, 4838, -4727, 4498, -4154, 3707, -3182, 2611, -2030, 1472, -961, 511, -93094],
    ![-4357, 9373, -16939, 28765, -48337, 84546, -169773, 595037, 676764, -250402, 163214, -124235, 101221, -85445, 73599, -64175, 56400, -49880, 4965, -5314, 5636, -5906, 6098, -6189, 6157, -5987, 5672, -5222, 4656, -4008, 3318, -2628, 1975, -1387, 880, -456, 102358],
    ![2940, -6297, 11278, -18826, 30614, -50115, 86219, -171310, 596422, 675565, -249408, 162407, -123598, 100735, -85088, 73353, -64031, 56399, -6951, 7337, -7655, 7868, -7947, 7865, -7609, 7177, -6584, 5860, -5050, 4202, -3367, 2585, -1888, 1292, -801, 406, -112362],
    ![-2015, 4304, -7666, 12667, -20222, 31992, -51446, 87473, -172460, 597451, 674688, -248702, 161862, -123202, 100471, -84942, 73318, -64155, 9676, -10034, 10256, -10299, 10133, -9745, 9142, -8348, 7407, -6377, 5318, -4289, 3338, -2495, 1779, -1191, 725, -362, 123208],
    ![1399, -2982, 5291, -8688, 13716, -21281, 33038, -52453, 88411, -173302, 598182, 674099, -248279, 161595, -123082, 100486, -85088, 73651, -13446, 13630, -13579, 13254, -12647, 11775, -10682, 9429, -8091, 6744, -5456, 4279, -3245, 2372, -1657, 1091, -654, 323, -135079],
    ![-982, 2089, -3698, 6045, -9474, 14525, -22095, 33833, -53201, 89081, -173867, 598625, 673813, -248180, 161676, -123338, 100917, -85759, 18753, -18447, 17791, -16779, 15450, -13876, 12145, -10356, 8600, -6953, 5471, -4184, 3105, -2226, 1530, -993, 589, -287, 148297],
    ![696, -1479, 2612, -4255, 6635, -10090, 15152, -22713, 34416, -53715, 89491, -174137, 598736, 673905, -248524, 162272, -124196, 102125, -26435, 24973, -23106, 20901, -18473, 15947, -13447, 11076, -8913, 7006, -5377, 4024, -2931, 2068, -1403, 900, -528, 256, -163445],
    ![-498, 1057, -1862, 3026, -4699, 7103, -10572, 15628, -23157, 34792, -53981, 89599, -174037, 598401, 674546, -249567, 163750, -126246, 38072, -33985, 29793, -25621, 21610, -17879, 14511, -11556, 9028, -6918, 5194, -3816, 2736, -1906, 1278, -813, 474, -228, 181615],
    ![360, -762, 1340, -2172, 3361, -5055, 7471, -10933, 15957, -23416, 34931, -53936, 89295, -173394, 597368, 676111, -251912, 167123, -57043, 46838, -38223, 30909, -24731, 19561, -15282, 11784, -8960, 6712, -4945, 3577, -2531, 1744, -1160, 732, -424, 203, -205036],
    ![-262, 554, -973, 1573, -2425, 3631, -5334, 7742, -11169, 16119, -23446, 34749, -53436, 88342, -171827, 595066, 679523, -257369, 92093, -66145, 48928, -36699, 27685, -20898, 15728, -11767, 8732, -6413, 4649, -3319, 2324, -1587, 1048, -658, 379, -181, 239005],
    ![193, -407, 713, -1149, 1765, -2630, 3841, -5532, 7901, -11248, 16052, -23136, 34057, -52157, 86180, -168368, 589915, 687888, -174727, 97828, -62752, 42882, -30308, 21813, -15838, 11528, -8372, 6044, -4323, 3052, -2118, 1437, -943, 589, -338, 161, -300530],
    ![-142, 300, -524, 842, -1289, 1911, -2774, 3964, -5606, 7878, -11054, 15569, -22179, 32327, -49153, 81017, -159391, 574766, 574766, -159391, 81017, -49153, 32327, -22179, 15569, -11054, 7878, -5606, 3964, -2774, 1911, -1289, 842, -524, 300, -142, 516206],
    ![161, -338, 589, -943, 1437, -2118, 3052, -4323, 6044, -8372, 11528, -15838, 21813, -30308, 42882, -62752, 97828, -174727, 687888, 589915, -168368, 86180, -52157, 34057, -23136, 16052, -11248, 7901, -5532, 3841, -2630, 1765, -1149, 713, -407, 193, -300530],
    ![-181, 379, -658, 1048, -1587, 2324, -3319, 4649, -6413, 8732, -11767, 15728, -20898, 27685, -36699, 48928, -66145, 92093, -257369, 679523, 595066, -171827, 88342, -53436, 34749, -23446, 16119, -11169, 7742, -5334, 3631, -2425, 1573, -973, 554, -262, 239005],
    ![203, -424, 732, -1160, 1744, -2531, 3577, -4945, 6712, -8960, 11784, -15282, 19561, -24731, 30909, -38223, 46838, -57043, 167123, -251912, 676111, 597368, -173394, 89295, -53936, 34931, -23416, 15957, -10933, 7471, -5055, 3361, -2172, 1340, -762, 360, -205036],
    ![-228, 474, -813, 1278, -1906, 2736, -3816, 5194, -6918, 9028, -11556, 14511, -17879, 21610, -25621, 29793, -33985, 38072, -126246, 163750, -249567, 674546, 598401, -174037, 89599, -53981, 34792, -23157, 15628, -10572, 7103, -4699, 3026, -1862, 1057, -498, 181615],
    ![256, -528, 900, -1403, 2068, -2931, 4024, -5377, 7006, -8913, 11076, -13447, 15947, -18473, 20901, -23106, 24973, -26435, 102125, -124196, 162272, -248524, 673905, 598736, -174137, 89491, -53715, 34416, -22713, 15152, -10090, 6635, -4255, 2612, -1479, 696, -163445],
    ![-287, 589, -993, 1530, -2226, 3105, -4184, 5471, -6953, 8600, -10356, 12145, -13876, 15450, -16779, 17791, -18447, 18753, -85759, 100917, -123338, 161676, -248180, 673813, 598625, -173867, 89081, -53201, 33833, -22095, 14525, -9474, 6045, -3698, 2089, -982, 148297],
    ![323, -654, 1091, -1657, 2372, -3245, 4279, -5456, 6744, -8091, 9429, -10682, 11775, -12647, 13254, -13579, 13630, -13446, 73651, -85088, 100486, -123082, 161595, -248279, 674099, 598182, -173302, 88411, -52453, 33038, -21281, 13716, -8688, 5291, -2982, 1399, -135079],
    ![-362, 725, -1191, 1779, -2495, 3338, -4289, 5318, -6377, 7407, -8348, 9142, -9745, 10133, -10299, 10256, -10034, 9676, -64155, 73318, -84942, 100471, -123202, 161862, -248702, 674688, 597451, -172460, 87473, -51446, 31992, -20222, 12667, -7666, 4304, -2015, 123208],
    ![406, -801, 1292, -1888, 2585, -3367, 4202, -5050, 5860, -6584, 7177, -7609, 7865, -7947, 7868, -7655, 7337, -6951, 56399, -64031, 73353, -85088, 100735, -123598, 162407, -249408, 675565, 596422, -171310, 86219, -50115, 30614, -18826, 11278, -6297, 2940, -112362],
    ![-456, 880, -1387, 1975, -2628, 3318, -4008, 4656, -5222, 5672, -5987, 6157, -6189, 6098, -5906, 5636, -5314, 4965, -49880, 56400, -64175, 73599, -85445, 101221, -124235, 163214, -250402, 676764, 595037, -169773, 84546, -48337, 28765, -16939, 9373, -4357, 102358],
    ![511, -961, 1472, -2030, 2611, -3182, 3707, -4154, 4498, -4727, 4838, -4839, 4745, -4575, 4349, -4085, 3801, -3512, 44290, -49953, 56605, -64477, 74010, -85986, 101919, -125120, 164313, -251742, 678373, 593175, -167700, 82274, -45899, 26199, -14274, 6586, -93094],
    ![-573, 1041, -1537, 2040, -2522, 2953, -3309, 3572, -3736, 3802, -3782, 3689, -3539, 3350, -3135, 2906, -2675, 2450, -39430, 44401, -50187, 56934, -64914, 74579, -86720, 102857, -126302, 165783, -253541, 680554, 590622, -164826, 79081, -42417, 22455, -10225, 84515],
    ![641, -1113, 1570, -1990, 2351, -2636, 2834, -2946, 2978, -2942, 2851, -2719, 2560, -2385, 2203, -2021, 1844, -1677, 35167, -39563, 44650, -50527, 57381, -65496, 75334, -87694, 104104, -127886, 167773, -256010, 683600, 586990, -160665, 74358, -37123, 16487, -76590],
    ![-713, 1169, -1558, 1869, -2098, 2243, -2312, 2315, -2266, 2177, -2061, 1928, -1787, 1643, -1501, 1365, -1236, 1118, -31413, 35319, -39823, 44999, -50983, 57974, -66267, 76337, -88997, 105793, -130061, 170551, -259529, 688056, 581529, -154241, 66800, -28145, 69311],
    ![788, -1194, 1480, -1665, 1765, -1796, 1774, -1714, 1628, -1526, 1415, -1302, 1190, -1082, 980, -884, 797, -717, 28113, -31598, 35608, -40202, 45487, -51611, 58787, -67327, 77723, -90814, 108177, -133185, 174634, -264850, 695060, 572580, -143243, 52870, -62693],
    ![-853, 1161, -1314, 1372, -1367, 1322, -1253, 1170, -1081, 991, -903, 819, -740, 667, -599, 538, -482, 432, -25260, 28385, -31978, 36086, -40799, 46237, -52564, 60010, -68911, 79796, -93551, 111813, -138046, 181169, -273710, 707426, 555617, -120377, 56822],
    ![879, -1023, 1034, -990, 923, -848, 773, -699, 631, -567, 509, -456, 408, -364, 326, -291, 260, -232, 22993, -25835, 29101, -32832, 37105, -42025, 47728, -54401, 62304, -71821, 83545, -98463, 118363, -146949, 193544, -291454, 734751, 512050, -52096],
    ![-754, 688, -598, 519, -451, 393, -345, 303, -267, 236, -209, 185, -164, 146, -130, 116, -103, 92, -22845, 25668, -28910, 32613, -36852, 41726, -47368, 53951, -61716, 71003, -82315, 96433, -114648, 139279, -175016, 233233, -352404, 848096, 52081]]

/-- Test vector. -/
def pendX' : Fin 37 → ℤ := ![422, 722, 1022, 1331, 1657, 2004, 2377, 2781, 3221, 3704, 4236, 4824, 5476, 6200, 7005, 7902, 8900, 10000, 10000, 8900, 7902, 7005, 6200, 5476, 4824, 4236, 3704, 3221, 2781, 2377, 2004, 1657, 1331, 1022, 722, 422, 4369]

/-- Row-sum bound. -/
def pendH' : ℤ := 1000014848641

/-- The mask. -/
def pendMask' (i j : Fin 37) : Bool := if j.val = 36 then i.val = 18 else i = j || i.val = j.val + 1

set_option maxRecDepth 100000 in
set_option maxHeartbeats 2000000 in
theorem sigma_gt : 12746 / 10000 < sigma := by
  have h0 : SchurBound pendMask' (sigma ^ 2) := by
    have h1 : RectBound pendInf (sigma ^ 2) := rectBound_rnorm pendInf_bdd
    refine h1.pullEq (fun i : Fin 37 => some (2 * (i.val : ℤ) - 36))
      (fun j : Fin 37 => if j.val = 36 then none else some (2 * (j.val : ℤ) - 35)) fun i j => ?_
    have hi := i.2; have hj := j.2
    rw [Bool.eq_iff_iff]
    by_cases h : j.val = 36
    · simp only [pendMask', h, ite_true, pendInf, decide_eq_true_iff]; omega
    · simp only [pendMask', h, ite_false, pendInf, Bool.or_eq_true, decide_eq_true_iff, Fin.ext_iff]
      omega
  have h1 : ∀ j, ∑ k, |∑ i, pendT' i j * pendT' i k| ≤ pendH' := by decide +kernel
  have h2 : 162460516 * pendH' * ∑ j, pendX' j ^ 2
      < 100000000 * ∑ i, (∑ j, if pendMask' i j then pendT' i j * pendX' j else 0) ^ 2 := by
    decide +kernel
  have h3 : 0 < pendH' * ∑ j, pendX' j ^ 2 := by decide +kernel
  have h4 := h0 _ _ (opBound_of_rowSum pendT' pendH' h1) fun j => (pendX' j : ℝ)
  have e1 : energy ((fun i j => if pendMask' i j then (pendT' i j : ℝ) else 0) *ᵥ
      fun j => (pendX' j : ℝ))
      = ((∑ i, (∑ j, if pendMask' i j then pendT' i j * pendX' j else 0) ^ 2 : ℤ) : ℝ) := by
    push_cast
    simp [energy, Matrix.mulVec, dotProduct, ite_mul]
  have e2 : energy (fun j => (pendX' j : ℝ)) = ((∑ j, pendX' j ^ 2 : ℤ) : ℝ) := by
    push_cast; rfl
  rw [e1, e2] at h4
  have h2' : (162460516 : ℝ) * pendH' * ((∑ j, pendX' j ^ 2 : ℤ) : ℝ) < 100000000 *
      ((∑ i, (∑ j, if pendMask' i j then pendT' i j * pendX' j else 0) ^ 2 : ℤ) : ℝ) := by
    exact_mod_cast h2
  have h3' : (0 : ℝ) < pendH' * ((∑ j, pendX' j ^ 2 : ℤ) : ℝ) := by exact_mod_cast h3
  have h5 : (162460516 / 100000000 : ℝ) < sigma ^ 2 := by
    by_contra hcon
    push Not at hcon
    nlinarith
  have h6 : 0 ≤ sigma := rnorm_nonneg _
  by_contra hcon
  push Not at hcon
  nlinarith

theorem four_div_pi_lt_sigma : 4 / Real.pi < sigma := by
  refine lt_trans ?_ sigma_gt
  rw [div_lt_iff₀ Real.pi_pos]
  nlinarith [Real.pi_gt_d4]

/-! ### Accumulation points -/

set_option maxHeartbeats 1000000 in
/-- Below `σ`, every accumulation point is the norm of the one-sided infinite path or of a finite piece
with an infinite path attached. Up to `t < σ` finitely many pieces suffice. -/
theorem accPt_subset_limits {t : ℝ} (ht : t < sigma) : ∃ c W : ℕ,
    {x : ℝ | x ≤ t ∧ AccPt x (Filter.principal normSet)} ⊆ limits c W := by
  classical
  have hs0 : 0 < sigma := lt_trans (by positivity) four_div_pi_lt_sigma
  obtain ⟨t', ht1, ht2⟩ := exists_between (max_lt ht hs0)
  have ht0 : 0 ≤ t' := (le_max_right t 0).trans ht1.le
  have htt : t < t' := (le_max_left t 0).trans_lt ht1
  obtain ⟨K, hK⟩ := exists_arm ht0 ht2
  have hu2 : t' ^ 2 < 2 := by
    have h1 := ht2.trans_le sigma_le
    calc t' ^ 2 < √2 ^ 2 := pow_lt_pow_left₀ h1 ht0 two_ne_zero
      _ = 2 := Real.sq_sqrt (by norm_num)
  obtain ⟨D, hD⟩ := uniform_row_degree.{0, 0} (t' ^ 2) hu2
  obtain ⟨c, hc⟩ : ∃ c, c = 3 * (K + 3) + 1 := ⟨_, rfl⟩
  obtain ⟨W, hW⟩ : ∃ W, W = (D + 1) ^ (6 * (K + 3)) := ⟨_, rfl⟩
  -- norms of finite masks
  let S : Set ℝ := {y | y = 0 ∨ (∃ n, y = rnorm (cycMask n)) ∨
    ∃ (N : ℕ) (g : Fin N → Fin W → Fin W → Bool), Thin c g ∧ y = rnorm (bandMask g)}
  have hS : ∀ {I J : Type} [Fintype I] [Fintype J] (A : I → J → Bool), SchurBound A (t' ^ 2) →
      rnorm A ∈ S := by
    intro I J _ _ A hA
    refine rnorm_mem_of_connected (Or.inl rfl) (u := t' ^ 2) ?_ hA
    intro I J _ _ _ _ A hA hconn hrow hcol
    have hdeg := suppG_degree_le (sq_nonneg t') D (fun A hA hs r s h => hD A hA hs r s h) hA hrow hcol
    obtain ⟨x, y, ⟨n, -, -, e⟩ | ⟨N, g, -, hg, e⟩⟩ := connected_codes hconn hrow hcol hdeg
      (hK A ((schurBound_symMask_iff _ (sq_nonneg t')).mpr hA))
    · exact Or.inr (Or.inl ⟨n, e⟩)
    · subst hc; subst hW; exact Or.inr (Or.inr ⟨N, g, hg, e⟩)
  refine ⟨c, W, ?_⟩
  rintro x ⟨hxt, hacc⟩
  by_contra hxL
  -- a neighborhood away from the limits
  obtain ⟨ε, hε, hεL, hεt⟩ : ∃ ε > 0, (∀ l ∈ limits c W, 2 * ε ≤ |x - l|) ∧ x + ε ≤ t' := by
    obtain ⟨l0, hl0, hmin⟩ := Finset.exists_min_image (limits c W) (fun l => |x - l|)
      ⟨_, mem_insert_self _ _⟩
    have h1 : 0 < |x - l0| := abs_pos.mpr (sub_ne_zero.mpr fun e => hxL (e ▸ hl0))
    refine ⟨min (|x - l0| / 2) (t' - x), lt_min (by linarith) (by linarith), fun l hl => ?_, ?_⟩
    · have := hmin l hl
      have := min_le_left (|x - l0| / 2) (t' - x)
      linarith
    · have := min_le_right (|x - l0| / 2) (t' - x); linarith
  obtain ⟨N0, hcy, hth⟩ := near_limits c W ht0 hε
  let F : Finset ℝ := insert 0 (((range N0).image fun n => rnorm (cycMask n)) ∪
    (range N0).biUnion fun N => (univ : Finset (Fin N → Fin W → Fin W → Bool)).image
      fun g => rnorm (bandMask g))
  have hSF : ∀ y ∈ S, x - ε < y → y < x + ε → y ∈ F := by
    rintro y (rfl | ⟨n, rfl⟩ | ⟨N, g, hg, rfl⟩) h1 h2
    · exact mem_insert_self _ _
    · by_cases hn : n < N0
      · exact mem_insert_of_mem (mem_union_left _ (mem_image_of_mem _ (mem_range.mpr hn)))
      · obtain ⟨l, hl, h3⟩ := hcy n (by omega)
        have h4 := hεL l hl
        have h5 := abs_sub_le x (rnorm (cycMask n)) l
        have h6 : |x - rnorm (cycMask n)| < ε := by rw [abs_lt]; constructor <;> linarith
        linarith
    · by_cases hn : N < N0
      · exact mem_insert_of_mem (mem_union_right _ (mem_biUnion.mpr ⟨N, mem_range.mpr hn,
          mem_image_of_mem _ (mem_univ g)⟩))
      · obtain ⟨l, hl, h3⟩ := hth N g (by omega) hg (by linarith)
        have h4 := hεL l hl
        have h5 := abs_sub_le x (rnorm (bandMask g)) l
        have h6 : |x - rnorm (bandMask g)| < ε := by rw [abs_lt]; constructor <;> linarith
        linarith
  have hNF : ∀ y ∈ normSet, x - ε < y → y < x + ε → y ∈ F := by
    rintro y ⟨X, Y, A, hb, rfl⟩ h1 h2
    have hb : Bdd A := hb
    by_contra hyF
    have h0F : (0 : ℝ) ∈ F := mem_insert_self _ _
    have h0 : 0 < rnorm A := lt_of_le_of_ne (rnorm_nonneg A) fun h => hyF (h ▸ h0F)
    obtain ⟨z, hz, hzmax⟩ := Finset.exists_max_image (F.filter (· < rnorm A)) id
      ⟨0, mem_filter.mpr ⟨h0F, h0⟩⟩
    have hz' := (mem_filter.mp hz).2
    have hz0 : 0 ≤ z := hzmax 0 (mem_filter.mpr ⟨h0F, h0⟩)
    obtain ⟨I, J, _, _, r, s, -, -, hrs⟩ := exists_finite_gt (A := A) (t := max z (x - ε))
      (hz0.trans (le_max_left _ _)) (max_lt hz' h1)
    have hle := rnorm_reindex_le hb r s
    have hlt : rnorm (fun i j => A (r i) (s j)) < t' := by linarith
    have hfin : Bdd fun i j => A (r i) (s j) := bdd_of_fintype _
    have hmem := hS _ ((rectBound_iff_schurBound (fun i j => A (r i) (s j)) _).mp
      (rectBound_of_lt hfin hlt))
    have hF := hSF _ hmem ((le_max_right _ _).trans_lt hrs) (by linarith)
    rcases hle.eq_or_lt with h | h
    · exact hyF (h ▸ hF)
    · exact absurd ((le_max_left _ _).trans_lt hrs) (not_lt.mpr (hzmax _ (mem_filter.mpr ⟨hF, h⟩)))
  -- so `x` is not an accumulation point
  have hU : Set.Ioo (x - ε) (x + ε) ∩ ((F.erase x : Finset ℝ) : Set ℝ)ᶜ ∈ nhds x :=
    Filter.inter_mem (Ioo_mem_nhds (by linarith) (by linarith))
      ((F.erase x).finite_toSet.isClosed.isOpen_compl.mem_nhds (by simp))
  obtain ⟨y, ⟨⟨hy1, hy2⟩, hyN⟩, hyx⟩ := (accPt_iff_nhds.mp hacc) _ hU
  exact hy2 (mem_coe.mpr (mem_erase.mpr ⟨hyx, hNF y hyN hy1.1 hy1.2⟩))

/-- **Finitely many accumulation points below `σ`.** -/
theorem finite_accPt {t : ℝ} (ht : t < sigma) :
    {x : ℝ | x ≤ t ∧ AccPt x (Filter.principal normSet)}.Finite := by
  obtain ⟨c, W, h⟩ := accPt_subset_limits ht
  exact (limits c W).finite_toSet.subset h

/-- **No interval of norms starts below `σ`.** -/
theorem no_interval {a b : ℝ} (hab : a < b) (h : Set.Icc a b ⊆ normSet) : sigma ≤ a := by
  by_contra hlt
  push Not at hlt
  obtain ⟨t, ht1, ht2⟩ := exists_between (lt_min hab hlt)
  have htb : t < b := ht2.trans_le (min_le_left _ _)
  refine (Set.Ioo_infinite ht1) ((finite_accPt (ht2.trans_le (min_le_right _ _))).subset ?_)
  rintro x ⟨hx1, hx2⟩
  refine ⟨hx2.le, accPt_iff_nhds.mpr fun U hU => ?_⟩
  have h1 : U ∩ Set.Ioo a b ∈ nhds x := Filter.inter_mem hU (Ioo_mem_nhds hx1 (hx2.trans htb))
  obtain ⟨y, hy, hne⟩ := (infinite_of_mem_nhds x h1).nontrivial.exists_ne x
  exact ⟨y, ⟨hy.1, h ⟨hy.2.1.le, hy.2.2.le⟩⟩, hne⟩

end SchurIdempotents
