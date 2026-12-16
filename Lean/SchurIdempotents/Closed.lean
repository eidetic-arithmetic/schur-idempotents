import SchurIdempotents.Complex
/-!
# The set of norms is closed

A finite mask all of whose one-row deletions satisfy the squared bound `u` satisfies the squared
bound `u m / (m - 1)`, where `m` is the number of rows. So when there is a gap just below `t`,
every finite mask of norm at least `t` contains one of bounded size. These finitely many masks
have finitely many norms, so `t` cannot be approached only from above without being attained.
Limits from below are attained by block sums.
-/
namespace SchurIdempotents
open Finset Matrix

section Light
variable {I J : Type} [Fintype I] [Fintype J] [DecidableEq I]

/-- **Light rows.** If every one-row deletion satisfies the squared bound `u`, then the whole mask
satisfies `(m - 1) ‖·‖² ≤ m u`. -/
theorem light_row {A : I → J → Bool} {u : ℝ}
    (h : ∀ i₀, SchurBound (fun (i : {i // i ≠ i₀}) j => A i.1 j) u) (hm : 2 ≤ Fintype.card I) :
    SchurBound A (u * (Fintype.card I / (Fintype.card I - 1))) := by
  intro T K hT x
  set m : ℝ := (Fintype.card I : ℝ) with hmdef
  have hm2 : (2 : ℝ) ≤ m := by rw [hmdef]; exact_mod_cast hm
  set y : I → ℝ := (fun i j => if A i j then T i j else 0) *ᵥ x with hy
  have key : ∀ i₀, energy y - y i₀ ^ 2 ≤ u * K * energy x := by
    intro i₀
    have hT' : OpBound (fun (i : {i // i ≠ i₀}) j => T i.1 j) K := by
      intro z
      refine le_trans ?_ (hT z)
      have := Fintype.sum_subtype_add_sum_subtype (fun i => i ≠ i₀) (fun i => (T *ᵥ z) i ^ 2)
      have h0 : 0 ≤ ∑ i : {i // ¬ i ≠ i₀}, (T *ᵥ z) i ^ 2 := sum_nonneg fun _ _ => sq_nonneg _
      change ∑ i : {i // i ≠ i₀}, (T *ᵥ z) i ^ 2 ≤ ∑ i, (T *ᵥ z) i ^ 2
      linarith
    have h1 := h i₀ _ K hT' x
    have h2 : energy ((fun (i : {i // i ≠ i₀}) j => if A i.1 j then T i.1 j else 0) *ᵥ x)
        = energy y - y i₀ ^ 2 := by
      change ∑ i : {i // i ≠ i₀}, y i ^ 2 = ∑ i, y i ^ 2 - y i₀ ^ 2
      rw [← Finset.sum_subtype (univ.erase i₀) (by simp) (fun i => y i ^ 2),
        ← Finset.add_sum_erase univ _ (mem_univ i₀)]
      ring
    rw [← h2]; exact h1
  have hsum := Finset.sum_le_sum fun i₀ (_ : i₀ ∈ (univ : Finset I)) => key i₀
  simp only [sum_sub_distrib, sum_const, card_univ, nsmul_eq_mul] at hsum
  have he : ∑ i, y i ^ 2 = energy y := rfl
  rw [he, ← hmdef] at hsum
  have hpos : 0 < m - 1 := by linarith
  have : energy y ≤ m * (u * K * energy x) / (m - 1) := by
    rw [le_div_iff₀ hpos]; linarith
  calc energy y ≤ m * (u * K * energy x) / (m - 1) := this
    _ = u * (m / (m - 1)) * K * energy x := by ring

end Light

/-! ### Basic facts about `rnorm` -/

variable {X Y : Type}

/-- The mask has a finite norm. -/
def Bdd (A : X → Y → Bool) : Prop := ∃ t, 0 ≤ t ∧ RectBound A (t ^ 2)

lemma Bdd.intro {A : X → Y → Bool} {t : ℝ} (ht : 0 ≤ t) (h : RectBound A (t ^ 2)) : Bdd A := by
  unfold Bdd; exact Exists.intro t (And.intro ht h)

lemma rnorm_nonneg (A : X → Y → Bool) : 0 ≤ rnorm A := Real.sInf_nonneg fun _ h => h.1

lemma rnorm_le {A : X → Y → Bool} {t : ℝ} (ht : 0 ≤ t) (h : RectBound A (t ^ 2)) : rnorm A ≤ t :=
  csInf_le ⟨0, fun _ h => h.1⟩ ⟨ht, h⟩

lemma rectBound_of_lt {A : X → Y → Bool} (hb : Bdd A) {t : ℝ} (h : rnorm A < t) :
    RectBound A (t ^ 2) := by
  obtain ⟨s, ⟨hs, hBs⟩, hst⟩ := exists_lt_of_csInf_lt (s := {t : ℝ | 0 ≤ t ∧ RectBound A (t ^ 2)}) hb h
  exact hBs.mono (pow_le_pow_left₀ hs hst.le 2)

lemma SchurBound.of_forall_gt {I J : Type} [Fintype I] [Fintype J] {A : I → J → Bool} {s : ℝ}
    (h : ∀ t, s < t → SchurBound A (t ^ 2)) : SchurBound A (s ^ 2) := by
  intro T K hT x
  have hc : Filter.Tendsto (fun t : ℝ => t ^ 2 * K * energy x) (nhdsWithin s (Set.Ioi s))
      (nhds (s ^ 2 * K * energy x)) := by
    have : Continuous fun t : ℝ => t ^ 2 * K * energy x := by fun_prop
    exact (this.tendsto s).mono_left nhdsWithin_le_nhds
  exact ge_of_tendsto hc (Filter.eventually_of_mem self_mem_nhdsWithin fun t ht => h t ht T K hT x)

/-- The infimum in the definition of `rnorm` is attained. -/
lemma rectBound_rnorm {A : X → Y → Bool} (hb : Bdd A) : RectBound A (rnorm A ^ 2) := by
  intro I J _ _ r c hr hc
  exact SchurBound.of_forall_gt fun t ht => rectBound_of_lt hb ht r c hr hc

lemma rnorm_le_iff {A : X → Y → Bool} (hb : Bdd A) {t : ℝ} (ht : 0 ≤ t) :
    rnorm A ≤ t ↔ RectBound A (t ^ 2) :=
  ⟨fun h => RectBound.mono (rectBound_rnorm hb) (pow_le_pow_left₀ (rnorm_nonneg A) h 2), rnorm_le ht⟩

lemma rnorm_le_of_schurBound {I J : Type} [Fintype I] [Fintype J] {A : I → J → Bool} {t : ℝ}
    (ht : 0 ≤ t) (h : SchurBound A (t ^ 2)) : rnorm A ≤ t := by
  classical
  have h' : RectBound A (t ^ 2) := h.rect
  exact rnorm_le ht h'

lemma zero_mask_bound (u : ℝ) (hu : 0 ≤ u) : RectBound (fun (_ : X) (_ : Y) => false) u := by
  intro I J _ _ r c _ _
  have h0 : SchurBound (fun (_ : I) (_ : J) => false) 0 := by
    intro T K _ x
    simp [energy, Matrix.mulVec, dotProduct]
  exact h0.mono hu

lemma bdd_zero : Bdd (fun (_ : X) (_ : Y) => false) := by
  have h : RectBound (fun (_ : X) (_ : Y) => false) ((0 : ℝ) ^ 2) :=
    zero_mask_bound _ (sq_nonneg _)
  exact Exists.intro 0 (And.intro le_rfl h)

lemma rnorm_zero : rnorm (fun (_ : X) (_ : Y) => false) = 0 := by
  have h : RectBound (fun (_ : X) (_ : Y) => false) ((0 : ℝ) ^ 2) :=
    zero_mask_bound _ (sq_nonneg _)
  exact le_antisymm (rnorm_le le_rfl h) (rnorm_nonneg _)

lemma bdd_of_fintype {I J : Type} [Fintype I] [Fintype J] (A : I → J → Bool) : Bdd A := by
  classical
  refine ⟨Real.sqrt (Fintype.card I), Real.sqrt_nonneg _, ?_⟩
  rw [Real.sq_sqrt (Nat.cast_nonneg _)]
  exact (SchurBound.of_fintype A).rect

lemma Bdd.reindex {X' Y' : Type} {A : X → Y → Bool} (hb : Bdd A) (φ : X' → X) (ψ : Y' → Y) :
    Bdd fun x y => A (φ x) (ψ y) := by
  obtain ⟨t, ht, h⟩ := hb; exact ⟨t, ht, h.reindex φ ψ⟩

lemma rnorm_reindex_le {X' Y' : Type} {A : X → Y → Bool} (hb : Bdd A) (φ : X' → X) (ψ : Y' → Y) :
    rnorm (fun x y => A (φ x) (ψ y)) ≤ rnorm A :=
  rnorm_le (rnorm_nonneg A) (RectBound.reindex (rectBound_rnorm hb) φ ψ)

lemma rnorm_transpose {A : X → Y → Bool} (hb : Bdd A) :
    rnorm (fun y x => A x y) = rnorm A := by
  have hb' : Bdd fun y x => A x y := by
    obtain ⟨t, ht, h⟩ := hb; exact ⟨t, ht, h.transpose (sq_nonneg t)⟩
  apply le_antisymm
  · exact rnorm_le (rnorm_nonneg _) (RectBound.transpose (rectBound_rnorm hb) (sq_nonneg _))
  · have h : RectBound A (rnorm (fun y x => A x y) ^ 2) :=
      RectBound.transpose (A := fun y x => A x y) (rectBound_rnorm hb') (sq_nonneg _)
    exact rnorm_le (A := A) (rnorm_nonneg _) h

lemma rnorm_mem {A : X → Y → Bool} (hb : Bdd A) : rnorm A ∈ normSet := ⟨X, Y, A, hb, rfl⟩

/-- A mask of norm above `t` has a finite restriction of norm above `t`. -/
lemma exists_finite_gt {A : X → Y → Bool} {t : ℝ} (ht : 0 ≤ t) (h : t < rnorm A) :
    ∃ (I J : Type) (_ : Fintype I) (_ : Fintype J) (r : I → X) (c : J → Y),
      Function.Injective r ∧ Function.Injective c ∧ t < rnorm fun i j => A (r i) (c j) := by
  classical
  by_contra hcon
  push Not at hcon
  refine absurd (rnorm_le ht ?_) (not_le.mpr h)
  intro I J _ _ r c hr hc
  rw [← rectBound_iff_schurBound]
  exact (rnorm_le_iff (bdd_of_fintype _) ht).mp
    (hcon I J inferInstance inferInstance r c hr hc)

/-! ### Block sums -/

/-- The block sum of a sequence of masks. -/
def blockSum (X Y : ℕ → Type) (A : ∀ n, X n → Y n → Bool) (x : Σ n, X n) (y : Σ n, Y n) : Bool :=
  if h : x.1 = y.1 then A y.1 (h ▸ x.2) y.2 else false

lemma blockSum_same (X Y : ℕ → Type) (A : ∀ n, X n → Y n → Bool) (n : ℕ) (x : X n) (y : Y n) :
    blockSum X Y A ⟨n, x⟩ ⟨n, y⟩ = A n x y := by simp [blockSum]

lemma blockSum_bound (X Y : ℕ → Type) (A : ∀ n, X n → Y n → Bool) {u : ℝ}
    (h : ∀ n, RectBound (A n) u) : RectBound (blockSum X Y A) u := by
  classical
  intro I J _ _ r c hr hc
  obtain ⟨N, hrN, hcN⟩ : ∃ N : ℕ, (∀ i, (r i).1 < N) ∧ ∀ j, (c j).1 < N := by
    refine ⟨(∑ i, (r i).1) + (∑ j, (c j).1) + 1, fun i => ?_, fun j => ?_⟩
    · have := single_le_sum (f := fun i => (r i).1) (fun _ _ => Nat.zero_le _) (mem_univ i)
      omega
    · have := single_le_sum (f := fun j => (c j).1) (fun _ _ => Nat.zero_le _) (mem_univ j)
      omega
  refine SchurBound.of_components (C := Fin N) (fun i => ⟨(r i).1, hrN i⟩)
    (fun j => ⟨(c j).1, hcN j⟩) (fun i j hij => ?_) fun n => ?_
  · by_contra hne
    have hne' : ¬ (r i).1 = (c j).1 := fun h => hne (Fin.ext h)
    simp [blockSum, hne'] at hij
  · have hi : ∀ i : {i // (⟨(r i).1, hrN i⟩ : Fin N) = n}, (r i.1).1 = n.1 :=
      fun i => congrArg Fin.val i.2
    have hj : ∀ j : {j // (⟨(c j).1, hcN j⟩ : Fin N) = n}, (c j.1).1 = n.1 :=
      fun j => congrArg Fin.val j.2
    have hr' : ∀ i : {i // (⟨(r i).1, hrN i⟩ : Fin N) = n}, ∃ x : X n, r i.1 = ⟨n, x⟩ :=
      fun i => ⟨hi i ▸ (r i.1).2, Sigma.ext (hi i) (by simp)⟩
    have hc' : ∀ j : {j // (⟨(c j).1, hcN j⟩ : Fin N) = n}, ∃ y : Y n, c j.1 = ⟨n, y⟩ :=
      fun j => ⟨hj j ▸ (c j.1).2, Sigma.ext (hj j) (by simp)⟩
    choose r' hr' using hr'
    choose c' hc' using hc'
    have hB : SchurBound (fun i j => A n (r' i) (c' j)) u :=
      (rectBound_iff_schurBound _ _).mp (RectBound.reindex (h n) r' c')
    have he : (fun i j => blockSum X Y A (r i.1) (c j.1)) = fun i j => A n (r' i) (c' j) := by
      funext i j; rw [hr' i, hc' j, blockSum_same]
    exact he ▸ hB

/-- A class of masks that is stable under restriction and under countable block sums. -/
structure StableClass (P : ∀ {X Y : Type}, (X → Y → Bool) → Prop) : Prop where
  restrict : ∀ {X Y X' Y' : Type} {A : X → Y → Bool} (φ : X' → X) (ψ : Y' → Y),
    Function.Injective φ → Function.Injective ψ → P A → P fun x y => A (φ x) (ψ y)
  blockSum : ∀ {X Y : ℕ → Type} {A : ∀ n, X n → Y n → Bool},
    (∀ n, P (A n)) → P (blockSum X Y A)

/-- The norms of the bounded masks in a class. -/
def normSetOf (P : ∀ {X Y : Type}, (X → Y → Bool) → Prop) : Set ℝ :=
  {x | ∃ (X Y : Type) (A : X → Y → Bool), P A ∧ Bdd A ∧ rnorm A = x}

variable {P : ∀ {X Y : Type}, (X → Y → Bool) → Prop}

/-- The supremum of a bounded sequence of norms of a stable class is a norm of the class. -/
theorem sup_mem (hP : StableClass P) {t : ℝ} (s : ℕ → ℝ) (hs : ∀ n, s n ∈ normSetOf P)
    (hle : ∀ n, s n ≤ t) (hsup : ∀ a < t, ∃ n, a < s n) (ht : 0 ≤ t) : t ∈ normSetOf P := by
  choose X Y A hPA hb hA using hs
  have hB : RectBound (blockSum X Y A) (t ^ 2) :=
    blockSum_bound X Y A fun n => (rnorm_le_iff (hb n) ht).mp (by rw [hA]; exact hle n)
  have hbd : Bdd (blockSum X Y A) := ⟨t, ht, hB⟩
  refine ⟨_, _, blockSum X Y A, hP.blockSum hPA, hbd, le_antisymm (rnorm_le ht hB) ?_⟩
  by_contra hlt
  obtain ⟨n, hn⟩ := hsup _ (not_le.mp hlt)
  have := rnorm_reindex_le hbd (fun x : X n => (⟨n, x⟩ : Σ n, X n)) (fun y : Y n => ⟨n, y⟩)
  simp only [blockSum_same] at this
  rw [← hA n] at hn
  exact absurd hn (not_lt.mpr this)

/-! ### Finite witnesses -/

/-- One row can be deleted from a large mask of norm at least `t`, keeping the norm at least `t`,
when no one-row deletion has norm in `(a, t)`. -/
lemma exists_row {a t : ℝ} (ha : 0 ≤ a) (hat : a < t) {I J : Type} [Fintype I] [Fintype J]
    [DecidableEq I] {A : I → J → Bool}
    (hgap : ∀ i₀, (rnorm fun (i : {i // i ≠ i₀}) j => A i.1 j) < t →
      (rnorm fun (i : {i // i ≠ i₀}) j => A i.1 j) ≤ a)
    (hA : t ≤ rnorm A) (hm : t ^ 2 / (t ^ 2 - a ^ 2) < Fintype.card I) :
    ∃ i₀, t ≤ rnorm fun (i : {i // i ≠ i₀}) j => A i.1 j := by
  classical
  by_contra hcon
  push Not at hcon
  have ht : 0 < t := lt_of_le_of_lt ha hat
  have hd : 0 < t ^ 2 - a ^ 2 := by nlinarith
  set m : ℝ := (Fintype.card I : ℝ) with hmdef
  have hm1 : 1 < m := lt_of_le_of_lt (by rw [le_div_iff₀ hd]; nlinarith [sq_nonneg a]) hm
  have hm2 : 2 ≤ Fintype.card I := by
    have : 1 < Fintype.card I := by rw [hmdef] at hm1; exact_mod_cast hm1
    omega
  have h1 : ∀ i₀, SchurBound (fun (i : {i // i ≠ i₀}) j => A i.1 j) (a ^ 2) := fun i₀ => by
    have hbd := bdd_of_fintype fun (i : {i // i ≠ i₀}) j => A i.1 j
    rw [← rectBound_iff_schurBound]
    exact (rnorm_le_iff hbd ha).mp (hgap i₀ (hcon i₀))
  have h2 := light_row h1 hm2
  have hlt : a ^ 2 * (m / (m - 1)) < t ^ 2 := by
    rw [div_lt_iff₀ hd] at hm
    rw [← mul_div_assoc, div_lt_iff₀ (by linarith)]
    nlinarith
  have h0 : 0 ≤ a ^ 2 * (m / (m - 1)) :=
    mul_nonneg (sq_nonneg a) (div_nonneg (by linarith) (by linarith))
  have h3 : rnorm A ≤ Real.sqrt (a ^ 2 * (m / (m - 1))) := by
    apply rnorm_le (Real.sqrt_nonneg _)
    rw [Real.sq_sqrt h0]
    exact h2.rect
  have h4 : Real.sqrt (a ^ 2 * (m / (m - 1))) < t := by
    rw [Real.sqrt_lt' ht]; exact hlt
  linarith

/-- **Finite witnesses.** If `(a, t)` is a gap in the set of norms of a stable class, every finite
mask of the class of norm at least `t` has a restriction of norm at least `t` with at most
`t² / (t² - a²)` rows and columns. -/
theorem exists_witness (hP : StableClass P) {a t : ℝ} (ha : 0 ≤ a) (hat : a < t)
    (hgap : ∀ x ∈ normSetOf P, x < t → x ≤ a) (N : ℕ) :
    ∀ (I J : Type) [Fintype I] [Fintype J] (A : I → J → Bool), P A →
      Fintype.card I + Fintype.card J ≤ N → t ≤ rnorm A →
      ∃ (p q : ℕ) (r : Fin p → I) (c : Fin q → J), Function.Injective r ∧ Function.Injective c ∧
        (p : ℝ) ≤ t ^ 2 / (t ^ 2 - a ^ 2) ∧ (q : ℝ) ≤ t ^ 2 / (t ^ 2 - a ^ 2) ∧
        t ≤ rnorm fun i j => A (r i) (c j) := by
  classical
  induction N with
  | zero =>
    intro I J _ _ A hPA hN hA
    have hI : Fintype.card I = 0 := by omega
    have : IsEmpty I := Fintype.card_eq_zero_iff.mp hI
    have e : A = fun _ _ => false := by funext i; exact isEmptyElim i
    rw [e, rnorm_zero] at hA
    linarith [lt_of_le_of_lt ha hat]
  | succ N ih =>
    intro I J _ _ A hPA hN hA
    by_cases hI : t ^ 2 / (t ^ 2 - a ^ 2) < Fintype.card I
    · have hg : ∀ i₀, (rnorm fun (i : {i // i ≠ i₀}) j => A i.1 j) < t →
          (rnorm fun (i : {i // i ≠ i₀}) j => A i.1 j) ≤ a := fun i₀ => by
        have hb : Bdd fun (i : {i // i ≠ i₀}) j => A i.1 j := bdd_of_fintype _
        have hp : P fun (i : {i // i ≠ i₀}) j => A i.1 j := hP.restrict
          (fun i : {i // i ≠ i₀} => i.1) (fun j => j) Subtype.val_injective Function.injective_id hPA
        exact hgap _ (Exists.intro _ (Exists.intro _ (Exists.intro _
          (And.intro hp (And.intro hb rfl)))))
      obtain ⟨i₀, hi⟩ := exists_row (A := A) ha hat hg hA hI
      have hc : Fintype.card {i // i ≠ i₀} + Fintype.card J ≤ N := by
        have := Fintype.card_subtype_lt (p := fun i => i ≠ i₀) (x := i₀) (by simp)
        omega
      obtain ⟨p, q, r, c, hr, hc', hp, hq, hn⟩ := ih _ _ _
        (hP.restrict _ id Subtype.val_injective Function.injective_id hPA) hc hi
      exact ⟨p, q, fun i => r i, c, Subtype.val_injective.comp hr, hc', hp, hq, hn⟩
    by_cases hJ : t ^ 2 / (t ^ 2 - a ^ 2) < Fintype.card J
    · have hA' : t ≤ rnorm fun j i => A i j := by rwa [rnorm_transpose (bdd_of_fintype A)]
      have hg : ∀ j₀, (rnorm fun (j : {j // j ≠ j₀}) i => A i j.1) < t →
          (rnorm fun (j : {j // j ≠ j₀}) i => A i j.1) ≤ a := fun j₀ => by
        have hb : Bdd fun i (j : {j // j ≠ j₀}) => A i j.1 := bdd_of_fintype _
        rw [rnorm_transpose hb]
        have hp : P fun i (j : {j // j ≠ j₀}) => A i j.1 := hP.restrict (fun i => i)
          (fun j : {j // j ≠ j₀} => j.1) Function.injective_id Subtype.val_injective hPA
        exact hgap _ (Exists.intro _ (Exists.intro _ (Exists.intro _
          (And.intro hp (And.intro hb rfl)))))
      obtain ⟨j₀, hj⟩ := exists_row (A := fun j i => A i j) ha hat hg hA' hJ
      have hj' : t ≤ rnorm fun i (j : {j // j ≠ j₀}) => A i j.1 := by
        have hb : Bdd fun i (j : {j // j ≠ j₀}) => A i j.1 := bdd_of_fintype _
        rw [← rnorm_transpose hb]; exact hj
      have hc : Fintype.card I + Fintype.card {j // j ≠ j₀} ≤ N := by
        have := Fintype.card_subtype_lt (p := fun j => j ≠ j₀) (x := j₀) (by simp)
        omega
      obtain ⟨p, q, r, c, hr, hc', hp, hq, hn⟩ := ih _ _ _
        (hP.restrict id _ Function.injective_id Subtype.val_injective hPA) hc hj'
      exact ⟨p, q, r, fun j => c j, hr, Subtype.val_injective.comp hc', hp, hq, hn⟩
    · refine ⟨_, _, (Fintype.equivFin I).symm, (Fintype.equivFin J).symm, Equiv.injective _,
        Equiv.injective _, not_lt.mp hI, not_lt.mp hJ, hA.trans ?_⟩
      have := rnorm_reindex_le
        (bdd_of_fintype fun i j => A ((Fintype.equivFin I).symm i) ((Fintype.equivFin J).symm j))
        (Fintype.equivFin I) (Fintype.equivFin J)
      simpa using this

/-- The norms of masks with at most `n` rows and `n` columns form a finite set. -/
lemma finite_small (n : ℕ) :
    {x : ℝ | ∃ p ≤ n, ∃ q ≤ n, ∃ B : Fin p → Fin q → Bool, rnorm B = x}.Finite := by
  have : {x : ℝ | ∃ p ≤ n, ∃ q ≤ n, ∃ B : Fin p → Fin q → Bool, rnorm B = x} =
      ⋃ p ∈ Set.Iic n, ⋃ q ∈ Set.Iic n, Set.range fun B : Fin p → Fin q → Bool => rnorm B := by
    ext x; simp
  rw [this]
  exact (Set.finite_Iic n).biUnion fun p _ => (Set.finite_Iic n).biUnion fun q _ =>
    Set.finite_range _

/-- **Closedness.** The set of norms of a stable class of masks is closed. -/
theorem normSetOf_isClosed (hP : StableClass P) : IsClosed (normSetOf P) := by
  classical
  rw [← isSeqClosed_iff_isClosed]
  intro s t hs hst
  have ht0 : 0 ≤ t := ge_of_tendsto' hst fun n => by
    obtain ⟨X, Y, A, -, -, h⟩ := hs n; rw [← h]; exact rnorm_nonneg A
  by_contra hmem
  -- either norms accumulate at `t` from below, or there is a gap below `t`
  by_cases hbelow : ∀ a < t, ∃ x ∈ normSetOf P, a < x ∧ x < t
  · refine hmem ?_
    choose f hf hfa hft using fun n : ℕ =>
      hbelow (t - 1 / ((n : ℝ) + 1)) (by have : (0 : ℝ) < 1 / ((n : ℝ) + 1) := by positivity
                                         linarith)
    refine sup_mem hP f hf (fun n => (hft n).le) (fun a ha => ?_) ht0
    obtain ⟨n, hn⟩ := exists_nat_one_div_lt (sub_pos.mpr ha)
    exact ⟨n, by linarith [hfa n]⟩
  push Not at hbelow
  obtain ⟨a₀, ha₀, hgap₀⟩ := hbelow
  have h0mem : (0 : ℝ) ∈ normSetOf P := by
    obtain ⟨X, Y, A, hPA, -, -⟩ := hs 0
    have h1 := hP.restrict (fun e : Empty => e.elim) (fun e : Empty => e.elim)
      (fun e => e.elim) (fun e => e.elim) hPA
    have e : (fun (x y : Empty) => A x.elim y.elim) = fun _ _ => false := by
      funext x; exact x.elim
    rw [e] at h1
    have h2 : Bdd (fun (_ _ : Empty) => false) := bdd_zero
    have h3 : rnorm (fun (_ _ : Empty) => false) = 0 := rnorm_zero
    exact Exists.intro _ (Exists.intro _ (Exists.intro _ (And.intro h1 (And.intro h2 h3))))
  have htpos : 0 < t := lt_of_le_of_ne ht0 fun h => hmem (h ▸ h0mem)
  set a := max a₀ 0
  have ha : 0 ≤ a := le_max_right _ _
  have hat : a < t := max_lt ha₀ htpos
  have hgap : ∀ x ∈ normSetOf P, x < t → x ≤ a := fun x hx hxt => by
    by_contra h
    exact absurd hxt (not_lt.mpr (hgap₀ x hx (lt_of_le_of_lt (le_max_left _ _) (not_le.mp h))))
  -- the finitely many norms of small masks leave room just above `t`
  obtain ⟨n, hn⟩ := exists_nat_ge (t ^ 2 / (t ^ 2 - a ^ 2))
  set F := {x : ℝ | ∃ p ≤ n, ∃ q ≤ n, ∃ B : Fin p → Fin q → Bool, P B ∧ rnorm B = x}
  have hF : F.Finite := (finite_small n).subset
    fun x ⟨p, hp, q, hq, B, _, hB⟩ => ⟨p, hp, q, hq, B, hB⟩
  have htF : t ∉ F := by
    rintro ⟨p, -, q, -, B, hPB, rfl⟩; exact hmem ⟨_, _, B, hPB, bdd_of_fintype B, rfl⟩
  obtain ⟨ε, hε, hball⟩ := Metric.isOpen_iff.mp hF.isClosed.isOpen_compl t htF
  obtain ⟨N, hN⟩ := Metric.tendsto_atTop.mp hst (min ε (t - a)) (lt_min hε (by linarith))
  have hd := hN N le_rfl
  rw [Real.dist_eq, abs_lt] at hd
  have hd1 : s N < t + ε := by linarith [hd.2, min_le_left ε (t - a)]
  have hd2 : a < s N := by linarith [hd.1, min_le_right ε (t - a)]
  have hsN : t < s N := by
    rcases lt_trichotomy (s N) t with h | h | h
    · exact absurd (hgap _ (hs N) h) (not_le.mpr hd2)
    · exact absurd (h ▸ hs N) hmem
    · exact h
  obtain ⟨X, Y, A, hPA, hb, hA⟩ := hs N
  rw [← hA] at hsN hd1
  obtain ⟨I, J, _, _, r, c, hr, hc, hrc⟩ := exists_finite_gt ht0 hsN
  obtain ⟨p, q, r', c', hr', hc', hp, hq, hw⟩ :=
    exists_witness hP ha hat hgap _ I J _ (hP.restrict r c hr hc hPA) le_rfl hrc.le
  have hle := rnorm_reindex_le hb (fun i => r (r' i)) (fun j => c (c' j))
  have hwF : (rnorm fun i j => A (r (r' i)) (c (c' j))) ∈ F :=
    ⟨p, by exact_mod_cast hp.trans hn, q, by exact_mod_cast hq.trans hn, _,
      hP.restrict (fun i => r (r' i)) (fun j => c (c' j)) (hr.comp hr') (hc.comp hc') hPA, rfl⟩
  refine hball ?_ hwF
  rw [Metric.mem_ball, Real.dist_eq, abs_lt]
  constructor <;> linarith

/-- **Closedness.** The set of norms of idempotent Schur multipliers is closed. -/
theorem normSet_isClosed : IsClosed normSet := by
  have hP : StableClass fun {X Y : Type} (_ : X → Y → Bool) => True :=
    ⟨fun _ _ _ _ _ => trivial, fun _ => trivial⟩
  have e : normSetOf (fun {X Y : Type} (_ : X → Y → Bool) => True) = normSet := by
    ext x
    exact ⟨fun ⟨X, Y, A, _, h⟩ => ⟨X, Y, A, h⟩, fun ⟨X, Y, A, h⟩ => ⟨X, Y, A, trivial, h⟩⟩
  exact e ▸ normSetOf_isClosed hP

/-! ### Masks with a bounded number of ones in each row, and sums of blocky masks -/

/-- The support of a blocky mask is a union of rectangles with disjoint row sets and disjoint
column sets: rows that share a one are equal. -/
def Blocky {X Y : Type} (B : X → Y → Bool) : Prop :=
  ∀ x x' y y', B x y = true → B x' y = true → B x y' = true → B x' y' = true

/-- `A` is the combination, with the given integer coefficients, of blocky masks. -/
def IsBlockySum {L : ℕ} (σ : Fin L → ℤ) {X Y : Type} (A : X → Y → Bool) : Prop :=
  ∃ B : Fin L → X → Y → Bool, (∀ l, Blocky (B l)) ∧
    ∀ x y, (if A x y then (1 : ℤ) else 0) = ∑ l, σ l * if B l x y then 1 else 0

lemma Blocky.blockSum {X Y : ℕ → Type} {B : ∀ n, X n → Y n → Bool} (h : ∀ n, Blocky (B n)) :
    Blocky (blockSum X Y B) := by
  rintro ⟨n, x⟩ ⟨n', x'⟩ ⟨k, y⟩ ⟨k', y'⟩ h1 h2 h3
  have e1 : n = k := by by_contra hne; simp [SchurIdempotents.blockSum, hne] at h1
  have e2 : n' = k := by by_contra hne; simp [SchurIdempotents.blockSum, hne] at h2
  have e3 : n = k' := by by_contra hne; simp [SchurIdempotents.blockSum, hne] at h3
  subst e1; subst e2; subst e3
  rw [blockSum_same] at *
  exact h _ _ _ _ _ h1 h2 h3

theorem isBlockySum_stable {L : ℕ} (σ : Fin L → ℤ) :
    StableClass fun {X Y : Type} (A : X → Y → Bool) => IsBlockySum σ A where
  restrict φ ψ _ _ := fun ⟨B, hB, h⟩ =>
    ⟨fun l x y => B l (φ x) (ψ y), fun l _ _ _ _ => hB l _ _ _ _, fun x y => h (φ x) (ψ y)⟩
  blockSum {X Y A} h := by
    choose B hB h using h
    refine ⟨fun l => SchurIdempotents.blockSum X Y fun n => B n l,
      fun l => Blocky.blockSum fun n => hB n l, ?_⟩
    rintro ⟨n, x⟩ ⟨k, y⟩
    by_cases e : n = k
    · subst e; simpa only [blockSum_same] using h n x y
    · simp [SchurIdempotents.blockSum, e]

/-- Levene's set `𝒩_L`: the norms of the masks that are signed sums of `L` blocky masks. -/
def blockyNormSet (L : ℕ) : Set ℝ :=
  {x | ∃ ε : Fin L → Bool, x ∈ normSetOf
    (fun {X Y : Type} (A : X → Y → Bool) => IsBlockySum (fun l => if ε l then 1 else -1) A)}

/-- **Closedness for a fixed number of blocky masks.** -/
theorem blockyNormSet_isClosed (L : ℕ) : IsClosed (blockyNormSet L) := by
  have e : blockyNormSet L = ⋃ ε : Fin L → Bool, normSetOf
      (fun {X Y : Type} (A : X → Y → Bool) => IsBlockySum (fun l => if ε l then 1 else -1) A) := by
    ext x; simp [blockyNormSet]
  rw [e]
  exact isClosed_iUnion_of_finite fun ε => normSetOf_isClosed (isBlockySum_stable _)

/-- Masks with at most `k` ones in each row. -/
def RowSparse (k : ℕ) {X Y : Type} (A : X → Y → Bool) : Prop :=
  ∀ x (s : Finset Y), (∀ y ∈ s, A x y = true) → s.card ≤ k

theorem rowSparse_stable (k : ℕ) :
    StableClass fun {X Y : Type} (A : X → Y → Bool) => RowSparse k A where
  restrict φ ψ _ hψ h := fun x s hs => by
    rw [← card_map ⟨ψ, hψ⟩]
    exact h (φ x) _ fun y hy => by
      obtain ⟨z, hz, rfl⟩ := mem_map.mp hy; exact hs z hz
  blockSum {X Y A} h := by
    classical
    rintro ⟨n, x⟩ s hs
    have hn : ∀ p ∈ s, ∃ y : Y n, p = ⟨n, y⟩ := by
      rintro ⟨k, y⟩ hp
      have e : n = k := by
        by_contra hne
        have := hs _ hp
        simp [SchurIdempotents.blockSum, hne] at this
      subst e; exact ⟨y, rfl⟩
    have hs' : s = (s.preimage (fun y : Y n => (⟨n, y⟩ : Σ n, Y n))
        (fun a _ b _ hab => by simpa using hab)).map ⟨fun y => ⟨n, y⟩, fun a b hab => by simpa using hab⟩ := by
      ext p
      simp only [mem_map]
      constructor
      · intro hp; obtain ⟨y, rfl⟩ := hn p hp; exact ⟨y, mem_preimage.mpr hp, rfl⟩
      · rintro ⟨y, hy, rfl⟩; exact mem_preimage.mp hy
    rw [hs', card_map]
    refine h n x _ fun y hy => ?_
    have := hs _ (mem_preimage.mp hy)
    rwa [blockSum_same] at this

/-- **Closedness at bounded row degree.** -/
theorem rowSparse_isClosed (k : ℕ) :
    IsClosed (normSetOf fun {X Y : Type} (A : X → Y → Bool) => RowSparse k A) :=
  normSetOf_isClosed (rowSparse_stable k)

/-- **Closedness, complex scalars.** -/
theorem cnormSet_isClosed : IsClosed cnormSet := cnormSet_eq ▸ normSet_isClosed

/-! ### Countable index sets -/

/-- The norms of bounded masks indexed by `ℕ × ℕ`. -/
def natNormSet : Set ℝ := {x | ∃ A : ℕ → ℕ → Bool, Bdd A ∧ rnorm A = x}

/-- Masks indexed by `ℕ × ℕ` have the same norms as masks on arbitrary index sets. -/
theorem natNormSet_eq : natNormSet = normSet := by
  classical
  apply Set.Subset.antisymm
  · rintro x ⟨A, hb, rfl⟩; exact rnorm_mem hb
  rintro x ⟨X, Y, A, hb, rfl⟩
  have hb : Bdd A := hb
  rcases (rnorm_nonneg A).eq_or_lt with h0 | hpos
  · exact Exists.intro _ (And.intro bdd_zero (rnorm_zero.trans h0))
  -- finite restrictions whose norms tend to the norm of `A`
  have hlt : ∀ n : ℕ, max (rnorm A - 1 / ((n : ℝ) + 1)) 0 < rnorm A := fun n =>
    max_lt (by have : (0 : ℝ) < 1 / ((n : ℝ) + 1) := by positivity
               linarith) hpos
  choose I J fI fJ r c _ _ hrc using fun n => exists_finite_gt (le_max_right _ _) (hlt n)
  have hX : Nonempty X := by
    by_contra h
    have : IsEmpty X := not_nonempty_iff.mp h
    have e : A = fun _ _ => false := by funext i; exact isEmptyElim i
    rw [e, rnorm_zero] at hpos
    exact lt_irrefl _ hpos
  have hY : Nonempty Y := by
    by_contra h
    have : IsEmpty Y := not_nonempty_iff.mp h
    have e : A = fun _ _ => false := by funext i j; exact isEmptyElim j
    rw [e, rnorm_zero] at hpos
    exact lt_irrefl _ hpos
  have cI : ∀ n, Countable (I n) := fun n => Finite.to_countable
  have cJ : ∀ n, Countable (J n) := fun n => Finite.to_countable
  obtain ⟨φ, hφ⟩ := exists_surjective_nat (Option (Σ n, I n))
  obtain ⟨ψ, hψ⟩ := exists_surjective_nat (Option (Σ n, J n))
  let f : ℕ → X := fun k => (φ k).elim hX.some fun p => r p.1 p.2
  let g : ℕ → Y := fun k => (ψ k).elim hY.some fun p => c p.1 p.2
  have hB : Bdd fun k l => A (f k) (g l) := hb.reindex f g
  refine ⟨fun k l => A (f k) (g l), hB, le_antisymm (rnorm_reindex_le hb f g) ?_⟩
  refine le_of_forall_pos_lt_add fun ε hε => ?_
  obtain ⟨n, hn⟩ := exists_nat_one_div_lt hε
  choose σ hσ using fun i : I n => hφ (some ⟨n, i⟩)
  choose τ hτ using fun j : J n => hψ (some ⟨n, j⟩)
  have hle := rnorm_reindex_le hB σ τ
  have he : (fun i j => A (f (σ i)) (g (τ j))) = fun i j => A (r n i) (c n j) := by
    funext i j; simp [f, g, hσ, hτ]
  rw [he] at hle
  have := lt_of_le_of_lt (le_max_left _ _) (hrc n)
  linarith

end SchurIdempotents
