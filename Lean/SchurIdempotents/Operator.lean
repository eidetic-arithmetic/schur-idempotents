import SchurIdempotents.Closed
import Mathlib.Analysis.InnerProductSpace.l2Space
import Mathlib.Analysis.InnerProductSpace.Adjoint
/-!
# The norm of a mask is the norm of its Schur multiplier on `ℓ²`

`crnorm` is defined through finite restrictions. Here it is identified with the operator norm of
the map `T ↦ A ∘ T` on bounded operators from `ℓ²(Y)` to `ℓ²(X)`.
-/
namespace SchurIdempotents
open Finset Matrix Complex
open scoped InnerProductSpace ENNReal

variable {X Y : Type}

set_option linter.unusedSectionVars false

/-- `ℓ²(X)` over the complex numbers. -/
noncomputable abbrev L2 (X : Type) := lp (fun _ : X => ℂ) 2

/-- Coordinate vectors. -/
noncomputable def ev [DecidableEq X] (x : X) : L2 X := lp.single 2 x (1 : ℂ)

/-- Matrix entries of an operator. -/
noncomputable def entry [DecidableEq Y] (T : L2 Y →L[ℂ] L2 X) (x : X) (y : Y) : ℂ := T (ev y) x

lemma norm_sq_eq (v : L2 X) : ‖v‖ ^ 2 = ∑' x, ‖v x‖ ^ 2 := by
  have := lp.norm_rpow_eq_tsum (p := 2) (by norm_num) v
  simpa using this

lemma summable_sq (v : L2 X) : Summable fun x => ‖v x‖ ^ 2 := by
  have := (lp.memℓp v).summable (by norm_num)
  simpa using this

lemma sum_sq_le (v : L2 X) (s : Finset X) : ∑ x ∈ s, ‖v x‖ ^ 2 ≤ ‖v‖ ^ 2 := by
  rw [norm_sq_eq]; exact (summable_sq v).sum_le_tsum s fun _ _ => sq_nonneg _

/-- A function with bounded finite square sums is an element of `ℓ²`. -/
lemma exists_l2 (f : X → ℂ) {C : ℝ} (hC : 0 ≤ C) (h : ∀ s : Finset X, ∑ x ∈ s, ‖f x‖ ^ 2 ≤ C ^ 2) :
    ∃ v : L2 X, (∀ x, v x = f x) ∧ ‖v‖ ≤ C := by
  have hs : Summable fun x => ‖f x‖ ^ 2 := summable_of_sum_le (fun _ => sq_nonneg _) h
  have hm : Memℓp f 2 := memℓp_gen (by simpa using hs)
  refine ⟨⟨f, hm⟩, fun _ => rfl, ?_⟩
  refine abs_le_of_sq_le_sq' ?_ hC |>.2
  rw [norm_sq_eq]
  exact hs.tsum_le_of_sum_le h

lemma sum_coe {J : Type} (s : Finset J) (f : J → L2 X) (x : X) : (∑ j ∈ s, f j) x = ∑ j ∈ s, f j x :=
  map_sum (lp.evalCLM ℂ (fun _ : X => ℂ) 2 x) f s

variable [DecidableEq X] [DecidableEq Y]

lemma ev_apply (x x' : X) : ev x x' = if x' = x then 1 else 0 := by
  by_cases h : x' = x
  · subst h; simp [ev]
  · simp [ev, h]

/-- The finitely supported vector with the given coefficients. -/
noncomputable def fvec {J : Type} [Fintype J] (c : J → Y) (x : J → ℂ) : L2 Y := ∑ j, x j • ev (c j)

lemma fvec_apply {J : Type} [Fintype J] {c : J → Y} (hc : Function.Injective c) (x : J → ℂ) (j : J) :
    fvec c x (c j) = x j := by
  classical
  rw [fvec, sum_coe]
  simp [ev_apply, hc.eq_iff]

lemma norm_fvec {J : Type} [Fintype J] {c : J → Y} (hc : Function.Injective c) (x : J → ℂ) :
    ‖fvec c x‖ ^ 2 = cenergy x := by
  classical
  rw [norm_sq_eq, tsum_eq_sum (s := univ.map ⟨c, hc⟩)]
  · simp [cenergy, fvec_apply hc, Complex.normSq_eq_norm_sq]
  · intro y hy
    have : ∀ j, y ≠ c j := fun j h => hy (by simp [h])
    rw [fvec, sum_coe]
    simp [ev_apply, this]

lemma map_fvec {J : Type} [Fintype J] (T : L2 Y →L[ℂ] L2 X) (c : J → Y) (x : J → ℂ) (a : X) :
    T (fvec c x) a = ∑ j, entry T a (c j) * x j := by
  rw [fvec, map_sum, sum_coe]
  simp [entry, mul_comm]

/-- Compressions of a bounded operator are bounded. -/
lemma compress {I J : Type} [Fintype I] [Fintype J] (T : L2 Y →L[ℂ] L2 X) {r : I → X} {c : J → Y}
    (hr : Function.Injective r) (hc : Function.Injective c) :
    COpBound (fun i j => entry T (r i) (c j)) (‖T‖ ^ 2) := by
  intro x
  have h1 : cenergy ((fun i j => entry T (r i) (c j)) *ᵥ x) = ∑ i, ‖T (fvec c x) (r i)‖ ^ 2 := by
    simp [cenergy, map_fvec, Matrix.mulVec, dotProduct, Complex.normSq_eq_norm_sq]
  rw [h1, ← norm_fvec hc, ← mul_pow]
  calc ∑ i, ‖T (fvec c x) (r i)‖ ^ 2 = ∑ a ∈ univ.map ⟨r, hr⟩, ‖T (fvec c x) a‖ ^ 2 := by simp
    _ ≤ ‖T (fvec c x)‖ ^ 2 := sum_sq_le _ _
    _ ≤ (‖T‖ * ‖fvec c x‖) ^ 2 := pow_le_pow_left₀ (norm_nonneg _) (T.le_opNorm _) 2

/-- Vectors are sums of their coordinates, so entries determine an operator. -/
lemma hasSum_entry (T : L2 Y →L[ℂ] L2 X) (v : L2 Y) (x : X) :
    HasSum (fun y => entry T x y * v y) (T v x) := by
  have h := lp.hasSum_single (p := 2) (by norm_num) v
  have h2 := h.mapL T
  have h3 := h2.mapL (lp.evalCLM ℂ (fun _ : X => ℂ) 2 x)
  have e : (fun y => entry T x y * v y)
      = fun y => (lp.evalCLM ℂ (fun _ : X => ℂ) 2 x) (T (lp.single 2 y (v y))) := by
    funext y
    have : (lp.single 2 y (v y) : L2 Y) = (v y) • ev y := by
      rw [ev, ← lp.single_smul]; simp
    rw [this, map_smul, map_smul, smul_eq_mul, mul_comm]; rfl
  rw [e]; exact h3

/-- Two operators with the same entries agree. -/
lemma ext_entry {S T : L2 Y →L[ℂ] L2 X} (h : ∀ x y, entry S x y = entry T x y) : S = T := by
  ext v x
  have h1 := hasSum_entry S v x
  simp only [h] at h1
  exact h1.unique (hasSum_entry T v x)

/-- A matrix whose finite restrictions are uniformly bounded is the matrix of an operator. -/
lemma exists_operator (a : X → Y → ℂ) {C : ℝ} (hC : 0 ≤ C)
    (hrow : ∀ x (v : L2 Y), Summable fun y => a x y * v y)
    (h : ∀ (s : Finset X) (t : Finset Y), COpBound (fun (i : s) (j : t) => a i j) (C ^ 2)) :
    ∃ S : L2 Y →L[ℂ] L2 X, (∀ x y, entry S x y = a x y) ∧ ‖S‖ ≤ C := by
  have hb : ∀ v : L2 Y, ∀ s : Finset X, ∑ x ∈ s, ‖∑' y, a x y * v y‖ ^ 2 ≤ (C * ‖v‖) ^ 2 := by
    intro v s
    have hlim : Filter.Tendsto (fun t : Finset Y => ∑ x ∈ s, ‖∑ y ∈ t, a x y * v y‖ ^ 2)
        Filter.atTop (nhds (∑ x ∈ s, ‖∑' y, a x y * v y‖ ^ 2)) :=
      tendsto_finsetSum _ fun x _ => ((hrow x v).hasSum.norm).pow 2
    refine le_of_tendsto' hlim fun t => ?_
    have h1 := h s t fun j => v j
    have e1 : cenergy ((fun (i : s) (j : t) => a i j) *ᵥ fun j => v j)
        = ∑ x ∈ s, ‖∑ y ∈ t, a x y * v y‖ ^ 2 := by
      rw [← Finset.sum_coe_sort s]
      refine Finset.sum_congr rfl fun i _ => ?_
      rw [Complex.normSq_eq_norm_sq]
      congr 2
      exact Finset.sum_coe_sort t fun y => a i y * v y
    have e2 : cenergy (fun j : t => v j) = ∑ y ∈ t, ‖v y‖ ^ 2 := by
      rw [← Finset.sum_coe_sort t]
      exact Finset.sum_congr rfl fun j _ => Complex.normSq_eq_norm_sq _
    rw [e1, e2] at h1
    rw [mul_pow]
    exact h1.trans (mul_le_mul_of_nonneg_left (sum_sq_le v t) (sq_nonneg C))
  choose f hf hfn using fun v : L2 Y =>
    exists_l2 (fun x => ∑' y, a x y * v y) (mul_nonneg hC (norm_nonneg v)) (hb v)
  let S0 : L2 Y →ₗ[ℂ] L2 X :=
    { toFun := f
      map_add' := fun v w => by
        ext x
        rw [lp.coeFn_add, Pi.add_apply, hf, hf, hf, ← (hrow x v).tsum_add (hrow x w)]
        exact tsum_congr fun y => by rw [lp.coeFn_add, Pi.add_apply, mul_add]
      map_smul' := fun c v => by
        ext x
        rw [RingHom.id_apply, lp.coeFn_smul, Pi.smul_apply, hf, hf, smul_eq_mul, ← tsum_mul_left]
        exact tsum_congr fun y => by rw [lp.coeFn_smul, Pi.smul_apply, smul_eq_mul]; ring }
  refine ⟨S0.mkContinuous C hfn, fun x y => ?_, LinearMap.mkContinuous_norm_le _ hC _⟩
  change f (ev y) x = a x y
  rw [hf, tsum_eq_single y fun z hz => by simp [ev_apply, hz]]
  simp [ev_apply]

/-- The finite-rank operator with a given finite matrix. -/
lemma exists_inflation {I J : Type} [Fintype I] [Fintype J] (M : Matrix I J ℂ) {r : I → X}
    {c : J → Y} (hr : Function.Injective r) (hc : Function.Injective c) {K : ℝ} (hK : 0 ≤ K)
    (hM : COpBound M K) :
    ∃ T : L2 Y →L[ℂ] L2 X, (∀ i j, entry T (r i) (c j) = M i j) ∧ ‖T‖ ≤ Real.sqrt K := by
  let T0 : L2 Y →ₗ[ℂ] L2 X :=
    { toFun := fun v => fvec r (M *ᵥ fun j => v (c j))
      map_add' := fun v w => by
        simp only [fvec, ← Finset.sum_add_distrib, ← add_smul]
        refine Finset.sum_congr rfl fun i _ => ?_
        congr 1
        simp [Matrix.mulVec, dotProduct, mul_add, Finset.sum_add_distrib]
      map_smul' := fun a v => by
        simp only [fvec, Finset.smul_sum, smul_smul, RingHom.id_apply]
        refine Finset.sum_congr rfl fun i _ => ?_
        congr 1
        simp only [Matrix.mulVec, dotProduct, Finset.mul_sum, lp.coeFn_smul, Pi.smul_apply,
          smul_eq_mul]
        exact Finset.sum_congr rfl fun j _ => by ring }
  have hT0 : ∀ v, ‖T0 v‖ ≤ Real.sqrt K * ‖v‖ := by
    intro v
    refine abs_le_of_sq_le_sq' ?_ (by positivity) |>.2
    rw [mul_pow, Real.sq_sqrt hK]
    change ‖fvec r (M *ᵥ fun j => v (c j))‖ ^ 2 ≤ _
    rw [norm_fvec hr]
    refine (hM _).trans (mul_le_mul_of_nonneg_left ?_ hK)
    calc cenergy (fun j => v (c j)) = ∑ y ∈ univ.map ⟨c, hc⟩, ‖v y‖ ^ 2 := by
          simp [cenergy, Complex.normSq_eq_norm_sq]
      _ ≤ _ := sum_sq_le v _
  refine ⟨T0.mkContinuous _ hT0, fun i j => ?_, LinearMap.mkContinuous_norm_le _ (by positivity) _⟩
  classical
  change fvec r (M *ᵥ fun j' => ev (c j) (c j')) (r i) = M i j
  rw [fvec_apply hr]
  simp [Matrix.mulVec, dotProduct, ev_apply, hc.eq_iff]

/-- `S` is the entrywise product of the mask `A` with `T`. -/
def IsMasked (A : X → Y → Bool) (T S : L2 Y →L[ℂ] L2 X) : Prop :=
  ∀ x y, entry S x y = if A x y then entry T x y else 0

/-- **Finite restrictions and operators give the same bounds.** -/
theorem crectBound_iff (A : X → Y → Bool) {t : ℝ} (ht : 0 ≤ t) :
    CRectBound A (t ^ 2) ↔
      ∀ T : L2 Y →L[ℂ] L2 X, ∃ S, IsMasked A T S ∧ ‖S‖ ≤ t * ‖T‖ := by
  constructor
  · intro h T
    refine exists_operator (fun x y => if A x y then entry T x y else 0)
      (mul_nonneg ht (norm_nonneg T)) (fun x v => ?_) fun s u => ?_
    · refine Summable.of_norm_bounded (hasSum_entry T v x).summable.norm fun y => ?_
      split_ifs
      · exact le_rfl
      · rw [zero_mul, norm_zero]; exact norm_nonneg _
    · rw [mul_pow]
      exact h (fun i : s => i.1) (fun j : u => j.1) Subtype.val_injective Subtype.val_injective
        _ _ (compress T Subtype.val_injective Subtype.val_injective)
  · intro h I J _ _ r c hr hc M K hM x
    rcases lt_or_ge K 0 with hK | hK
    · have hx : cenergy x = 0 := by
        have h1 := hM x
        have h2 : 0 ≤ cenergy (M *ᵥ x) := Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _
        have h3 : 0 ≤ cenergy x := Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _
        nlinarith
      have hx' : x = 0 := by
        funext j
        have := (Finset.sum_eq_zero_iff_of_nonneg fun _ _ => Complex.normSq_nonneg _).mp hx j
          (mem_univ j)
        simpa using this
      subst hx'
      have e0 : ∀ M' : Matrix I J ℂ, cenergy (M' *ᵥ (0 : J → ℂ)) = 0 := fun M' => by
        rw [Matrix.mulVec_zero]; simp [cenergy]
      rw [hx, mul_zero]
      exact (e0 _).le
    obtain ⟨T, hT, hTn⟩ := exists_inflation M hr hc hK hM
    obtain ⟨S, hS, hSn⟩ := h T
    have h1 := compress S hr hc x
    have e : (fun i j => entry S (r i) (c j)) = fun i j => if A (r i) (c j) then M i j else 0 := by
      funext i j; rw [hS, hT]
    rw [e] at h1
    refine h1.trans (mul_le_mul_of_nonneg_right ?_
      (Finset.sum_nonneg fun _ _ => Complex.normSq_nonneg _))
    calc ‖S‖ ^ 2 ≤ (t * Real.sqrt K) ^ 2 := pow_le_pow_left₀ (norm_nonneg _)
          (hSn.trans (mul_le_mul_of_nonneg_left hTn ht)) 2
      _ = t ^ 2 * K := by rw [mul_pow, Real.sq_sqrt hK]

/-- **The norm of a mask is the operator norm of its Schur multiplier.** If the finite
restrictions of `A` are uniformly bounded, then `T ↦ A ∘ T` is a bounded linear map on the bounded
operators from `ℓ²(Y)` to `ℓ²(X)`, and its norm is `crnorm A`. -/
theorem exists_schurMultiplier (A : X → Y → Bool) (hb : Bdd A) :
    ∃ Φ : (L2 Y →L[ℂ] L2 X) →L[ℂ] (L2 Y →L[ℂ] L2 X),
      (∀ T, IsMasked A T (Φ T)) ∧ ‖Φ‖ = crnorm A := by
  have h0 : 0 ≤ crnorm A := by rw [crnorm_eq_rnorm]; exact rnorm_nonneg A
  have hc : CRectBound A (crnorm A ^ 2) := by
    rw [crnorm_eq_rnorm]; exact (rectBound_iff_complex A _).mp (rectBound_rnorm hb)
  choose Φ hΦ hn using (crectBound_iff A h0).mp hc
  let Φ0 : (L2 Y →L[ℂ] L2 X) →ₗ[ℂ] (L2 Y →L[ℂ] L2 X) :=
    { toFun := Φ
      map_add' := fun S T => ext_entry fun x y => by
        change _ = Φ S (ev y) x + Φ T (ev y) x
        have h1 := hΦ S x y; have h2 := hΦ T x y
        rw [entry] at h1 h2
        rw [hΦ, h1, h2]
        split_ifs
        · rfl
        · simp
      map_smul' := fun a T => ext_entry fun x y => by
        change _ = a * Φ T (ev y) x
        have h2 := hΦ T x y
        rw [entry] at h2
        rw [hΦ, h2]
        split_ifs
        · rfl
        · simp }
  refine ⟨Φ0.mkContinuous _ hn, hΦ, le_antisymm (LinearMap.mkContinuous_norm_le _ h0 _) ?_⟩
  have hN0 := norm_nonneg (Φ0.mkContinuous _ hn)
  set N := ‖Φ0.mkContinuous _ hn‖ with hNdef
  have hN : CRectBound A (N ^ 2) := (crectBound_iff A (norm_nonneg _)).mpr fun T =>
    ⟨Φ T, hΦ T, (Φ0.mkContinuous _ hn).le_opNorm T⟩
  have hN' : RectBound A (N ^ 2) := (rectBound_iff_complex A _).mpr hN
  rw [crnorm_eq_rnorm]
  exact rnorm_le hN0 hN'

/-- Conversely, a mask that defines a bounded Schur multiplier has bounded finite restrictions. -/
theorem bdd_of_schurMultiplier (A : X → Y → Bool)
    (Φ : (L2 Y →L[ℂ] L2 X) →L[ℂ] (L2 Y →L[ℂ] L2 X)) (hΦ : ∀ T, IsMasked A T (Φ T)) : Bdd A := by
  have hN : CRectBound A (‖Φ‖ ^ 2) := (crectBound_iff A (norm_nonneg _)).mpr fun T =>
    ⟨Φ T, hΦ T, Φ.le_opNorm T⟩
  have hN' : RectBound A (‖Φ‖ ^ 2) := (rectBound_iff_complex A _).mpr hN
  exact Bdd.intro (t := ‖Φ‖) (norm_nonneg Φ) hN'

end SchurIdempotents

namespace SchurIdempotents
/-- The norms of the idempotent Schur multipliers on the bounded operators of `ℓ²(ℕ)`: Levene's
set `𝒩`, stated directly with operators. -/
def leveneSet : Set ℝ :=
  {x | ∃ (A : ℕ → ℕ → Bool) (Φ : (L2 ℕ →L[ℂ] L2 ℕ) →L[ℂ] (L2 ℕ →L[ℂ] L2 ℕ)),
    (∀ T, IsMasked A T (Φ T)) ∧ ‖Φ‖ = x}

/-- **The set `𝒩` of this library is Levene's.** -/
theorem leveneSet_eq : leveneSet = normSet := by
  rw [← natNormSet_eq]
  ext x
  constructor
  · rintro ⟨A, Φ, hΦ, rfl⟩
    have hb := bdd_of_schurMultiplier A Φ hΦ
    obtain ⟨Ψ, hΨ, hn⟩ := exists_schurMultiplier A hb
    have e : Φ = Ψ := ContinuousLinearMap.ext fun T => ext_entry fun x y => by rw [hΦ, hΨ]
    exact Exists.intro A (And.intro hb (by rw [e, hn, crnorm_eq_rnorm]))
  · rintro ⟨A, hb, rfl⟩
    obtain ⟨Φ, hΦ, hn⟩ := exists_schurMultiplier A hb
    exact ⟨A, Φ, hΦ, by rw [hn, crnorm_eq_rnorm]⟩

end SchurIdempotents
