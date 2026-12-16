import SchurIdempotents.Corollary
/-!
# Real and complex scalars give the same norm (Lemma 3.1(f))

Levene's `𝒩` is defined over the complex field. The rest of the project works over `ℝ`. Here the
two are identified, without trace norms.

*Complex bounds give real ones*: a real contraction and a real vector are complex ones with the same
norms. *Real bounds give complex ones*: write a complex vector `x` as the real vector `(Re x, Im x)`
on `J × Bool`, and a complex matrix `T` as the real block matrix `[[Re T, -Im T], [Im T, Re T]]`.
This realification preserves the norms of vectors and the bound of `T`. It carries `A ∘ T` to
`A' ∘ T_ℝ`, where `A'((i, b), (j, c)) = A i j` duplicates every row and column of `A`. Duplication
does not change the real norm (Lemma 3.1(e)).
-/
namespace SchurIdempotents
open Finset Matrix Complex

/-- Squared Euclidean norm of a complex vector. -/
def cenergy {J : Type*} [Fintype J] (x : J → ℂ) : ℝ := ∑ j, Complex.normSq (x j)

/-- Squared complex operator-norm bound. -/
def COpBound {I J : Type*} [Fintype I] [Fintype J] (T : Matrix I J ℂ) (K : ℝ) :=
  ∀ x, cenergy (T *ᵥ x) ≤ K * cenergy x

/-- A squared complex Schur norm bound. -/
def CSchurBound {I J : Type*} [Fintype I] [Fintype J] (A : I → J → Bool) (u : ℝ) :=
  ∀ T : Matrix I J ℂ, ∀ K : ℝ, COpBound T K → COpBound (fun i j => if A i j then T i j else 0) (u * K)

/-- Complex bounds on all finite restrictions. -/
def CRectBound {X Y : Type*} (A : X → Y → Bool) (u : ℝ) :=
  ∀ {I J : Type} [Fintype I] [Fintype J] (r : I → X) (c : J → Y),
    Function.Injective r → Function.Injective c → CSchurBound (fun i j => A (r i) (c j)) u

/-- The complex norm of a mask on arbitrary index sets. -/
noncomputable def crnorm {X Y : Type} (A : X → Y → Bool) : ℝ :=
  sInf {t : ℝ | 0 ≤ t ∧ CRectBound A (t ^ 2)}

section Realify
variable {I J : Type} [Fintype I] [Fintype J]

/-- A complex vector as a real vector on `J × Bool`. -/
def re2 (x : J → ℂ) : J × Bool → ℝ := fun p => if p.2 then (x p.1).im else (x p.1).re

/-- A real vector on `J × Bool` as a complex vector. -/
def cx (y : J × Bool → ℝ) : J → ℂ := fun j => ⟨y (j, false), y (j, true)⟩

omit [Fintype J] in
lemma re2_cx (y : J × Bool → ℝ) : re2 (cx y) = y := by
  funext ⟨j, b⟩; cases b <;> rfl

lemma energy_re2 (x : J → ℂ) : energy (re2 x) = cenergy x := by
  simp only [energy, cenergy, Fintype.sum_prod_type, Fintype.sum_bool, re2, Complex.normSq_apply]
  refine Finset.sum_congr rfl fun j _ => ?_
  simp; ring

/-- The real block matrix of a complex matrix. -/
def realify (T : Matrix I J ℂ) : Matrix (I × Bool) (J × Bool) ℝ := fun p q =>
  match p.2, q.2 with
  | false, false => (T p.1 q.1).re
  | false, true => -(T p.1 q.1).im
  | true, false => (T p.1 q.1).im
  | true, true => (T p.1 q.1).re

omit [Fintype I] in
lemma realify_mulVec (T : Matrix I J ℂ) (x : J → ℂ) :
    realify T *ᵥ re2 x = re2 (T *ᵥ x) := by
  funext ⟨i, b⟩
  cases b <;>
    simp only [realify, re2, mulVec, dotProduct, Fintype.sum_prod_type, Fintype.sum_bool,
      Complex.re_sum, Complex.im_sum, Complex.mul_re, Complex.mul_im,
      Bool.false_eq_true, ite_false, ite_true]
  exact Finset.sum_congr rfl fun j _ => by ring

lemma realify_opBound {T : Matrix I J ℂ} {K : ℝ} (h : COpBound T K) : OpBound (realify T) K := by
  intro y
  rw [← re2_cx y, realify_mulVec, energy_re2, energy_re2]
  exact h _

omit [Fintype I] [Fintype J] in
lemma realify_mask (A : I → J → Bool) (T : Matrix I J ℂ) :
    realify (fun i j => if A i j then T i j else 0)
      = fun p q => if A p.1 q.1 then realify T p q else 0 := by
  funext ⟨i, b⟩ ⟨j, c⟩
  cases b <;> cases c <;> by_cases h : A i j <;> simp [realify, h]

/-- Real bounds give complex bounds. -/
theorem SchurBound.complex [DecidableEq I] [DecidableEq J] {A : I → J → Bool} {u : ℝ}
    (h : SchurBound A u) : CSchurBound A u := by
  intro T K hT x
  have h' := h.reindex (fun p : I × Bool => p.1) (fun q : J × Bool => q.1)
  have := h' (realify T) K (realify_opBound hT) (re2 x)
  have e := realify_mulVec (fun i j => if A i j then T i j else 0) x
  rw [realify_mask] at e
  rw [← energy_re2, ← energy_re2, ← e]
  exact this

/-- The complexification of a real matrix. -/
def cplx (T : Matrix I J ℝ) : Matrix I J ℂ := fun i j => (T i j : ℂ)

omit [Fintype I] in
lemma cplx_mulVec_re (T : Matrix I J ℝ) (z : J → ℂ) (i : I) :
    (cplx T *ᵥ z) i = ⟨(T *ᵥ fun j => (z j).re) i, (T *ᵥ fun j => (z j).im) i⟩ := by
  apply Complex.ext <;>
    simp [cplx, mulVec, dotProduct, Complex.re_sum, Complex.im_sum, Complex.mul_re, Complex.mul_im]

lemma cenergy_cplx (T : Matrix I J ℝ) (z : J → ℂ) :
    cenergy (cplx T *ᵥ z) = energy (T *ᵥ fun j => (z j).re) + energy (T *ᵥ fun j => (z j).im) := by
  simp only [cenergy, energy, cplx_mulVec_re, Complex.normSq_mk, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

lemma cenergy_split (z : J → ℂ) :
    cenergy z = energy (fun j => (z j).re) + energy (fun j => (z j).im) := by
  simp only [cenergy, energy, Complex.normSq_apply, ← Finset.sum_add_distrib]
  exact Finset.sum_congr rfl fun i _ => by ring

lemma cplx_opBound {T : Matrix I J ℝ} {K : ℝ} (h : OpBound T K) : COpBound (cplx T) K := by
  intro z
  rw [cenergy_cplx, cenergy_split]
  have := h (fun j => (z j).re); have := h (fun j => (z j).im)
  linarith

/-- Complex bounds give real bounds. -/
theorem CSchurBound.real {A : I → J → Bool} {u : ℝ} (h : CSchurBound A u) : SchurBound A u := by
  intro T K hT x
  have hc := h (cplx T) K (cplx_opBound hT) (fun j => (x j : ℂ))
  have hmask : (fun i j => if A i j then cplx T i j else 0)
      = cplx (fun i j => if A i j then T i j else 0) := by
    funext i j; by_cases hA : A i j <;> simp [cplx, hA]
  rw [hmask] at hc
  rw [cenergy_cplx (fun i j => if A i j then T i j else 0) (fun j => (x j : ℂ)),
    cenergy_split (fun j => (x j : ℂ))] at hc
  have e1 : (fun j => ((x j : ℂ)).re) = x := by funext j; simp
  have e2 : (fun j => ((x j : ℂ)).im) = 0 := by funext j; simp
  have e0 : energy (0 : J → ℝ) = 0 := by simp [energy]
  have e0' : energy (0 : I → ℝ) = 0 := by simp [energy]
  rw [e1, e2] at hc
  set S : Matrix I J ℝ := fun i j => if A i j then T i j else 0 with hS
  rw [Matrix.mulVec_zero, e0, e0', add_zero, add_zero] at hc
  exact hc

theorem schurBound_iff_complex [DecidableEq I] [DecidableEq J] (A : I → J → Bool) (u : ℝ) :
    SchurBound A u ↔ CSchurBound A u := ⟨SchurBound.complex, CSchurBound.real⟩

end Realify

theorem rectBound_iff_complex {X Y : Type*} (A : X → Y → Bool) (u : ℝ) :
    RectBound A u ↔ CRectBound A u := by
  classical
  exact ⟨fun h I J _ _ r c hr hc => (h r c hr hc).complex,
    fun h I J _ _ r c hr hc => (h r c hr hc).real⟩

/-- **Lemma 3.1(f).** The complex and real norms of a mask agree. -/
theorem crnorm_eq_rnorm {X Y : Type} (A : X → Y → Bool) : crnorm A = rnorm A := by
  unfold crnorm rnorm
  congr 1
  ext t
  simp only [Set.mem_ofPred_eq, rectBound_iff_complex]

/-- Levene's set `𝒩`, with complex scalars. -/
def cnormSet : Set ℝ :=
  {x | ∃ (X Y : Type) (A : X → Y → Bool), (∃ t, 0 ≤ t ∧ CRectBound A (t ^ 2)) ∧ crnorm A = x}

theorem cnormSet_eq : cnormSet = normSet := by
  ext x
  simp only [cnormSet, normSet, Set.mem_ofPred_eq, crnorm_eq_rnorm, ← rectBound_iff_complex]

/-- **Finiteness below `4/π`, complex scalars.** -/
theorem finite_below_complex {M : ℝ} (hM : M < 4 / Real.pi) :
    Set.Finite {x : ℝ | ∃ (X Y : Type) (A : X → Y → Bool),
      (∃ t, 0 ≤ t ∧ CRectBound A (t ^ 2)) ∧ crnorm A = x ∧ x ≤ M} := by
  convert finite_below hM using 3 with x
  simp only [crnorm_eq_rnorm, ← rectBound_iff_complex]

/-- **Theorem C(ii), complex scalars.** -/
theorem least_accumulation_complex :
    AccPt (4 / Real.pi) (Filter.principal cnormSet) ∧
      ∀ x < 4 / Real.pi, ¬ AccPt x (Filter.principal cnormSet) := by
  rw [cnormSet_eq]; exact least_accumulation

end SchurIdempotents
