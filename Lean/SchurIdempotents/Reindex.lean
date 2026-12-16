import SchurIdempotents.Witnesses
/-!
# Reindexing rows and columns

Lemma 3.1(a) and (e) of the article in one statement: if `A' i' j' = A (φ i') (ψ j')`
for arbitrary maps `φ`, `ψ`, then every Schur bound for `A` holds for `A'`. Injective maps give
restrictions; non-injective maps duplicate rows or columns. Applied in both directions, it shows
that removing twins does not change the norm.
-/
namespace SchurIdempotents
open Finset Matrix

variable {I I' J J' : Type*} [Fintype I] [Fintype I'] [Fintype J] [Fintype J']

lemma energy_nonneg (x : J → ℝ) : 0 ≤ energy x :=
  Finset.sum_nonneg fun _ _ => sq_nonneg _

/-- The fibres of `φ` partition the sum of squares. -/
lemma energy_fiberwise [DecidableEq I] (φ : I' → I) (v : I' → ℝ) :
    ∑ i, ∑ i' ∈ univ.filter (φ · = i), v i' ^ 2 = energy v :=
  Finset.sum_fiberwise univ φ (fun i' => v i' ^ 2)

/-- Combining each fibre with weights of total square at most one is a contraction. -/
lemma energy_combine_le [DecidableEq I] (φ : I' → I) (β v : I' → ℝ)
    (hβ : ∀ i, ∑ i' ∈ univ.filter (φ · = i), β i' ^ 2 ≤ 1) :
    energy (fun i => ∑ i' ∈ univ.filter (φ · = i), β i' * v i') ≤ energy v := by
  rw [← energy_fiberwise φ v, energy]
  refine Finset.sum_le_sum fun i _ => ?_
  calc (∑ i' ∈ univ.filter (φ · = i), β i' * v i') ^ 2
      ≤ (∑ i' ∈ univ.filter (φ · = i), β i' ^ 2) * ∑ i' ∈ univ.filter (φ · = i), v i' ^ 2 :=
        Finset.sum_mul_sq_le_sq_mul_sq _ _ _
    _ ≤ 1 * ∑ i' ∈ univ.filter (φ · = i), v i' ^ 2 :=
        mul_le_mul_of_nonneg_right (hβ i) (Finset.sum_nonneg fun _ _ => sq_nonneg _)
    _ = _ := one_mul _

omit [Fintype I] in
/-- Normalizing a vector on each fibre: weights with total square at most one whose
inner product with the vector on the fibre is the fibre norm. -/
lemma fibre_normalize [DecidableEq I] (φ : I' → I) (w : I' → ℝ) (i : I) :
    ∑ i' ∈ univ.filter (φ · = i),
        (w i' / Real.sqrt (∑ k ∈ univ.filter (φ · = i), w k ^ 2)) ^ 2 ≤ 1 ∧
    ∑ i' ∈ univ.filter (φ · = i),
        (w i' / Real.sqrt (∑ k ∈ univ.filter (φ · = i), w k ^ 2)) * w i'
      = Real.sqrt (∑ k ∈ univ.filter (φ · = i), w k ^ 2) := by
  set S := ∑ k ∈ univ.filter (φ · = i), w k ^ 2 with hSdef
  have hS : 0 ≤ S := Finset.sum_nonneg fun _ _ => sq_nonneg _
  have hn2 : Real.sqrt S ^ 2 = S := Real.sq_sqrt hS
  rcases eq_or_ne (Real.sqrt S) 0 with h0 | h0
  · simp [h0]
  · constructor
    · simp_rw [div_pow]
      rw [← Finset.sum_div, ← hSdef, hn2]
      exact div_self_le_one S
    · have : ∀ i' ∈ univ.filter (φ · = i), w i' / Real.sqrt S * w i' = w i' ^ 2 / Real.sqrt S :=
        fun _ _ => by ring
      rw [Finset.sum_congr rfl this, ← Finset.sum_div, ← hSdef]
      exact Real.div_sqrt

/-- Rows: `A' i' j = A (φ i') j` for an arbitrary map `φ`. -/
theorem SchurBound.reindex_rows [DecidableEq I] {A : I → J → Bool} {u : ℝ}
    (h : SchurBound A u) (φ : I' → I) : SchurBound (fun i' j => A (φ i') j) u := by
  intro T' K hT' x
  obtain ⟨w, hw⟩ : ∃ w : I' → ℝ, w = (fun i' j => if A (φ i') j then T' i' j else 0) *ᵥ x :=
    ⟨_, rfl⟩
  -- fibre norms and unit weights
  obtain ⟨n, hn⟩ : ∃ n : I → ℝ, n = fun i => Real.sqrt (∑ k ∈ univ.filter (φ · = i), w k ^ 2) :=
    ⟨_, rfl⟩
  obtain ⟨β, hβ⟩ : ∃ β : I' → ℝ, β = fun i' => w i' / n (φ i') := ⟨_, rfl⟩
  obtain ⟨T, hT⟩ : ∃ T : Matrix I J ℝ, T = fun i j => ∑ i' ∈ univ.filter (φ · = i), β i' * T' i' j :=
    ⟨_, rfl⟩
  have hβfib (i : I) : ∀ i' ∈ univ.filter (φ · = i), β i' = w i' / n i := fun i' hi' => by
    rw [hβ]; dsimp only; rw [(mem_filter.mp hi').2]
  have hnorm (i : I) := fibre_normalize φ w i
  have hunit (i : I) : ∑ i' ∈ univ.filter (φ · = i), β i' ^ 2 ≤ 1 := by
    rw [Finset.sum_congr rfl fun i' hi' => by rw [hβfib i i' hi'], hn]; exact (hnorm i).1
  have hpair (i : I) : ∑ i' ∈ univ.filter (φ · = i), β i' * w i' = n i := by
    rw [Finset.sum_congr rfl fun i' hi' => by rw [hβfib i i' hi'], hn]; exact (hnorm i).2
  -- (1) the masked combination sends `x` to the fibre norms
  have c1 (i : I) : ((fun i j => if A i j then T i j else 0) *ᵥ x) i = n i := by
    rw [← hpair i]
    have hj (j : J) : (if A i j then T i j else 0) * x j
        = ∑ i' ∈ univ.filter (φ · = i), β i' * ((if A (φ i') j then T' i' j else 0) * x j) := by
      have hφ : ∀ i' ∈ univ.filter (φ · = i), A (φ i') j = A i j :=
        fun i' hi' => by rw [(mem_filter.mp hi').2]
      rw [Finset.sum_congr rfl fun i' hi' => by rw [hφ i' hi']]
      by_cases hA : A i j
      · simp only [hA, ite_true, hT, Finset.sum_mul]
        exact Finset.sum_congr rfl fun _ _ => by ring
      · simp [hA]
    simp only [mulVec, dotProduct]
    rw [Finset.sum_congr rfl fun j _ => hj j, Finset.sum_comm, hw]
    exact Finset.sum_congr rfl fun i' _ => by
      simp only [mulVec, dotProduct]; rw [Finset.mul_sum]
  -- (2) `T` is a contraction composed with `T'`
  have c2 : OpBound T K := by
    intro y
    have hTy : T *ᵥ y = fun i => ∑ i' ∈ univ.filter (φ · = i), β i' * (T' *ᵥ y) i' := by
      funext i
      simp only [mulVec, dotProduct, hT, Finset.sum_mul, Finset.mul_sum]
      rw [Finset.sum_comm]
      exact Finset.sum_congr rfl fun _ _ => Finset.sum_congr rfl fun _ _ => by ring
    rw [hTy]
    exact (energy_combine_le φ β _ hunit).trans (hT' y)
  -- (3) both outputs have the same energy
  have c3 : energy ((fun i' j => if A (φ i') j then T' i' j else 0) *ᵥ x)
      = energy ((fun i j => if A i j then T i j else 0) *ᵥ x) := by
    rw [← hw, ← energy_fiberwise φ w]
    simp only [energy, c1, hn]
    exact Finset.sum_congr rfl fun i _ =>
      (Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)).symm
  rw [c3]
  exact h T K c2 x

/-- A negative operator bound forces an empty domain. -/
lemma OpBound.isEmpty_of_neg {T : Matrix I J ℝ} {K : ℝ} (h : OpBound T K) (hK : K < 0) :
    IsEmpty J := by
  by_contra hne
  obtain ⟨j⟩ := not_isEmpty_iff.mp hne
  classical
  have h1 := h (Pi.single j 1)
  have h2 : energy (Pi.single j (1 : ℝ) : J → ℝ) = 1 := by
    simp [energy, Pi.single_apply, Finset.sum_ite_eq']
  rw [h2] at h1
  linarith [energy_nonneg (T *ᵥ Pi.single j 1)]

/-- Columns: `A' i j' = A i (ψ j')` for an arbitrary map `ψ`. -/
theorem SchurBound.reindex_cols [DecidableEq J] {A : I → J → Bool} {u : ℝ}
    (h : SchurBound A u) (ψ : J' → J) : SchurBound (fun i j' => A i (ψ j')) u := by
  intro T' K hT' x'
  rcases lt_or_ge K 0 with hK | hK
  · have := hT'.isEmpty_of_neg hK
    simp [energy, mulVec, dotProduct]
  -- fibre norms of the input and the normalized input
  obtain ⟨ξ, hξ⟩ : ∃ ξ : J → ℝ, ξ = fun j => Real.sqrt (∑ k ∈ univ.filter (ψ · = j), x' k ^ 2) :=
    ⟨_, rfl⟩
  obtain ⟨β, hβ⟩ : ∃ β : J' → ℝ, β = fun j' => x' j' / ξ (ψ j') := ⟨_, rfl⟩
  obtain ⟨T, hT⟩ : ∃ T : Matrix I J ℝ, T = fun i j => ∑ j' ∈ univ.filter (ψ · = j), T' i j' * β j' :=
    ⟨_, rfl⟩
  have hβfib (j : J) : ∀ j' ∈ univ.filter (ψ · = j), β j' = x' j' / ξ j := fun j' hj' => by
    rw [hβ]; dsimp only; rw [(mem_filter.mp hj').2]
  have hnorm (j : J) := fibre_normalize ψ x' j
  have hunit (j : J) : ∑ j' ∈ univ.filter (ψ · = j), β j' ^ 2 ≤ 1 := by
    rw [Finset.sum_congr rfl fun j' hj' => by rw [hβfib j j' hj'], hξ]; exact (hnorm j).1
  -- β j' * ξ (ψ j') recovers x'
  have hrec (j' : J') : β j' * ξ (ψ j') = x' j' := by
    rcases eq_or_ne (ξ (ψ j')) 0 with h0 | h0
    · have hS : ∑ k ∈ univ.filter (ψ · = ψ j'), x' k ^ 2 = 0 := by
        have := congrFun hξ (ψ j'); rw [h0] at this
        exact (Real.sqrt_eq_zero (Finset.sum_nonneg fun _ _ => sq_nonneg _)).mp this.symm
      have hx : x' j' ^ 2 = 0 := (Finset.sum_eq_zero_iff_of_nonneg
        (fun _ _ => sq_nonneg _)).mp hS j' (by simp)
      rw [h0, mul_zero, pow_eq_zero_iff (by norm_num) |>.mp hx]
    · rw [hβ]; dsimp only; field_simp
  -- (1) same output
  have c1 : (fun i j => if A i j then T i j else 0) *ᵥ ξ
      = (fun i j' => if A i (ψ j') then T' i j' else 0) *ᵥ x' := by
    funext i
    simp only [mulVec, dotProduct, hT]
    rw [← Finset.sum_fiberwise univ ψ (fun j' => (if A i (ψ j') then T' i j' else 0) * x' j')]
    refine Finset.sum_congr rfl fun j _ => ?_
    have hR : ∑ j' ∈ univ.filter (ψ · = j), (if A i (ψ j') then T' i j' else 0) * x' j'
        = ∑ j' ∈ univ.filter (ψ · = j), (if A i j then T' i j' * x' j' else 0) :=
      Finset.sum_congr rfl fun j' hj' => by rw [(mem_filter.mp hj').2]; split_ifs <;> ring
    rw [hR]
    by_cases hA : A i j
    · simp only [hA, ite_true, Finset.sum_mul]
      refine Finset.sum_congr rfl fun j' hj' => ?_
      rw [mul_assoc, ← (mem_filter.mp hj').2, hrec]
    · simp [hA]
  -- (2) same input energy
  have c2 : energy ξ = energy x' := by
    rw [← energy_fiberwise ψ x']
    simp only [energy, hξ]
    exact Finset.sum_congr rfl fun j _ => Real.sq_sqrt (Finset.sum_nonneg fun _ _ => sq_nonneg _)
  -- (3) `T` is `T'` after a contraction of the input
  have c3 : OpBound T K := by
    intro y
    obtain ⟨z, hz⟩ : ∃ z : J' → ℝ, z = fun j' => β j' * y (ψ j') := ⟨_, rfl⟩
    have hTy : T *ᵥ y = T' *ᵥ z := by
      funext i
      simp only [mulVec, dotProduct, hT, hz, Finset.sum_mul]
      rw [← Finset.sum_fiberwise univ ψ (fun j' => T' i j' * (β j' * y (ψ j')))]
      refine Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun j' hj' => ?_
      rw [(mem_filter.mp hj').2]; ring
    have hzE : energy z ≤ energy y := by
      rw [← energy_fiberwise ψ z, energy]
      refine Finset.sum_le_sum fun j _ => ?_
      have : ∀ j' ∈ univ.filter (ψ · = j), z j' ^ 2 = β j' ^ 2 * y j ^ 2 := fun j' hj' => by
        rw [hz]; dsimp only; rw [(mem_filter.mp hj').2]; ring
      rw [Finset.sum_congr rfl this, ← Finset.sum_mul]
      exact (mul_le_of_le_one_left (sq_nonneg _) (hunit j))
    rw [hTy]
    exact (hT' z).trans (mul_le_mul_of_nonneg_left hzE hK)
  rw [← c1, ← c2]
  exact h T K c3 ξ

/-- Reindexing both sides by arbitrary maps. -/
theorem SchurBound.reindex [DecidableEq I] [DecidableEq J] {A : I → J → Bool} {u : ℝ}
    (h : SchurBound A u) (φ : I' → I) (ψ : J' → J) :
    SchurBound (fun i' j' => A (φ i') (ψ j')) u :=
  (h.reindex_rows φ).reindex_cols ψ

/-- Twin invariance: if `A` and `B` factor through each other by reindexing, they satisfy
the same Schur bounds. Taking `B` to be the restriction of `A` to one representative row and
column of each twin class gives Lemma 3.1(e). -/
theorem schurBound_iff_of_factor [DecidableEq I] [DecidableEq J] [DecidableEq I']
    [DecidableEq J'] {A : I → J → Bool} {B : I' → J' → Bool} {u : ℝ}
    (φ : I → I') (ψ : J → J') (σ : I' → I) (τ : J' → J)
    (hA : ∀ i j, A i j = B (φ i) (ψ j)) (hB : ∀ a b, B a b = A (σ a) (τ b)) :
    SchurBound A u ↔ SchurBound B u := by
  constructor
  · intro h
    have := h.reindex σ τ
    simpa only [← hB] using this
  · intro h
    have := h.reindex φ ψ
    simpa only [← hA] using this

/-- An operator bound passes to the transpose. -/
lemma OpBound.transpose {M : Matrix I J ℝ} {L : ℝ} (h : OpBound M L) (hL : 0 ≤ L) :
    OpBound Mᵀ L := by
  intro y
  set t := Mᵀ *ᵥ y with ht
  have hdot : energy t = ∑ i, y i * (M *ᵥ t) i := by
    have e1 : energy t = t ⬝ᵥ t := by simp [energy, dotProduct, sq]
    have e2 : t ⬝ᵥ t = y ⬝ᵥ (M *ᵥ t) := by
      rw [Matrix.dotProduct_mulVec, ht, Matrix.vecMul_transpose, dotProduct_comm]
    rw [e1, e2]; rfl
  have hcs : energy t ^ 2 ≤ energy y * energy (M *ᵥ t) := by
    rw [hdot]; exact Finset.sum_mul_sq_le_sq_mul_sq _ _ _
  have hy := energy_nonneg y
  have ht0 := energy_nonneg t
  have h2 : energy t ^ 2 ≤ energy y * (L * energy t) :=
    hcs.trans (mul_le_mul_of_nonneg_left (h t) hy)
  rcases eq_or_lt_of_le ht0 with h0 | hpos
  · rw [← h0]; exact mul_nonneg hL hy
  · nlinarith

/-- Lemma 3.1(c): transposing a mask preserves its Schur bounds (for `0 ≤ u`). -/
theorem SchurBound.transpose {A : I → J → Bool} {u : ℝ} (h : SchurBound A u) (hu : 0 ≤ u) :
    SchurBound (fun j i => A i j) u := by
  intro T K hT x
  rcases lt_or_ge K 0 with hK | hK
  · have := hT.isEmpty_of_neg hK
    simp [energy, mulVec, dotProduct]
  have h1 := (h Tᵀ K (hT.transpose hK)).transpose (mul_nonneg hu hK) x
  convert h1 using 3
  rfl

end SchurIdempotents
