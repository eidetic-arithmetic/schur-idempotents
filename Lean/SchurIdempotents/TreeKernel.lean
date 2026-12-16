import SchurIdempotents.Closed
/-!
# A factorization for masks of oriented trees

`p` sends a vertex to its parent. A row `x` and a column `y` are joined when one is the parent of
the other. The vectors `zvec u = δ_u - N⁻¹ ∑ δ_w`, with the sum over the `N` siblings `w` of `u`,
are orthogonal along the ancestors of a vertex, and the mask is a combination of their inner
products. Any factorization `P Qᵀ` of the coefficient matrix bounds the Schur norm.
-/
namespace SchurIdempotents
open Finset Matrix

section Kernel
variable {V : Type} [Fintype V] [DecidableEq V] (p : V → V)

/-- The number of siblings of `u`, including `u`. -/
def sibs (u : V) : ℕ := (univ.filter fun w => p w = p u).card

lemma sibs_pos (u : V) : 0 < sibs p u := card_pos.mpr ⟨u, by simp⟩

/-- The point mass at `u` minus the uniform mass on its siblings. -/
noncomputable def zvec (u w : V) : ℝ :=
  (if w = u then 1 else 0) - if p w = p u then (sibs p u : ℝ)⁻¹ else 0

lemma zvec_inner (u v : V) : ∑ w, zvec p u w * zvec p v w =
    (if u = v then 1 else 0) - if p u = p v then (sibs p u : ℝ)⁻¹ else 0 := by
  have e : ∀ w, zvec p u w * zvec p v w =
      (if w = u then (if w = v then (1 : ℝ) else 0) else 0)
      - (if w = u then (if p w = p v then (sibs p v : ℝ)⁻¹ else 0) else 0)
      - (if w = v then (if p w = p u then (sibs p u : ℝ)⁻¹ else 0) else 0)
      + (if p w = p u then (if p w = p v then (sibs p u : ℝ)⁻¹ * (sibs p v : ℝ)⁻¹ else 0) else 0) := by
    intro w
    simp only [zvec]
    split_ifs <;> ring
  simp only [e, sum_add_distrib, sum_sub_distrib, sum_ite_eq', mem_univ, ite_true]
  by_cases h : p u = p v
  · have hs : sibs p u = sibs p v := by simp only [sibs, h]
    have h0 : (sibs p v : ℝ) ≠ 0 := by exact_mod_cast (sibs_pos p v).ne'
    have e2 : (∑ w, if p w = p u then (if p w = p v then (sibs p u : ℝ)⁻¹ * (sibs p v : ℝ)⁻¹ else 0)
        else 0) = (sibs p v : ℝ)⁻¹ := by
      rw [hs]
      have : ∀ w, (if p w = p u then (if p w = p v then (sibs p v : ℝ)⁻¹ * (sibs p v : ℝ)⁻¹ else 0)
          else 0) = if p w = p v then (sibs p v : ℝ)⁻¹ * (sibs p v : ℝ)⁻¹ else 0 := by
        intro w; rw [h]; split_ifs <;> rfl
      simp only [this]
      rw [← sum_filter, sum_const, nsmul_eq_mul]
      change (sibs p v : ℝ) * _ = _
      field_simp
    rw [e2]
    simp only [h, hs, ite_true]
    ring
  · have e2 : (∑ w, if p w = p u then (if p w = p v then (sibs p u : ℝ)⁻¹ * (sibs p v : ℝ)⁻¹ else 0)
        else 0) = 0 := by
      refine sum_eq_zero fun w _ => ?_
      split_ifs with h1 h2
      · exact absurd (h1.symm.trans h2) h
      · rfl
      · rfl
    rw [e2]
    simp [h, Ne.symm h]

/-- Partial products. -/
noncomputable def pprod (g : ℕ → ℝ) (i : ℕ) : ℝ := ∏ l ∈ range i, g l

/-- The coefficient matrix. -/
noncomputable def coefM (g g' : ℕ → ℝ) (i j : ℕ) : ℝ :=
  if j = i + 1 then pprod g i else if i = j + 1 then pprod g' j else 0

variable {p}

/-- Vectors along the ancestors of a vertex are orthogonal. -/
lemma ray_norm {κ : Type} [Fintype κ] {x : V} {n : ℕ} {g : ℕ → ℝ}
    (hg : ∀ i ≤ n, (sibs p (p^[i] x) : ℝ)⁻¹ = g i)
    (hne : ∀ i j, i < j → j ≤ n + 1 → p^[i] x ≠ p^[j] x) (P : ℕ → κ → ℝ) :
    ∑ kw : κ × V, (∑ i ∈ range (n + 1), P i kw.1 * zvec p (p^[i] x) kw.2) ^ 2
      = ∑ i ∈ range (n + 1), (1 - g i) * ∑ k, P i k ^ 2 := by
  have hin : ∀ i ≤ n, ∀ j ≤ n, ∑ w, zvec p (p^[i] x) w * zvec p (p^[j] x) w
      = if i = j then 1 - g i else 0 := by
    intro i hi j hj
    rw [zvec_inner]
    by_cases hij : i = j
    · subst hij; simp [hg i hi]
    · have h1 : p^[i] x ≠ p^[j] x := by
        rcases lt_or_gt_of_ne hij with h | h
        · exact hne i j h (by omega)
        · exact (hne j i h (by omega)).symm
      have h2 : p (p^[i] x) ≠ p (p^[j] x) := by
        rw [← Function.iterate_succ_apply' p, ← Function.iterate_succ_apply' p]
        rcases lt_or_gt_of_ne hij with h | h
        · exact hne (i + 1) (j + 1) (by omega) (by omega)
        · exact (hne (j + 1) (i + 1) (by omega) (by omega)).symm
      simp [hij, h1, h2]
  rw [Fintype.sum_prod_type]
  have e1 : ∀ k : κ, ∑ w, (∑ i ∈ range (n + 1), P i k * zvec p (p^[i] x) w) ^ 2
      = ∑ i ∈ range (n + 1), (1 - g i) * P i k ^ 2 := by
    intro k
    have e2 : ∀ w, (∑ i ∈ range (n + 1), P i k * zvec p (p^[i] x) w) ^ 2
        = ∑ i ∈ range (n + 1), ∑ j ∈ range (n + 1),
          P i k * P j k * (zvec p (p^[i] x) w * zvec p (p^[j] x) w) := by
      intro w
      rw [sq, sum_mul_sum]
      exact sum_congr rfl fun i _ => sum_congr rfl fun j _ => by ring
    simp only [e2]
    rw [sum_comm]
    refine sum_congr rfl fun i hi => ?_
    rw [sum_comm]
    simp only [← mul_sum]
    have hi' : i ≤ n := by simpa [Nat.lt_succ_iff] using hi
    rw [sum_eq_single i]
    · rw [hin i hi' i hi']; simp; ring
    · intro j hj hji
      rw [hin i hi' j (by simpa [Nat.lt_succ_iff] using hj)]; simp [Ne.symm hji]
    · intro h; exact absurd hi h
  simp only [e1]
  rw [sum_comm]
  exact sum_congr rfl fun i _ => by rw [mul_sum]

/-- **The tree factorization.** -/
theorem tree_bound {I J κ : Type} [Fintype I] [Fintype J] [Fintype κ] {A : I → J → Bool}
    (r : I → V) (c : J → V) {n : ℕ} {g g' : ℕ → ℝ}
    (hA : ∀ x y, (if A x y then (1 : ℝ) else 0)
      = (if r x = p (c y) then 1 else 0) + if p (r x) = c y then 1 else 0)
    (hg : ∀ x, ∀ i ≤ n, (sibs p (p^[i] (r x)) : ℝ)⁻¹ = g i)
    (hg' : ∀ y, ∀ i ≤ n, (sibs p (p^[i] (c y)) : ℝ)⁻¹ = g' i)
    (hr : ∀ x i j, i < j → j ≤ n + 1 → p^[i] (r x) ≠ p^[j] (r x))
    (hc : ∀ y i j, i < j → j ≤ n + 1 → p^[i] (c y) ≠ p^[j] (c y))
    (h0 : 0 ≤ pprod g n) (h0' : 0 ≤ pprod g' n)
    (P Q : ℕ → κ → ℝ)
    (hPQ : ∀ i ≤ n, ∀ j ≤ n, ∑ k, P i k * Q j k = coefM g g' i j) {u v : ℝ}
    (hu : (∑ i ∈ range (n + 1), (1 - g i) * ∑ k, P i k ^ 2) + pprod g n + pprod g' n ≤ u)
    (hv : (∑ j ∈ range (n + 1), (1 - g' j) * ∑ k, Q j k ^ 2) + pprod g n + pprod g' n ≤ v)
    (hu0 : 0 ≤ u) : SchurBound A (u * v) := by
  classical
  let Z : I → (κ × V) ⊕ (V ⊕ V) → ℝ := fun x => Sum.elim
    (fun kw => ∑ i ∈ range (n + 1), P i kw.1 * zvec p (p^[i] (r x)) kw.2)
    (Sum.elim (fun w => if w = p^[n] (r x) then √(pprod g n) else 0)
      fun w => if w = p^[n + 1] (r x) then √(pprod g' n) else 0)
  let W : J → (κ × V) ⊕ (V ⊕ V) → ℝ := fun y => Sum.elim
    (fun kw => ∑ j ∈ range (n + 1), Q j kw.1 * zvec p (p^[j] (c y)) kw.2)
    (Sum.elim (fun w => if w = p^[n + 1] (c y) then √(pprod g n) else 0)
      fun w => if w = p^[n] (c y) then √(pprod g' n) else 0)
  refine SchurBound.of_factorization Z W hu0 (fun x => ?_) (fun y => ?_) fun x y => ?_
  · rw [Fintype.sum_sum_type, Fintype.sum_sum_type]
    simp only [Z, Sum.elim_inl, Sum.elim_inr, ite_pow, zero_pow two_ne_zero, Real.sq_sqrt h0,
      Real.sq_sqrt h0', sum_ite_eq', mem_univ, ite_true]
    rw [ray_norm (hg x) (hr x) P]
    linarith
  · rw [Fintype.sum_sum_type, Fintype.sum_sum_type]
    simp only [W, Sum.elim_inl, Sum.elim_inr, ite_pow, zero_pow two_ne_zero, Real.sq_sqrt h0,
      Real.sq_sqrt h0', sum_ite_eq', mem_univ, ite_true]
    rw [ray_norm (hg' y) (hc y) Q]
    linarith
  · rw [Fintype.sum_sum_type, Fintype.sum_sum_type]
    simp only [Z, W, Sum.elim_inl, Sum.elim_inr]
    -- the main block
    have e1 : ∑ kw : κ × V, (∑ i ∈ range (n + 1), P i kw.1 * zvec p (p^[i] (r x)) kw.2)
        * (∑ j ∈ range (n + 1), Q j kw.1 * zvec p (p^[j] (c y)) kw.2)
        = ∑ i ∈ range (n + 1), ∑ j ∈ range (n + 1), coefM g g' i j *
          ∑ w, zvec p (p^[i] (r x)) w * zvec p (p^[j] (c y)) w := by
      have e2 : ∀ i ∈ range (n + 1), ∀ j ∈ range (n + 1), coefM g g' i j *
          (∑ w, zvec p (p^[i] (r x)) w * zvec p (p^[j] (c y)) w)
          = ∑ kw : κ × V, (P i kw.1 * zvec p (p^[i] (r x)) kw.2)
            * (Q j kw.1 * zvec p (p^[j] (c y)) kw.2) := by
        intro i hi j hj
        rw [← hPQ i (by simpa [Nat.lt_succ_iff] using hi) j (by simpa [Nat.lt_succ_iff] using hj),
          Fintype.sum_prod_type, sum_mul_sum]
        exact sum_congr rfl fun k _ => sum_congr rfl fun w _ => by ring
      rw [sum_congr rfl fun i hi => sum_congr rfl fun j hj => e2 i hi j hj]
      simp only [sum_mul_sum]
      rw [sum_comm]
      exact sum_congr rfl fun i _ => sum_comm
    have e3 : ∀ a b : V, ∀ t : ℝ, 0 ≤ t → ∑ w, (if w = a then √t else 0) * (if w = b then √t else 0)
        = t * if a = b then 1 else 0 := by
      intro a b t ht
      have : ∀ w, (if w = a then √t else 0) * (if w = b then √t else 0)
          = if w = a then (if a = b then t else 0) else 0 := by
        intro w
        by_cases h1 : w = a
        · subst h1
          by_cases h2 : w = b
          · simp [h2, Real.mul_self_sqrt ht]
          · simp [h2]
        · simp [h1]
      simp [this]
    rw [e1, e3 _ _ _ h0, e3 _ _ _ h0', hA]
    -- the double sum has two diagonals, and both telescope
    set S : ℕ → ℕ → ℝ := fun i j => ∑ w, zvec p (p^[i] (r x)) w * zvec p (p^[j] (c y)) w with hS
    have e4 : ∑ i ∈ range (n + 1), ∑ j ∈ range (n + 1), coefM g g' i j * S i j
        = (∑ i ∈ range n, pprod g i * S i (i + 1)) + ∑ j ∈ range n, pprod g' j * S (j + 1) j := by
      have e5 : ∀ i j, coefM g g' i j * S i j = (if j = i + 1 then pprod g i * S i (i + 1) else 0)
          + if i = j + 1 then pprod g' j * S (j + 1) j else 0 := by
        intro i j
        simp only [coefM]
        split_ifs with h1 h2 h2
        · omega
        · subst h1; ring
        · subst h2; ring
        · ring
      simp only [e5, sum_add_distrib]
      congr 1
      · rw [sum_range_succ]
        have : ∑ j ∈ range (n + 1), (if j = n + 1 then pprod g n * S n (n + 1) else 0) = 0 :=
          sum_eq_zero fun j hj => ite_eq_right (by have := mem_range.mp hj; omega)
        rw [this, add_zero]
        refine sum_congr rfl fun i hi => ?_
        rw [sum_ite_eq', ite_eq_left (by have := mem_range.mp hi; simp; omega)]
      · rw [sum_comm, sum_range_succ]
        have : ∑ i ∈ range (n + 1), (if i = n + 1 then pprod g' n * S (n + 1) n else 0) = 0 :=
          sum_eq_zero fun j hj => ite_eq_right (by have := mem_range.mp hj; omega)
        rw [this, add_zero]
        refine sum_congr rfl fun i hi => ?_
        rw [sum_ite_eq', ite_eq_left (by have := mem_range.mp hi; simp; omega)]
    have e6 : ∑ i ∈ range n, pprod g i * S i (i + 1)
        = (if r x = p (c y) then 1 else 0)
          - pprod g n * if p^[n] (r x) = p^[n + 1] (c y) then 1 else 0 := by
      have : ∀ i ∈ range n, pprod g i * S i (i + 1)
          = pprod g i * (if p^[i] (r x) = p^[i + 1] (c y) then (1 : ℝ) else 0)
            - pprod g (i + 1) * (if p^[i + 1] (r x) = p^[i + 1 + 1] (c y) then 1 else 0) := by
        intro i hi
        simp only [hS, zvec_inner, ← Function.iterate_succ_apply' p,
          hg x i (by have := mem_range.mp hi; omega), pprod, prod_range_succ]
        split_ifs <;> ring
      rw [sum_congr rfl this, sum_range_sub']
      simp [pprod]
    have e7 : ∑ j ∈ range n, pprod g' j * S (j + 1) j
        = (if p (r x) = c y then 1 else 0)
          - pprod g' n * if p^[n + 1] (r x) = p^[n] (c y) then 1 else 0 := by
      have : ∀ j ∈ range n, pprod g' j * S (j + 1) j
          = pprod g' j * (if p^[j + 1] (r x) = p^[j] (c y) then (1 : ℝ) else 0)
            - pprod g' (j + 1) * (if p^[j + 1 + 1] (r x) = p^[j + 1] (c y) then 1 else 0) := by
        intro j hj
        have hsym : S (j + 1) j = ∑ w, zvec p (p^[j] (c y)) w * zvec p (p^[j + 1] (r x)) w :=
          sum_congr rfl fun w _ => mul_comm _ _
        rw [hsym]
        simp only [zvec_inner, ← Function.iterate_succ_apply' p,
          hg' y j (by have := mem_range.mp hj; omega), pprod, prod_range_succ,
          eq_comm (a := p^[j] (c y)), eq_comm (a := p^[j.succ] (c y))]
        split_ifs <;> ring
      rw [sum_congr rfl this, sum_range_sub']
      simp [pprod]
    rw [e4, e6, e7]
    ring

end Kernel

end SchurIdempotents
