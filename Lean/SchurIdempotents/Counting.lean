import SchurIdempotents.Finiteness
import SchurIdempotents.PathSharp
/-!
# Counting the norms below `4/π`

Put `δ = 4/π - max M 0` and let `n ≥ 1` with `n² > 8/δ`. The sharp path bound
`‖P_n‖ ≥ 4/π - π/(n+1)²` shows that `P_n` has norm above `M`. Every norm at most `M` is then `0` or
the norm of one of the square masks of size at most `∑_{k < 2n-1} (2^140)^k`. Hence there are at
most `1 + 2^(140(2n-1)) · 2^(2^(280(2n-1)))` such norms: doubly exponential in `δ^(-1/2)`.

The key step is that a norm determined by a finite family is the largest norm in the family.
-/
namespace SchurIdempotents
open Finset

/-- The norm of a square finite mask. -/
noncomputable def fnorm (B : Σ a : ℕ, Fin a → Fin a → Bool) : ℝ :=
  sInf {t : ℝ | 0 ≤ t ∧ SchurBound B.2 (t ^ 2)}

section fnorm
variable (B : Σ a : ℕ, Fin a → Fin a → Bool)

lemma fnorm_set_nonempty : {t : ℝ | 0 ≤ t ∧ SchurBound B.2 (t ^ 2)}.Nonempty := by
  refine ⟨Real.sqrt (Fintype.card (Fin B.1)), Real.sqrt_nonneg _, ?_⟩
  rw [Real.sq_sqrt (Nat.cast_nonneg _)]
  exact SchurBound.of_fintype _

lemma fnorm_nonneg : 0 ≤ fnorm B := le_csInf (fnorm_set_nonempty B) fun _ h => h.1

lemma fnorm_le {t : ℝ} (ht : 0 ≤ t) (h : SchurBound B.2 (t ^ 2)) : fnorm B ≤ t :=
  csInf_le ⟨0, fun _ h => h.1⟩ ⟨ht, h⟩

lemma schurBound_of_fnorm_lt {t : ℝ} (h : fnorm B < t) : SchurBound B.2 (t ^ 2) := by
  obtain ⟨s, ⟨hs, hBs⟩, hst⟩ := exists_lt_of_csInf_lt (fnorm_set_nonempty B) h
  exact hBs.mono (pow_le_pow_left₀ hs hst.le 2)

end fnorm

/-- A mask whose nonnegative bounds are those of a finite family `S` has norm `0` (if `S` is empty)
or the largest norm in `S`. -/
theorem rnorm_mem_of_core {X Y : Type} (A : X → Y → Bool)
    (S : Finset (Σ a : ℕ, Fin a → Fin a → Bool))
    (hiff : ∀ v : ℝ, 0 ≤ v → (RectBound A v ↔ ∀ B ∈ S, SchurBound B.2 v)) :
    rnorm A ∈ insert (0 : ℝ) (S.image fnorm) := by
  classical
  have key : ∀ t : ℝ, 0 ≤ t → (RectBound A (t ^ 2) ↔ ∀ B ∈ S, SchurBound B.2 (t ^ 2)) :=
    fun t _ => hiff _ (sq_nonneg t)
  rcases S.eq_empty_or_nonempty with rfl | hS
  · refine mem_insert.mpr (Or.inl ?_)
    refine IsLeast.csInf_eq ⟨⟨le_rfl, (key 0 le_rfl).mpr (by simp)⟩, fun t ht => ht.1⟩
  · refine mem_insert.mpr (Or.inr ?_)
    obtain ⟨B0, hB0, hm⟩ := exists_mem_eq_sup' hS fnorm
    set m := S.sup' hS fnorm
    have hm0 : 0 ≤ m := hm ▸ fnorm_nonneg B0
    have hmem : ∀ t, m < t → t ∈ {t : ℝ | 0 ≤ t ∧ RectBound A (t ^ 2)} := fun t ht =>
      ⟨hm0.trans ht.le, (key t (hm0.trans ht.le)).mpr fun B hB =>
        schurBound_of_fnorm_lt B (lt_of_le_of_lt (le_sup' fnorm hB) ht)⟩
    have hval : rnorm A = m := by
      apply le_antisymm
      · exact le_of_forall_gt_imp_ge_of_dense fun t ht => csInf_le ⟨0, fun _ h => h.1⟩ (hmem t ht)
      · refine le_csInf ⟨m + 1, hmem _ (by linarith)⟩ fun t ⟨ht, hAt⟩ => ?_
        exact sup'_le hS fnorm fun B hB => fnorm_le B ht (((key t ht).mp hAt) B hB)
    rw [hval, hm]
    exact mem_image_of_mem _ hB0

/-- **Finiteness below `4/π`, counting form.** Let `M < 4/π`, `δ = 4/π - max M 0`, and `n ≥ 1` with
`n² > 8/δ`. Every norm at most `M` of a bounded zero–one mask is `0` or the norm of a member of
`coreSet (2^140) n`. -/
theorem norms_le_subset {M : ℝ} (hM : M < 4 / Real.pi) (n : ℕ) (hn0 : 0 < n)
    (hn : 8 / (4 / Real.pi - max M 0) < (n : ℝ) ^ 2) :
    {x : ℝ | ∃ (X Y : Type) (A : X → Y → Bool),
      (∃ t, 0 ≤ t ∧ RectBound A (t ^ 2)) ∧ rnorm A = x ∧ x ≤ M} ⊆
      ↑(insert (0 : ℝ) ((coreSet (2 ^ 140) n).image fnorm)) := by
  classical
  have hpi3 := Real.pi_gt_three
  have hpi4 := Real.pi_lt_four
  have hk1 : 1 < 4 / Real.pi := by rw [lt_div_iff₀ (by linarith)]; linarith
  set M₀ := max M 0
  have hM0 : 0 ≤ M₀ := le_max_right M 0
  have hδ : 0 < 4 / Real.pi - M₀ := by
    have := max_lt hM (show (0 : ℝ) < 4 / Real.pi by linarith); linarith
  set δ := 4 / Real.pi - M₀
  set M' := M₀ + δ / 2
  have hM'0 : 0 ≤ M' := by positivity
  have hM'4 : M' < 4 / Real.pi := by simp only [M', δ]; linarith
  have hu : M' ^ 2 < (4 / Real.pi) ^ 2 := pow_lt_pow_left₀ hM'4 hM'0 two_ne_zero
  have hfail : ¬ SchurBound (pathF n) (M' ^ 2) := by
    intro hP
    have hq := pathF_lower_quad n hn0 hP
    have hn1 : (n : ℝ) ^ 2 < ((n : ℝ) + 1) ^ 2 := by
      have : (0 : ℝ) ≤ n := Nat.cast_nonneg n
      nlinarith
    have hsmall : Real.pi / ((n : ℝ) + 1) ^ 2 < δ / 2 := by
      have hpos : (0 : ℝ) < ((n : ℝ) + 1) ^ 2 := by positivity
      rw [div_lt_iff₀ hpos]
      rw [div_lt_iff₀ hδ] at hn
      nlinarith
    have hgt : M' < 4 / Real.pi - Real.pi / ((n : ℝ) + 1) ^ 2 := by simp only [M', δ] at *; linarith
    have := pow_lt_pow_left₀ hgt hM'0 two_ne_zero
    linarith
  have hcore := rect_core_of _ (finite_core_of (sq_nonneg M') hu n hfail)
  rintro x ⟨X, Y, A, ⟨t0, ht0, hA0⟩, rfl, hxM⟩
  have hne : {t : ℝ | 0 ≤ t ∧ RectBound A (t ^ 2)}.Nonempty := ⟨t0, ht0, hA0⟩
  obtain ⟨t, ⟨ht, hAt⟩, htM'⟩ := exists_lt_of_csInf_lt hne
    (lt_of_le_of_lt hxM (lt_of_le_of_lt (le_max_left M 0) (show M₀ < M₀ + δ / 2 by linarith)))
  have hAM' : RectBound A (M' ^ 2) := hAt.mono (pow_le_pow_left₀ ht htM'.le 2)
  obtain ⟨S, hS, hiff⟩ := hcore X Y A hAM'
  have := rnorm_mem_of_core A S hiff
  rw [Finset.mem_coe]
  rcases mem_insert.mp this with h | h
  · exact mem_insert.mpr (Or.inl h)
  · obtain ⟨B, hB, hBx⟩ := mem_image.mp h
    exact mem_insert.mpr (Or.inr (mem_image.mpr ⟨B, hS hB, hBx⟩))

lemma card_coreSet_le (n : ℕ) :
    (coreSet (2 ^ 140) n).card ≤ 2 ^ (140 * (2 * n - 1)) * 2 ^ (2 ^ (280 * (2 * n - 1))) := by
  set m := 2 * n - 1
  rw [card_coreSet]
  set B := ∑ k ∈ range m, (2 ^ 140) ^ k
  have hB : B < (2 ^ 140) ^ m := Nat.geomSum_lt (by norm_num) fun k hk => mem_range.mp hk
  have hB' : B + 1 ≤ 2 ^ (140 * m) := by rw [pow_mul]; omega
  calc ∑ a ∈ range (B + 1), (2 ^ a) ^ a ≤ (range (B + 1)).card • (2 ^ (2 ^ (280 * m))) := by
        refine sum_le_card_nsmul _ _ _ fun a ha => ?_
        have ha : a ≤ 2 ^ (140 * m) := by have := mem_range.mp ha; omega
        rw [← pow_mul]
        refine Nat.pow_le_pow_right (by norm_num) ?_
        calc a * a ≤ 2 ^ (140 * m) * 2 ^ (140 * m) := Nat.mul_le_mul ha ha
          _ = 2 ^ (280 * m) := by rw [← pow_add]; ring_nf
    _ ≤ 2 ^ (140 * m) * 2 ^ (2 ^ (280 * m)) := by
        rw [card_range, smul_eq_mul]; exact Nat.mul_le_mul_right _ hB'

/-- **Finiteness below `4/π`, quantitative.** For `M < 4/π` and `n ≥ 1` with `n² > 8 / (4/π - max M 0)`, there
are at most `1 + 2^(140(2n-1)) · 2^(2^(280(2n-1)))` norms at most `M`. -/
theorem count_le {M : ℝ} (hM : M < 4 / Real.pi) (n : ℕ) (hn0 : 0 < n)
    (hn : 8 / (4 / Real.pi - max M 0) < (n : ℝ) ^ 2) :
    Set.ncard {x : ℝ | ∃ (X Y : Type) (A : X → Y → Bool),
      (∃ t, 0 ≤ t ∧ RectBound A (t ^ 2)) ∧ rnorm A = x ∧ x ≤ M} ≤
      1 + 2 ^ (140 * (2 * n - 1)) * 2 ^ (2 ^ (280 * (2 * n - 1))) := by
  classical
  calc _ ≤ Set.ncard (↑(insert (0 : ℝ) ((coreSet (2 ^ 140) n).image fnorm)) : Set ℝ) :=
        Set.ncard_le_ncard (norms_le_subset hM n hn0 hn) (Finset.finite_toSet _)
    _ = (insert (0 : ℝ) ((coreSet (2 ^ 140) n).image fnorm)).card := Set.ncard_coe_finset _
    _ ≤ 1 + ((coreSet (2 ^ 140) n).image fnorm).card := by
        rw [add_comm]; exact card_insert_le _ _
    _ ≤ 1 + (coreSet (2 ^ 140) n).card := Nat.add_le_add_left card_image_le _
    _ ≤ _ := Nat.add_le_add_left (card_coreSet_le n) _

end SchurIdempotents
