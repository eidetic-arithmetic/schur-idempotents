import SchurIdempotents.Counting
import SchurIdempotents.Corollary
/-!
# The lower bound in Theorem C(iii)

`κ_{2n} = (4/π) · g(π/(4n))` with `g(x) = x cot x`. The function `g` decreases strictly on
`(0, π/2)`, so the even cycle norms increase strictly with `n`. The bound `g(x) ≤ 1 - x²/8` on
`(0, 1]` gives `κ_{2n} ≤ 4/π - π/(32 n²)`. Hence the even cycles `C_2, C_4, …, C_{2K}` give `K`
distinct norms at most `M` as soon as `4/π - π/(32 K²) ≤ M`.
-/
namespace SchurIdempotents
open Finset Real

/-- `x cot x`. -/
noncomputable def xcot (x : ℝ) : ℝ := x * cos x / sin x

lemma xcot_strictAntiOn : StrictAntiOn xcot (Set.Ioo 0 (π / 2)) := by
  have hpi := pi_pos
  have hsin : ∀ x ∈ Set.Ioo 0 (π / 2), 0 < sin x := fun x hx =>
    sin_pos_of_pos_of_lt_pi hx.1 (by linarith [hx.2])
  have hderiv : ∀ x ∈ Set.Ioo 0 (π / 2),
      HasDerivAt xcot ((sin x * cos x - x) / sin x ^ 2) x := by
    intro x hx
    have hs := (hsin x hx).ne'
    have h1 : HasDerivAt (fun y => y * cos y) (1 * cos x + x * -sin x) x :=
      (hasDerivAt_id x).mul (hasDerivAt_cos x)
    have h2 := h1.div (hasDerivAt_sin x) hs
    have hsc := sin_sq_add_cos_sq x
    have key : (1 * cos x + x * -sin x) * sin x - x * cos x * cos x = sin x * cos x - x := by
      linear_combination (-x) * hsc
    rw [key] at h2
    exact h2
  refine strictAntiOn_of_deriv_neg (convex_Ioo 0 (π / 2)) ?_ ?_
  · intro x hx
    exact (hderiv x hx).continuousAt.continuousWithinAt
  · intro x hx
    rw [interior_Ioo] at hx
    rw [(hderiv x hx).deriv]
    apply div_neg_of_neg_of_pos _ (pow_pos (hsin x hx) 2)
    have h2 : sin (2 * x) < 2 * x := sin_lt (by linarith [hx.1])
    rw [sin_two_mul] at h2
    linarith

lemma xcot_le (x : ℝ) (hx0 : 0 < x) (hx1 : x ≤ 1) : xcot x ≤ 1 - x ^ 2 / 8 := by
  have hs : x - x ^ 3 / 6 < sin x := sin_gt_sub_cube hx0
  have hcb := cos_bound (x := x) (by rw [abs_of_pos hx0]; exact hx1)
  rw [abs_of_pos hx0] at hcb
  have hc : cos x ≤ 1 - x ^ 2 / 2 + x ^ 4 * (5 / 96) := by
    have := (abs_le.mp hcb).2; linarith
  have hx3 : 0 < x - x ^ 3 / 6 := by nlinarith
  have hspos : 0 < sin x := by linarith
  rw [xcot, div_le_iff₀ hspos]
  have hx2 : x ^ 2 ≤ 1 := by nlinarith
  have hpos : 0 ≤ 1 - x ^ 2 / 8 := by nlinarith
  calc x * cos x ≤ x * (1 - x ^ 2 / 2 + x ^ 4 * (5 / 96)) := mul_le_mul_of_nonneg_left hc hx0.le
    _ ≤ (1 - x ^ 2 / 8) * (x - x ^ 3 / 6) := by nlinarith [pow_pos hx0 3, pow_pos hx0 5]
    _ ≤ (1 - x ^ 2 / 8) * sin x := mul_le_mul_of_nonneg_left hs.le hpos

/-- `κ_{2n} = (4/π) · g(π/(4n))`. -/
lemma kappa_even_eq (n : ℕ) (hn : 0 < n) [NeZero (2 * n)] :
    kappa (2 * n) = 4 / π * xcot (π / (4 * n)) := by
  have hnR : (0 : ℝ) < n := by exact_mod_cast hn
  rw [kappa_eq_sum, ← Finset.mul_sum]
  push_cast
  rw [sum_abs_cos_even n hn, xcot]
  have hs : 0 < sin (π / (4 * n)) := sin_pos_of_pos_of_lt_pi (by positivity) (by
    rw [div_lt_iff₀ (by positivity)]
    have : (1 : ℝ) ≤ n := by exact_mod_cast hn
    nlinarith [pi_pos])
  field_simp

lemma kappa_even_strictMono {m n : ℕ} (hm : 0 < m) (hmn : m < n) [NeZero (2 * m)]
    [NeZero (2 * n)] : kappa (2 * m) < kappa (2 * n) := by
  rw [kappa_even_eq m hm, kappa_even_eq n (by omega)]
  have hpi := pi_pos
  have hmR : (1 : ℝ) ≤ m := by exact_mod_cast hm
  have hmnR : (m : ℝ) < n := by exact_mod_cast hmn
  have mem : ∀ k : ℕ, (1 : ℝ) ≤ k → π / (4 * k) ∈ Set.Ioo 0 (π / 2) := fun k hk =>
    ⟨by positivity, by rw [div_lt_div_iff₀ (by positivity) (by norm_num)]; nlinarith⟩
  have hlt : π / (4 * n) < π / (4 * m) :=
    div_lt_div_of_pos_left hpi (by positivity) (by linarith)
  have := xcot_strictAntiOn (mem n (by linarith)) (mem m hmR) hlt
  exact mul_lt_mul_of_pos_left this (by positivity)

lemma kappa_even_upper (n : ℕ) (hn : 0 < n) [NeZero (2 * n)] :
    kappa (2 * n) ≤ 4 / π - π / (32 * (n : ℝ) ^ 2) := by
  rw [kappa_even_eq n hn]
  have hpi := pi_pos
  have hn1 : (1 : ℝ) ≤ n := by exact_mod_cast hn
  have hx1 : π / (4 * n) ≤ 1 := by
    rw [div_le_one (by positivity)]; nlinarith [pi_lt_four]
  have h := xcot_le (π / (4 * n)) (by positivity) hx1
  calc 4 / π * xcot (π / (4 * n)) ≤ 4 / π * (1 - (π / (4 * n)) ^ 2 / 8) :=
        mul_le_mul_of_nonneg_left h (by positivity)
    _ = 4 / π - π / (32 * (n : ℝ) ^ 2) := by field_simp; ring

/-- **Theorem C(iii), lower bound.** If `M < 4/π` and `4/π - π/(32 K²) ≤ M` with `K ≥ 1`, there are
at least `K` norms at most `M`, namely those of the even cycles `C_2, …, C_{2K}`. With
`δ = 4/π - M` this gives at least `⌊(π/(32δ))^{1/2}⌋` norms. -/
theorem count_ge {M : ℝ} (hM : M < 4 / π) (K : ℕ) (hK : 0 < K)
    (hKM : 4 / π - π / (32 * (K : ℝ) ^ 2) ≤ M) :
    K ≤ Set.ncard {x : ℝ | ∃ (X Y : Type) (A : X → Y → Bool),
      (∃ t, 0 ≤ t ∧ RectBound A (t ^ 2)) ∧ rnorm A = x ∧ x ≤ M} := by
  classical
  have : NeZero (2 * K) := ⟨by omega⟩
  set S := {x : ℝ | ∃ (X Y : Type) (A : X → Y → Bool),
      (∃ t, 0 ≤ t ∧ RectBound A (t ^ 2)) ∧ rnorm A = x ∧ x ≤ M}
  have hS : S.Finite := finite_below hM
  let f : ℕ → ℝ := fun m => kappa (2 * (m + 1))
  have hf : Set.InjOn f (range K) := by
    intro a _ b _ hab
    by_contra hne
    rcases lt_or_gt_of_ne hne with h | h
    · exact (kappa_even_strictMono (m := a + 1) (n := b + 1) (by omega) (by omega)).ne hab
    · exact (kappa_even_strictMono (m := b + 1) (n := a + 1) (by omega) (by omega)).ne hab.symm
  have hsub : (((range K).image f : Finset ℝ) : Set ℝ) ⊆ S := by
    intro x hx
    obtain ⟨m, hm, rfl⟩ := mem_image.mp (Finset.mem_coe.mp hx)
    have hmK := mem_range.mp hm
    obtain ⟨X, Y, A, hb, hr⟩ := kappa_mem (2 * (m + 1)) (by omega)
    refine ⟨X, Y, A, hb, hr, ?_⟩
    calc f m ≤ kappa (2 * K) := by
          rcases Nat.lt_or_ge (m + 1) K with h | h
          · exact (kappa_even_strictMono (m := m + 1) (n := K) (by omega) h).le
          · have hmK' : m + 1 = K := by omega
            subst hmK'
            exact le_rfl
      _ ≤ 4 / π - π / (32 * (K : ℝ) ^ 2) := kappa_even_upper K hK
      _ ≤ M := hKM
  calc K = ((range K).image f).card := by rw [card_image_of_injOn hf, card_range]
    _ = Set.ncard (((range K).image f : Finset ℝ) : Set ℝ) := (Set.ncard_coe_finset _).symm
    _ ≤ Set.ncard S := Set.ncard_le_ncard hsub hS

end SchurIdempotents
