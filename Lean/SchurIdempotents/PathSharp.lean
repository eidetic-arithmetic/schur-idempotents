import SchurIdempotents.Path
import SchurIdempotents.Reduction
/-!
# The path bound with quadratic error

Restrict the real circulant test of `Path.lean`, on a long cycle `ℤ/M`, to a window of `N`
consecutive indices. On the window the masked test matrix is `(κ_M/2)(I + S)`, where `S` is the
shift. Testing on the sine vector `f_k = sin((k+1)π/(N+1))`, which satisfies
`∑ f_k f_{k+1} = cos(π/(N+1)) ∑ f_k²`, gives

  `‖P_N‖ ≥ κ_M (1 + cos(π/(N+1)))/2`.

Letting `M → ∞` gives `‖P_N‖ ≥ (4/π) cos²(π/(2(N+1))) ≥ 4/π - π/(N+1)²`.
-/
namespace SchurIdempotents
open Finset Matrix Complex ComplexConjugate

/-! ### The two entries of the test matrix on the path -/

section Entries
variable {M : ℕ} [NeZero M]

lemma mult_mul_ech (m : ZMod M) : mult m * ech (-m) = conj (mult m) := by
  have hc : conj (1 + ech (-m)) = 1 + ech m := by rw [map_add, map_one, conj_ech, neg_neg]
  have h1 : ech m * ech (-m) = 1 := by rw [← ech_add, add_neg_cancel, ech_zero]
  rw [mult, map_div₀, Complex.conj_conj, Complex.conj_ofReal, div_mul_eq_mul_div, hc, add_mul,
    one_mul, h1, add_comm]

lemma circ_mult_diag_re (x : ZMod M) : (circ mult x x).re = kappa M / 2 := by
  have hsum : ∑ m : ZMod M, mult m + ∑ m : ZMod M, mult m * ech (-m)
      = ((∑ m : ZMod M, ‖1 + ech (-m)‖ : ℝ) : ℂ) := by
    rw [← Finset.sum_add_distrib, Complex.ofReal_sum]
    refine Finset.sum_congr rfl fun m _ => ?_
    rw [← mult_pair]; ring
  have hconj : ∑ m : ZMod M, mult m * ech (-m) = conj (∑ m : ZMod M, mult m) := by
    rw [map_sum]; exact Finset.sum_congr rfl fun m _ => mult_mul_ech m
  have hre : (∑ m : ZMod M, mult m).re = (∑ m : ZMod M, ‖1 + ech (-m)‖) / 2 := by
    have := congrArg Complex.re hsum
    rw [Complex.add_re, hconj, Complex.conj_re, Complex.ofReal_re] at this
    linarith
  simp only [circ, sub_self, mul_zero, ech_zero, mul_one]
  rw [← Complex.ofReal_natCast, ← Complex.ofReal_inv, Complex.re_ofReal_mul, hre, kappa]
  ring

lemma circ_mult_super_re (x : ZMod M) : (circ mult x (x + 1)).re = kappa M / 2 := by
  have : circ mult x (x + 1) = conj (circ mult x x) := by
    simp only [circ, sub_self, mul_zero, ech_zero, mul_one, show x - (x + 1) = -1 by ring,
      mul_neg_one, map_mul, map_inv₀, map_natCast, map_sum]
    congr 1
    exact Finset.sum_congr rfl fun m _ => mult_mul_ech m
  rw [this, Complex.conj_re, circ_mult_diag_re]

end Entries

/-! ### The sine vector -/

lemma sine_shift_sum (N : ℕ) :
    ∑ i ∈ range N, Real.sin ((i + 1) * (Real.pi / (N + 1))) *
        Real.sin ((i + 2) * (Real.pi / (N + 1)))
      = Real.cos (Real.pi / (N + 1)) *
        ∑ i ∈ range N, Real.sin ((i + 1) * (Real.pi / (N + 1))) ^ 2 := by
  set h := Real.pi / (N + 1) with hh
  let g : ℕ → ℝ := fun k => Real.sin (k * h)
  have hg0 : g 0 = 0 := by simp [g]
  have hgN : g (N + 1) = 0 := by
    simp only [g]; push_cast
    rw [hh, mul_div_cancel₀ _ (by positivity), Real.sin_pi]
  have hrec : ∀ k, 2 * Real.cos h * g (k + 1) = g k + g (k + 2) := by
    intro k
    simp only [g]; push_cast
    have e1 : ((k : ℝ) + 1) * h = k * h + h := by ring
    have e2 : ((k : ℝ) + 2) * h = (k * h + h) + h := by ring
    rw [e1, e2, Real.sin_add (k * h + h) h,
      show k * h = (k * h + h) - h by ring, Real.sin_sub (k * h + h) h]
    ring
  -- write both sums through `g`
  have hA : ∑ i ∈ range N, Real.sin ((i + 1) * h) * Real.sin ((i + 2) * h)
      = ∑ i ∈ range N, g (i + 1) * g (i + 2) := by
    refine Finset.sum_congr rfl fun i _ => ?_; simp only [g]; push_cast; ring_nf
  have hB : ∑ i ∈ range N, Real.sin ((i + 1) * h) ^ 2 = ∑ i ∈ range N, g (i + 1) ^ 2 := by
    refine Finset.sum_congr rfl fun i _ => ?_; simp only [g]; push_cast; ring_nf
  rw [hA, hB]
  -- the backward shifted sum equals the forward one
  have hback : ∑ i ∈ range N, g (i + 1) * g i = ∑ i ∈ range N, g (i + 1) * g (i + 2) := by
    rcases Nat.eq_zero_or_pos N with rfl | hN
    · simp
    obtain ⟨n, rfl⟩ : ∃ n, N = n + 1 := ⟨N - 1, by omega⟩
    rw [Finset.sum_range_succ' (fun i => g (i + 1) * g i), Finset.sum_range_succ]
    rw [show n + 1 + 1 = n + 2 by ring] at hgN
    simp only [hg0, mul_zero, add_zero, hgN]
    exact Finset.sum_congr rfl fun i _ => by ring_nf
  have key : 2 * Real.cos h * ∑ i ∈ range N, g (i + 1) ^ 2
      = ∑ i ∈ range N, g (i + 1) * g i + ∑ i ∈ range N, g (i + 1) * g (i + 2) := by
    rw [Finset.mul_sum, ← Finset.sum_add_distrib]
    refine Finset.sum_congr rfl fun i _ => ?_
    have := hrec i
    calc 2 * Real.cos h * g (i + 1) ^ 2 = g (i + 1) * (2 * Real.cos h * g (i + 1)) := by ring
      _ = g (i + 1) * g i + g (i + 1) * g (i + 2) := by rw [this]; ring
  rw [hback] at key
  linarith

/-! ### The window test -/

/-- For `N < M`, `‖P_N‖ ≥ κ_M (1 + cos(π/(N+1)))/2`, in squared form. -/
theorem pathF_lower_kappa (N M : ℕ) [NeZero M] (hNM : N < M) (hN : 0 < N) {u : ℝ}
    (hu : SchurBound (pathF N) u) :
    (kappa M * (1 + Real.cos (Real.pi / (N + 1))) / 2) ^ 2 ≤ u := by
  classical
  set h := Real.pi / (N + 1)
  set κ := kappa M
  let ι : Fin N → ZMod M := fun i => (i.val : ZMod M)
  have hι : Function.Injective ι := by
    intro i j hij
    simp only [ι] at hij
    have := congrArg ZMod.val hij
    rw [ZMod.val_natCast, ZMod.val_natCast, Nat.mod_eq_of_lt (by omega),
      Nat.mod_eq_of_lt (by omega)] at this
    exact Fin.ext this
  let T : Matrix (ZMod M) (ZMod M) ℝ := fun i j => (circ mult i j).re
  let T' : Matrix (Fin N) (Fin N) ℝ := fun i j => T (ι i) (ι j)
  -- the window is a contraction
  have hT' : OpBound T' 1 := by
    intro x
    let xe : ZMod M → ℝ := Function.extend ι x 0
    have hxe : ∀ i, xe (ι i) = x i := fun i => hι.extend_apply x 0 i
    have hsum : ∀ (a : ZMod M → ℝ), ∑ k, a k * xe k = ∑ j, a (ι j) * x j := by
      intro a
      rw [← Finset.sum_subset (Finset.subset_univ (univ.image ι)) (fun k _ hk => ?_),
        Finset.sum_image (fun i _ j _ hij => hι hij)]
      · exact Finset.sum_congr rfl fun j _ => by rw [hxe]
      · have : xe k = 0 := by
          simp only [xe]
          rw [Function.extend_apply']
          · rfl
          · rintro ⟨i, rfl⟩; exact hk (mem_image_of_mem _ (mem_univ _))
        rw [this, mul_zero]
    have hrow : ∀ i, (T' *ᵥ x) i = (T *ᵥ xe) (ι i) := fun i => by
      simp only [mulVec, dotProduct, T']
      rw [hsum]
    have hE : energy xe = energy x := by
      unfold energy
      have := hsum xe
      simp only [← sq] at this
      rw [this]; exact Finset.sum_congr rfl fun j _ => by rw [hxe, sq]
    calc energy (T' *ᵥ x) = ∑ i, (T *ᵥ xe) (ι i) ^ 2 := by
          unfold energy; exact Finset.sum_congr rfl fun i _ => by rw [hrow]
      _ = ∑ k ∈ univ.image ι, (T *ᵥ xe) k ^ 2 :=
          (Finset.sum_image (f := fun k => (T *ᵥ xe) k ^ 2) (fun i _ j _ hij => hι hij)).symm
      _ ≤ ∑ k, (T *ᵥ xe) k ^ 2 :=
          Finset.sum_le_sum_of_subset_of_nonneg (subset_univ _) fun _ _ _ => sq_nonneg _
      _ ≤ 1 * energy xe := circ_re_opBound mult mult_normSq xe
      _ = 1 * energy x := by rw [hE]
  -- the masked window
  have hdiag : ∀ i : Fin N, T' i i = κ / 2 := fun i => circ_mult_diag_re _
  have hsup : ∀ i j : Fin N, j.val = i.val + 1 → T' i j = κ / 2 := by
    intro i j hij
    simp only [T', T, ι]
    rw [hij, Nat.cast_add, Nat.cast_one]
    exact circ_mult_super_re _
  let f : Fin N → ℝ := fun i => Real.sin ((i.val + 1) * h)
  let fs : Fin N → ℝ := fun i => if hi : i.val + 1 < N then f ⟨i.val + 1, hi⟩ else 0
  let g := (fun i j => if pathF N i j then T' i j else 0) *ᵥ f
  have hg : ∀ i, g i = κ / 2 * (f i + fs i) := by
    intro i
    simp only [g, mulVec, dotProduct]
    have hent : ∀ j, (if pathF N i j then T' i j else 0) * f j
        = κ / 2 * ((if j = i then f j else 0) + (if j.val = i.val + 1 then f j else 0)) := by
      intro j
      by_cases h1 : j = i
      · subst h1
        have : ¬ j.val = j.val + 1 := by omega
        simp [pathF, hdiag]
      · by_cases h2 : j.val = i.val + 1
        · have : pathF N i j = true := by simp [pathF, h2]
          simp [this, hsup i j h2, h1, h2]
        · have : pathF N i j = false := by
            simp only [pathF, decide_eq_false_iff_not, not_or]
            exact ⟨fun h => h1 (Fin.ext h), h2⟩
          simp [this, h1, h2]
    simp_rw [hent, ← Finset.mul_sum, Finset.sum_add_distrib, Finset.sum_ite_eq', mem_univ,
      ite_true]
    congr 2
    simp only [fs]
    split_ifs with hi
    · rw [Finset.sum_eq_single ⟨i.val + 1, hi⟩ (fun j _ hj => by
        rw [ite_eq_right]; exact fun h => hj (Fin.ext h)) (by simp)]
      simp
    · exact Finset.sum_eq_zero fun j _ => by
        rw [ite_eq_right]; intro h; exact hi (h ▸ j.isLt)
  -- sums through `range N`
  have hfsum : ∑ i, f i ^ 2 = ∑ i ∈ range N, Real.sin ((i + 1) * h) ^ 2 := by
    rw [Fin.sum_univ_eq_sum_range (fun i => Real.sin ((i + 1) * h) ^ 2)]
  let F : ℕ → ℝ := fun i => Real.sin ((i + 1) * h) *
      if i + 1 < N then Real.sin ((i + 2) * h) else 0
  have hfsF : ∑ i, f i * fs i = ∑ i ∈ range N, F i := by
    rw [← Fin.sum_univ_eq_sum_range F]
    refine Finset.sum_congr rfl fun i _ => ?_
    simp only [f, fs, F]
    split_ifs <;> push_cast <;> ring_nf
  have hfs : ∑ i, f i * fs i
      = ∑ i ∈ range N, Real.sin ((i + 1) * h) * Real.sin ((i + 2) * h) := by
    rw [hfsF]
    · refine Finset.sum_congr rfl fun i hi => ?_
      simp only [F]
      split_ifs with h'
      · rfl
      · have : i + 1 = N := by have := mem_range.mp hi; omega
        have hpi : ((i : ℝ) + 2) * h = Real.pi := by
          simp only [h]; rw [show (i : ℝ) + 2 = N + 1 by exact_mod_cast (by omega : i + 2 = N + 1)]
          field_simp
        rw [hpi, Real.sin_pi]
  have hpair : ∑ i, f i * g i = κ / 2 * (1 + Real.cos h) * ∑ i, f i ^ 2 := by
    simp_rw [hg]
    have : ∑ i, f i * (κ / 2 * (f i + fs i)) = κ / 2 * (∑ i, f i ^ 2 + ∑ i, f i * fs i) := by
      rw [mul_add, Finset.mul_sum, Finset.mul_sum, ← Finset.sum_add_distrib]
      exact Finset.sum_congr rfl fun i _ => by ring
    rw [this, hfs, sine_shift_sum, ← hfsum]; ring
  have hE0 : 0 < ∑ i, f i ^ 2 := by
    have hf0 : 0 < f ⟨0, hN⟩ := by
      simp only [f, Nat.cast_zero, zero_add, one_mul, h]
      apply Real.sin_pos_of_pos_of_lt_pi (by positivity)
      rw [div_lt_iff₀ (by positivity)]; nlinarith [Real.pi_pos, (by exact_mod_cast hN : (0:ℝ) < N)]
    calc (0 : ℝ) < f ⟨0, hN⟩ ^ 2 := by positivity
      _ ≤ _ := Finset.single_le_sum (fun i _ => sq_nonneg (f i)) (mem_univ _)
  -- Cauchy–Schwarz and the bound
  have hcs := Finset.sum_mul_sq_le_sq_mul_sq univ f g
  have hb := hu T' 1 hT' f
  rw [mul_one] at hb
  have hgE : ∑ i, g i ^ 2 ≤ u * ∑ i, f i ^ 2 := hb
  rw [hpair] at hcs
  set E := ∑ i, f i ^ 2
  have : (κ / 2 * (1 + Real.cos h)) ^ 2 * E ^ 2 ≤ u * E * E := by
    calc (κ / 2 * (1 + Real.cos h)) ^ 2 * E ^ 2 = (κ / 2 * (1 + Real.cos h) * E) ^ 2 := by ring
      _ ≤ E * ∑ i, g i ^ 2 := hcs
      _ ≤ E * (u * E) := mul_le_mul_of_nonneg_left hgE hE0.le
      _ = u * E * E := by ring
  have hE2 : 0 < E * E := mul_pos hE0 hE0
  have h' : (κ / 2 * (1 + Real.cos h)) ^ 2 * (E * E) ≤ u * (E * E) := by
    have e1 : (κ / 2 * (1 + Real.cos h)) ^ 2 * (E * E) = (κ / 2 * (1 + Real.cos h)) ^ 2 * E ^ 2 := by
      ring
    have e2 : u * (E * E) = u * E * E := by ring
    rw [e1, e2]; exact this
  calc (κ * (1 + Real.cos h) / 2) ^ 2 = (κ / 2 * (1 + Real.cos h)) ^ 2 := by ring
    _ ≤ u := le_of_mul_le_mul_right h' hE2

/-- **The sharp path bound.** `‖P_N‖ ≥ (4/π)(1 + cos(π/(N+1)))/2`, in squared form. -/
theorem pathF_lower (N : ℕ) (hN : 0 < N) {u : ℝ} (hu : SchurBound (pathF N) u) :
    (4 / Real.pi * (1 + Real.cos (Real.pi / (N + 1))) / 2) ^ 2 ≤ u := by
  set A := (1 + Real.cos (Real.pi / (N + 1))) / 2
  have hA : 0 ≤ A := by have := Real.neg_one_le_cos (Real.pi / (N + 1)); simp only [A]; linarith
  have hk : ∀ m : ℕ, N < m → (4 / Real.pi - 1 / m) * A ≤ Real.sqrt u := by
    intro m hm
    have hm0 : 0 < m := by omega
    have : NeZero (2 * m) := ⟨by omega⟩
    have h1 := pathF_lower_kappa N (2 * m) (by omega) hN hu
    have hκ := kappa_even_ge m hm0
    have hκ0 : 0 ≤ kappa (2 * m) := by rw [kappa]; positivity
    have h2 : kappa (2 * m) * A ≤ Real.sqrt u := by
      rw [show kappa (2 * m) * (1 + Real.cos (Real.pi / (N + 1))) / 2 = kappa (2 * m) * A by
        simp only [A]; ring] at h1
      exact Real.le_sqrt_of_sq_le h1
    nlinarith
  have hsq : 4 / Real.pi * A ≤ Real.sqrt u := by
    refine le_of_forall_pos_lt_add fun ε hε => ?_
    obtain ⟨m, hm⟩ := exists_nat_gt (max (N : ℝ) ((A + 1) / ε))
    have hmN : N < m := by exact_mod_cast lt_of_le_of_lt (le_max_left _ _) hm
    have hm1 : (A + 1) / ε < m := lt_of_le_of_lt (le_max_right _ _) hm
    have hmpos : (0 : ℝ) < m := by
      have : (0 : ℝ) ≤ (A + 1) / ε := by positivity
      linarith
    have h3 := hk m hmN
    have : A / m < ε := by
      rw [div_lt_iff₀ hmpos]; rw [div_lt_iff₀ hε] at hm1; linarith
    have e : (4 / Real.pi - 1 / m) * A = 4 / Real.pi * A - A / m := by ring
    linarith
  have hsu : 0 ≤ 4 / Real.pi * A := by have := Real.pi_pos; positivity
  have hu0 : 0 ≤ u := by
    have : NeZero (2 * (N + 1)) := ⟨by omega⟩
    exact (sq_nonneg _).trans (pathF_lower_kappa N (2 * (N + 1)) (by omega) hN hu)
  calc (4 / Real.pi * (1 + Real.cos (Real.pi / (N + 1))) / 2) ^ 2 = (4 / Real.pi * A) ^ 2 := by
        simp only [A]; ring
    _ ≤ Real.sqrt u ^ 2 := pow_le_pow_left₀ hsu hsq 2
    _ = u := Real.sq_sqrt hu0

/-- The quadratic form: `‖P_N‖ ≥ 4/π - π/(N+1)²`, in squared form. -/
theorem pathF_lower_quad (N : ℕ) (hN : 0 < N) {u : ℝ} (hu : SchurBound (pathF N) u) :
    (4 / Real.pi - Real.pi / (N + 1) ^ 2) ^ 2 ≤ u := by
  have h := pathF_lower N hN hu
  set x := Real.pi / (N + 1)
  have hcos : 1 - x ^ 2 / 2 ≤ Real.cos x := Real.one_sub_sq_div_two_le_cos
  have hpi := Real.pi_pos
  have hN1 : (1 : ℝ) ≤ N := by exact_mod_cast hN
  have hx : x ≤ Real.pi / 2 := by
    simp only [x]; rw [div_le_div_iff₀ (by positivity) (by norm_num)]; nlinarith
  have hx0 : 0 < x := by positivity
  have e : 4 / Real.pi - Real.pi / (N + 1) ^ 2 = 4 / Real.pi * (1 - x ^ 2 / 4) := by
    simp only [x]; field_simp
  have hlow : 0 ≤ 4 / Real.pi * (1 - x ^ 2 / 4) := by
    have : x ^ 2 ≤ 4 := by
      have : Real.pi / 2 < 2 := by linarith [Real.pi_lt_four]
      nlinarith
    have : 0 ≤ 1 - x ^ 2 / 4 := by linarith
    positivity
  have hle : 4 / Real.pi * (1 - x ^ 2 / 4) ≤ 4 / Real.pi * (1 + Real.cos x) / 2 := by
    rw [mul_div_assoc]
    apply mul_le_mul_of_nonneg_left _ (by positivity)
    linarith
  rw [e]
  exact (pow_le_pow_left₀ hlow hle 2).trans h

end SchurIdempotents
