import SchurIdempotents.Cycle
import SchurIdempotents.TrigSums
/-!
# The least accumulation point (Theorem C(ii))

`4/π` belongs to the set `𝒩` of Schur norms of bounded zero–one masks, it is approached from
below by even cycles and from above by odd cycles, it is an accumulation point of `𝒩`, and no
smaller number is. Moreover `𝒩 ∩ [0, 4/π)` is infinite while `𝒩 ∩ [0, x]` is finite for each
`x < 4/π`; that is, `𝒩 ∩ [0, 4/π)` has order type `ω`.
-/
namespace SchurIdempotents
open Finset Topology Filter

/-- The set of Schur norms of bounded zero–one masks. -/
def normSet : Set ℝ :=
  {x | ∃ (X Y : Type) (A : X → Y → Bool), (∃ t, 0 ≤ t ∧ RectBound A (t ^ 2)) ∧ rnorm A = x}

/-- Every cycle norm belongs to `𝒩`. -/
lemma kappa_mem (N : ℕ) [NeZero N] (hN : 2 ≤ N) : kappa N ∈ normSet := by
  have hk : 0 ≤ kappa N := by rw [kappa]; positivity
  exact ⟨ZMod N, ZMod N, cycleMask, ⟨kappa N, hk, by rw [sq]; exact (cycle_upper hN).rect⟩,
    rnorm_cycle hN⟩

/-- The infinite path: diagonal and superdiagonal on `ℤ`. -/
def lineMask (x y : ℤ) : Bool := decide (y = x ∨ y = x + 1)

/-- Every finite restriction of the infinite path is a reindexing of an even cycle. -/
theorem lineMask_bound : RectBound lineMask ((4 / Real.pi) ^ 2) := by
  intro I J _ _ r c _ _
  set R : ℕ := ∑ i, (r i).natAbs + ∑ j, (c j).natAbs
  set n := R + 1
  have : NeZero (2 * n) := ⟨by omega⟩
  have hbr (i : I) : |r i| ≤ R := by
    rw [Int.abs_eq_natAbs]
    exact_mod_cast (single_le_sum (f := fun i => (r i).natAbs) (fun _ _ => Nat.zero_le _)
      (mem_univ i)).trans (Nat.le_add_right _ _)
  have hbc (j : J) : |c j| ≤ R := by
    rw [Int.abs_eq_natAbs]
    exact_mod_cast (single_le_sum (f := fun j => (c j).natAbs) (fun _ _ => Nat.zero_le _)
      (mem_univ j)).trans (Nat.le_add_left _ _)
  have hnR : ((n : ℕ) : ℤ) = (R : ℤ) + 1 := by simp [n]
  have hcast (a b : ℤ) (h : |b - a| < 2 * n) :
      ((b : ZMod (2 * n)) = (a : ZMod (2 * n))) ↔ b = a := by
    constructor
    · intro e
      have hd := (ZMod.intCast_eq_intCast_iff_dvd_sub b a (2 * n)).mp e
      push_cast at hd
      have := Int.eq_zero_of_abs_lt_dvd hd (by rw [abs_sub_comm]; exact_mod_cast h)
      linarith
    · rintro rfl; rfl
  have heq (i : I) (j : J) : lineMask (r i) (c j) = cycleMask ((r i : ℤ) : ZMod (2 * n)) (c j) := by
    have hr := abs_le.mp (hbr i)
    have hc := abs_le.mp (hbc j)
    unfold lineMask cycleMask
    apply decide_eq_decide.mpr
    have h1 := hcast (r i) (c j) (by rw [abs_lt]; constructor <;> omega)
    have h2 : ((c j : ℤ) : ZMod (2 * n)) = ((r i : ℤ) : ZMod (2 * n)) + 1 ↔ c j = r i + 1 := by
      rw [show ((r i : ℤ) : ZMod (2 * n)) + 1 = ((r i + 1 : ℤ) : ZMod (2 * n)) by push_cast; rfl]
      exact hcast (r i + 1) (c j) (by rw [abs_lt]; constructor <;> omega)
    rw [h1, h2]
  have hcyc := (cycle_upper (N := 2 * n) (by omega)).reindex
    (fun i : I => ((r i : ℤ) : ZMod (2 * n))) (fun j : J => ((c j : ℤ) : ZMod (2 * n)))
  have hk0 : 0 ≤ kappa (2 * n) := by rw [kappa]; positivity
  have hk := kappa_even_lt n (by omega)
  convert hcyc.mono (show kappa (2 * n) * kappa (2 * n) ≤ (4 / Real.pi) ^ 2 by nlinarith) using 1
  funext i j
  exact heq i j

/-- The infinite path has norm exactly `4/π`. -/
theorem rnorm_lineMask : rnorm lineMask = 4 / Real.pi := by
  have hpos : 0 < 4 / Real.pi := by have := Real.pi_pos; positivity
  have hset : {t : ℝ | 0 ≤ t ∧ RectBound lineMask (t ^ 2)} = Set.Ici (4 / Real.pi) := by
    ext t
    simp only [Set.mem_ofPred_eq, Set.mem_Ici]
    constructor
    · rintro ⟨ht, hA⟩
      by_contra hlt
      push Not at hlt
      obtain ⟨N, hN, hfail⟩ := exists_pathF_gt (pow_lt_pow_left₀ hlt ht two_ne_zero)
      apply hfail
      have := hA (fun i : Fin N => ((i.val : ℕ) : ℤ)) (fun j : Fin N => ((j.val : ℕ) : ℤ))
        (fun a b h => by simpa [Fin.ext_iff] using h) (fun a b h => by simpa [Fin.ext_iff] using h)
      convert this using 1
      funext i j
      simp only [pathF, lineMask]
      apply decide_eq_decide.mpr
      constructor <;> rintro (h | h) <;> [left; right; left; right] <;> omega
    · intro ht
      exact ⟨hpos.le.trans ht, lineMask_bound.mono (pow_le_pow_left₀ hpos.le ht 2)⟩
  rw [rnorm, hset, csInf_Ici]

/-- `4/π ∈ 𝒩` (Levene, Corollary 4.6, in its two-sided form). -/
theorem four_div_pi_mem : 4 / Real.pi ∈ normSet :=
  ⟨ℤ, ℤ, lineMask, ⟨4 / Real.pi, by have := Real.pi_pos; positivity, lineMask_bound⟩,
    rnorm_lineMask⟩

/-- Even cycles approach `4/π` from below. -/
theorem approach_below {ε : ℝ} (hε : 0 < ε) :
    ∃ x ∈ normSet, 4 / Real.pi - ε < x ∧ x < 4 / Real.pi := by
  obtain ⟨n, hn⟩ := exists_nat_gt (1 / ε)
  have hn0 : 0 < n := by
    have : (0 : ℝ) < n := lt_trans (by positivity) hn
    exact_mod_cast this
  have : NeZero (2 * n) := ⟨by omega⟩
  refine ⟨kappa (2 * n), kappa_mem _ (by omega), ?_, kappa_even_lt n hn0⟩
  have h1 := kappa_even_ge n hn0
  have h2 : 1 / (n : ℝ) < ε := by
    rw [div_lt_iff₀ (by exact_mod_cast hn0)]; rw [div_lt_iff₀ hε] at hn; linarith
  linarith

/-- Odd cycles approach `4/π` from above. -/
theorem approach_above {ε : ℝ} (hε : 0 < ε) :
    ∃ x ∈ normSet, 4 / Real.pi < x ∧ x < 4 / Real.pi + ε := by
  obtain ⟨n, hn⟩ := exists_nat_gt (1 / ε)
  have hn0 : 0 < n := by
    have : (0 : ℝ) < n := lt_trans (by positivity) hn
    exact_mod_cast this
  have : NeZero (2 * n + 1) := ⟨by omega⟩
  obtain ⟨h1, h2⟩ := kappa_odd_bounds n
  refine ⟨kappa (2 * n + 1), kappa_mem _ (by omega), h1, h2.trans_le ?_⟩
  have hnR : (1 : ℝ) ≤ n := by exact_mod_cast hn0
  have : 1 / ((2 * n + 1 : ℝ) ^ 2) ≤ 1 / (n : ℝ) := by
    apply one_div_le_one_div_of_le (by positivity); nlinarith
  have h3 : 1 / (n : ℝ) < ε := by
    rw [div_lt_iff₀ (by positivity)]; rw [div_lt_iff₀ hε] at hn; linarith
  linarith

/-- **Theorem C(ii)**, accumulation: `4/π` is an accumulation point of `𝒩` and no smaller real
number is. -/
theorem least_accumulation :
    AccPt (4 / Real.pi) (𝓟 normSet) ∧ ∀ x < 4 / Real.pi, ¬ AccPt x (𝓟 normSet) := by
  constructor
  · rw [accPt_iff_nhds]
    intro U hU
    obtain ⟨ε, hε, hball⟩ := Metric.mem_nhds_iff.mp hU
    obtain ⟨y, hy, h1, h2⟩ := approach_below hε
    refine ⟨y, ⟨hball ?_, hy⟩, h2.ne⟩
    rw [Metric.mem_ball, Real.dist_eq, abs_lt]; constructor <;> linarith
  · intro x hx hacc
    set M := (x + 4 / Real.pi) / 2
    have hM : M < 4 / Real.pi := by simp only [M]; linarith
    have hxM : x < M := by simp only [M]; linarith
    have hfin := finite_below hM
    set F := {y : ℝ | ∃ (X Y : Type) (A : X → Y → Bool),
      (∃ t, 0 ≤ t ∧ RectBound A (t ^ 2)) ∧ rnorm A = y ∧ y ≤ M} \ {x}
    have hF : F.Finite := hfin.subset Set.sdiff_subset
    have hU : Set.Iio M ∩ Fᶜ ∈ 𝓝 x :=
      Filter.inter_mem (Iio_mem_nhds hxM) (hF.isClosed.isOpen_compl.mem_nhds (by simp [F]))
    obtain ⟨y, ⟨⟨hyM, hyF⟩, hyN⟩, hyx⟩ := (accPt_iff_nhds.mp hacc) _ hU
    obtain ⟨X, Y, A, hb, hr⟩ := hyN
    exact hyF ⟨⟨X, Y, A, hb, hr, le_of_lt hyM⟩, hyx⟩

/-- **Theorem C(ii)**, order type: `𝒩 ∩ [0, 4/π)` is infinite, and each `𝒩 ∩ [0, x]` with
`x < 4/π` is finite. -/
theorem order_type_omega :
    (normSet ∩ Set.Iio (4 / Real.pi)).Infinite ∧
      ∀ x < 4 / Real.pi, (normSet ∩ Set.Iic x).Finite := by
  constructor
  · intro hfin
    obtain ⟨m, hm⟩ : ∃ m < 4 / Real.pi, ∀ y ∈ normSet ∩ Set.Iio (4 / Real.pi), y ≤ m := by
      rcases (normSet ∩ Set.Iio (4 / Real.pi)).eq_empty_or_nonempty with h | h
      · obtain ⟨y, hy, h1, h2⟩ := approach_below one_pos
        exact absurd (show y ∈ (∅ : Set ℝ) from h ▸ ⟨hy, h2⟩) (Set.notMem_empty y)
      · obtain ⟨m, hmS, hmax⟩ := Set.exists_max_image _ id hfin h
        exact ⟨m, hmS.2, hmax⟩
    obtain ⟨y, hy, h1, h2⟩ := approach_below (show 0 < 4 / Real.pi - m by linarith)
    have := hm.2 y ⟨hy, h2⟩
    linarith
  · intro x hx
    refine (finite_below hx).subset ?_
    rintro y ⟨⟨X, Y, A, hb, hr⟩, hy⟩
    exact ⟨X, Y, A, hb, hr, hr ▸ hy⟩

end SchurIdempotents
