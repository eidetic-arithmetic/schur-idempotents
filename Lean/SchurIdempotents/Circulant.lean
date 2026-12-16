import SchurIdempotents.Reindex
/-!
# Circulant contractions

A discrete Plancherel identity on `ZMod N`, and the consequence that a circulant matrix whose
Fourier multipliers have modulus at most one is a contraction. Only the real parts of its
entries are used later, and these form a real contraction as well.
-/
namespace SchurIdempotents
open Finset Matrix Complex ComplexConjugate

variable {N : ℕ} [NeZero N]

/-- The standard character `j ↦ exp(2πij/N)`. -/
noncomputable abbrev ech (j : ZMod N) : ℂ := ZMod.stdAddChar j

lemma ech_add (a b : ZMod N) : ech (a + b) = ech a * ech b := AddChar.map_add_eq_mul _ a b

lemma ech_zero : ech (0 : ZMod N) = 1 := AddChar.map_zero_eq_one _

lemma ech_mul_conj (x : ZMod N) : ech x * conj (ech x) = 1 := by
  rw [mul_conj, ech, ZMod.stdAddChar_apply, normSq_eq_norm_sq, Circle.norm_coe]; simp

lemma conj_ech (x : ZMod N) : conj (ech x) = ech (-x) := by
  have h1 : ech x * ech (-x) = 1 := by rw [← ech_add, add_neg_cancel, ech_zero]
  calc conj (ech x) = conj (ech x) * (ech x * ech (-x)) := by rw [h1, mul_one]
    _ = (ech x * conj (ech x)) * ech (-x) := by ring
    _ = ech (-x) := by rw [ech_mul_conj, one_mul]

lemma sum_ech (t : ZMod N) : ∑ i, ech (t * i) = if t = 0 then (N : ℂ) else 0 := by
  split_ifs with h
  · simp [h]
  · exact AddChar.sum_eq_zero_of_ne_one (ZMod.isPrimitive_stdAddChar N h)

/-- Discrete Plancherel identity. -/
lemma plancherel (a : ZMod N → ℂ) :
    ∑ i, normSq (∑ m, a m * ech (m * i)) = N * ∑ m, normSq (a m) := by
  have h1 (i : ZMod N) : (∑ m, a m * ech (m * i)) * conj (∑ m, a m * ech (m * i))
      = ∑ m, ∑ m', a m * conj (a m') * ech ((m - m') * i) := by
    rw [map_sum, Finset.sum_mul_sum]
    refine Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun m' _ => ?_
    rw [map_mul, conj_ech, sub_mul, sub_eq_add_neg, ech_add]; ring
  have h2 (m m' : ZMod N) : ∑ i, a m * conj (a m') * ech ((m - m') * i)
      = if m' = m then a m * conj (a m) * N else 0 := by
    rw [← Finset.mul_sum, sum_ech]
    by_cases h : m' = m
    · subst h; simp
    · have : m - m' ≠ 0 := sub_ne_zero.mpr (Ne.symm h)
      simp [h, this]
  have key : ∑ i, (∑ m, a m * ech (m * i)) * conj (∑ m, a m * ech (m * i))
      = N * ∑ m, a m * conj (a m) := by
    calc ∑ i, (∑ m, a m * ech (m * i)) * conj (∑ m, a m * ech (m * i))
        = ∑ i, ∑ m, ∑ m', a m * conj (a m') * ech ((m - m') * i) :=
          Finset.sum_congr rfl fun i _ => h1 i
      _ = ∑ m, ∑ i, ∑ m', a m * conj (a m') * ech ((m - m') * i) := Finset.sum_comm
      _ = ∑ m, ∑ m', ∑ i, a m * conj (a m') * ech ((m - m') * i) :=
          Finset.sum_congr rfl fun m _ => Finset.sum_comm
      _ = ∑ m, ∑ m', (if m' = m then a m * conj (a m) * N else 0) :=
          Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun m' _ => h2 m m'
      _ = ∑ m, a m * conj (a m) * N := by
          refine Finset.sum_congr rfl fun m _ => ?_
          rw [Finset.sum_ite_eq']; simp
      _ = N * ∑ m, a m * conj (a m) := by
          rw [Finset.mul_sum]; exact Finset.sum_congr rfl fun m _ => by ring
  have hns (z : ℂ) : (normSq z : ℂ) = z * conj z := (mul_conj z).symm
  exact_mod_cast (by simpa [hns] using key : (∑ i, (normSq (∑ m, a m * ech (m * i)) : ℂ))
    = N * ∑ m, (normSq (a m) : ℂ))

/-- The circulant matrix with Fourier multipliers `μ`. -/
noncomputable def circ (μ : ZMod N → ℂ) (i j : ZMod N) : ℂ :=
  (N : ℂ)⁻¹ * ∑ m, μ m * ech (m * (i - j))

/-- A circulant matrix whose multipliers have modulus at most one is a contraction. -/
lemma circ_contract (μ : ZMod N → ℂ) (hμ : ∀ m, normSq (μ m) ≤ 1) (x : ZMod N → ℂ) :
    ∑ i, normSq (∑ j, circ μ i j * x j) ≤ ∑ j, normSq (x j) := by
  obtain ⟨xh, hxh⟩ : ∃ xh : ZMod N → ℂ, xh = fun m => ∑ j, x j * ech (j * (-m)) := ⟨_, rfl⟩
  have hrow (i : ZMod N) :
      ∑ j, circ μ i j * x j = ∑ m, ((N : ℂ)⁻¹ * μ m * xh m) * ech (m * i) := by
    simp only [circ, hxh, Finset.sum_mul, Finset.mul_sum]
    rw [Finset.sum_comm]
    refine Finset.sum_congr rfl fun m _ => Finset.sum_congr rfl fun j _ => ?_
    have : m * (i - j) = m * i + j * (-m) := by ring
    rw [this, ech_add]; ring
  have hx : ∑ m, normSq (xh m) = N * ∑ j, normSq (x j) := by
    rw [← plancherel x, hxh]
    exact Fintype.sum_equiv (Equiv.neg _) _ _ fun m => rfl
  have hN : (0 : ℝ) < N := by exact_mod_cast Nat.pos_of_ne_zero (NeZero.ne N)
  rw [Finset.sum_congr rfl fun i _ => by rw [hrow i], plancherel]
  calc (N : ℝ) * ∑ m, normSq ((N : ℂ)⁻¹ * μ m * xh m)
      = (N : ℝ)⁻¹ * ∑ m, normSq (μ m) * normSq (xh m) := by
        simp only [normSq_mul, normSq_inv, normSq_natCast, Finset.mul_sum]
        refine Finset.sum_congr rfl fun m _ => ?_
        field_simp
    _ ≤ (N : ℝ)⁻¹ * ∑ m, normSq (xh m) := by
        refine mul_le_mul_of_nonneg_left (Finset.sum_le_sum fun m _ => ?_) (by positivity)
        exact mul_le_of_le_one_left (normSq_nonneg _) (hμ m)
    _ = ∑ j, normSq (x j) := by rw [hx]; field_simp

/-- The real parts of a contractive circulant form a real contraction. -/
lemma circ_re_opBound (μ : ZMod N → ℂ) (hμ : ∀ m, normSq (μ m) ≤ 1) :
    OpBound (fun i j => (circ μ i j).re) 1 := by
  intro y
  have hrow (i : ZMod N) : ((fun i j => (circ μ i j).re) *ᵥ y) i
      = (∑ j, circ μ i j * (y j : ℂ)).re := by
    simp [mulVec, dotProduct, Complex.re_sum]
  calc energy ((fun i j => (circ μ i j).re) *ᵥ y)
      = ∑ i, (∑ j, circ μ i j * (y j : ℂ)).re ^ 2 := by simp only [energy, hrow]
    _ ≤ ∑ i, normSq (∑ j, circ μ i j * (y j : ℂ)) :=
        Finset.sum_le_sum fun i _ => by rw [sq]; exact re_sq_le_normSq _
    _ ≤ ∑ j, normSq (y j : ℂ) := circ_contract μ hμ _
    _ = 1 * energy y := by simp [energy, normSq_ofReal, sq]

end SchurIdempotents
