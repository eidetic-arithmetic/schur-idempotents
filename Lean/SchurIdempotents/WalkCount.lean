import SchurIdempotents.LocalBound
/-!
# Walks in the high-girth graphs

The number of walks of length `n` from `x` to a vertex at distance `k` is the one in the infinite
biregular tree, as long as `n + k` is small. It is computed by a recursion on lists.
-/
namespace SchurIdempotents
set_option linter.unusedSectionVars false
open Finset SimpleGraph Matrix

/-- The number of neighbors one step further from the root, at level `k`. -/
def outDeg (d e : ℕ) (k : ℕ) : ℕ := if k = 0 then d else if k % 2 = 0 then d - 1 else e - 1

/-- One step of the recursion. -/
def stepL (d e : ℕ) (l : List ℕ) : List ℕ :=
  (List.range (l.length + 1)).map fun k =>
    (if k = 0 then 0 else l.getD (k - 1) 0) + outDeg d e k * l.getD (k + 1) 0

/-- Entry `k` is the number of walks of length `n` from the root to a vertex at level `k`. -/
def walkL (d e : ℕ) : ℕ → List ℕ
  | 0 => [1]
  | n + 1 => stepL d e (walkL d e n)

lemma stepL_getD (d e : ℕ) (l : List ℕ) (k : ℕ) : (stepL d e l).getD k 0 =
    (if k = 0 then 0 else l.getD (k - 1) 0) + outDeg d e k * l.getD (k + 1) 0 := by
  by_cases hk : k < l.length + 1
  · rw [List.getD_eq_getElem _ _ (by simpa [stepL] using hk)]
    simp [stepL]
  · rw [List.getD_eq_default _ _ (by simp [stepL]; omega)]
    have h1 : l.getD (k - 1) 0 = 0 := List.getD_eq_default _ _ (by omega)
    have h2 : l.getD (k + 1) 0 = 0 := List.getD_eq_default _ _ (by omega)
    rw [h1, h2]; simp

section
variable {a b N : ℕ} [NeZero a] [NeZero b]

open Classical in
/-- The adjacency matrix over the natural numbers. -/
noncomputable def adN (a b N : ℕ) [NeZero a] [NeZero b] : Matrix (LV a b N) (LV a b N) ℕ :=
  fun u v => if (LG a b N).Adj u v then 1 else 0

/-- Degree of a vertex on the given side. -/
def dg (a b : ℕ) (s : Bool) : ℕ := if s then a else b

theorem walk_count {ρ : ℕ} (hN : 2 * ρ ≤ N) (x : LV a b N) : ∀ n v, (LG a b N).dist x v + n ≤ ρ →
    (adN a b N ^ n) x v = if (LG a b N).Reachable x v
      then (walkL (dg a b (side x)) (dg a b (!side x)) n).getD ((LG a b N).dist x v) 0 else 0 := by
  classical
  intro n
  induction n with
  | zero =>
    intro v _
    rw [pow_zero, Matrix.one_apply]
    by_cases h : x = v
    · subst h; simp [walkL]
    · rw [ite_eq_right h]
      split_ifs with h1
      · have : (LG a b N).dist x v ≠ 0 := fun h0 => h (h1.dist_eq_zero_iff.mp h0)
        rw [walkL, List.getD_eq_default _ _ (by simp; omega)]
      · rfl
  | succ n ih =>
    intro v hv
    set L := walkL (dg a b (side x)) (dg a b (!side x)) n with hL
    rw [pow_succ, Matrix.mul_apply]
    have e0 : ∑ u, (adN a b N ^ n) x u * adN a b N u v
        = ∑ u ∈ (LG a b N).neighborFinset v, (adN a b N ^ n) x u := by
      have : ∀ u, (adN a b N ^ n) x u * adN a b N u v
          = if u ∈ (LG a b N).neighborFinset v then (adN a b N ^ n) x u else 0 := by
        intro u
        by_cases h : (LG a b N).Adj u v
        · have h' : u ∈ (LG a b N).neighborFinset v := (mem_neighborFinset _ _ _).mpr h.symm
          have e : adN a b N u v = 1 := ite_eq_left h
          rw [ite_eq_left h', e, mul_one]
        · have h' : u ∉ (LG a b N).neighborFinset v := fun h1 =>
            h ((mem_neighborFinset _ _ _).mp h1).symm
          have e : adN a b N u v = 0 := ite_eq_right h
          rw [ite_eq_right h', e, mul_zero]
      simp only [this]
      rw [sum_ite_mem, univ_inter]
    rw [e0]
    by_cases hr : (LG a b N).Reachable x v
    · rw [ite_eq_left hr]
      change _ = (stepL _ _ L).getD _ 0
      rw [stepL_getD]
      set k := (LG a b N).dist x v with hk
      -- values at neighbors
      have hval : ∀ u ∈ (LG a b N).neighborFinset v, (adN a b N ^ n) x u
          = L.getD ((LG a b N).dist x u) 0 := by
        intro u hu
        rw [mem_neighborFinset] at hu
        have := dist_adj hr hu
        rw [ih u (by omega), ite_eq_left (hr.trans hu.reachable)]
      rw [sum_congr rfl hval]
      have hside : side v = side x ↔ Even k := color_of_dist (suppG_bip (liftMask a b N)) x k v hr rfl
      have hdeg : ((LG a b N).neighborFinset v).card
          = if k % 2 = 0 then dg a b (side x) else dg a b (!side x) := by
        rw [LG_degree]
        rcases Nat.even_or_odd k with h | h
        · have h1 := hside.mpr h
          rw [ite_eq_left (Nat.even_iff.mp h), h1]; rfl
        · have h1 : side v = !side x := by
            have h2 : ¬ side v = side x := fun h3 => (Nat.not_even_iff_odd.mpr h) (hside.mp h3)
            revert h2; cases side v <;> cases side x <;> simp
          have h3 : k % 2 ≠ 0 := by have := Nat.odd_iff.mp h; omega
          simp only [h3, ite_false, h1]; rfl
      rcases Nat.eq_zero_or_pos k with h0 | hpos
      · -- at the root all neighbors are at level one
        have h1 : ∀ u ∈ (LG a b N).neighborFinset v, L.getD ((LG a b N).dist x u) 0 = L.getD 1 0 := by
          intro u hu
          rw [mem_neighborFinset] at hu
          have := dist_adj hr hu
          rw [show (LG a b N).dist x u = 1 by omega]
        rw [sum_congr rfl h1, sum_const, hdeg, h0]
        simp [outDeg]
      · have hreg : Reg x ρ v := ⟨hr, hpos, by omega⟩
        set q := par x ρ v with hq
        have hp := hreg.isPred
        have hqm : q ∈ (LG a b N).neighborFinset v := (mem_neighborFinset _ _ _).mpr hp.1.symm
        rw [← add_sum_erase _ _ hqm]
        have h1 : ∀ u ∈ ((LG a b N).neighborFinset v).erase q,
            L.getD ((LG a b N).dist x u) 0 = L.getD (k + 1) 0 := by
          intro u hu
          obtain ⟨hne, hu⟩ := mem_erase.mp hu
          rw [mem_neighborFinset] at hu
          rcases dist_adj hr hu with h | h
          · rw [h]
          · exact absurd (hreg.unique hN ⟨hu.symm, hr.trans hu.reachable, h⟩) hne
        have h2 : k = (LG a b N).dist x q + 1 := hp.2.2
        have hk0 : k ≠ 0 := by omega
        have hk1 : (LG a b N).dist x q = k - 1 := by omega
        rw [sum_congr rfl h1, sum_const, card_erase_of_mem hqm, hdeg, hk1, smul_eq_mul]
        simp only [outDeg, hk0, ite_false]
        split_ifs <;> rfl
    · rw [ite_eq_right hr]
      refine sum_eq_zero fun u hu => ?_
      rw [mem_neighborFinset] at hu
      have hu' : ¬ (LG a b N).Reachable x u := fun h => hr (h.trans hu.symm.reachable)
      have : ∀ m w, ¬ (LG a b N).Reachable x w → (adN a b N ^ m) x w = 0 := by
        intro m
        induction m with
        | zero =>
          intro w hw
          rw [pow_zero, Matrix.one_apply, ite_eq_right]
          rintro rfl; exact hw (Reachable.refl _)
        | succ m ihm =>
          intro w hw
          rw [pow_succ, Matrix.mul_apply]
          refine sum_eq_zero fun z _ => ?_
          by_cases hz : (LG a b N).Adj z w
          · rw [ihm z fun h => hw (h.trans hz.reachable), zero_mul]
          · have e : adN a b N z w = 0 := ite_eq_right hz
            rw [e, mul_zero]
      exact this n u hu'

/-- Closed walks. -/
theorem closed_walks {ρ : ℕ} (hN : 2 * ρ ≤ N) (x : LV a b N) {n : ℕ} (hn : n ≤ ρ) :
    (adN a b N ^ n) x x = (walkL (dg a b (side x)) (dg a b (!side x)) n).getD 0 0 := by
  rw [walk_count hN x n x (by simp; omega)]
  simp

end

end SchurIdempotents
