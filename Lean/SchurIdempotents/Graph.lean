import Mathlib
/-!
# Distance chains and balls

For a vertex `w` at distance `L` from `u`, stepping back along distance layers gives a chain
`x 0, …, x L = w` with `dist u (x k) = k`. Adjacent vertices have distances differing by at
most one, so such a chain is an induced path. In a graph of degree at most `D` the vertices
at distance `k` number at most `D^k`.
-/
namespace SchurIdempotents
open Finset SimpleGraph

variable {V : Type*} {G : SimpleGraph V}

/-- A vertex at distance `k+1` has a neighbor at distance `k`. -/
lemma exists_pred {u w : V} {k : ℕ} (hr : G.Reachable u w) (hk : G.dist u w = k + 1) :
    ∃ x, G.Adj x w ∧ G.Reachable u x ∧ G.dist u x = k := by
  obtain ⟨q, hq⟩ := hr.symm.exists_walk_length_eq_dist
  rw [dist_comm, hk] at hq
  cases q with
  | nil => simp at hq
  | @cons _ x _ hadj q' =>
    simp only [Walk.length_cons, add_left_inj] at hq
    refine ⟨x, hadj.symm, ⟨q'.reverse⟩, le_antisymm ?_ ?_⟩
    · rw [dist_comm]; exact hq ▸ dist_le q'
    · have h1 := (hadj.symm.reachable).dist_triangle_right u
      rw [dist_eq_one_iff_adj.mpr hadj.symm, hk] at h1
      omega

/-- A distance chain ending at `w`. -/
lemma exists_chain (u : V) : ∀ (L : ℕ) (w : V), G.Reachable u w → G.dist u w = L →
    ∃ x : ℕ → V, x L = w ∧ (∀ k ≤ L, G.Reachable u (x k) ∧ G.dist u (x k) = k) ∧
      ∀ k < L, G.Adj (x k) (x (k + 1)) := by
  intro L
  induction L with
  | zero => intro w hr hd; exact ⟨fun _ => w, rfl, fun k hk => by
      obtain rfl : k = 0 := by omega
      exact ⟨hr, hd⟩, fun k hk => absurd hk (by omega)⟩
  | succ L ih =>
    intro w hr hd
    obtain ⟨p, hpw, hpr, hpd⟩ := exists_pred hr hd
    obtain ⟨x, hxL, hx, hadj⟩ := ih p hpr hpd
    refine ⟨fun k => if k = L + 1 then w else x k, by simp, fun k hk => ?_, fun k hk => ?_⟩
    · by_cases h : k = L + 1
      · simp [h, hr, hd]
      · simp only [h, ite_false]; exact hx k (by omega)
    · by_cases h : k = L
      · subst h; simp [hxL, hpw]
      · have h1 : k ≠ L + 1 := by omega
        have h2 : k + 1 ≠ L + 1 := by omega
        simp only [h1, h2, ite_false]; exact hadj k (by omega)

/-- A distance chain is an induced path: vertices two or more steps apart are not adjacent. -/
lemma chain_not_adj {u : V} {L : ℕ} {x : ℕ → V}
    (hx : ∀ k ≤ L, G.Reachable u (x k) ∧ G.dist u (x k) = k) {i j : ℕ} (hj : j ≤ L)
    (hij : i + 1 < j) : ¬ G.Adj (x i) (x j) := by
  intro h
  have hi := (hx i (by omega)).2
  have hj' := (hx j hj).2
  rcases h.diff_dist_adj (u := u) with h1 | h1 | h1 <;> omega

/-- Distinct positions on a distance chain are distinct vertices. -/
lemma chain_injective {u : V} {L : ℕ} {x : ℕ → V}
    (hx : ∀ k ≤ L, G.Reachable u (x k) ∧ G.dist u (x k) = k) {i j : ℕ} (hi : i ≤ L)
    (hj : j ≤ L) (h : x i = x j) : i = j := by
  have := (hx i hi).2; have := (hx j hj).2
  rw [h] at *; omega

/-- Adjacency along a chain is exactly adjacency of consecutive positions. -/
lemma chain_adj_iff {u : V} {L : ℕ} {x : ℕ → V}
    (hx : ∀ k ≤ L, G.Reachable u (x k) ∧ G.dist u (x k) = k)
    (hadj : ∀ k < L, G.Adj (x k) (x (k + 1))) {a b : ℕ} (ha : a ≤ L) (hb : b ≤ L) :
    G.Adj (x a) (x b) ↔ a = b + 1 ∨ b = a + 1 := by
  constructor
  · intro h
    rcases lt_trichotomy a b with hab | rfl | hab
    · by_contra hc
      exact chain_not_adj hx hb (by omega) h
    · exact absurd h (G.irrefl)
    · by_contra hc
      exact chain_not_adj hx ha (by omega) h.symm
  · rintro (rfl | rfl)
    · exact (hadj b (by omega)).symm
    · exact hadj a (by omega)

variable [Fintype V] [DecidableEq V] [DecidableRel G.Adj]

/-- Vertices at distance exactly `k`, in a graph of degree at most `D`, number at most `D^k`. -/
lemma card_sphere_le (u : V) (D : ℕ) (hD : ∀ v, (G.neighborFinset v).card ≤ D) (k : ℕ) :
    (univ.filter fun w => G.Reachable u w ∧ G.dist u w = k).card ≤ D ^ k := by
  classical
  induction k with
  | zero =>
    refine (card_le_one.mpr fun a ha b hb => ?_).trans (by simp)
    simp only [mem_filter, mem_univ, true_and] at ha hb
    rw [← ha.1.dist_eq_zero_iff.mp ha.2, ← hb.1.dist_eq_zero_iff.mp hb.2]
  | succ k ih =>
    have hsub : (univ.filter fun w => G.Reachable u w ∧ G.dist u w = k + 1) ⊆
        (univ.filter fun w => G.Reachable u w ∧ G.dist u w = k).biUnion (fun x => G.neighborFinset x) := by
      intro w hw
      simp only [mem_filter, mem_univ, true_and] at hw
      obtain ⟨x, hxw, hxr, hxd⟩ := exists_pred hw.1 hw.2
      exact mem_biUnion.mpr ⟨x, by simp [hxr, hxd], (mem_neighborFinset _ _ _).mpr hxw⟩
    calc _ ≤ _ := card_le_card hsub
      _ ≤ ∑ x ∈ univ.filter (fun w => G.Reachable u w ∧ G.dist u w = k),
            (G.neighborFinset x).card := card_biUnion_le
      _ ≤ ∑ x ∈ univ.filter (fun w => G.Reachable u w ∧ G.dist u w = k), D :=
            sum_le_sum fun x _ => hD x
      _ = _ * D := by rw [sum_const, smul_eq_mul]
      _ ≤ D ^ k * D := Nat.mul_le_mul_right _ ih
      _ = D ^ (k + 1) := (pow_succ _ _).symm

/-- If every vertex reachable from `u` is at distance less than `L`, the component of `u`
has at most `∑_{k<L} D^k` vertices. -/
lemma card_reachable_le (u : V) (D L : ℕ) (hD : ∀ v, (G.neighborFinset v).card ≤ D)
    (hL : ∀ w, G.Reachable u w → G.dist u w < L) :
    (univ.filter fun w => G.Reachable u w).card ≤ ∑ k ∈ range L, D ^ k := by
  classical
  have hsub : (univ.filter fun w => G.Reachable u w) ⊆
      (range L).biUnion fun k => univ.filter fun w => G.Reachable u w ∧ G.dist u w = k := by
    intro w hw
    simp only [mem_filter, mem_univ, true_and] at hw
    exact mem_biUnion.mpr ⟨G.dist u w, mem_range.mpr (hL w hw), by simp [hw]⟩
  exact (card_le_card hsub).trans (card_biUnion_le.trans
    (sum_le_sum fun k _ => card_sphere_le u D hD k))

end SchurIdempotents
