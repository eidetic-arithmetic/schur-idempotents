import SchurIdempotents.Graph
/-!
# Distance chains
-/
namespace SchurIdempotents
open Finset SimpleGraph

variable {V : Type*}

/-- Two-coloring. -/
def Bip (G : SimpleGraph V) (c : V → Bool) : Prop := ∀ u v, G.Adj u v → c u ≠ c v

/-- The shape of a distance chain. -/
def Chain (G : SimpleGraph V) (u : V) (L : ℕ) (x : ℕ → V) : Prop :=
  (∀ k ≤ L, G.Reachable u (x k) ∧ G.dist u (x k) = k) ∧ ∀ k < L, G.Adj (x k) (x (k + 1))

lemma Chain.dist_le {G : SimpleGraph V} {u : V} {L : ℕ} {x : ℕ → V} (h : Chain G u L x) {i j : ℕ}
    (hij : i ≤ j) (hj : j ≤ L) : G.Reachable (x i) (x j) ∧ G.dist (x i) (x j) ≤ j - i := by
  induction j, hij using Nat.le_induction with
  | base => simp
  | succ j hij ih =>
    obtain ⟨h1, h2⟩ := ih (by omega)
    have h3 := h.2 j (by omega)
    refine ⟨h1.trans h3.reachable, ?_⟩
    have := h3.reachable.dist_triangle_right (x i)
    rw [dist_eq_one_iff_adj.mpr h3] at this
    omega

lemma dist_tri {G : SimpleGraph V} {a b c : V} (h1 : G.Reachable a b) (h2 : G.Reachable b c) :
    G.dist a c ≤ G.dist a b + G.dist b c := by
  obtain ⟨p, hp⟩ := h1.exists_walk_length_eq_dist
  obtain ⟨q, hq⟩ := h2.exists_walk_length_eq_dist
  rw [← hp, ← hq, ← Walk.length_append]; exact G.dist_le _

/-- The subgraph induced on a set, with all other vertices isolated. -/
def inside (G : SimpleGraph V) (S : Set V) : SimpleGraph V where
  Adj u v := G.Adj u v ∧ u ∈ S ∧ v ∈ S
  symm := ⟨fun _ _ h => ⟨h.1.symm, h.2.2, h.2.1⟩⟩
  loopless := ⟨fun _ h => G.irrefl h.1⟩

end SchurIdempotents
