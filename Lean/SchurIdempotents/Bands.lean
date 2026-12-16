import SchurIdempotents.Chains
import SchurIdempotents.DegreeFour
import SchurIdempotents.PathSharp
/-!
# Support graphs of degree four, and banded masks

The support graph of a reduced mask of norm below `9/7` has maximum degree at most four. A graph with
labelled distance layers is a banded mask.
-/
namespace SchurIdempotents
set_option linter.unusedSectionVars false
open Finset Matrix SimpleGraph

variable {I J : Type} [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J]

/-- The two sides of the support graph. -/
def side : I ⊕ J → Bool := Sum.elim (fun _ => true) fun _ => false

lemma suppG_bip (A : I → J → Bool) : Bip (suppG A) side := by
  rintro (i | j) (i' | j') h <;> simp_all [suppG, symMask, side]

/-- Degree at most four in the reduced support graph. -/
lemma suppG_degree_le_four {A : I → J → Bool} {u : ℝ} (hu0 : 0 ≤ u) (hu : u < 81 / 49)
    (h : SchurBound A u) (hrow : ∀ i i' : I, i ≠ i' → ∃ j, A i j ≠ A i' j)
    (hcol : ∀ j j' : J, j ≠ j' → ∃ i, A i j ≠ A i j') (v : I ⊕ J) :
    ((suppG A).neighborFinset v).card ≤ 4 := by
  classical
  rcases v with i | j
  · have hsub : (suppG A).neighborFinset (.inl i) ⊆
        (univ.filter fun j => A i j = true).image Sum.inr := by
      intro w hw
      rw [mem_neighborFinset] at hw
      rcases w with i' | j
      · exact absurd hw (by simp [suppG, symMask])
      · exact mem_image.mpr ⟨j, by simpa [suppG, symMask] using hw, rfl⟩
    refine (card_le_card hsub).trans (card_image_le.trans ?_)
    exact row_degree_le_four hu h.rect hcol i _ (fun y hy => (mem_filter.mp hy).2)
  · have hsub : (suppG A).neighborFinset (.inr j) ⊆
        (univ.filter fun i => A i j = true).image Sum.inl := by
      intro w hw
      rw [mem_neighborFinset] at hw
      rcases w with i | j'
      · exact mem_image.mpr ⟨i, by simpa [suppG, symMask] using hw, rfl⟩
      · exact absurd hw (by simp [suppG, symMask])
    refine (card_le_card hsub).trans (card_image_le.trans ?_)
    have hT : RectBound (fun j i => A i j) u := (h.transpose hu0).rect
    exact row_degree_le_four (A := fun j i => A i j) hu hT (fun i i' hii' => hrow i i' hii') j _
      (fun y hy => (mem_filter.mp hy).2)

/-- In a bipartite graph the color is determined by the parity of the distance. -/
lemma color_of_dist {V : Type*} {G : SimpleGraph V} {col : V → Bool} (hcol : Bip G col) (x : V) :
    ∀ k w, G.Reachable x w → G.dist x w = k → (col w = col x ↔ Even k) := by
  intro k
  induction k with
  | zero => intro w hr hd; rw [hr.dist_eq_zero_iff.mp hd]; simp
  | succ k ih =>
    intro w hr hd
    obtain ⟨y, hyw, hyr, hyd⟩ := exists_pred hr hd
    have h1 := ih y hyr hyd
    have h2 := hcol _ _ hyw
    rw [Nat.even_add_one, ← h1]
    revert h2; cases col y <;> cases col w <;> cases col x <;> simp

/-- Vertices arranged in `N` layers of width `W`. -/
abbrev Lay (N W : ℕ) := Fin N × Fin W

/-- The symmetric mask with the given edges between consecutive layers. -/
def bandMask {N W : ℕ} (g : Fin N → Fin W → Fin W → Bool) (p q : Lay N W) : Bool :=
  if p.1.val + 1 = q.1.val then g p.1 p.2 q.2
  else if q.1.val + 1 = p.1.val then g q.1 q.2 p.2 else false

/-- Adding zero rows and columns does not change Schur bounds. -/
lemma schurBound_extend {C Λ : Type} [Fintype C] [Fintype Λ] [DecidableEq C] [DecidableEq Λ]
    {B : C → C → Bool} {M : Λ → Λ → Bool} {v : ℝ} (hv : 0 ≤ v) (e : C → Λ)
    (he : Function.Injective e) (h1 : ∀ x y, B x y = M (e x) (e y))
    (h2 : ∀ p q, M p q = true → p ∈ Set.range e ∧ q ∈ Set.range e) :
    SchurBound B v ↔ SchurBound M v := by
  classical
  constructor
  · intro h
    refine SchurBound.of_components (C := Bool) (fun p => decide (p ∈ Set.range e))
      (fun q => decide (q ∈ Set.range e)) (fun p q hpq => by simp [h2 p q hpq]) fun b => ?_
    cases b
    · have hz : SchurBound (fun (p : {p // decide (p ∈ Set.range e) = false})
          (q : {q // decide (q ∈ Set.range e) = false}) => M p.1 q.1) 0 := by
        intro T K _ x
        have : ∀ (p : {p // decide (p ∈ Set.range e) = false})
            (q : {q // decide (q ∈ Set.range e) = false}), M p.1 q.1 = false := by
          intro p q
          by_contra hne
          have := (h2 p.1 q.1 (by simpa using hne)).1
          have hp := p.2
          rw [decide_eq_false_iff_not] at hp
          exact hp this
        simp [energy, Matrix.mulVec, dotProduct, this]
      exact hz.mono hv
    · have hs : ∀ p : {p // decide (p ∈ Set.range e) = true}, ∃ x, e x = p.1 := fun p =>
        of_decide_eq_true p.2
      choose r hr using hs
      have h3 := h.reindex r r
      refine (congrArg (fun B => SchurBound B v) ?_).mpr h3
      funext p q
      rw [h1, hr, hr]
  · intro h
    have h3 := h.reindex e e
    refine (congrArg (fun B => SchurBound B v) ?_).mpr h3
    funext x y
    exact h1 x y

end SchurIdempotents
