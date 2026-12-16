import SchurIdempotents.DegreeBound
import SchurIdempotents.Reindex
/-!
# Masks on arbitrary index sets

`RectBound A u` bounds the squared Schur norm of every finite restriction of `A`; this is how
the article defines the norm of a mask on arbitrary index sets. Reindexing along arbitrary maps
and transposition preserve these bounds. In particular removing twin rows and columns does not
change the norm of an infinite mask either.
-/
namespace SchurIdempotents
open Finset

variable {X Y X' Y' : Type*}

/-- Reindexing rows and columns of a mask on arbitrary index sets by arbitrary maps. -/
theorem RectBound.reindex {A : X → Y → Bool} {u : ℝ} (h : RectBound A u)
    (φ : X' → X) (ψ : Y' → Y) : RectBound (fun x y => A (φ x) (ψ y)) u := by
  classical
  intro I J _ _ r c _ _
  -- the finitely many rows and columns actually used, indexed by `Fin`
  let R := Set.range (φ ∘ r)
  let Cc := Set.range (ψ ∘ c)
  let er := Fintype.equivFin R
  let ec := Fintype.equivFin Cc
  let r0 : Fin (Fintype.card R) → X := fun a => (er.symm a).1
  let c0 : Fin (Fintype.card Cc) → Y := fun b => (ec.symm b).1
  have hr0 : Function.Injective r0 := fun a b hab =>
    er.symm.injective (Subtype.ext hab)
  have hc0 : Function.Injective c0 := fun a b hab =>
    ec.symm.injective (Subtype.ext hab)
  have hB := h r0 c0 hr0 hc0
  have := hB.reindex (fun i => er ⟨φ (r i), i, rfl⟩) (fun j => ec ⟨ψ (c j), j, rfl⟩)
  simpa [r0, c0] using this

/-- Transposing a mask on arbitrary index sets. -/
theorem RectBound.transpose {A : X → Y → Bool} {u : ℝ} (h : RectBound A u) (hu : 0 ≤ u) :
    RectBound (fun y x => A x y) u := by
  intro I J _ _ r c hr hc
  exact (h c r hc hr).transpose hu

/-- Twin invariance for masks on arbitrary index sets: if `A` and `B` factor through each other
by reindexing, they satisfy the same bounds. -/
theorem rectBound_iff_of_factor {A : X → Y → Bool} {B : X' → Y' → Bool} {u : ℝ}
    (φ : X → X') (ψ : Y → Y') (σ : X' → X) (τ : Y' → Y)
    (hA : ∀ x y, A x y = B (φ x) (ψ y)) (hB : ∀ a b, B a b = A (σ a) (τ b)) :
    RectBound A u ↔ RectBound B u := by
  have eB : (fun a b => A (σ a) (τ b)) = B := funext₂ fun a b => (hB a b).symm
  have eA : (fun x y => B (φ x) (ψ y)) = A := funext₂ fun x y => (hA x y).symm
  exact ⟨fun h => eB ▸ h.reindex σ τ, fun h => eA ▸ h.reindex φ ψ⟩

end SchurIdempotents
