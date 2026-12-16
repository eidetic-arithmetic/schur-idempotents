import SchurIdempotents.Reindex
/-!
# Components

Lemma 3.1(b) of the article: if the support of a mask is block diagonal for labelings
`ci` of rows and `cj` of columns, then a Schur bound holding on every block holds for the mask.
-/
namespace SchurIdempotents
open Finset Matrix

variable {I J C : Type*} [Fintype I] [Fintype J]

/-- Splitting a sum over a type into a subtype and its complement. -/
lemma sum_split (p : J → Prop) [DecidablePred p] (f : J → ℝ) :
    ∑ j, f j = ∑ a : Subtype p, f a + ∑ a : {j // ¬ p j}, f a :=
  (Fintype.sum_subtype_add_sum_subtype p f).symm

/-- Extending a vector on a subtype by zero preserves its energy and its pairings. -/
lemma extend_zero (q : J → Prop) [DecidablePred q] (y : Subtype q → ℝ) (g : J → ℝ) :
    energy (fun j => if h : q j then y ⟨j, h⟩ else 0) = energy y ∧
    ∑ j, g j * (if h : q j then y ⟨j, h⟩ else 0) = ∑ b : Subtype q, g b * y b := by
  constructor
  · rw [energy, sum_split q,
      Finset.sum_eq_zero (s := univ) (fun (a : {j // ¬ q j}) _ => by simp [a.2]), add_zero]
    exact Finset.sum_congr rfl fun a _ => by simp [a.2]
  · rw [sum_split q,
      Finset.sum_eq_zero (s := univ) (fun (a : {j // ¬ q j}) _ => by simp [a.2]), add_zero]
    exact Finset.sum_congr rfl fun a _ => by simp [a.2]

/-- Compression to a block preserves operator bounds. -/
lemma OpBound.compress {T : Matrix I J ℝ} {K : ℝ} (hT : OpBound T K) (p : I → Prop) (q : J → Prop)
    [DecidablePred p] [DecidablePred q] :
    OpBound (fun (i : Subtype p) (j : Subtype q) => T i j) K := by
  intro y
  obtain ⟨hE, -⟩ := extend_zero q y (fun _ => 0)
  have hout (a : Subtype p) :
      ((fun (i : Subtype p) (j : Subtype q) => T i j) *ᵥ y) a
        = (T *ᵥ fun j => if h : q j then y ⟨j, h⟩ else 0) a := by
    simp only [mulVec, dotProduct]
    exact ((extend_zero q y (fun j => T a j)).2).symm
  calc energy ((fun (i : Subtype p) (j : Subtype q) => T i j) *ᵥ y)
      = ∑ a : Subtype p, (T *ᵥ fun j => if h : q j then y ⟨j, h⟩ else 0) a ^ 2 := by
        simp only [energy, hout]
    _ ≤ energy (T *ᵥ fun j => if h : q j then y ⟨j, h⟩ else 0) := by
        rw [energy, sum_split p]
        exact le_add_of_nonneg_right (Finset.sum_nonneg fun _ _ => sq_nonneg _)
    _ ≤ K * energy y := by rw [← hE]; exact hT _

variable [Fintype C] [DecidableEq C]

/-- Lemma 3.1(b): a Schur bound on every block of a block-diagonal mask holds for the mask. -/
theorem SchurBound.of_components {A : I → J → Bool} {u : ℝ} (ci : I → C) (cj : J → C)
    (hA : ∀ i j, A i j = true → ci i = cj j)
    (hb : ∀ c, SchurBound (fun (i : {i // ci i = c}) (j : {j // cj j = c}) => A i j) u) :
    SchurBound A u := by
  intro T K hT x
  -- restriction of the input to each column block
  have hrow (i : I) : ((fun i j => if A i j then T i j else 0) *ᵥ x) i
      = ((fun (a : {i // ci i = ci i}) (b : {j // cj j = ci i}) =>
            if A a b then T a b else 0) *ᵥ fun b => x b) ⟨i, rfl⟩ := by
    simp only [mulVec, dotProduct]
    rw [sum_split (fun j => cj j = ci i)]
    have h0 : ∑ a : {j // ¬ cj j = ci i}, (if A i a then T i a else 0) * x a = 0 :=
      Finset.sum_eq_zero fun a _ => by
        have : A i a = false := by
          by_contra hc; exact a.2 (hA i a (by simpa using hc)).symm
        simp [this]
    rw [h0, add_zero]
  calc energy ((fun i j => if A i j then T i j else 0) *ᵥ x)
      = ∑ c, ∑ i ∈ univ.filter (ci · = c),
          ((fun i j => if A i j then T i j else 0) *ᵥ x) i ^ 2 :=
        (energy_fiberwise ci _).symm
    _ = ∑ c, energy ((fun (a : {i // ci i = c}) (b : {j // cj j = c}) =>
            if A a b then T a b else 0) *ᵥ fun b => x b) := by
        refine Finset.sum_congr rfl fun c _ => ?_
        rw [energy, Finset.sum_subtype (univ.filter (ci · = c)) (p := (ci · = c)) (by simp)]
        refine Finset.sum_congr rfl fun a _ => ?_
        obtain ⟨i, hi⟩ := a
        subst hi
        rw [hrow i]; rfl
    _ ≤ ∑ c, u * K * energy (fun b : {j // cj j = c} => x b) :=
        Finset.sum_le_sum fun c _ =>
          hb c _ K (hT.compress (ci · = c) (cj · = c)) _
    _ = u * K * energy x := by
        rw [← Finset.mul_sum, ← energy_fiberwise cj x]
        congr 1
        refine Finset.sum_congr rfl fun c _ => ?_
        rw [energy, Finset.sum_subtype (univ.filter (cj · = c)) (p := (cj · = c)) (by simp)]

end SchurIdempotents
