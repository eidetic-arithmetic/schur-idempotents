import SchurIdempotents.Reduction
import SchurIdempotents.Graph
import SchurIdempotents.DegreeBound
import SchurIdempotents.Factorization
import SchurIdempotents.DegreePi
/-!
# Finiteness below `4/π`

For `u < (4/π)²` there is a finite family `𝓑` of finite masks such that the Schur bounds of
every mask `A` with `RectBound A u` are exactly those shared by a subfamily of `𝓑`. Consequently
the Schur norms at most any `M < 4/π` form a finite set.

Proof: reduce twins; pass to the symmetric support on rows ⊕ columns; bound degrees by
`row_degree_lt`; a vertex far from another would give an induced path, excluded by the path
lower bound; so components have bounded size and are reindexings of masks on `Fin a`.
-/
namespace SchurIdempotents
open Finset SimpleGraph

/-! ### Monotonicity and restriction -/

lemma SchurBound.mono {I J : Type*} [Fintype I] [Fintype J] {A : I → J → Bool} {u u' : ℝ}
    (h : SchurBound A u) (huu : u ≤ u') : SchurBound A u' := by
  intro T K hT x
  rcases lt_or_ge K 0 with hK | hK
  · have := hT.isEmpty_of_neg hK
    simp [energy, Matrix.mulVec, dotProduct]
  exact (h T K hT x).trans (mul_le_mul_of_nonneg_right (mul_le_mul_of_nonneg_right huu hK)
    (energy_nonneg x))

lemma RectBound.mono {X Y : Type*} {A : X → Y → Bool} {u u' : ℝ} (h : RectBound A u)
    (huu : u ≤ u') : RectBound A u' := fun r c hr hc => (h r c hr hc).mono huu

lemma SchurBound.rect {I J : Type} [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J]
    {A : I → J → Bool} {u : ℝ} (h : SchurBound A u) : RectBound A u :=
  fun r c _ _ => h.reindex r c

/-! ### The support graph -/

variable {I J : Type} [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J]

/-- The bipartite support graph of `A` on `I ⊕ J`. -/
def suppG (A : I → J → Bool) : SimpleGraph (I ⊕ J) where
  Adj v w := symMask A v w = true
  symm := ⟨fun v w h => by rwa [symMask_comm]⟩
  loopless := ⟨fun v h => by rw [symMask_self] at h; exact Bool.false_ne_true h⟩

instance (A : I → J → Bool) : DecidableRel (suppG A).Adj :=
  fun v w => inferInstanceAs (Decidable (symMask A v w = true))

/-- Degree bound in the support graph of a mask with distinct rows and columns. -/
lemma suppG_degree_le {A : I → J → Bool} {u : ℝ} (hu0 : 0 ≤ u) (D : ℕ)
    (hD : ∀ {X Y : Type} (A : X → Y → Bool), RectBound A u →
      (∀ x y : Y, x ≠ y → ∃ r, A r x ≠ A r y) →
      ∀ (root : X) (s : Finset Y), (∀ y ∈ s, A root y = true) → s.card < D)
    (h : SchurBound A u) (hrow : ∀ i i' : I, i ≠ i' → ∃ j, A i j ≠ A i' j)
    (hcol : ∀ j j' : J, j ≠ j' → ∃ i, A i j ≠ A i j') (v : I ⊕ J) :
    ((suppG A).neighborFinset v).card ≤ D := by
  classical
  rcases v with i | j
  · have hsub : (suppG A).neighborFinset (.inl i) ⊆
        (univ.filter fun j => A i j = true).image Sum.inr := by
      intro w hw
      rw [mem_neighborFinset] at hw
      rcases w with i' | j
      · exact absurd hw (by simp [suppG, symMask])
      · exact mem_image.mpr ⟨j, by simpa [suppG, symMask] using hw, rfl⟩
    refine (card_le_card hsub).trans (card_image_le.trans (le_of_lt ?_))
    exact hD A h.rect hcol i _ (fun y hy => (mem_filter.mp hy).2)
  · have hsub : (suppG A).neighborFinset (.inr j) ⊆
        (univ.filter fun i => A i j = true).image Sum.inl := by
      intro w hw
      rw [mem_neighborFinset] at hw
      rcases w with i | j'
      · exact mem_image.mpr ⟨i, by simpa [suppG, symMask] using hw, rfl⟩
      · exact absurd hw (by simp [suppG, symMask])
    refine (card_le_card hsub).trans (card_image_le.trans (le_of_lt ?_))
    exact hD (fun j i => A i j) (h.transpose hu0).rect (fun i i' hii' => hrow i i' hii') j _
      (fun y hy => (mem_filter.mp hy).2)

/-- No vertex is far from another: a distance chain of length `2N − 1` would make `pathF N`
a reindexing of the symmetric mask. -/
lemma suppG_dist_lt {A : I → J → Bool} {u : ℝ} {N : ℕ} (hfail : ¬ SchurBound (pathF N) u)
    (h : SchurBound (symMask A) u) {x0 w : I ⊕ J} (hr : (suppG A).Reachable x0 w) :
    (suppG A).dist x0 w < 2 * N - 1 := by
  by_contra hc
  push Not at hc
  obtain ⟨x, -, hx, hadj⟩ := exists_chain (G := suppG A) x0 _ w hr rfl
  apply hfail
  have hb := h.reindex (fun i : Fin N => x (2 * i.val + 1)) (fun j : Fin N => x (2 * j.val))
  convert hb using 1
  funext i j
  have hi := i.2; have hj := j.2
  have key := chain_adj_iff (G := suppG A) hx hadj (a := 2 * i.val + 1) (b := 2 * j.val)
    (by omega) (by omega)
  have e : symMask A (x (2 * i.val + 1)) (x (2 * j.val)) = true ↔ (j.val = i.val ∨ j.val = i.val + 1) := by
    rw [show (symMask A (x (2 * i.val + 1)) (x (2 * j.val)) = true) ↔
      (suppG A).Adj (x (2 * i.val + 1)) (x (2 * j.val)) from Iff.rfl, key]
    omega
  simp only [pathF]
  rcases hcase : symMask A (x (2 * i.val + 1)) (x (2 * j.val)) with _ | _
  · rw [hcase] at e; simp only [Bool.false_eq_true, false_iff] at e
    simp [e]
  · rw [hcase] at e; simp only [true_iff] at e
    simp [e]

/-! ### The finite core -/

open Classical in
/-- If every component of the reduced support graph of a finite mask has at most `Bnd` vertices,
its nonnegative Schur bounds are exactly those shared by a subfamily of the masks on `Fin a × Fin a`
with `a ≤ Bnd`. -/
theorem core_of_comp_bound (Bnd : ℕ) (A : I → J → Bool)
    (hsize : ∀ c : (suppG (redMask A)).ConnectedComponent,
      Fintype.card {x // (suppG (redMask A)).connectedComponentMk x = c} ≤ Bnd) :
    ∃ S ⊆ ((range (Bnd + 1)).sigma fun a => (univ : Finset (Fin a → Fin a → Bool))),
      ∀ v : ℝ, 0 ≤ v → (SchurBound A v ↔ ∀ B ∈ S, SchurBound B.2 v) := by
  classical
  have hcomp : ∀ v, SchurBound (symMask (redMask A)) v ↔
      ∀ c : (suppG (redMask A)).ConnectedComponent,
        SchurBound (fun (x : {x // (suppG (redMask A)).connectedComponentMk x = c})
          (y : {y // (suppG (redMask A)).connectedComponentMk y = c}) =>
            symMask (redMask A) x.1 y.1) v := fun v =>
    ⟨fun h c => h.reindex Subtype.val Subtype.val,
     fun h => SchurBound.of_components _ _
      (fun x y hxy => SimpleGraph.ConnectedComponent.connectedComponentMk_eq_of_adj hxy) h⟩
  refine ⟨univ.image fun c : (suppG (redMask A)).ConnectedComponent =>
      (⟨Fintype.card {x // (suppG (redMask A)).connectedComponentMk x = c},
        fun p q => symMask (redMask A)
          ((Fintype.equivFin {x // (suppG (redMask A)).connectedComponentMk x = c}).symm p).1
          ((Fintype.equivFin {x // (suppG (redMask A)).connectedComponentMk x = c}).symm q).1⟩ :
        Σ a : ℕ, Fin a → Fin a → Bool), ?_, ?_⟩
  · intro B hB
    obtain ⟨c, -, rfl⟩ := mem_image.mp hB
    simp only [mem_sigma, mem_range, mem_univ, and_true]
    exact Nat.lt_succ_of_le (hsize c)
  · intro v hv
    have hfin (c : (suppG (redMask A)).ConnectedComponent) :
        SchurBound (fun (x : {x // (suppG (redMask A)).connectedComponentMk x = c})
          (y : {y // (suppG (redMask A)).connectedComponentMk y = c}) =>
            symMask (redMask A) x.1 y.1) v ↔
        SchurBound (fun p q => symMask (redMask A)
          ((Fintype.equivFin {x // (suppG (redMask A)).connectedComponentMk x = c}).symm p).1
          ((Fintype.equivFin {x // (suppG (redMask A)).connectedComponentMk x = c}).symm q).1) v :=
      schurBound_iff_of_factor (Fintype.equivFin _) (Fintype.equivFin _)
        (Fintype.equivFin _).symm (Fintype.equivFin _).symm
        (fun x y => by simp) (fun p q => rfl)
    rw [← schurBound_redMask_iff A, ← schurBound_symMask_iff _ hv, hcomp]
    constructor
    · intro h B hB
      obtain ⟨c, -, rfl⟩ := mem_image.mp hB
      exact (hfin c).mp (h c)
    · intro h c
      exact (hfin c).mpr (h _ (mem_image.mpr ⟨c, mem_univ _, rfl⟩))

/-- The explicit finite family: all square masks of size at most `∑_{k < 2N-1} D^k`. -/
def coreSet (D N : ℕ) : Finset (Σ a : ℕ, Fin a → Fin a → Bool) :=
  (range (∑ k ∈ range (2 * N - 1), D ^ k + 1)).sigma fun a => (univ : Finset (Fin a → Fin a → Bool))

lemma card_coreSet (D N : ℕ) :
    (coreSet D N).card = ∑ a ∈ range (∑ k ∈ range (2 * N - 1), D ^ k + 1), (2 ^ a) ^ a := by
  simp [coreSet, Finset.card_sigma]

/-- The finite core with explicit data: if `pathF N` fails the bound `u < (4/π)²`, then
`coreSet (2^140) N` controls every finite mask with the bound `u`. -/
theorem finite_core_of {u : ℝ} (hu0 : 0 ≤ u) (hu : u < (4 / Real.pi) ^ 2) (N : ℕ)
    (hfail : ¬ SchurBound (pathF N) u) : ∀ (I J : Type) [Fintype I] [Fintype J]
      [DecidableEq I] [DecidableEq J] (A : I → J → Bool), SchurBound A u →
      ∃ S ⊆ coreSet (2 ^ 140) N, ∀ v : ℝ, 0 ≤ v → (SchurBound A v ↔ ∀ B ∈ S, SchurBound B.2 v) := by
  classical
  have hu2 : u < 2 := by
    have hp := Real.pi_gt_three
    have : (4 / Real.pi) ^ 2 < 2 := by
      rw [div_pow, div_lt_iff₀ (by positivity)]; nlinarith
    linarith
  -- the uniform constant `2^140` of `DegreePi.lean`
  have hD : ∀ {X Y : Type} (A : X → Y → Bool), RectBound A u →
      (∀ x y : Y, x ≠ y → ∃ r, A r x ≠ A r y) →
      ∀ (root : X) (s : Finset Y), (∀ y ∈ s, A root y = true) → s.card < 2 ^ 140 :=
    fun A => uniform_row_degree_pi u hu.le A
  unfold coreSet
  generalize (2 : ℕ) ^ 140 = D at hD ⊢
  intro I J _ _ _ _ A hA
  have hA' : SchurBound (redMask A) u := (schurBound_redMask_iff A).mpr hA
  have hsym : SchurBound (symMask (redMask A)) u := (schurBound_symMask_iff _ hu0).mpr hA'
  have hdeg : ∀ v, ((suppG (redMask A)).neighborFinset v).card ≤ D :=
    suppG_degree_le hu0 D hD hA' (redMask_rows_distinct A) (redMask_cols_distinct A)
  have hdist : ∀ x0 w, (suppG (redMask A)).Reachable x0 w →
      (suppG (redMask A)).dist x0 w < 2 * N - 1 :=
    fun x0 w hr => suppG_dist_lt hfail hsym hr
  refine core_of_comp_bound _ A fun c => ?_
  induction c using SimpleGraph.ConnectedComponent.ind with
  | h x0 =>
    rw [Fintype.card_subtype]
    have e : (univ.filter fun x => (suppG (redMask A)).connectedComponentMk x
        = (suppG (redMask A)).connectedComponentMk x0)
        = univ.filter fun x => (suppG (redMask A)).Reachable x0 x := by
      ext x
      simp only [mem_filter, mem_univ, true_and, SimpleGraph.ConnectedComponent.eq]
      exact ⟨fun h => h.symm, fun h => h.symm⟩
    rw [e]
    exact card_reachable_le x0 D _ hdeg (hdist x0)

/-- For `u < (4/π)²` there is a finite family `𝓑` of masks on `Fin a × Fin a` such that the
nonnegative Schur bounds of every finite mask satisfying the bound `u` are exactly those shared by
a subfamily of `𝓑`. -/
theorem finite_core {u : ℝ} (hu0 : 0 ≤ u) (hu : u < (4 / Real.pi) ^ 2) :
    ∃ 𝓑 : Finset (Σ a : ℕ, Fin a → Fin a → Bool), ∀ (I J : Type) [Fintype I] [Fintype J]
      [DecidableEq I] [DecidableEq J] (A : I → J → Bool), SchurBound A u →
      ∃ S ⊆ 𝓑, ∀ v : ℝ, 0 ≤ v → (SchurBound A v ↔ ∀ B ∈ S, SchurBound B.2 v) := by
  obtain ⟨N, -, hfail⟩ := exists_pathF_gt hu
  exact ⟨_, finite_core_of hu0 hu N hfail⟩

/-! ### Masks on arbitrary index sets -/

/-- The finite core for masks on arbitrary index sets, through their finite restrictions. -/
theorem rect_core_of {u : ℝ} (𝓑 : Finset (Σ a : ℕ, Fin a → Fin a → Bool))
    (h𝓑 : ∀ (I J : Type) [Fintype I] [Fintype J]
      [DecidableEq I] [DecidableEq J] (A : I → J → Bool), SchurBound A u →
      ∃ S ⊆ 𝓑, ∀ v : ℝ, 0 ≤ v → (SchurBound A v ↔ ∀ B ∈ S, SchurBound B.2 v)) :
    ∀ (X Y : Type) (A : X → Y → Bool),
      RectBound A u → ∃ S ⊆ 𝓑, ∀ v : ℝ, 0 ≤ v → (RectBound A v ↔ ∀ B ∈ S, SchurBound B.2 v) := by
  classical
  intro X Y A hA
  -- the members of `𝓑` that describe some finite restriction indexed by `Fin m × Fin n`
  let P : (Σ a : ℕ, Fin a → Fin a → Bool) → Prop := fun B =>
    ∃ (m n : ℕ) (r : Fin m → X) (c : Fin n → Y), Function.Injective r ∧ Function.Injective c ∧
      ∃ S' ⊆ 𝓑, (∀ v : ℝ, 0 ≤ v →
        (SchurBound (fun i j => A (r i) (c j)) v ↔ ∀ B' ∈ S', SchurBound B'.2 v)) ∧ B ∈ S'
  refine ⟨𝓑.filter P, filter_subset _ _, fun v hv => ⟨fun h B hB => ?_, fun h => ?_⟩⟩
  · obtain ⟨-, m, n, r, c, hr, hc, S', -, hS', hBS⟩ := mem_filter.mp hB
    exact (hS' v hv).mp (h r c hr hc) B hBS
  · intro I' J' _ _ r c hr hc
    -- move the restriction to `Fin` indices
    let er := Fintype.equivFin I'
    let ec := Fintype.equivFin J'
    have hiff : SchurBound (fun i j => A (r i) (c j)) v ↔
        SchurBound (fun p q => A (r (er.symm p)) (c (ec.symm q))) v :=
      schurBound_iff_of_factor er ec er.symm ec.symm (fun i j => by simp) (fun p q => rfl)
    rw [hiff]
    have hres : SchurBound (fun p q => A (r (er.symm p)) (c (ec.symm q))) u :=
      hA _ _ (hr.comp er.symm.injective) (hc.comp ec.symm.injective)
    obtain ⟨S', hS'sub, hS'⟩ := h𝓑 _ _ _ hres
    refine (hS' v hv).mpr fun B' hB' => h B' (mem_filter.mpr ⟨hS'sub hB', ?_⟩)
    exact ⟨_, _, _, _, hr.comp er.symm.injective, hc.comp ec.symm.injective, S', hS'sub, hS',
      hB'⟩

theorem rect_core {u : ℝ} (hu0 : 0 ≤ u) (hu : u < (4 / Real.pi) ^ 2) :
    ∃ 𝓑 : Finset (Σ a : ℕ, Fin a → Fin a → Bool), ∀ (X Y : Type) (A : X → Y → Bool),
      RectBound A u → ∃ S ⊆ 𝓑, ∀ v : ℝ, 0 ≤ v → (RectBound A v ↔ ∀ B ∈ S, SchurBound B.2 v) := by
  obtain ⟨𝓑, h𝓑⟩ := finite_core hu0 hu
  exact ⟨𝓑, rect_core_of 𝓑 h𝓑⟩

/-- The Schur norm of a mask on arbitrary index sets: the infimum of `t ≥ 0` with every finite
restriction bounded by `t`. -/
noncomputable def rnorm {X Y : Type} (A : X → Y → Bool) : ℝ :=
  sInf {t : ℝ | 0 ≤ t ∧ RectBound A (t ^ 2)}

/-- **Finiteness below `4/π`.** For every `M < 4/π`, the Schur norms at most `M` of bounded idempotent
Schur multipliers, over all index sets, form a finite set. -/
theorem finite_below {M : ℝ} (hM : M < 4 / Real.pi) :
    Set.Finite {x : ℝ | ∃ (X Y : Type) (A : X → Y → Bool),
      (∃ t, 0 ≤ t ∧ RectBound A (t ^ 2)) ∧ rnorm A = x ∧ x ≤ M} := by
  classical
  have hpos : 0 < 4 / Real.pi := by have := Real.pi_pos; positivity
  set M' := (max M 0 + 4 / Real.pi) / 2 with hM'
  have hM'0 : 0 ≤ M' := by have := le_max_right M 0; rw [hM']; positivity
  have hMM' : max M 0 < M' := by
    rw [hM']; have := max_lt hM hpos; linarith
  have hM'4 : M' < 4 / Real.pi := by
    rw [hM']; have := max_lt hM hpos; linarith
  have hu : M' ^ 2 < (4 / Real.pi) ^ 2 := pow_lt_pow_left₀ hM'4 hM'0 two_ne_zero
  obtain ⟨𝓑, h𝓑⟩ := rect_core (sq_nonneg M') hu
  let F : Finset (Σ a : ℕ, Fin a → Fin a → Bool) → ℝ := fun S =>
    sInf {t : ℝ | 0 ≤ t ∧ ∀ B ∈ S, SchurBound B.2 (t ^ 2)}
  refine ((𝓑.powerset : Set (Finset _)).toFinite.image F).subset ?_
  rintro x ⟨X, Y, A, ⟨t0, ht0, hA0⟩, rfl, hxM⟩
  have hne : {t : ℝ | 0 ≤ t ∧ RectBound A (t ^ 2)}.Nonempty := ⟨t0, ht0, hA0⟩
  have hbdd : BddBelow {t : ℝ | 0 ≤ t ∧ RectBound A (t ^ 2)} := ⟨0, fun t ht => ht.1⟩
  -- the infimum is below `M'`, so `A` satisfies the bound `M'²`
  obtain ⟨t, ⟨ht, hAt⟩, htM'⟩ := exists_lt_of_csInf_lt hne
    (lt_of_le_of_lt hxM (lt_of_le_of_lt (le_max_left M 0) hMM'))
  have hAM' : RectBound A (M' ^ 2) := hAt.mono (pow_le_pow_left₀ ht htM'.le 2)
  obtain ⟨S, hS, hiff⟩ := h𝓑 X Y A hAM'
  refine ⟨S, by simpa using hS, ?_⟩
  simp only [F, rnorm]
  congr 1
  ext t
  simp only [Set.mem_ofPred_eq]
  exact ⟨fun ⟨h0, h⟩ => ⟨h0, (hiff _ (sq_nonneg t)).mpr h⟩,
    fun ⟨h0, h⟩ => ⟨h0, (hiff _ (sq_nonneg t)).mp h⟩⟩

/-! ### Finite masks are bounded, and their two bound predicates agree -/

lemma SchurBound.of_fintype {I J : Type} [Fintype I] [Fintype J] (A : I → J → Bool) :
    SchurBound A (Fintype.card I) := by
  classical
  have := SchurBound.of_factorization (A := A) (ι := I) (fun i k => if k = i then 1 else 0)
    (fun j k => if A k j then 1 else 0) (p := 1) (q := Fintype.card I) zero_le_one
    (fun i => by simp) (fun j => ?_) (fun i j => by
      rw [Finset.sum_eq_single i (fun b _ hb => by simp [hb]) (by simp)]; simp)
  · simpa using this
  · calc ∑ k, (if A k j then (1 : ℝ) else 0) ^ 2 ≤ ∑ _k : I, (1 : ℝ) :=
          Finset.sum_le_sum fun k _ => by split_ifs <;> norm_num
      _ = Fintype.card I := by simp

lemma rectBound_iff_schurBound {I J : Type} [Fintype I] [Fintype J] [DecidableEq I]
    [DecidableEq J] (A : I → J → Bool) (v : ℝ) : RectBound A v ↔ SchurBound A v :=
  ⟨fun h => h id id Function.injective_id Function.injective_id, fun h => h.rect⟩

end SchurIdempotents
