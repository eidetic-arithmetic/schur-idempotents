import SchurIdempotents.HighGirth
import SchurIdempotents.TreeKernel
/-!
# Small restrictions of the high-girth graphs

A small connected set of vertices of the graph of `HighGirth.lean` lies in a region where every
vertex has a unique neighbor closer to a distant vertex `ω`. Taking this neighbor as the parent,
the factorization of `TreeKernel.lean` bounds the Schur norm of every small restriction.
-/
namespace SchurIdempotents
set_option linter.unusedSectionVars false
open Finset SimpleGraph

section Local
variable {a b N : ℕ} [NeZero a] [NeZero b]

noncomputable instance : DecidableEq (LV a b N) := Classical.decEq _

/-- The graph. -/
noncomputable abbrev LG (a b N : ℕ) [NeZero a] [NeZero b] : SimpleGraph (LV a b N) := suppG (liftMask a b N)

/-- Degrees: `a` on the row side, `b` on the column side. -/
lemma LG_degree (v : LV a b N) :
    ((LG a b N).neighborFinset v).card = if side v then a else b := by
  classical
  rcases v with x | y
  · have : (LG a b N).neighborFinset (.inl x) =
        (univ.filter fun y => liftMask a b N x y = true).map ⟨Sum.inr, Sum.inr_injective⟩ := by
      ext w
      rw [mem_neighborFinset]
      rcases w with x' | y <;> simp [LG, suppG, symMask]
    rw [this, card_map, liftMask_row]; simp [side]
  · have : (LG a b N).neighborFinset (.inr y) =
        (univ.filter fun x => liftMask a b N x y = true).map ⟨Sum.inl, Sum.inl_injective⟩ := by
      ext w
      rw [mem_neighborFinset]
      rcases w with x | y' <;> simp [LG, suppG, symMask]
    rw [this, card_map, liftMask_col]; simp [side]

/-- `y` is a neighbor of `v` closer to `ω`. -/
def IsPred (ω v y : LV a b N) : Prop :=
  (LG a b N).Adj y v ∧ (LG a b N).Reachable ω y ∧
    (LG a b N).dist ω v = (LG a b N).dist ω y + 1

open Classical in
/-- The parent. -/
noncomputable def par (ω : LV a b N) (ρ : ℕ) (v : LV a b N) : LV a b N :=
  if h : (LG a b N).dist ω v ≤ ρ ∧ ∃ y, IsPred ω v y then h.2.choose else v

/-- Vertices with a parent. -/
def Reg (ω : LV a b N) (ρ : ℕ) (v : LV a b N) : Prop :=
  (LG a b N).Reachable ω v ∧ 1 ≤ (LG a b N).dist ω v ∧ (LG a b N).dist ω v ≤ ρ

lemma Reg.isPred {ω v : LV a b N} {ρ : ℕ} (h : Reg ω ρ v) : IsPred ω v (par ω ρ v) := by
  obtain ⟨k, hk⟩ : ∃ k, (LG a b N).dist ω v = k + 1 := ⟨(LG a b N).dist ω v - 1, by have := h.2.1; omega⟩
  obtain ⟨y, hy1, hy2, hy3⟩ := exists_pred h.1 hk
  have hex : (LG a b N).dist ω v ≤ ρ ∧ ∃ y, IsPred ω v y :=
    ⟨h.2.2, y, hy1, hy2, by omega⟩
  rw [par, dite_eq_left hex]
  exact hex.2.choose_spec

lemma Reg.unique {ω v y : LV a b N} {ρ : ℕ} (hN : 2 * ρ ≤ N) (h : Reg ω ρ v) (hy : IsPred ω v y) :
    y = par ω ρ v := by
  have h1 := h.isPred
  have h2 := h.2.2
  have e1 := hy.2.2
  have e2 := h1.2.2
  exact pred_unique hN (k := (LG a b N).dist ω y) (by omega) e1 ⟨hy.2.1, rfl⟩
    ⟨h1.2.1, show (LG a b N).dist ω (par ω ρ v) = (LG a b N).dist ω y by omega⟩ hy.1 h1.1

lemma par_of_not_reg {ω v : LV a b N} {ρ : ℕ} (h : ¬ Reg ω ρ v) : par ω ρ v = v := by
  rw [par, dite_eq_right]
  rintro ⟨h1, y, hy⟩
  exact h ⟨hy.2.1.trans hy.1.reachable, by have := hy.2.2; omega, h1⟩

/-- Adjacent reachable vertices differ in distance by exactly one. -/
lemma dist_adj {ω u v : LV a b N} (hu : (LG a b N).Reachable ω u) (h : (LG a b N).Adj u v) :
    (LG a b N).dist ω v = (LG a b N).dist ω u + 1 ∨
      (LG a b N).dist ω u = (LG a b N).dist ω v + 1 := by
  have hv := hu.trans h.reachable
  have hne : (LG a b N).dist ω u ≠ (LG a b N).dist ω v := by
    intro hd
    have h1 := color_of_dist (suppG_bip (liftMask a b N)) ω _ u hu rfl
    have h2 := color_of_dist (suppG_bip (liftMask a b N)) ω _ v hv rfl
    have h3 := suppG_bip (liftMask a b N) _ _ h
    change _ ↔ Even ((LG a b N).dist ω u) at h1
    change _ ↔ Even ((LG a b N).dist ω v) at h2
    rw [hd, ← h2] at h1
    revert h1 h3
    cases side u <;> cases side v <;> cases side ω <;> simp
  rcases h.diff_dist_adj (u := ω) with h1 | h1 | h1 <;> omega

/-- Adjacency in terms of parents. -/
lemma adj_iff_par {ω u v : LV a b N} {ρ : ℕ} (hN : 2 * ρ ≤ N) (hu : Reg ω ρ u) (hv : Reg ω ρ v) :
    (LG a b N).Adj u v ↔ u = par ω ρ v ∨ par ω ρ u = v := by
  constructor
  · intro h
    rcases dist_adj hu.1 h with h1 | h1
    · exact Or.inl (hv.unique hN ⟨h, hu.1, h1⟩)
    · exact Or.inr (hu.unique hN ⟨h.symm, hv.1, h1⟩).symm
  · rintro (h | h)
    · rw [h]; exact hv.isPred.1
    · rw [← h]; exact hu.isPred.1.symm

/-- The number of siblings. -/
lemma sibs_eq {ω u : LV a b N} {ρ : ℕ} (hN : 2 * ρ ≤ N) (hu : Reg ω ρ u)
    (h2 : 2 ≤ (LG a b N).dist ω u) :
    sibs (par ω ρ) u + 1 = if side (par ω ρ u) then a else b := by
  classical
  set q := par ω ρ u with hq
  have hp := hu.isPred
  rw [← hq] at hp
  have hqd := hp.2.2
  have hqreg : Reg ω ρ q := ⟨hp.2.1, by omega, by have := hu.2.2; omega⟩
  have e : (univ.filter fun w => par ω ρ w = par ω ρ u) =
      ((LG a b N).neighborFinset q).erase (par ω ρ q) := by
    ext w
    simp only [mem_filter, mem_univ, true_and, mem_erase, mem_neighborFinset, ← hq]
    constructor
    · intro hw
      by_cases hwr : Reg ω ρ w
      · have h3 := hwr.isPred
        rw [hw] at h3
        refine ⟨fun h => ?_, h3.1⟩
        have h4 := hqreg.isPred.2.2
        rw [← h] at h4
        have := h3.2.2
        omega
      · rw [par_of_not_reg hwr] at hw
        exact absurd (hw ▸ hqreg) hwr
    · rintro ⟨h3, h4⟩
      rcases dist_adj hqreg.1 h4 with h5 | h5
      · have hwr : Reg ω ρ w := ⟨hqreg.1.trans h4.reachable, by omega, by have := hu.2.2; omega⟩
        exact (hwr.unique hN ⟨h4, hqreg.1, h5⟩).symm
      · exact absurd (hqreg.unique hN ⟨h4.symm, hqreg.1.trans h4.reachable, h5⟩) h3
  rw [sibs, e, card_erase_of_mem ((mem_neighborFinset _ _ _).mpr hqreg.isPred.1.symm), LG_degree]
  have : 0 < ((LG a b N).neighborFinset q).card :=
    card_pos.mpr ⟨_, (mem_neighborFinset _ _ _).mpr hqreg.isPred.1.symm⟩
  rw [LG_degree] at this
  omega

/-- Ancestors. -/
lemma reg_iterate {ω v : LV a b N} {ρ : ℕ} (hv : (LG a b N).Reachable ω v)
    (hρ : (LG a b N).dist ω v ≤ ρ) : ∀ i, i ≤ (LG a b N).dist ω v →
      (LG a b N).Reachable ω ((par ω ρ)^[i] v) ∧
      (LG a b N).dist ω ((par ω ρ)^[i] v) = (LG a b N).dist ω v - i ∧
      (side ((par ω ρ)^[i] v) = side v ↔ Even i) := by
  intro i
  induction i with
  | zero => intro _; simp [hv]
  | succ i ih =>
    intro hi
    obtain ⟨h1, h2, h3⟩ := ih (by omega)
    have hr : Reg ω ρ ((par ω ρ)^[i] v) := ⟨h1, by omega, by omega⟩
    have hp := hr.isPred
    rw [Function.iterate_succ_apply']
    refine ⟨hp.2.1, by have := hp.2.2; omega, ?_⟩
    have h4 := suppG_bip (liftMask a b N) _ _ hp.1
    rw [Nat.even_add_one, ← h3]
    revert h4
    cases side (par ω ρ ((par ω ρ)^[i] v)) <;> cases side ((par ω ρ)^[i] v) <;> cases side v <;> simp

/-- There are vertices at every small distance from a vertex. -/
lemma exists_at_dist {ρ : ℕ} (hN : 2 * ρ ≤ N) (ha : 2 ≤ a) (hb : 2 ≤ b) (x : LV a b N) :
    ∀ k ≤ ρ, ∃ w, (LG a b N).Reachable x w ∧ (LG a b N).dist x w = k := by
  classical
  intro k
  induction k with
  | zero => intro _; exact ⟨x, by simp⟩
  | succ k ih =>
    intro hk
    obtain ⟨w, hw1, hw2⟩ := ih (by omega)
    have hdeg : 1 < ((LG a b N).neighborFinset w).card := by
      rw [LG_degree]; split_ifs <;> omega
    obtain ⟨y, hy, y', hy', hne⟩ := one_lt_card.mp hdeg
    rw [mem_neighborFinset] at hy hy'
    by_contra hcon
    push Not at hcon
    have h1 : ∀ z, (LG a b N).Adj w z → (LG a b N).dist x w = (LG a b N).dist x z + 1 := by
      intro z hz
      rcases dist_adj hw1 hz with h | h
      · exact absurd (by omega) (hcon z (hw1.trans hz.reachable))
      · exact h
    have hreg : Reg x ρ w := ⟨hw1, by have := h1 y hy; omega, by omega⟩
    have e1 := hreg.unique hN ⟨hy.symm, hw1.trans hy.reachable, h1 y hy⟩
    have e2 := hreg.unique hN ⟨hy'.symm, hw1.trans hy'.reachable, h1 y' hy'⟩
    exact hne (e1.trans e2.symm)

/-- Sibling coefficients along the ancestors of a row. -/
noncomputable def coR (a b : ℕ) (i : ℕ) : ℝ := if Even i then ((b : ℝ) - 1)⁻¹ else ((a : ℝ) - 1)⁻¹

lemma coR_nonneg {a b : ℕ} (ha : 1 ≤ a) (hb : 1 ≤ b) (i : ℕ) : 0 ≤ coR a b i := by
  have h1 : (1 : ℝ) ≤ a := by exact_mod_cast ha
  have h2 : (1 : ℝ) ≤ b := by exact_mod_cast hb
  rw [coR]; split_ifs <;> exact inv_nonneg.mpr (by linarith)

/-- A bound for masks whose vertices lie in a ball of radius `m`. -/
theorem ball_bound {κ : Type} [Fintype κ] (ha : 2 ≤ a) (hb : 2 ≤ b) {n m : ℕ}
    (hN : 2 * (2 * m + n + 4) ≤ N) (P Q : ℕ → κ → ℝ)
    (hPQ : ∀ i ≤ n, ∀ j ≤ n, ∑ k, P i k * Q j k = coefM (coR a b) (coR b a) i j) {u v : ℝ}
    (hu : (∑ i ∈ range (n + 1), (1 - coR a b i) * ∑ k, P i k ^ 2)
      + pprod (coR a b) n + pprod (coR b a) n ≤ u)
    (hv : (∑ j ∈ range (n + 1), (1 - coR b a j) * ∑ k, Q j k ^ 2)
      + pprod (coR a b) n + pprod (coR b a) n ≤ v) (hu0 : 0 ≤ u)
    {I J : Type} [Fintype I] [Fintype J] (r : I → Fin b × LK a b N) (c : J → Fin a × LK a b N)
    (x0 : LV a b N)
    (hr : ∀ i, (LG a b N).Reachable x0 (.inl (r i)) ∧ (LG a b N).dist x0 (.inl (r i)) ≤ m)
    (hc : ∀ j, (LG a b N).Reachable x0 (.inr (c j)) ∧ (LG a b N).dist x0 (.inr (c j)) ≤ m) :
    SchurBound (fun i j => liftMask a b N (r i) (c j)) (u * v) := by
  classical
  set ρ := 2 * m + n + 4 with hρ
  obtain ⟨ω, hω1, hω2⟩ := exists_at_dist hN ha hb x0 (m + n + 3) (by omega)
  have hloc : ∀ v : LV a b N, (LG a b N).Reachable x0 v → (LG a b N).dist x0 v ≤ m →
      (LG a b N).Reachable ω v ∧ n + 3 ≤ (LG a b N).dist ω v ∧ (LG a b N).dist ω v + 1 ≤ ρ := by
    intro v h1 h2
    have e1 := dist_tri h1 (h1.symm.trans hω1)
    have e2 := dist_tri hω1.symm h1
    rw [(LG a b N).dist_comm (u := v) (v := ω)] at e1
    rw [(LG a b N).dist_comm (u := ω) (v := x0)] at e2
    exact ⟨hω1.symm.trans h1, by omega, by omega⟩
  have hR := fun i => hloc _ (hr i).1 (hr i).2
  have hC := fun j => hloc _ (hc j).1 (hc j).2
  have hregI : ∀ i, Reg ω ρ (.inl (r i)) := fun i =>
    ⟨(hR i).1, by have := (hR i).2.1; omega, by have := (hR i).2.2; omega⟩
  have hregJ : ∀ j, Reg ω ρ (.inr (c j)) := fun j =>
    ⟨(hC j).1, by have := (hC j).2.1; omega, by have := (hC j).2.2; omega⟩
  have hray : ∀ v : LV a b N, (LG a b N).Reachable ω v → n + 3 ≤ (LG a b N).dist ω v →
      (LG a b N).dist ω v + 1 ≤ ρ → ∀ i j, i < j → j ≤ n + 1 →
        (par ω ρ)^[i] v ≠ (par ω ρ)^[j] v := by
    intro v h1 h2 h3 i j hij hj he
    have e1 := (reg_iterate h1 (by omega : _ ≤ ρ) i (by omega)).2.1
    have e2 := (reg_iterate h1 (by omega : _ ≤ ρ) j (by omega)).2.1
    rw [he, e2] at e1; omega
  have hsib : ∀ v : LV a b N, (LG a b N).Reachable ω v → n + 3 ≤ (LG a b N).dist ω v →
      (LG a b N).dist ω v + 1 ≤ ρ → ∀ i ≤ n,
        (sibs (par ω ρ) ((par ω ρ)^[i] v) : ℝ)⁻¹
          = if (side v = true ↔ Even i) then ((b : ℝ) - 1)⁻¹ else ((a : ℝ) - 1)⁻¹ := by
    intro v h1 h2 h3 i hi
    obtain ⟨e1, e2, e3⟩ := reg_iterate h1 (by omega : _ ≤ ρ) i (by omega)
    obtain ⟨-, -, e4⟩ := reg_iterate h1 (by omega : _ ≤ ρ) (i + 1) (by omega)
    have h4 := sibs_eq hN (ω := ω) (u := (par ω ρ)^[i] v) ⟨e1, by omega, by omega⟩ (by omega)
    rw [← Function.iterate_succ_apply' (par ω ρ)] at h4
    have h5 : side ((par ω ρ)^[i.succ] v) = true ↔ ¬ (side v = true ↔ Even i) := by
      rw [Nat.even_add_one] at e4
      change (side ((par ω ρ)^[i.succ] v) = side v ↔ ¬ Even i) at e4
      by_cases hev : Even i <;> simp only [hev, not_true, not_false_iff, iff_true, iff_false] at e4 ⊢ <;>
        revert e4 <;> cases side ((par ω ρ)^[i.succ] v) <;> cases side v <;> simp
    have h6 : (sibs (par ω ρ) ((par ω ρ)^[i] v) : ℝ) + 1
        = if (side v = true ↔ Even i) then (b : ℝ) else a := by
      by_cases h7 : (side v = true ↔ Even i)
      · have h8 : ¬ side ((par ω ρ)^[i.succ] v) = true := fun h => h5.mp h h7
        rw [ite_eq_right h8] at h4
        rw [ite_eq_left h7]; exact_mod_cast h4
      · rw [ite_eq_left (h5.mpr h7)] at h4
        rw [ite_eq_right h7]; exact_mod_cast h4
    have h9 : (sibs (par ω ρ) ((par ω ρ)^[i] v) : ℝ)
        = if (side v = true ↔ Even i) then (b : ℝ) - 1 else a - 1 := by
      split_ifs at h6 ⊢ <;> linarith
    rw [h9]; split_ifs <;> rfl
  refine tree_bound (p := par ω ρ) (fun i => .inl (r i)) (fun j => .inr (c j)) (n := n)
    (g := coR a b) (g' := coR b a) (fun i j => ?_) (fun i l hl => ?_) (fun j l hl => ?_)
    (fun i => hray _ (hR i).1 (hR i).2.1 (hR i).2.2) (fun j => hray _ (hC j).1 (hC j).2.1 (hC j).2.2)
    (prod_nonneg fun i _ => coR_nonneg (by omega) (by omega) i)
    (prod_nonneg fun i _ => coR_nonneg (by omega) (by omega) i) P Q hPQ hu hv hu0
  · have h1 := adj_iff_par hN (hregI i) (hregJ j)
    have h2 : (LG a b N).Adj (.inl (r i)) (.inr (c j)) ↔ liftMask a b N (r i) (c j) = true := Iff.rfl
    have h3 : ¬ ((Sum.inl (r i) : LV a b N) = par ω ρ (.inr (c j)) ∧
        par ω ρ (.inl (r i)) = .inr (c j)) := by
      rintro ⟨e1, e2⟩
      have d1 := (hregJ j).isPred.2.2
      have d2 := (hregI i).isPred.2.2
      rw [← e1] at d1; rw [e2] at d2
      omega
    rw [h2] at h1
    by_cases h4 : (Sum.inl (r i) : LV a b N) = par ω ρ (.inr (c j)) <;>
      by_cases h5 : par ω ρ (.inl (r i)) = (Sum.inr (c j) : LV a b N) <;>
      simp_all
  · rw [hsib _ (hR i).1 (hR i).2.1 (hR i).2.2 l hl]; simp [side, coR]
  · rw [hsib _ (hC j).1 (hC j).2.1 (hC j).2.2 l hl]
    simp only [side, coR, Sum.elim_inr, Bool.false_eq_true, false_iff]
    by_cases h : Even l <;> simp [h]

/-- **Small restrictions are bounded.** -/
theorem small_bound {κ : Type} [Fintype κ] (ha : 2 ≤ a) (hb : 2 ≤ b) {n m : ℕ}
    (hN : 2 * (2 * m + n + 4) ≤ N) (P Q : ℕ → κ → ℝ)
    (hPQ : ∀ i ≤ n, ∀ j ≤ n, ∑ k, P i k * Q j k = coefM (coR a b) (coR b a) i j) {u v : ℝ}
    (hu : (∑ i ∈ range (n + 1), (1 - coR a b i) * ∑ k, P i k ^ 2)
      + pprod (coR a b) n + pprod (coR b a) n ≤ u)
    (hv : (∑ j ∈ range (n + 1), (1 - coR b a j) * ∑ k, Q j k ^ 2)
      + pprod (coR a b) n + pprod (coR b a) n ≤ v) (hu0 : 0 ≤ u)
    {I J : Type} [Fintype I] [Fintype J] (hcard : Fintype.card I + Fintype.card J ≤ m)
    (r : I → Fin b × LK a b N) (c : J → Fin a × LK a b N) :
    SchurBound (fun i j => liftMask a b N (r i) (c j)) (u * v) := by
  classical
  set B : I → J → Bool := fun i j => liftMask a b N (r i) (c j) with hB
  let φ : I ⊕ J → LV a b N := Sum.map r c
  have hφ : ∀ x y, (suppG B).Adj x y → (LG a b N).Adj (φ x) (φ y) := by
    rintro (i | j) (i' | j') h <;> exact h
  let F : suppG B →g LG a b N := ⟨φ, fun {x y} h => hφ x y h⟩
  -- connected vertices are at distance at most `m`
  have hd : ∀ x y, (suppG B).Reachable x y →
      (LG a b N).Reachable (φ x) (φ y) ∧ (LG a b N).dist (φ x) (φ y) ≤ m := by
    intro x y h
    obtain ⟨q, hq⟩ := h.exists_isPath
    refine ⟨⟨q.map F⟩, ?_⟩
    have h1 := (LG a b N).dist_le (q.map F)
    rw [Walk.length_map] at h1
    have h2 := hq.length_lt
    rw [Fintype.card_sum] at h2
    exact h1.trans (by omega)
  refine SchurBound.of_components (C := (suppG B).ConnectedComponent)
    (fun i => (suppG B).connectedComponentMk (.inl i)) (fun j => (suppG B).connectedComponentMk (.inr j))
    (fun i j hij => ConnectedComponent.connectedComponentMk_eq_of_adj (G := suppG B) hij) fun C => ?_
  induction C using ConnectedComponent.ind with
  | h x0 =>
    exact ball_bound ha hb hN P Q hPQ hu hv hu0
      (fun i : {i // (suppG B).connectedComponentMk (.inl i) = (suppG B).connectedComponentMk x0} =>
        r i.1)
      (fun j : {j // (suppG B).connectedComponentMk (.inr j) = (suppG B).connectedComponentMk x0} =>
        c j.1) (φ x0)
      (fun i => hd x0 (.inl i.1) (ConnectedComponent.exact i.2).symm)
      (fun j => hd x0 (.inr j.1) (ConnectedComponent.exact j.2).symm)

end Local

end SchurIdempotents
