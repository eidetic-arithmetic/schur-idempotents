import SchurIdempotents.Chains
/-!
# Graphs without a long path carrying a pendant vertex

Let `G` be a finite connected bipartite graph in which different vertices have different
neighborhoods, and suppose that `G` contains no induced path of length `2K` with a further vertex
adjacent only to its middle. If the diameter of `G` is large, `G` is a cycle, or a path with bounded
pieces attached at its two ends.
-/
namespace SchurIdempotents
set_option linter.unusedSectionVars false
open Finset SimpleGraph

section Structure
variable {V : Type*} {G : SimpleGraph V} {col : V → Bool} {K : ℕ}

/-- An induced path with `2K + 1` vertices and a vertex adjacent only to its middle. -/
def HasY (G : SimpleGraph V) (K : ℕ) : Prop :=
  ∃ (x : ℕ → V) (w : V), (∀ i j, i ≤ 2 * K → j ≤ 2 * K → (G.Adj (x i) (x j) ↔ i + 1 = j ∨ j + 1 = i)) ∧
    ∀ i, i ≤ 2 * K → (G.Adj w (x i) ↔ i = K)

/-- Different vertices have different neighborhoods. -/
def TwinFree (G : SimpleGraph V) : Prop := ∀ u v, u ≠ v → ∃ w, ¬ (G.Adj w u ↔ G.Adj w v)

/-- A geodesic. -/
def Geo (G : SimpleGraph V) (L : ℕ) (x : ℕ → V) : Prop :=
  ∀ i j, i ≤ j → j ≤ L → G.dist (x i) (x j) = j - i

variable (hG : G.Connected) (hcol : Bip G col)

include hG in
lemma dtri (u v w : V) : G.dist u w ≤ G.dist u v + G.dist v w := hG.dist_triangle

lemma dadj {u v : V} (h : G.Adj u v) : G.dist u v = 1 := dist_eq_one_iff_adj.mpr h

lemma Geo.adj_iff {L : ℕ} {x : ℕ → V} (h : Geo G L x) {i j : ℕ} (hi : i ≤ L) (hj : j ≤ L) :
    G.Adj (x i) (x j) ↔ i + 1 = j ∨ j + 1 = i := by
  rw [← dist_eq_one_iff_adj]
  rcases le_total i j with hij | hij
  · rw [h i j hij hj]; omega
  · rw [G.dist_comm, h j i hij hi]; omega

lemma Geo.inj {L : ℕ} {x : ℕ → V} (h : Geo G L x) {i j : ℕ} (hi : i ≤ L) (hj : j ≤ L)
    (e : x i = x j) : i = j := by
  rcases le_total i j with hij | hij
  · have := h i j hij hj; rw [e, G.dist_self] at this; omega
  · have := h j i hij hi; rw [e, G.dist_self] at this; omega

lemma Geo.sub {L : ℕ} {x : ℕ → V} (h : Geo G L x) {s L' : ℕ} (hs : s + L' ≤ L) :
    Geo G L' fun i => x (s + i) := fun i j hij hj => by
  rw [h (s + i) (s + j) (by omega) (by omega)]; omega

lemma Geo.rev {L : ℕ} {x : ℕ → V} (h : Geo G L x) : Geo G L fun i => x (L - i) := fun i j hij hj => by
  rw [G.dist_comm, h (L - j) (L - i) (by omega) (by omega)]; omega

lemma Geo.hasY {L : ℕ} {x : ℕ → V} (h : Geo G L x) {w : V} {c : ℕ} (h1 : K ≤ c) (h2 : c + K ≤ L)
    (hw : ∀ i, i ≤ L → (G.Adj w (x i) ↔ i = c)) : HasY G K := by
  refine ⟨fun i => x (c - K + i), w, fun i j hi hj => ?_, fun i hi => ?_⟩
  · rw [h.adj_iff (by omega) (by omega)]; omega
  · rw [hw _ (by omega)]; omega

include hG hcol in
lemma Geo.nbr {L : ℕ} {x : ℕ → V} (h : Geo G L x) {w : V} {i j : ℕ} (hij : i ≤ j) (hj : j ≤ L)
    (h1 : G.Adj w (x i)) (h2 : G.Adj w (x j)) : j = i ∨ j = i + 2 := by
  have h3 := dtri hG (x i) w (x j)
  rw [dadj h1.symm, dadj h2, h i j hij hj] at h3
  have h4 : j ≠ i + 1 := by
    rintro rfl
    have e1 := hcol _ _ h1
    have e2 := hcol _ _ h2
    have e3 := hcol _ _ ((h.adj_iff (by omega) hj).mpr (Or.inl rfl))
    revert e1 e2 e3
    cases col w <;> cases col (x i) <;> cases col (x (i + 1)) <;> simp
  omega

include hG in
lemma Geo.replace {L : ℕ} {x : ℕ → V} (h : Geo G L x) {w : V} {j : ℕ} (h0 : 1 ≤ j) (hj : j + 1 ≤ L)
    (h1 : G.Adj w (x (j - 1))) (h2 : G.Adj w (x (j + 1))) : Geo G L (Function.update x j w) := by
  have lo : ∀ i, i < j → G.dist (x i) w = j - i := by
    intro i hi
    have a1 := dtri hG (x i) (x (j - 1)) w
    have a2 := dtri hG (x i) w (x (j + 1))
    rw [h i (j - 1) (by omega) (by omega), dadj h1.symm] at a1
    rw [h i (j + 1) (by omega) hj, dadj h2] at a2
    omega
  have hi' : ∀ i, j < i → i ≤ L → G.dist w (x i) = i - j := by
    intro i hi hiL
    have a1 := dtri hG w (x (j + 1)) (x i)
    have a2 := dtri hG (x (j - 1)) w (x i)
    rw [h (j + 1) i (by omega) hiL, dadj h2] at a1
    rw [h (j - 1) i (by omega) hiL, dadj h1.symm] at a2
    omega
  intro a b hab hb
  by_cases ha : a = j
  · subst ha
    by_cases hb' : b = a
    · subst hb'; simp
    · rw [Function.update_self, Function.update_of_ne hb']
      exact hi' b (by omega) hb
  · rw [Function.update_of_ne ha]
    by_cases hb' : b = j
    · subst hb'; rw [Function.update_self]; exact lo a (by omega)
    · rw [Function.update_of_ne hb']; exact h a b hab hb

include hG hcol in
lemma twin_aux {L : ℕ} {x : ℕ → V} (h : Geo G L x) {w u : V} {j : ℕ} (h0 : K + 2 ≤ j)
    (hj : j + K + 2 ≤ L) (h1 : G.Adj w (x (j - 1))) (h2 : G.Adj w (x (j + 1)))
    (hu : G.Adj u w) (hu' : ¬ G.Adj u (x j)) : HasY G K := by
  have h' := h.replace hG (by omega) (by omega) h1 h2
  have hj' : G.Adj u (Function.update x j w j) := by rw [Function.update_self]; exact hu
  have key : ∀ i, i ≤ L → i ≠ j → G.Adj u (x i) → i = j + 2 ∨ i + 2 = j := by
    intro i hi hij ha
    have ha' : G.Adj u (Function.update x j w i) := by rwa [Function.update_of_ne hij]
    rcases le_total i j with hle | hle
    · have := h'.nbr hG hcol hle (by omega) ha' hj'; omega
    · have := h'.nbr hG hcol hle hi hj' ha'; omega
  by_cases hex : ∃ i, i ≤ L ∧ i ≠ j ∧ G.Adj u (x i)
  · obtain ⟨i, hi, hij, ha⟩ := hex
    have hi2 := key i hi hij ha
    refine h.hasY (w := u) (c := i) (by omega) (by omega) fun i' hi' => ⟨fun ha2 => ?_, ?_⟩
    · have hne : i' ≠ j := fun e => hu' (e ▸ ha2)
      have hi3 := key i' hi' hne ha2
      rcases le_total i i' with hle | hle
      · have := h.nbr hG hcol hle hi' ha ha2; omega
      · have := h.nbr hG hcol hle hi ha2 ha; omega
    · rintro rfl; exact ha
  · push Not at hex
    refine h'.hasY (w := u) (c := j) (by omega) (by omega) fun i hi => ⟨fun ha => ?_, ?_⟩
    · by_contra hne
      rw [Function.update_of_ne hne] at ha
      exact hex i hi hne ha
    · rintro rfl; exact hj'

include hG hcol in
lemma no_twin (htw : TwinFree G) (hno : ¬ HasY G K) {L : ℕ} {x : ℕ → V} (h : Geo G L x) {w : V}
    {j : ℕ} (h0 : K + 2 ≤ j) (hj : j + K + 2 ≤ L) (h1 : G.Adj w (x (j - 1)))
    (h2 : G.Adj w (x (j + 1))) : w = x j := by
  by_contra hne
  obtain ⟨u, hu⟩ := htw w (x j) hne
  by_cases hw : G.Adj u w
  · exact hno (twin_aux hG hcol h h0 hj h1 h2 hw fun h' => hu ⟨fun _ => h', fun _ => hw⟩)
  · have hx : G.Adj u (x j) := by
      by_contra h'; exact hu ⟨fun a => absurd a hw, fun a => absurd a h'⟩
    have h' := h.replace hG (by omega) (by omega) h1 h2
    refine hno (twin_aux hG hcol h' (w := x j) (u := u) h0 hj ?_ ?_ hx ?_)
    · rw [Function.update_of_ne (by omega), h.adj_iff (by omega) (by omega)]; omega
    · rw [Function.update_of_ne (by omega), h.adj_iff (by omega) (by omega)]; omega
    · rwa [Function.update_self]

include hG hcol in
/-- **Local lemma.** A vertex in the middle of a geodesic has no further neighbors. -/
theorem inner_nbr (htw : TwinFree G) (hno : ¬ HasY G K) {L : ℕ} {x : ℕ → V} (h : Geo G L x) {w : V}
    {c : ℕ} (h0 : K + 3 ≤ c) (hc : c + K + 3 ≤ L) (hw : G.Adj (x c) w) :
    w = x (c - 1) ∨ w = x (c + 1) := by
  by_contra hne
  push Not at hne
  refine hno (h.hasY (w := w) (c := c) (by omega) (by omega) fun i hi => ⟨fun ha => ?_, ?_⟩)
  · by_contra hic
    rcases le_total i c with hle | hle
    · have e := h.nbr hG hcol hle (by omega) ha hw.symm
      refine hne.1 (no_twin hG hcol htw hno h (j := c - 1) (by omega) (by omega) ?_ ?_)
      · rwa [show c - 1 - 1 = i by omega]
      · rw [show c - 1 + 1 = c by omega]; exact hw.symm
    · have e := h.nbr hG hcol hle hi hw.symm ha
      refine hne.2 (no_twin hG hcol htw hno h (j := c + 1) (by omega) (by omega) ?_ ?_)
      · rw [show c + 1 - 1 = c by omega]; exact hw.symm
      · rwa [show c + 1 + 1 = i by omega]
  · rintro rfl; exact hw.symm

/-! ### Cuts -/

include hG in
/-- A set that can be left only through `s`. -/
lemma cut_dist {X : V → Prop} {s t : V} (hX : ∀ v v', X v → ¬ X v' → G.Adj v v' → v = s)
    (ht : ¬ X t) {v : V} (hv : X v) : G.dist v s + G.dist s t ≤ G.dist v t := by
  obtain ⟨q, hq⟩ := hG.exists_walk_length_eq_dist v t
  rw [← hq]
  clear hq
  induction q with
  | nil => exact absurd hv ht
  | @cons u v' t hadj q ih =>
    rw [Walk.length_cons]
    by_cases h' : X v'
    · have := ih ht h'
      have h2 := dtri hG u v' s
      rw [dadj hadj] at h2
      omega
    · have e := hX u v' hv h' hadj
      subst e
      have := G.dist_le (Walk.cons hadj q)
      rw [Walk.length_cons] at this
      rw [G.dist_self]; omega

include hG in
lemma closed_all {S : V → Prop} (hS : ∀ v w, S v → G.Adj v w → S w) {a : V} (ha : S a) (v : V) : S v := by
  obtain ⟨q⟩ := hG.preconnected a v
  induction q with
  | nil => exact ha
  | cons hadj _ ih => exact ih (hS _ _ ha hadj)

/-! ### The middle of a long geodesic -/

section Middle
variable {L A : ℕ} {p : ℕ → V} {M : Set V}

/-- The situation in the middle of a geodesic: the vertices `p i`, `A ≤ i ≤ L - A`, form `M` and have
no neighbors outside the geodesic. -/
structure Mid (G : SimpleGraph V) (L A : ℕ) (p : ℕ → V) (M : Set V) : Prop where
  geo : Geo G L p
  hA : 1 ≤ A
  hL : 6 * A ≤ L
  mem : ∀ v, v ∈ M ↔ ∃ i, A ≤ i ∧ i + A ≤ L ∧ v = p i
  nbr : ∀ i, A ≤ i → i + A ≤ L → ∀ w, G.Adj (p i) w → w = p (i - 1) ∨ w = p (i + 1)

lemma Mid.rev (h : Mid G L A p M) : Mid G L A (fun i => p (L - i)) M where
  geo := h.geo.rev
  hA := h.hA
  hL := h.hL
  mem v := by
    rw [h.mem]
    constructor
    · rintro ⟨i, h1, h2, rfl⟩; exact ⟨L - i, by omega, by omega, by congr 1; omega⟩
    · rintro ⟨i, h1, h2, rfl⟩; exact ⟨L - i, by omega, by omega, rfl⟩
  nbr i h1 h2 w hw := by
    rcases h.nbr (L - i) (by omega) (by omega) w hw with e | e
    · right; rw [e]; exact congrArg p (by omega)
    · left; rw [e]; exact congrArg p (by have := h.hA; omega)

lemma Mid.notMem (h : Mid G L A p M) {i : ℕ} (hi : i ≤ L) (h' : i < A ∨ L < i + A) : p i ∉ M := by
  rw [h.mem]
  rintro ⟨j, h1, h2, e⟩
  have := h.geo.inj hi (by omega) e
  omega

/-- A neighbor of `M` outside `M` is one of the two ends. -/
lemma Mid.boundary (h : Mid G L A p M) {u : V} (hu : u ∉ M) {i : ℕ} (h1 : A ≤ i) (h2 : i + A ≤ L)
    (hadj : G.Adj (p i) u) : (i = A ∧ u = p (A - 1)) ∨ (i + A = L ∧ u = p (L - A + 1)) := by
  rcases h.nbr i h1 h2 u hadj with e | e
  · left
    have : i = A := by
      by_contra hne
      exact hu ((h.mem u).mpr ⟨i - 1, by omega, by omega, e⟩)
    subst this; exact ⟨rfl, e⟩
  · right
    have : i + A = L := by
      by_contra hne
      exact hu ((h.mem u).mpr ⟨i + 1, by omega, by omega, e⟩)
    exact ⟨this, by rw [e]; congr 1; omega⟩

/-- The graph without its middle. -/
abbrev Out (G : SimpleGraph V) (M : Set V) : SimpleGraph V := inside G Mᶜ

lemma out_reach_notMem {a v : V} (ha : a ∉ M) (h : (Out G M).Reachable a v) : v ∉ M := by
  obtain ⟨q⟩ := h
  induction q with
  | nil => exact ha
  | cons hadj _ ih => exact ih hadj.2.2

include hG in
lemma Mid.cover (h : Mid G L A p M) (v : V) :
    (Out G M).Reachable (p (A - 1)) v ∨ (Out G M).Reachable (p (L - A + 1)) v ∨ v ∈ M := by
  have := h.hA; have := h.hL
  have n1 : p (A - 1) ∉ M := h.notMem (by omega) (by omega)
  have n2 : p (L - A + 1) ∉ M := h.notMem (by omega) (by omega)
  refine closed_all hG (S := fun v => (Out G M).Reachable (p (A - 1)) v ∨
    (Out G M).Reachable (p (L - A + 1)) v ∨ v ∈ M) ?_ (a := p (A - 1)) (Or.inl Reachable.rfl) v
  intro v w hv hadj
  by_cases hw : w ∈ M
  · exact Or.inr (Or.inr hw)
  rcases hv with hv | hv | hv
  · exact Or.inl (hv.trans (Adj.reachable ⟨hadj, out_reach_notMem n1 hv, hw⟩))
  · exact Or.inr (Or.inl (hv.trans (Adj.reachable ⟨hadj, out_reach_notMem n2 hv, hw⟩)))
  · obtain ⟨i, h1, h2, rfl⟩ := (h.mem v).mp hv
    rcases h.boundary hw h1 h2 hadj with ⟨-, rfl⟩ | ⟨-, rfl⟩
    · exact Or.inl Reachable.rfl
    · exact Or.inr (Or.inl Reachable.rfl)

include hG in
/-- If the two ends are not connected outside the middle, distances from one side pass through the
end of that side. -/
lemma Mid.side_dist (h : Mid G L A p M) (hsep : ¬ (Out G M).Reachable (p (A - 1)) (p (L - A + 1)))
    {v : V} (hv : (Out G M).Reachable (p (A - 1)) v) :
    G.dist v (p (A - 1)) + (L - A + 1) ≤ G.dist v (p L) := by
  have := h.hA; have := h.hL
  have n1 : p (A - 1) ∉ M := h.notMem (by omega) (by omega)
  have hend : ∀ j, L - A + 1 ≤ j → j ≤ L → (Out G M).Reachable (p (L - A + 1)) (p j) := by
    intro j hj
    induction j, hj using Nat.le_induction with
    | base => intro _; exact Reachable.rfl
    | succ j hj ih =>
      intro hjL
      refine (ih (by omega)).trans (Adj.reachable ⟨?_, h.notMem (by omega) (by omega),
        h.notMem hjL (by omega)⟩)
      exact (h.geo.adj_iff (by omega) hjL).mpr (Or.inl rfl)
  have h1 := cut_dist hG (X := fun v => (Out G M).Reachable (p (A - 1)) v) (s := p (A - 1))
    (t := p L) ?_ (fun h' => hsep (h'.trans (hend L (by omega) le_rfl).symm)) hv
  · rw [h.geo (A - 1) L (by omega) le_rfl] at h1
    omega
  · intro v v' hv hv' hadj
    have hvM := out_reach_notMem n1 hv
    by_cases hM : v' ∈ M
    · obtain ⟨i, h1, h2, rfl⟩ := (h.mem v').mp hM
      rcases h.boundary hvM h1 h2 hadj.symm with ⟨-, e⟩ | ⟨-, e⟩
      · exact e
      · exact absurd (e ▸ hv) hsep
    · exact absurd (hv.trans (Adj.reachable ⟨hadj, hvM, hM⟩)) hv'

include hG in
/-- **Case 1.** The layers in the middle are single vertices, and the far end is bounded. -/
theorem Mid.path_case (h : Mid G L A p M) (hdiam : ∀ u v, G.dist u v ≤ L)
    (hsep : ¬ (Out G M).Reachable (p (A - 1)) (p (L - A + 1))) (v : V)
    (hv : 2 * A ≤ G.dist (p 0) v + 1) :
    (G.dist (p 0) v + A ≤ L → v = p (G.dist (p 0) v)) ∧
      (L < G.dist (p 0) v + A → G.dist (p (L - A + 1)) v < A) := by
  have hA := h.hA; have hL := h.hL
  have hsep' : ¬ (Out G M).Reachable (p (L - (A - 1))) (p (L - (L - A + 1))) := fun h' => hsep (by
    rw [show L - (A - 1) = L - A + 1 by omega, show L - (L - A + 1) = A - 1 by omega] at h'
    exact h'.symm)
  rcases h.cover hG v with hc | hc | hc
  · have h1 := h.side_dist hG hsep hc
    have h2 := hdiam v (p L)
    have h3 := dtri hG (p 0) (p (A - 1)) v
    rw [h.geo 0 (A - 1) (by omega) (by omega), G.dist_comm (u := p (A - 1))] at h3
    omega
  · have h1 := h.rev.side_dist hG hsep' (v := v) (by
      rwa [show L - (A - 1) = L - A + 1 by omega])
    simp only [Nat.sub_self] at h1
    rw [show L - (A - 1) = L - A + 1 by omega, G.dist_comm (v := p 0)] at h1
    have h2 := hdiam (p 0) v
    refine ⟨fun h3 => by omega, fun _ => ?_⟩
    rw [G.dist_comm]; omega
  · obtain ⟨i, h1, h2, rfl⟩ := (h.mem v).mp hc
    rw [h.geo 0 i (by omega) (by omega)] at hv ⊢
    simp only [Nat.sub_zero]
    exact ⟨fun _ => trivial, fun h3 => by omega⟩

/-! ### Case 2: a cycle -/

/-- A shortest path between the two ends outside the middle. -/
structure Link (G : SimpleGraph V) (L A : ℕ) (p : ℕ → V) (M : Set V) (l : ℕ) (q : ℕ → V) : Prop where
  first : q 0 = p (A - 1)
  last : q l = p (L - A + 1)
  adj : ∀ j < l, (Out G M).Adj (q j) (q (j + 1))
  dist : ∀ i j, i ≤ j → j ≤ l → (Out G M).dist (q i) (q j) = j - i

lemma walk_up {H : SimpleGraph V} {q : ℕ → V} {l : ℕ} (h : ∀ j < l, H.Adj (q j) (q (j + 1))) {i : ℕ} :
    ∀ j, i ≤ j → j ≤ l → ∃ w : H.Walk (q i) (q j), w.length = j - i := by
  intro j hij
  induction j, hij using Nat.le_induction with
  | base => intro _; exact ⟨Walk.nil, by simp⟩
  | succ j hij ih =>
    intro hj
    obtain ⟨w, hw⟩ := ih (by omega)
    exact ⟨w.append (Walk.cons (h j (by omega)) Walk.nil), by
      rw [Walk.length_append, hw]; simp; omega⟩

lemma exists_link (h : Mid G L A p M)
    (hr : (Out G M).Reachable (p (A - 1)) (p (L - A + 1))) :
    ∃ l q, Link G L A p M l q ∧ L - 2 * A + 2 ≤ l := by
  have hA := h.hA; have hL := h.hL
  obtain ⟨l, hl⟩ : ∃ l, (Out G M).dist (p (A - 1)) (p (L - A + 1)) = l := ⟨_, rfl⟩
  obtain ⟨q, hq, hq1, hq2⟩ := exists_chain (G := Out G M) (p (A - 1)) l _ hr hl
  have h0 : q 0 = p (A - 1) := ((hq1 0 (by omega)).1.dist_eq_zero_iff.mp (hq1 0 (by omega)).2).symm
  refine ⟨l, q, ⟨h0, hq, hq2, fun i j hij hj => ?_⟩, ?_⟩
  · obtain ⟨w, hw⟩ := walk_up hq2 j hij hj
    have h1 := (Out G M).dist_le w
    have h2 := (hq1 i (by omega)).1.dist_triangle_left (q j)
    rw [(hq1 i (by omega)).2, (hq1 j hj).2] at h2
    omega
  · obtain ⟨w, hw⟩ := hr.exists_walk_length_eq_dist
    have h1 := G.dist_le (w.mapLe (show Out G M ≤ G from fun _ _ h => h.1))
    rw [Walk.length_map, hw, hl, h.geo (A - 1) (L - A + 1) (by omega) (by omega)] at h1
    omega

lemma Link.rev {l : ℕ} {q : ℕ → V} (hA : 1 ≤ A) (hL : 6 * A ≤ L) (h : Link G L A p M l q) :
    Link G L A (fun i => p (L - i)) M l fun j => q (l - j) where
  first := by simp only [Nat.sub_zero, h.last]; exact congrArg p (by omega)
  last := by simp only [Nat.sub_self, h.first]; exact congrArg p (by omega)
  adj j hj := by
    have := (h.adj (l - (j + 1)) (by omega)).symm
    rwa [show l - (j + 1) + 1 = l - j by omega] at this
  dist i j hij hj := by
    rw [(Out G M).dist_comm, h.dist (l - j) (l - i) (by omega) (by omega)]; omega

include hG in
/-- Short walks do not use the middle to change sides. -/
lemma Mid.trunc (h : Mid G L A p M) (hr : (Out G M).Reachable (p (A - 1)) (p (L - A + 1)))
    {u w : V} (hw : w ∉ M) (t : G.Walk u w) :
    (u ∉ M → min (2 * A) ((Out G M).dist u w) ≤ t.length) ∧
    ∀ i, A ≤ i → i + A ≤ L → u = p i → min (2 * A) (min (i + 1 - A + (Out G M).dist (p (A - 1)) w)
      (L - A + 1 - i + (Out G M).dist (p (L - A + 1)) w)) ≤ t.length := by
  have hA := h.hA; have hL := h.hL
  have n1 : p (A - 1) ∉ M := h.notMem (by omega) (by omega)
  have n2 : p (L - A + 1) ∉ M := h.notMem (by omega) (by omega)
  have hall : ∀ v, v ∉ M → (Out G M).Reachable (p (A - 1)) v := fun v hv => by
    rcases h.cover hG v with hc | hc | hc
    · exact hc
    · exact hr.trans hc
    · exact absurd hc hv
  induction t with
  | nil =>
    refine ⟨fun _ => by simp, fun i h1 h2 e => absurd ((h.mem _).mpr ⟨i, h1, h2, e⟩) hw⟩
  | @cons u u' w hadj t ih =>
    obtain ⟨ih1, ih2⟩ := ih hw
    rw [Walk.length_cons]
    refine ⟨fun hu => ?_, fun i h1 h2 e => ?_⟩
    · by_cases hu' : u' ∈ M
      · obtain ⟨i, h1, h2, rfl⟩ := (h.mem u').mp hu'
        have h3 := ih2 i h1 h2 rfl
        rcases h.boundary hu h1 h2 hadj.symm with ⟨e1, rfl⟩ | ⟨e1, rfl⟩ <;> omega
      · have h3 := ih1 hu'
        have h4 : (Out G M).Adj u u' := ⟨hadj, hu, hu'⟩
        have h5 := h4.reachable.dist_triangle_left w
        rw [dist_eq_one_iff_adj.mpr h4] at h5
        omega
    · subst e
      by_cases hu' : u' ∈ M
      · obtain ⟨i', h1', h2', rfl⟩ := (h.mem u').mp hu'
        have h3 := ih2 i' h1' h2' rfl
        have h4 := (h.geo.adj_iff (by omega) (by omega)).mp hadj
        omega
      · have h3 := ih1 hu'
        rcases h.boundary hu' h1 h2 hadj with ⟨e1, rfl⟩ | ⟨e1, rfl⟩ <;> omega

/-- The closed path formed by the middle and the link. -/
def loop (L A : ℕ) (p q : ℕ → V) (i : ℕ) : V :=
  if i ≤ L - 2 * A + 2 then p (L - A + 1 - i) else q (i - (L - 2 * A + 2))

section Loop
variable {l : ℕ} {q : ℕ → V}

lemma loop_low (i : ℕ) (hi : i ≤ L - 2 * A + 2) : loop L A p q i = p (L - A + 1 - i) := by
  rw [loop, ite_eq_left hi]

lemma loop_high (h : Mid G L A p M) (hq : Link G L A p M l q) (i : ℕ) (hi : L - 2 * A + 2 ≤ i) :
    loop L A p q i = q (i - (L - 2 * A + 2)) := by
  have hA := h.hA; have hL := h.hL
  rcases hi.eq_or_lt with e | hlt
  · rw [← e, loop_low _ le_rfl, Nat.sub_self, hq.first]; exact congrArg p (by omega)
  · rw [loop, ite_eq_right (by omega)]

lemma Link.notMem (h : Mid G L A p M) (hq : Link G L A p M l q) (hl : L - 2 * A + 2 ≤ l) {j : ℕ}
    (hj : j ≤ l) : q j ∉ M := by
  rcases hj.eq_or_lt with rfl | hlt
  · have := (hq.adj (j - 1) (by omega)).2.2
    rwa [show j - 1 + 1 = j by omega] at this
  · exact (hq.adj j hlt).2.1

lemma loop_adj (h : Mid G L A p M) (hq : Link G L A p M l q) {i : ℕ}
    (hi : i < L - 2 * A + 2 + l) : G.Adj (loop L A p q i) (loop L A p q (i + 1)) := by
  have hA := h.hA; have hL := h.hL
  by_cases h1 : i < L - 2 * A + 2
  · rw [loop_low _ h1.le, loop_low _ (by omega), h.geo.adj_iff (by omega) (by omega)]; omega
  · rw [loop_high h hq _ (by omega), loop_high h hq _ (by omega),
      show i + 1 - (L - 2 * A + 2) = i - (L - 2 * A + 2) + 1 by omega]
    exact (hq.adj _ (by omega)).1

include hG in
/-- Short pieces of the closed path are geodesics. -/
lemma loop_geo (h : Mid G L A p M) (hq : Link G L A p M l q) (hl : L - 2 * A + 2 ≤ l) {i j : ℕ}
    (hij : i ≤ j) (hj : j ≤ L - 2 * A + 2 + l) (hs : j ≤ i + 2 * A) :
    G.dist (loop L A p q i) (loop L A p q j) = j - i := by
  have hA := h.hA; have hL := h.hL
  have hr : (Out G M).Reachable (p (A - 1)) (p (L - A + 1)) := by
    obtain ⟨w, -⟩ := walk_up hq.adj l (Nat.zero_le _) le_rfl
    rw [hq.first, hq.last] at w; exact ⟨w⟩
  apply le_antisymm
  · obtain ⟨w, hw⟩ := walk_up (H := G) (q := loop L A p q) (l := L - 2 * A + 2 + l)
      (fun i hi => loop_adj h hq hi) j hij hj
    exact hw ▸ G.dist_le w
  by_cases h1 : j ≤ L - 2 * A + 2
  · rw [loop_low _ h1, loop_low _ (by omega), G.dist_comm, h.geo _ _ (by omega) (by omega)]; omega
  rw [loop_high h hq j (by omega)]
  have hw := hq.notMem h hl (j := j - (L - 2 * A + 2)) (by omega)
  obtain ⟨t, ht⟩ := hG.exists_walk_length_eq_dist (loop L A p q i) (q (j - (L - 2 * A + 2)))
  rw [← ht]
  obtain ⟨h2, h3⟩ := h.trunc hG hr hw t
  clear ht
  generalize t.length = τ at h2 h3 ⊢
  by_cases h4 : L - 2 * A + 2 ≤ i
  · have e := loop_high h hq i h4
    have h5 := h2 (by rw [e]; exact hq.notMem h hl (by omega))
    rw [e, hq.dist _ _ (by omega) (by omega)] at h5
    omega
  · have e := loop_low (L := L) (A := A) (p := p) (q := q) i (by omega)
    have h5 := h3 (L - A + 1 - i) (by omega) (by omega) e
    rw [← hq.first, ← hq.last, hq.dist _ _ (by omega) (by omega), (Out G M).dist_comm (u := q l),
      hq.dist _ _ (by omega) (by omega)] at h5
    omega

include hG hcol in
lemma loop_nbr (htw : TwinFree G) (hno : ¬ HasY G K) (hAK : A = K + 3) (h : Mid G L A p M)
    (hq : Link G L A p M l q) (hl : L - 2 * A + 2 ≤ l) {c : ℕ} (h1 : 1 ≤ c)
    (h2 : c + A ≤ L - 2 * A + 2 + l) {w : V} (hw : G.Adj (loop L A p q c) w) :
    w = loop L A p q (c - 1) ∨ w = loop L A p q (c + 1) := by
  have hA := h.hA; have hL := h.hL
  by_cases hc : c < L - 2 * A + 2
  · rw [loop_low _ hc.le] at hw
    rw [loop_low _ (by omega), loop_low _ (by omega)]
    rcases h.nbr _ (by omega) (by omega) w hw with e | e
    · right; rw [e]; exact congrArg p (by omega)
    · left; rw [e]; exact congrArg p (by omega)
  · have hgeo : Geo G (2 * A) fun i => loop L A p q (c - A + i) := fun i j hij hj => by
      rw [loop_geo hG h hq hl (by omega) (by omega) (by omega)]; omega
    have := inner_nbr hG hcol htw hno hgeo (w := w) (c := A) (by omega) (by omega)
      (by rwa [show c - A + A = c by omega])
    rcases this with e | e
    · left; rw [e]; exact congrArg _ (by omega)
    · right; rw [e]; exact congrArg _ (by omega)

/-- Adjacency in a cycle with `n` vertices. -/
def CycAdj (n i j : ℕ) : Prop := i + 1 = j ∨ j + 1 = i ∨ (i = 0 ∧ j + 1 = n) ∨ (j = 0 ∧ i + 1 = n)

include hG hcol in
/-- **Case 2.** If the two ends are connected outside the middle, the graph is a cycle. -/
theorem Mid.cycle_case (htw : TwinFree G) (hno : ¬ HasY G K) (hAK : A = K + 3) (h : Mid G L A p M)
    (hr : (Out G M).Reachable (p (A - 1)) (p (L - A + 1))) :
    ∃ (n : ℕ) (y : ℕ → V), 3 ≤ n ∧ (∀ v, ∃ i < n, y i = v) ∧
      (∀ i j, i < n → j < n → y i = y j → i = j) ∧
      ∀ i j, i < n → j < n → (G.Adj (y i) (y j) ↔ CycAdj n i j) := by
  have hA := h.hA; have hL := h.hL
  obtain ⟨l, q, hq, hl⟩ := exists_link h hr
  set D := L - 2 * A + 2 with hD
  set y := loop L A p q with hy
  have hclose : y (D + l) = y 0 := by
    rw [hy, loop_high h hq _ (by omega), loop_low _ (by omega), show D + l - D = l by omega, hq.last]
    exact congrArg p (by omega)
  -- all neighbors
  have hn : ∀ i, i < D + l → ∀ w, G.Adj (y i) w → (w = y (i + 1)) ∨ (1 ≤ i ∧ w = y (i - 1)) ∨
      (i = 0 ∧ w = y (D + l - 1)) := by
    have hq' := hq.rev hA hL
    have hL2 : ∀ i, D ≤ i → i ≤ D + l → loop L A (fun i => p (L - i)) (fun j => q (l - j)) (2 * D + l - i)
        = y i := by
      intro i h1 h2
      rw [hy, loop_high h hq _ (by omega), loop_high h.rev hq' _ (by omega)]
      exact congrArg q (by omega)
    intro i hi w hw
    by_cases h0 : i = 0
    · subst h0
      have hw' : G.Adj (loop L A (fun i => p (L - i)) (fun j => q (l - j)) D) w := by
        have := hL2 (D + l) (by omega) le_rfl
        rw [show 2 * D + l - (D + l) = D by omega] at this
        rw [this, hclose]; exact hw
      rcases loop_nbr hG hcol htw hno hAK h.rev hq' hl (c := D) (by omega) (by omega) hw' with e | e
      · left
        rw [e, loop_low _ (by omega), hy, loop_low _ (by omega)]
        exact congrArg p (by omega)
      · right; right
        refine ⟨rfl, ?_⟩
        rw [e, ← hL2 (D + l - 1) (by omega) (by omega)]
        exact congrArg _ (by omega)
    · by_cases h1 : i + A ≤ D + l
      · rcases loop_nbr hG hcol htw hno hAK h hq hl (c := i) (by omega) (by omega) hw with e | e
        · exact Or.inr (Or.inl ⟨by omega, e⟩)
        · exact Or.inl e
      · have hw' : G.Adj (loop L A (fun i => p (L - i)) (fun j => q (l - j)) (2 * D + l - i)) w := by
          rw [hL2 i (by omega) (by omega)]; exact hw
        rcases loop_nbr hG hcol htw hno hAK h.rev hq' hl (c := 2 * D + l - i) (by omega) (by omega) hw'
          with e | e
        · left
          rw [e, ← hL2 (i + 1) (by omega) (by omega)]; exact congrArg _ (by omega)
        · right; left
          refine ⟨by omega, ?_⟩
          rw [e, ← hL2 (i - 1) (by omega) (by omega)]; exact congrArg _ (by omega)
  -- injectivity
  have hinj : ∀ i j, i < j → j < D + l → y i ≠ y j := by
    intro i j hij hj e
    by_cases h1 : j ≤ D
    · rw [hy, loop_low _ (by omega), loop_low _ h1] at e
      have := h.geo.inj (by omega) (by omega) e; omega
    · rw [hy, loop_high h hq j (by omega)] at e
      by_cases h2 : D ≤ i
      · rw [loop_high h hq i h2] at e
        have := hq.dist (i - D) (j - D) (by omega) (by omega)
        rw [e, (Out G M).dist_self] at this; omega
      · by_cases h3 : i = 0
        · subst h3
          have e2 : q l = q (j - D) := by
            rw [← e, hq.last, loop_low _ (by omega)]; exact congrArg p (by omega)
          have := hq.dist (j - D) l (by omega) le_rfl
          rw [e2, (Out G M).dist_self] at this; omega
        · rw [loop_low _ (by omega)] at e
          exact hq.notMem h hl (j := j - D) (by omega) (e ▸ (h.mem _).mpr ⟨_, by omega, by omega, rfl⟩)
  have hinj' : ∀ i j, i < D + l → j < D + l → y i = y j → i = j := by
    intro i j hi hj e
    rcases lt_trichotomy i j with h1 | h1 | h1
    · exact absurd e (hinj i j h1 hj)
    · exact h1
    · exact absurd e.symm (hinj j i h1 hi)
  have hstep : ∀ i, i < D + l → G.Adj (y i) (y (i + 1)) := fun i hi => loop_adj h hq hi
  refine ⟨D + l, y, by omega, ?_, hinj', fun i j hi hj => ⟨fun hadj => ?_, ?_⟩⟩
  · refine closed_all hG (S := fun v => ∃ i < D + l, y i = v) ?_ (a := y 0) ⟨0, by omega, rfl⟩
    rintro _ w ⟨i, hi, rfl⟩ hw
    rcases hn i hi w hw with e | ⟨h1, e⟩ | ⟨h1, e⟩
    · by_cases h2 : i + 1 < D + l
      · exact ⟨i + 1, h2, e.symm⟩
      · exact ⟨0, by omega, by rw [e, ← hclose]; exact congrArg y (by omega)⟩
    · exact ⟨i - 1, by omega, e.symm⟩
    · exact ⟨D + l - 1, by omega, e.symm⟩
  · rcases hn i hi _ hadj with e | ⟨h1, e⟩ | ⟨h1, e⟩
    · by_cases h2 : i + 1 < D + l
      · exact Or.inl (hinj' j (i + 1) hj h2 e).symm
      · have : y j = y 0 := by rw [e, ← hclose]; exact congrArg y (by omega)
        have := hinj' j 0 hj (by omega) this
        exact Or.inr (Or.inr (Or.inr ⟨this, by omega⟩))
    · have := hinj' j (i - 1) hj (by omega) e; exact Or.inr (Or.inl (by omega))
    · have := hinj' j (D + l - 1) hj (by omega) e; exact Or.inr (Or.inr (Or.inl ⟨h1, by omega⟩))
  · have hlast : G.Adj (y (D + l - 1)) (y 0) := by
      have := hstep (D + l - 1) (by omega)
      rwa [show D + l - 1 + 1 = D + l by omega, hclose] at this
    rintro (e | e | ⟨e1, e2⟩ | ⟨e1, e2⟩)
    · rw [← e]; exact hstep i hi
    · rw [← e]; exact (hstep j hj).symm
    · rw [e1, show j = D + l - 1 by omega]; exact hlast.symm
    · rw [e1, show i = D + l - 1 by omega]; exact hlast

end Loop

end Middle

include hG in
/-- The length of a cycle is at most twice its diameter plus one. -/
lemma cycle_length {n L : ℕ} {y : ℕ → V} (hn : 3 ≤ n)
    (hy : ∀ v, ∃ i < n, y i = v) (hinj : ∀ i j, i < n → j < n → y i = y j → i = j) (hadj : ∀ i j, i < n → j < n → (G.Adj (y i) (y j) ↔ CycAdj n i j))
    (hdiam : ∀ u v, G.dist u v ≤ L) : n ≤ 2 * L + 1 := by
  have key : ∀ (u w : V) (t : G.Walk u w), w = y 0 → ∀ i < n, y i = u → min i (n - i) ≤ t.length := by
    intro u w t
    induction t with
    | nil =>
      rintro e i hi e'
      have := hinj i 0 hi (by omega) (e'.trans e)
      rw [Walk.length_nil]; omega
    | @cons u u' w ha t ih =>
      intro e i hi e'
      obtain ⟨j, hj, rfl⟩ := hy u'
      have h1 := ih e j hj rfl
      rw [← e'] at ha
      have h2 := (hadj i j hi hj).mp ha
      unfold CycAdj at h2
      rw [Walk.length_cons]
      omega
  obtain ⟨t, ht⟩ := hG.exists_walk_length_eq_dist (y (n / 2)) (y 0)
  have h1 := key _ _ t rfl (n / 2) (by omega) rfl
  have h2 := hdiam (y (n / 2)) (y 0)
  omega

end Structure

end SchurIdempotents
