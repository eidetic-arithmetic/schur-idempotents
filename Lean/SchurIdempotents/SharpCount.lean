import SchurIdempotents.Structure
import SchurIdempotents.Bands
import SchurIdempotents.CountLower
/-!
# The number of norms below `4/π` has order `δ^(-1/2)`

A path with `33` vertices and a pendant vertex at its middle has norm above `4/π`. So the structure
theorem of `Structure.lean` applies to the components of masks of norm below `4/π`: a large
component is a cycle, or all but boundedly many of its distance layers are single vertices.
-/
namespace SchurIdempotents
set_option linter.unusedSectionVars false
open Finset Matrix SimpleGraph

/-! ### The obstruction -/

/-- The mask of a path with `33` vertices and a pendant vertex at its middle. Row `i` is vertex `2i`
of the path, column `j < 16` is vertex `2j + 1`, and the last column is the pendant vertex. -/
def pendMask (i j : Fin 17) : Bool := if j.val = 16 then i.val = 8 else i = j || i.val = j.val + 1

/-- Test matrix. -/
def pendT : Fin 17 → Fin 17 → ℤ :=
  ![![84071, -34737, 23053, -17452, 14079, -11797, 10142, -8890, 476, -525, 584, -654, 741, -846, 972, -1081, 19117],
    ![52027, 72681, -28527, 18934, -14478, 11816, -10013, 8705, -1023, 1090, -1162, 1236, -1304, 1355, -1354, 1203, -17355],
    ![-12769, 56402, 69975, -26764, 17697, -13584, 11163, -9544, 1678, -1720, 1752, -1763, 1740, -1664, 1495, -1152, 17560],
    ![5922, -15108, 58048, 68815, -25964, 17137, -13205, 10934, -2541, 2482, -2395, 2270, -2095, 1857, -1530, 1065, -18304],
    ![-3355, 7383, -16161, 58838, 68254, -25603, 16934, -13149, 3775, -3458, 3126, -2772, 2390, -1975, 1513, -976, 19515],
    ![2103, -4323, 8092, -16679, 59202, 68047, -25564, 17071, -5719, 4784, -3985, 3277, -2636, 2040, -1470, 893, -21369],
    ![-1401, 2762, -4801, 8422, -16866, 59249, 68175, -25955, 9247, -6720, 5028, -3794, 2840, -2068, 1413, -818, 24388],
    ![971, -1854, 3075, -4983, 8457, -16722, 58893, 68896, -17506, 9855, -6345, 4325, -3007, 2067, -1348, 751, -30280],
    ![-687, 1275, -2036, 3126, -4862, 8081, -15929, 57450, 57450, -15929, 8081, -4862, 3126, -2036, 1275, -687, 51785],
    ![751, -1348, 2067, -3007, 4325, -6345, 9855, -17506, 68896, 58893, -16722, 8457, -4983, 3075, -1854, 971, -30280],
    ![-818, 1413, -2068, 2840, -3794, 5028, -6720, 9247, -25955, 68175, 59249, -16866, 8422, -4801, 2762, -1401, 24388],
    ![893, -1470, 2040, -2636, 3277, -3985, 4784, -5719, 17071, -25564, 68047, 59202, -16679, 8092, -4323, 2103, -21369],
    ![-976, 1513, -1975, 2390, -2772, 3126, -3458, 3775, -13149, 16934, -25603, 68254, 58838, -16161, 7383, -3355, 19515],
    ![1065, -1530, 1857, -2095, 2270, -2395, 2482, -2541, 10934, -13205, 17137, -25964, 68815, 58048, -15108, 5922, -18304],
    ![-1152, 1495, -1664, 1740, -1763, 1752, -1720, 1678, -9544, 11163, -13584, 17697, -26764, 69975, 56402, -12769, 17560],
    ![1203, -1354, 1355, -1304, 1236, -1162, 1090, -1023, 8705, -10013, 11816, -14478, 18934, -28527, 72681, 52027, -17355],
    ![-1081, 972, -846, 741, -654, 584, -525, 476, -8890, 10142, -11797, 14079, -17452, 23053, -34737, 84071, 19117]]

/-- Test vector. -/
def pendX : Fin 17 → ℤ := ![170, 289, 406, 522, 639, 758, 879, 1000, 1000, 879, 758, 639, 522, 406, 289, 170, 440]

/-- Row-sum bound. -/
def pendH : ℤ := 10000683105

theorem pend_lower {u : ℝ} (hu : SchurBound pendMask u) : 16215 / 10000 < u := by
  have h1 : ∀ j, ∑ k, |∑ i, pendT i j * pendT i k| ≤ pendH := by decide +kernel
  have h2 : 16215 * pendH * ∑ j, pendX j ^ 2
      < 10000 * ∑ i, (∑ j, if pendMask i j then pendT i j * pendX j else 0) ^ 2 := by
    decide +kernel
  have h3 : 0 < pendH * ∑ j, pendX j ^ 2 := by decide +kernel
  have h4 := hu _ _ (opBound_of_rowSum pendT pendH h1) fun j => (pendX j : ℝ)
  have e1 : energy ((fun i j => if pendMask i j then (pendT i j : ℝ) else 0) *ᵥ
      fun j => (pendX j : ℝ))
      = ((∑ i, (∑ j, if pendMask i j then pendT i j * pendX j else 0) ^ 2 : ℤ) : ℝ) := by
    push_cast
    simp [energy, Matrix.mulVec, dotProduct, ite_mul]
  have e2 : energy (fun j => (pendX j : ℝ)) = ((∑ j, pendX j ^ 2 : ℤ) : ℝ) := by
    push_cast; rfl
  rw [e1, e2] at h4
  have h2' : (16215 : ℝ) * pendH * ((∑ j, pendX j ^ 2 : ℤ) : ℝ) < 10000 *
      ((∑ i, (∑ j, if pendMask i j then pendT i j * pendX j else 0) ^ 2 : ℤ) : ℝ) := by
    exact_mod_cast h2
  have h3' : (0 : ℝ) < pendH * ((∑ j, pendX j ^ 2 : ℤ) : ℝ) := by exact_mod_cast h3
  by_contra hcon
  push Not at hcon
  nlinarith

lemma pi_sq_lt' : (4 / Real.pi) ^ 2 < 16215 / 10000 := by
  have := Real.pi_gt_d4
  rw [div_pow, div_lt_iff₀ (by positivity)]
  nlinarith

variable {I J : Type} [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J]

lemma suppG_no_pend {A : I → J → Bool} {u : ℝ} (hu : u ≤ (4 / Real.pi) ^ 2)
    (h : SchurBound (symMask A) u) : ¬ HasY (suppG A) 16 := by
  rintro ⟨x, w, hx, hw⟩
  have hB := h.reindex (fun i : Fin 17 => x (2 * i.val))
    (fun j : Fin 17 => if j.val = 16 then w else x (2 * j.val + 1))
  have e : (fun i j : Fin 17 => symMask A (x (2 * i.val)) (if j.val = 16 then w else x (2 * j.val + 1)))
      = pendMask := by
    funext i j
    rw [Bool.eq_iff_iff]
    have hi := i.2; have hj := j.2
    by_cases h16 : j.val = 16
    · simp only [h16, ite_true, pendMask, decide_eq_true_iff]
      rw [symMask_comm]
      exact (hw (2 * i.val) (by omega)).trans (by omega)
    · simp only [h16, ite_false, pendMask, Bool.or_eq_true, decide_eq_true_iff]
      refine (hx (2 * i.val) (2 * j.val + 1) (by omega) (by omega)).trans ?_
      rw [Fin.ext_iff]; omega
  rw [e] at hB
  linarith [pend_lower hB, pi_sq_lt']

/-! ### Labelled layers -/

/-- `g` joins only the vertices with label `0` in all layers except the first and last `c`. -/
def Thin {N W : ℕ} (c : ℕ) (g : Fin N → Fin W → Fin W → Bool) : Prop :=
  ∀ k i j, c ≤ k.val → k.val + c < N → (g k i j = true ↔ i.val = 0 ∧ j.val = 0)

/-- A connected graph whose layers are bounded, and single vertices in the middle, is a thin banded
mask. -/
lemma component_thin {A : I → J → Bool} {N W c : ℕ} (x0 : I ⊕ J) (hconn : (suppG A).Connected)
    (hdist : ∀ w, (suppG A).dist x0 w < N) (hlast : ∃ z, (suppG A).dist x0 z + 1 = N) (hc : 1 ≤ c)
    (hlay : ∀ k, (univ.filter fun w => (suppG A).dist x0 w = k).card ≤ W)
    (hone : ∀ k, c ≤ k → k + c ≤ N → ∃ v, ∀ w, (suppG A).dist x0 w = k → w = v) :
    ∃ g : Fin N → Fin W → Fin W → Bool, Thin c g ∧
      ∀ v : ℝ, 0 ≤ v → (SchurBound (symMask A) v ↔ SchurBound (bandMask g) v) := by
  classical
  have hlab : ∀ k, ∃ ι : I ⊕ J → Fin W, (∀ x y, (suppG A).dist x0 x = k → (suppG A).dist x0 y = k →
      ι x = ι y → x = y) ∧ ((∃ v, ∀ w, (suppG A).dist x0 w = k → w = v) →
        ∀ w, (suppG A).dist x0 w = k → (ι w).val = 0) := by
    intro k
    have hW : 0 < W := by
      refine lt_of_lt_of_le ?_ (hlay 0)
      exact card_pos.mpr ⟨x0, by simp⟩
    set S := univ.filter fun w => (suppG A).dist x0 w = k with hSd
    let e := Finset.equivFin S
    refine ⟨fun x => if h : x ∈ S then ⟨(e ⟨x, h⟩).val, (e ⟨x, h⟩).2.trans_le (hlay k)⟩
      else ⟨0, hW⟩, fun x y hx hy hxy => ?_, ?_⟩
    · have hxS : x ∈ S := by simp [hSd, hx]
      have hyS : y ∈ S := by simp [hSd, hy]
      simp only [hxS, hyS, dite_eq_left, Fin.mk.injEq] at hxy
      have := e.injective (Fin.ext hxy)
      simpa using this
    · rintro ⟨v, hv⟩ w hw
      have hwS : w ∈ S := by simp [hSd, hw]
      have hc : S.card ≤ 1 := card_le_one.mpr fun a ha b hb => by
        rw [hv a (mem_filter.mp ha).2, hv b (mem_filter.mp hb).2]
      simp only [hwS, dite_eq_left]
      have := (e ⟨w, hwS⟩).2
      omega
  choose ι hι hι0 using hlab
  let e : I ⊕ J → Lay N W := fun x => (⟨(suppG A).dist x0 x, hdist x⟩, ι ((suppG A).dist x0 x) x)
  have he : Function.Injective e := by
    intro x y hxy
    have h1 : (suppG A).dist x0 x = (suppG A).dist x0 y := congrArg (fun p => p.1.val) hxy
    have h2 := congrArg Prod.snd hxy
    simp only [e] at h2
    rw [h1] at h2
    exact hι _ _ _ h1 rfl h2
  let g : Fin N → Fin W → Fin W → Bool := fun k i j => decide (∃ x y : I ⊕ J,
    (e x).1 = k ∧ (e x).2 = i ∧ (e y).1.val = k.val + 1 ∧ (e y).2 = j ∧ symMask A x y = true)
  have hg : ∀ x y : I ⊕ J, (e x).1.val + 1 = (e y).1.val →
      g (e x).1 (e x).2 (e y).2 = symMask A x y := by
    intro x y hxy
    rw [Bool.eq_iff_iff]
    simp only [g, decide_eq_true_iff]
    constructor
    · rintro ⟨x', y', h1, h2, h3, h4, h5⟩
      have hx : x' = x := he (Prod.ext h1 h2)
      have hy : y' = y := he (Prod.ext (Fin.ext (by omega)) h4)
      rwa [hx, hy] at h5
    · intro h
      exact ⟨x, y, rfl, rfl, hxy.symm, rfl, h⟩
  have hadj : ∀ x y : I ⊕ J, symMask A x y = true →
      (e x).1.val + 1 = (e y).1.val ∨ (e y).1.val + 1 = (e x).1.val := by
    intro x y h
    have h' : (suppG A).Adj x y := h
    have hne : (suppG A).dist x0 x ≠ (suppG A).dist x0 y := by
      intro hd
      have h1 := color_of_dist (suppG_bip A) x0 _ x (hconn.preconnected _ _) rfl
      have h2 := color_of_dist (suppG_bip A) x0 _ y (hconn.preconnected _ _) rfl
      have h3 := suppG_bip A _ _ h'
      rw [hd, ← h2] at h1
      revert h1 h3
      cases side x <;> cases side y <;> cases side x0 <;> simp
    change (suppG A).dist x0 x + 1 = (suppG A).dist x0 y ∨
      (suppG A).dist x0 y + 1 = (suppG A).dist x0 x
    rcases h'.diff_dist_adj (u := x0) with h1 | h1 | h1 <;> omega
  refine ⟨g, fun k i j hk1 hk2 => ?_, fun v hv => schurBound_extend hv e he (fun x y => ?_)
    fun p q hpq => ?_⟩
  · -- the middle
    simp only [g, decide_eq_true_iff]
    constructor
    · rintro ⟨x, y, h1, h2, h3, h4, -⟩
      have hx : (suppG A).dist x0 x = k.val := congrArg Fin.val h1
      have hy : (suppG A).dist x0 y = k.val + 1 := h3
      refine ⟨?_, ?_⟩
      · rw [← h2]
        exact hι0 _ (hx ▸ hone _ hk1 (by omega)) x rfl
      · rw [← h4]
        exact hι0 _ (hy ▸ hone _ (by omega) (by omega)) y rfl
    · rintro ⟨hi, hj⟩
      -- a vertex in layer `k + 1` and its predecessor
      have hex : ∃ y, (suppG A).dist x0 y = k.val + 1 := by
        obtain ⟨z, hz⟩ := hlast
        obtain ⟨y, -, hy, -⟩ := exists_chain x0 _ z (hconn.preconnected _ _) rfl
        exact ⟨y (k.val + 1), (hy _ (by omega)).2⟩
      obtain ⟨y, hy⟩ := hex
      obtain ⟨x, hxy, -, hx⟩ := exists_pred (hconn.preconnected x0 y) hy
      refine ⟨x, y, Fin.ext hx, Fin.ext ?_, hy, Fin.ext ?_, hxy⟩
      · rw [hi]; exact hι0 _ (hx ▸ hone _ hk1 (by omega)) x rfl
      · rw [hj]; exact hι0 _ (hy ▸ hone _ (by omega) (by omega)) y rfl
  · by_cases h1 : (e x).1.val + 1 = (e y).1.val
    · simp only [bandMask, h1, ite_eq_left, hg x y h1]
    · by_cases h2 : (e y).1.val + 1 = (e x).1.val
      · simp only [bandMask, h1, h2, ite_eq_right, not_false_iff, ite_eq_left, hg y x h2]
        exact symMask_comm A _ _
      · simp only [bandMask, h1, h2, ite_eq_right, not_false_iff]
        by_contra hne
        rcases hadj x y (by simpa using hne) with h | h
        · exact h1 h
        · exact h2 h
  · simp only [bandMask] at hpq
    split_ifs at hpq with h1 h2
    · simp only [g, decide_eq_true_iff] at hpq
      obtain ⟨x, y, e1, e2, e3, e4, -⟩ := hpq
      exact ⟨⟨x, Prod.ext e1 e2⟩, ⟨y, Prod.ext (Fin.ext (by omega)) e4⟩⟩
    · simp only [g, decide_eq_true_iff] at hpq
      obtain ⟨x, y, e1, e2, e3, e4, -⟩ := hpq
      exact ⟨⟨y, Prod.ext (Fin.ext (by omega)) e4⟩, ⟨x, Prod.ext e1 e2⟩⟩

/-! ### Components -/

/-- The mask of a cycle with `n` vertices, as a symmetric mask. -/
def cycMask (n : ℕ) (i j : Fin n) : Bool :=
  decide (i.val + 1 = j.val ∨ j.val + 1 = i.val ∨ (i.val = 0 ∧ j.val + 1 = n) ∨
    (j.val = 0 ∧ i.val + 1 = n))

lemma rnorm_congr {I' J' : Type} [Fintype I'] [Fintype J'] [DecidableEq I'] [DecidableEq J']
    {A : I → J → Bool} {B : I' → J' → Bool}
    (h : ∀ v : ℝ, 0 ≤ v → (SchurBound A v ↔ SchurBound B v)) : rnorm A = rnorm B := by
  have key : ∀ t : ℝ, 0 ≤ t → (rnorm A ≤ t ↔ rnorm B ≤ t) := fun t ht => by
    rw [rnorm_le_iff (bdd_of_fintype A) ht, rnorm_le_iff (bdd_of_fintype B) ht,
      rectBound_iff_schurBound, rectBound_iff_schurBound, h _ (sq_nonneg t)]
  exact le_antisymm ((key _ (rnorm_nonneg _)).mpr le_rfl) ((key _ (rnorm_nonneg _)).mp le_rfl)

/-- The number of free layers at each end. -/
def cEnd : ℕ := 3 * (16 + 3) + 1
/-- The bound for the size of a layer. -/
def wLay : ℕ := (4 + 1) ^ (6 * (16 + 3))

open Classical in
/-- The candidate norms. -/
noncomputable def thinCand (Λ : ℕ) : Finset ℝ :=
  insert 0 (((range (Λ + 2)).biUnion fun N =>
      (univ.filter fun g : Fin N → Fin wLay → Fin wLay → Bool => Thin cEnd g).image
        fun g => rnorm (bandMask g))
    ∪ (range (2 * Λ + 2)).image fun n => rnorm (cycMask n))

lemma twinFree_suppG {A : I → J → Bool} (hconn : (suppG A).Connected)
    (hrow : ∀ i i' : I, i ≠ i' → ∃ j, A i j ≠ A i' j)
    (hcol : ∀ j j' : J, j ≠ j' → ∃ i, A i j ≠ A i j') : TwinFree (suppG A) := by
  intro u v huv
  have hb := suppG_bip A
  by_cases hs : side u = side v
  · rcases u with i | j <;> rcases v with i' | j' <;> simp [side] at hs
    · obtain ⟨j, hj⟩ := hrow i i' (fun e => huv (by rw [e]))
      refine ⟨.inr j, fun h => hj ?_⟩
      rw [Bool.eq_iff_iff]; exact h
    · obtain ⟨i, hi⟩ := hcol j j' (fun e => huv (by rw [e]))
      refine ⟨.inl i, fun h => hi ?_⟩
      rw [Bool.eq_iff_iff]; exact h
  · obtain ⟨q⟩ := hconn.preconnected u v
    cases q with
    | nil => exact absurd rfl huv
    | @cons _ w _ h _ =>
      refine ⟨w, fun h' => ?_⟩
      have h1 := hb _ _ h
      have h2 := hb _ _ (h'.mp h.symm)
      revert hs h1 h2
      cases side u <;> cases side v <;> cases side w <;> simp

lemma geom_le (D n : ℕ) : ∑ i ∈ range n, D ^ i ≤ (D + 1) ^ n := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [sum_range_succ, pow_succ]
    have h1 : D ^ n ≤ (D + 1) ^ n := Nat.pow_le_pow_left (Nat.le_succ D) n
    rcases Nat.eq_zero_or_pos D with rfl | hD
    · rcases n with _ | n
      · simp
      · simpa using ih
    · have h2 : (D + 1) ^ n * 1 ≤ (D + 1) ^ n * D := Nat.mul_le_mul_left _ hD
      rw [mul_add]; omega

/-- **Connected masks.** A connected mask with distinct rows and columns, bounded degrees and without
the obstruction has the norm of a cycle or of a thin banded mask. -/
theorem connected_codes {A : I → J → Bool} (hconn : (suppG A).Connected)
    (hrow : ∀ i i' : I, i ≠ i' → ∃ j, A i j ≠ A i' j)
    (hcol : ∀ j j' : J, j ≠ j' → ∃ i, A i j ≠ A i j') {D K : ℕ}
    (hdeg : ∀ v, ((suppG A).neighborFinset v).card ≤ D) (hno : ¬ HasY (suppG A) K) :
    ∃ x y, (∃ n, 3 ≤ n ∧ n ≤ 2 * (suppG A).dist x y + 1 ∧ rnorm A = rnorm (cycMask n)) ∨
      ∃ (N : ℕ) (g : Fin N → Fin ((D + 1) ^ (6 * (K + 3))) → Fin ((D + 1) ^ (6 * (K + 3))) → Bool),
        N = (suppG A).dist x y + 1 ∧ Thin (3 * (K + 3) + 1) g ∧ rnorm A = rnorm (bandMask g) := by
  classical
  have htw := twinFree_suppG hconn hrow hcol
  have hb := suppG_bip A
  have hsph : ∀ x k, (univ.filter fun w => (suppG A).dist x w = k).card ≤ (D + 1) ^ k := fun x k => by
    have := (card_sphere_le (G := suppG A) x D hdeg k).trans (Nat.pow_le_pow_left (Nat.le_succ D) k)
    refine le_trans (card_le_card fun w hw => ?_) this
    exact mem_filter.mpr ⟨mem_univ _, hconn.preconnected _ _, (mem_filter.mp hw).2⟩
  have hsph' : ∀ x k, (univ.filter fun w => (suppG A).dist x w = k).card ≤ D ^ k := fun x k => by
    refine le_trans (card_le_card fun w hw => ?_) (card_sphere_le (G := suppG A) x D hdeg k)
    exact mem_filter.mpr ⟨mem_univ _, hconn.preconnected _ _, (mem_filter.mp hw).2⟩
  have hnA : rnorm A = rnorm (symMask A) := rnorm_congr fun v hv => (schurBound_symMask_iff A hv).symm
  -- a diameter
  have : Nonempty (I ⊕ J) := hconn.nonempty
  obtain ⟨⟨x0, z⟩, -, hmax⟩ := Finset.exists_max_image (univ : Finset ((I ⊕ J) × (I ⊕ J)))
    (fun q => (suppG A).dist q.1 q.2) univ_nonempty
  obtain ⟨L, hL⟩ : ∃ L, (suppG A).dist x0 z = L := ⟨_, rfl⟩
  have hdiam : ∀ a b, (suppG A).dist a b ≤ L := fun a b => hL ▸ hmax (a, b) (mem_univ _)
  obtain ⟨p, hpz, hp1, hp2⟩ := exists_chain x0 L z (hconn.preconnected _ _) hL
  have hch : Chain (suppG A) x0 L p := ⟨hp1, hp2⟩
  have hp0 : p 0 = x0 := ((hp1 0 (by omega)).1.dist_eq_zero_iff.mp (hp1 0 (by omega)).2).symm
  have hgeo : Geo (suppG A) L p := fun i j hij hj => by
    have h1 := (hch.dist_le hij hj).2
    have h2 := dist_tri (hp1 i (by omega)).1 (hch.dist_le hij hj).1
    rw [(hp1 i (by omega)).2, (hp1 j hj).2] at h2
    omega
  refine ⟨x0, z, ?_⟩
  rw [hL]
  obtain ⟨B, hB⟩ : ∃ B, B = K + 3 := ⟨_, rfl⟩
  rw [← hB]
  have hthin : (∀ k, (univ.filter fun w => (suppG A).dist x0 w = k).card ≤ (D + 1) ^ (6 * B)) →
      (∀ k, 3 * B + 1 ≤ k → k + (3 * B + 1) ≤ L + 1 → ∃ v, ∀ w, (suppG A).dist x0 w = k → w = v) →
      ∃ (N : ℕ) (g : Fin N → Fin ((D + 1) ^ (6 * B)) → Fin ((D + 1) ^ (6 * B)) → Bool),
        N = L + 1 ∧ Thin (3 * B + 1) g ∧ rnorm A = rnorm (bandMask g) := by
    intro h1 h2
    obtain ⟨g, hg1, hg2⟩ := component_thin (N := L + 1) (W := (D + 1) ^ (6 * B)) (c := 3 * B + 1) x0
      hconn (fun w => Nat.lt_succ_of_le (hdiam x0 w)) ⟨z, by rw [hL]⟩ (by omega) h1 h2
    exact ⟨L + 1, g, rfl, hg1, by rw [hnA, rnorm_congr hg2]⟩
  have hpow : ∀ k ≤ 6 * B, (D + 1) ^ k ≤ (D + 1) ^ (6 * B) := fun k hk =>
    Nat.pow_le_pow_right (by omega) hk
  by_cases hlong : 6 * B ≤ L
  swap
  · refine Or.inr (hthin (fun k => ?_) fun k h1 h2 => by omega)
    by_cases hk : k ≤ 6 * B
    · exact (hsph x0 k).trans (hpow k hk)
    · rw [card_eq_zero.mpr]
      · exact Nat.zero_le _
      · refine filter_eq_empty_iff.mpr fun w _ hw => ?_
        have := hdiam x0 w; omega
  -- the middle of the diameter
  let M : Set (I ⊕ J) := {v | ∃ i, B ≤ i ∧ i + B ≤ L ∧ v = p i}
  have hmid : Mid (suppG A) L B p M := ⟨hgeo, by omega, by omega, fun v => Iff.rfl,
    fun i h1 h2 w hw => inner_nbr hconn hb htw hno hgeo (by omega) (by omega) hw⟩
  by_cases hsep : (Out (suppG A) M).Reachable (p (B - 1)) (p (L - B + 1))
  · -- a cycle
    obtain ⟨n, y, hn, hy, hinj, hadj⟩ := hmid.cycle_case hconn hb htw hno hB hsep
    have hlen := cycle_length hconn hn hy hinj hadj hdiam
    choose φ hφ1 hφ2 using hy
    have e1 : ∀ i j : Fin n, cycMask n i j = symMask A (y i) (y j) := fun i j => by
      rw [Bool.eq_iff_iff, cycMask, decide_eq_true_iff]
      exact (hadj i j i.2 j.2).symm
    have : rnorm (symMask A) = rnorm (cycMask n) := rnorm_congr fun v _ => by
      constructor
      · intro h
        have := h.reindex (fun i : Fin n => y i) (fun j : Fin n => y j)
        exact (congrArg (fun B => SchurBound B v) (funext₂ e1)).mpr this
      · intro h
        have := h.reindex (fun x => (⟨φ x, hφ1 x⟩ : Fin n)) (fun x => (⟨φ x, hφ1 x⟩ : Fin n))
        refine (congrArg (fun B => SchurBound B v) (funext₂ fun a b => ?_)).mpr this
        rw [e1]; simp only [hφ2]
    exact Or.inl ⟨n, hn, hlen, by rw [hnA, this]⟩
  · -- a path with two ends
    have hpc := fun v hv => hmid.path_case hconn hdiam hsep v hv
    rw [hp0] at hpc
    refine Or.inr (hthin (fun k => ?_) fun k h1 h2 => ?_)
    · by_cases hk1 : k + 1 < 2 * B
      · exact (hsph x0 k).trans (hpow k (by omega))
      by_cases hk2 : k + B ≤ L
      · refine le_trans (card_le_one.mpr fun a ha b hb => ?_) (Nat.one_le_pow _ _ (by omega))
        have ha' := (mem_filter.mp ha).2; have hb' := (mem_filter.mp hb).2
        have h3 := (hpc a (by omega)).1 (by omega)
        have h4 := (hpc b (by omega)).1 (by omega)
        rw [h3, h4, ha', hb']
      · refine le_trans (card_le_card (t := (range B).biUnion fun i =>
          univ.filter fun w => (suppG A).dist (p (L - B + 1)) w = i) fun w hw => ?_) ?_
        · have hw' := (mem_filter.mp hw).2
          have h3 := (hpc w (by omega)).2 (by omega)
          exact mem_biUnion.mpr ⟨_, mem_range.mpr h3, mem_filter.mpr ⟨mem_univ _, rfl⟩⟩
        · refine card_biUnion_le.trans ((sum_le_sum fun i _ => hsph' _ i).trans ?_)
          exact (geom_le D B).trans (hpow B (by omega))
    · refine ⟨p k, fun w hw => ?_⟩
      have := (hpc w (by omega)).1 (by omega)
      rwa [hw] at this

/-- The norm of a connected mask with distinct rows and columns below `4/π` is a candidate. -/
theorem connected_mem {A : I → J → Bool} {u : ℝ} (hu0 : 0 ≤ u) (hu : u ≤ (4 / Real.pi) ^ 2)
    (hA : SchurBound A u) (hconn : (suppG A).Connected)
    (hrow : ∀ i i' : I, i ≠ i' → ∃ j, A i j ≠ A i' j)
    (hcol : ∀ j j' : J, j ≠ j' → ∃ i, A i j ≠ A i j') {Λ : ℕ}
    (hΛ : ∀ x y, (suppG A).dist x y ≤ Λ) : rnorm A ∈ thinCand Λ := by
  classical
  have hsym : SchurBound (symMask A) u := (schurBound_symMask_iff _ hu0).mpr hA
  have hdeg := suppG_degree_le_four hu0 (by linarith [pi_sq_lt']) hA hrow hcol
  obtain ⟨x, y, ⟨n, -, hn, e⟩ | ⟨N, g, hN, hg, e⟩⟩ :=
    connected_codes hconn hrow hcol hdeg (suppG_no_pend hu hsym)
  · have := hΛ x y
    rw [e]
    exact mem_insert_of_mem (mem_union_right _ (mem_image.mpr ⟨n, mem_range.mpr (by omega), rfl⟩))
  · have := hΛ x y
    rw [e]
    refine mem_insert_of_mem (mem_union_left _ (mem_biUnion.mpr ⟨N, mem_range.mpr (by omega), ?_⟩))
    exact mem_image.mpr ⟨g, mem_filter.mpr ⟨mem_univ _, hg⟩, rfl⟩

/-- **Structure below `4/π`.** A connected mask with distinct rows and columns and norm at most `4/π`
is a cycle, or all but at most `4 ^ 115` of its vertices lie on a geodesic and have no neighbors
outside it. -/
theorem structure_below {A : I → J → Bool} {u : ℝ} (hu0 : 0 ≤ u) (hu : u ≤ (4 / Real.pi) ^ 2)
    (hA : SchurBound A u) (hconn : (suppG A).Connected)
    (hrow : ∀ i i' : I, i ≠ i' → ∃ j, A i j ≠ A i' j)
    (hcol : ∀ j j' : J, j ≠ j' → ∃ i, A i j ≠ A i j') :
    (∃ (n : ℕ) (y : ℕ → I ⊕ J), 3 ≤ n ∧ (∀ v, ∃ i < n, y i = v) ∧
      (∀ i j, i < n → j < n → y i = y j → i = j) ∧
      ∀ i j, i < n → j < n → ((suppG A).Adj (y i) (y j) ↔ CycAdj n i j)) ∨
    ∃ (L : ℕ) (p : ℕ → I ⊕ J) (E : Finset (I ⊕ J)), Geo (suppG A) L p ∧ E.card ≤ 4 ^ 115 ∧
      ∀ v ∉ E, ∃ i, 1 ≤ i ∧ i + 1 ≤ L ∧ v = p i ∧
        ∀ w, (suppG A).Adj v w → w = p (i - 1) ∨ w = p (i + 1) := by
  classical
  have hsym : SchurBound (symMask A) u := (schurBound_symMask_iff _ hu0).mpr hA
  have hdeg := suppG_degree_le_four hu0 (by linarith [pi_sq_lt']) hA hrow hcol
  have htw := twinFree_suppG hconn hrow hcol
  have hno := suppG_no_pend hu hsym
  have hb := suppG_bip A
  have hball : ∀ x r, (univ.filter fun w => (suppG A).dist x w < r).card ≤ ∑ k ∈ range r, 4 ^ k := by
    intro x r
    refine le_trans (card_le_card (t := (range r).biUnion fun k =>
      univ.filter fun w => (suppG A).Reachable x w ∧ (suppG A).dist x w = k) fun w hw => ?_)
      (card_biUnion_le.trans (sum_le_sum fun k _ => card_sphere_le (G := suppG A) x 4 hdeg k))
    exact mem_biUnion.mpr ⟨_, mem_range.mpr (mem_filter.mp hw).2,
      mem_filter.mpr ⟨mem_univ _, hconn.preconnected _ _, rfl⟩⟩
  have : Nonempty (I ⊕ J) := hconn.nonempty
  obtain ⟨⟨x0, z⟩, -, hmax⟩ := Finset.exists_max_image (univ : Finset ((I ⊕ J) × (I ⊕ J)))
    (fun q => (suppG A).dist q.1 q.2) univ_nonempty
  obtain ⟨L, hL⟩ : ∃ L, (suppG A).dist x0 z = L := ⟨_, rfl⟩
  have hdiam : ∀ a b, (suppG A).dist a b ≤ L := fun a b => hL ▸ hmax (a, b) (mem_univ _)
  obtain ⟨p, hpz, hp1, hp2⟩ := exists_chain x0 L z (hconn.preconnected _ _) hL
  have hch : Chain (suppG A) x0 L p := ⟨hp1, hp2⟩
  have hp0 : p 0 = x0 := ((hp1 0 (by omega)).1.dist_eq_zero_iff.mp (hp1 0 (by omega)).2).symm
  have hgeo : Geo (suppG A) L p := fun i j hij hj => by
    have h1 := (hch.dist_le hij hj).2
    have h2 := dist_tri (hp1 i (by omega)).1 (hch.dist_le hij hj).1
    rw [(hp1 i (by omega)).2, (hp1 j hj).2] at h2
    omega
  by_cases hlong : 114 ≤ L
  swap
  · refine Or.inr ⟨L, p, univ.filter fun w => (suppG A).dist x0 w < 114, hgeo,
      (hball x0 114).trans (by decide +kernel), fun v hv => absurd (mem_filter.mpr ⟨mem_univ v, ?_⟩) hv⟩
    have := hdiam x0 v; omega
  let M : Set (I ⊕ J) := {v | ∃ i, 19 ≤ i ∧ i + 19 ≤ L ∧ v = p i}
  have hmid : Mid (suppG A) L 19 p M := ⟨hgeo, by norm_num, by omega, fun v => Iff.rfl,
    fun i h1 h2 w hw => inner_nbr hconn hb htw hno hgeo (by omega) (by omega) hw⟩
  by_cases hsep : (Out (suppG A) M).Reachable (p (19 - 1)) (p (L - 19 + 1))
  · exact Or.inl (hmid.cycle_case hconn hb htw hno rfl hsep)
  · have hpc := fun v hv => hmid.path_case hconn hdiam hsep v hv
    rw [hp0] at hpc
    refine Or.inr ⟨L, p, (univ.filter fun w => (suppG A).dist x0 w < 38) ∪
      univ.filter fun w => (suppG A).dist (p (L - 19 + 1)) w < 19, hgeo, ?_, fun v hv => ?_⟩
    · refine (card_union_le _ _).trans ((add_le_add (hball _ _) (hball _ _)).trans ?_)
      decide +kernel
    · rw [mem_union, not_or] at hv
      have h1 : 38 ≤ (suppG A).dist x0 v := by
        by_contra h; exact hv.1 (mem_filter.mpr ⟨mem_univ _, by omega⟩)
      have h2 : 19 ≤ (suppG A).dist (p (L - 19 + 1)) v := by
        by_contra h; exact hv.2 (mem_filter.mpr ⟨mem_univ _, by omega⟩)
      have h3 := hpc v (by omega)
      have h4 : (suppG A).dist x0 v + 19 ≤ L := by
        by_contra h; have := h3.2 (by omega); omega
      have h5 := h3.1 h4
      refine ⟨(suppG A).dist x0 v, by omega, by omega, h5, fun w hw => ?_⟩
      exact hmid.nbr _ (by omega) h4 w (by rw [← h5]; exact hw)

/-- The mask of a component. -/
abbrev compMask (B : I → J → Bool) (c : (suppG B).ConnectedComponent)
    (i : {i // (suppG B).connectedComponentMk (.inl i) = c})
    (j : {j // (suppG B).connectedComponentMk (.inr j) = c}) : Bool := B i.1 j.1

lemma compMask_connected (B : I → J → Bool) (c : (suppG B).ConnectedComponent) :
    (suppG (compMask B c)).Connected := by
  let em : {i // (suppG B).connectedComponentMk (.inl i) = c} ⊕
      {j // (suppG B).connectedComponentMk (.inr j) = c} → I ⊕ J := Sum.map Subtype.val Subtype.val
  have hem : Function.Injective em := Sum.map_injective.mpr ⟨Subtype.val_injective, Subtype.val_injective⟩
  have hadj : ∀ a b, (suppG B).Adj (em a) (em b) → (suppG (compMask B c)).Adj a b := by
    rintro (a | a) (b | b) h <;> exact h
  have hc : ∀ a, (suppG B).connectedComponentMk (em a) = c := by
    rintro (a | a) <;> exact a.2
  have hsurj : ∀ v, (suppG B).connectedComponentMk v = c → ∃ a, em a = v := by
    rintro (v | v) h
    · exact ⟨.inl ⟨v, h⟩, rfl⟩
    · exact ⟨.inr ⟨v, h⟩, rfl⟩
  have key : ∀ (x y : I ⊕ J) (_ : (suppG B).Walk x y) a b, em a = x → em b = y →
      (suppG (compMask B c)).Reachable a b := by
    intro x y q
    induction q with
    | nil => intro a b ha hb; rw [hem (ha.trans hb.symm)]
    | @cons x x' y h q ih =>
      intro a b ha hb
      obtain ⟨a', ha'⟩ := hsurj x' (by
        rw [← hc a, ha]; exact (ConnectedComponent.connectedComponentMk_eq_of_adj h).symm)
      exact (Adj.reachable (hadj a a' (by rw [ha, ha']; exact h))).trans (ih a' b ha' hb)
  have hne : Nonempty ({i // (suppG B).connectedComponentMk (.inl i) = c} ⊕
      {j // (suppG B).connectedComponentMk (.inr j) = c}) := by
    induction c using ConnectedComponent.ind with
    | h v => obtain ⟨a, -⟩ := hsurj v rfl; exact ⟨a⟩
  exact ⟨fun a b => by
    obtain ⟨q⟩ := ConnectedComponent.exact ((hc a).trans (hc b).symm)
    exact key _ _ q a b rfl rfl⟩

/-- **Reduction to connected masks.** If `S` contains `0` and the norms of the connected masks with
distinct rows and columns and squared norm at most `u`, it contains the norms of all finite masks with
squared norm at most `u`. -/
theorem rnorm_mem_of_connected {S : Set ℝ} (h0 : (0 : ℝ) ∈ S) {u : ℝ}
    (hS : ∀ {I J : Type} [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J] (A : I → J → Bool),
      SchurBound A u → (suppG A).Connected → (∀ i i' : I, i ≠ i' → ∃ j, A i j ≠ A i' j) →
      (∀ j j' : J, j ≠ j' → ∃ i, A i j ≠ A i j') → rnorm A ∈ S)
    {A : I → J → Bool} (hA : SchurBound A u) : rnorm A ∈ S := by
  classical
  set B := redMask A with hB
  have hBu : SchurBound B u := (schurBound_redMask_iff A).mpr hA
  have hrow := redMask_rows_distinct A
  have hcol := redMask_cols_distinct A
  have hmem : ∀ c : (suppG B).ConnectedComponent, rnorm (compMask B c) ∈ S := by
    intro c
    have hCu : SchurBound (compMask B c) u := hBu.reindex Subtype.val Subtype.val
    refine hS (compMask B c) hCu (compMask_connected B c) ?_ ?_
    · intro i i' hii'
      obtain ⟨j, hj⟩ := hrow i.1 i'.1 (fun e => hii' (Subtype.ext e))
      have hjc : (suppG B).connectedComponentMk (.inr j) = c := by
        rcases h1 : B i.1 j with _ | _
        · rcases h2 : B i'.1 j with _ | _
          · exact absurd (h1.trans h2.symm) hj
          · rw [← i'.2]
            exact (ConnectedComponent.connectedComponentMk_eq_of_adj
              (show (suppG B).Adj (.inl i'.1) (.inr j) from h2)).symm
        · rw [← i.2]
          exact (ConnectedComponent.connectedComponentMk_eq_of_adj
            (show (suppG B).Adj (.inl i.1) (.inr j) from h1)).symm
      exact ⟨⟨j, hjc⟩, hj⟩
    · intro j j' hjj'
      obtain ⟨i, hi⟩ := hcol j.1 j'.1 (fun e => hjj' (Subtype.ext e))
      have hic : (suppG B).connectedComponentMk (.inl i) = c := by
        rcases h1 : B i j.1 with _ | _
        · rcases h2 : B i j'.1 with _ | _
          · exact absurd (h1.trans h2.symm) hi
          · rw [← j'.2]
            exact ConnectedComponent.connectedComponentMk_eq_of_adj
              (show (suppG B).Adj (.inl i) (.inr j'.1) from h2)
        · rw [← j.2]
          exact ConnectedComponent.connectedComponentMk_eq_of_adj
            (show (suppG B).Adj (.inl i) (.inr j.1) from h1)
      exact ⟨⟨i, hic⟩, hi⟩
  have keyn : ∀ t : ℝ, 0 ≤ t → (rnorm A ≤ t ↔ ∀ c, rnorm (compMask B c) ≤ t) := by
    intro t ht
    rw [rnorm_le_iff (bdd_of_fintype A) ht, rectBound_iff_schurBound, ← schurBound_redMask_iff A]
    constructor
    · intro h c
      rw [rnorm_le_iff (bdd_of_fintype _) ht, rectBound_iff_schurBound]
      exact h.reindex Subtype.val Subtype.val
    · intro h
      refine SchurBound.of_components (C := (suppG B).ConnectedComponent)
        (fun i => (suppG B).connectedComponentMk (.inl i)) (fun j => (suppG B).connectedComponentMk (.inr j))
        (fun i j hij => ConnectedComponent.connectedComponentMk_eq_of_adj
          (show (suppG B).Adj (.inl i) (.inr j) from hij)) fun c => ?_
      have := h c
      rw [rnorm_le_iff (bdd_of_fintype _) ht, rectBound_iff_schurBound] at this
      exact this
  by_cases hne : Nonempty (suppG B).ConnectedComponent
  · obtain ⟨c1, -, hc1⟩ := Finset.exists_max_image univ (fun c => rnorm (compMask B c))
      (univ_nonempty_iff.mpr hne)
    have h1 : rnorm A = rnorm (compMask B c1) :=
      le_antisymm ((keyn _ (rnorm_nonneg _)).mpr fun c => hc1 c (mem_univ _))
        ((keyn _ (rnorm_nonneg _)).mp le_rfl c1)
    rw [h1]; exact hmem c1
  · have h1 : rnorm A = 0 :=
      le_antisymm ((keyn 0 le_rfl).mpr fun c => absurd ⟨c⟩ hne) (rnorm_nonneg _)
    rw [h1]; exact h0

/-- The norm of a finite mask below `4/π` is a candidate. -/
theorem rnorm_mem_thinCand {A : I → J → Bool} {u : ℝ} (hu0 : 0 ≤ u) (hu : u ≤ (4 / Real.pi) ^ 2)
    {n : ℕ} (hfail : ¬ SchurBound (pathF n) u) (hA : SchurBound A u) : rnorm A ∈ thinCand (2 * n) := by
  refine rnorm_mem_of_connected (S := (thinCand (2 * n) : Set ℝ)) (mem_insert_self _ _) ?_ hA
  intro I J _ _ _ _ A hA hconn hrow hcol
  refine connected_mem hu0 hu hA hconn hrow hcol fun x y => ?_
  have := suppG_dist_lt hfail ((schurBound_symMask_iff _ hu0).mpr hA) (hconn.preconnected x y)
  omega

/-! ### Counting -/

/-- The number of thin masks of each length is bounded. -/
lemma card_thin (N W c : ℕ) [DecidablePred fun g : Fin N → Fin W → Fin W → Bool => Thin c g] :
    (univ.filter fun g : Fin N → Fin W → Fin W → Bool => Thin c g).card
      ≤ Fintype.card ((Fin c → Fin W → Fin W → Bool) × (Fin c → Fin W → Fin W → Bool)) := by
  classical
  rw [← card_univ]
  refine card_le_card_of_injOn (fun g => (fun a i j => if h : a.val < N then g ⟨a, h⟩ i j else false,
    fun a i j => if h : a.val < N then g ⟨N - 1 - a, by omega⟩ i j else false))
    (fun _ _ => mem_coe.mpr (mem_univ _)) ?_
  intro g hg g' hg' e
  have hg := (mem_filter.mp (mem_coe.mp hg)).2
  have hg' := (mem_filter.mp (mem_coe.mp hg')).2
  have e1 := congrArg Prod.fst e
  have e2 := congrArg Prod.snd e
  funext k i j
  by_cases h1 : k.val < c
  · have := congrFun (congrFun (congrFun e1 ⟨k, h1⟩) i) j
    simpa [k.2] using this
  · by_cases h2 : k.val + c < N
    · rw [Bool.eq_iff_iff, hg k i j (by omega) h2, hg' k i j (by omega) h2]
    · have hk := k.2
      have := congrFun (congrFun (congrFun e2 ⟨N - 1 - k, by omega⟩) i) j
      have e3 : N - 1 - (N - 1 - k.val) = k.val := by omega
      simpa [show N - 1 - k.val < N by omega, e3] using this

/-- **Linearly many candidates.** -/
theorem exists_card_thinCand : ∃ C : ℕ, ∀ Λ, (thinCand Λ).card ≤ C * (Λ + 1) := by
  classical
  obtain ⟨D, hD⟩ : ∃ D, D = Fintype.card ((Fin cEnd → Fin wLay → Fin wLay → Bool) ×
    (Fin cEnd → Fin wLay → Fin wLay → Bool)) := ⟨_, rfl⟩
  refine ⟨2 * D + 3, fun Λ => ?_⟩
  refine (card_insert_le _ _).trans ?_
  have h1 : ((range (Λ + 2)).biUnion fun N =>
      (univ.filter fun g : Fin N → Fin wLay → Fin wLay → Bool => Thin cEnd g).image
        fun g => rnorm (bandMask g)).card ≤ (Λ + 2) * D := by
    refine card_biUnion_le.trans ((sum_le_card_nsmul _ _ D fun N _ => ?_).trans (by simp))
    rw [hD]; exact card_image_le.trans (card_thin N wLay cEnd)
  have h2 : ((range (2 * Λ + 2)).image fun n => rnorm (cycMask n)).card ≤ 2 * Λ + 2 :=
    card_image_le.trans (by simp)
  have h3 := (card_union_le ((range (Λ + 2)).biUnion fun N =>
      (univ.filter fun g : Fin N → Fin wLay → Fin wLay → Bool => Thin cEnd g).image
        fun g => rnorm (bandMask g)) ((range (2 * Λ + 2)).image fun n => rnorm (cycMask n)))
  nlinarith [Nat.zero_le (D * Λ)]

/-- If the norms of finite masks below a level lie in a finite set, so do all norms below it. -/
lemma norms_subset {F : Finset ℝ} (h0F : (0 : ℝ) ∈ F) {M M' : ℝ} (hM : M < M') (hF : ∀ {I J : Type} [Fintype I] [Fintype J] (A : I → J → Bool),
      SchurBound A (M' ^ 2) → rnorm A ∈ F) : normSet ∩ Set.Iic M ⊆ (F : Set ℝ) := by
  classical
  rintro x ⟨⟨X, Y, A, hb, rfl⟩, hxM⟩
  have hb : Bdd A := hb
  by_contra hxF
  have h0 : 0 < rnorm A := lt_of_le_of_ne (rnorm_nonneg A) fun h => hxF (h ▸ h0F)
  obtain ⟨y, hy, hymax⟩ := Finset.exists_max_image (F.filter (· < rnorm A)) id
    ⟨0, mem_filter.mpr ⟨h0F, h0⟩⟩
  have hy' := (mem_filter.mp hy).2
  have hy0 : 0 ≤ y := hymax 0 (mem_filter.mpr ⟨h0F, h0⟩)
  obtain ⟨I, J, _, _, r, c, hr, hc, hrc⟩ := exists_finite_gt hy0 hy'
  have hle := rnorm_reindex_le hb r c
  have hlt : rnorm (fun i j => A (r i) (c j)) < M' := lt_of_le_of_lt (hle.trans hxM) hM
  have hfin : Bdd fun i j => A (r i) (c j) := bdd_of_fintype _
  have hS : SchurBound (fun i j => A (r i) (c j)) (M' ^ 2) :=
    (rectBound_iff_schurBound _ _).mp (rectBound_of_lt hfin hlt)
  have hmem := hF _ hS
  rcases hle.eq_or_lt with h | h
  · exact hxF (h ▸ hmem)
  · exact absurd hrc (not_lt.mpr (hymax _ (mem_filter.mpr ⟨hmem, h⟩)))

/-- **The number of norms up to `4/π - δ` is at most a constant times `δ^(-1/2)`.** -/
theorem count_le_sharp : ∃ C : ℝ, 0 < C ∧ ∀ M : ℝ, 0 ≤ M → M < 4 / Real.pi →
    (normSet ∩ Set.Iic M).Finite ∧
      ((normSet ∩ Set.Iic M).ncard : ℝ) ≤ C / √(4 / Real.pi - M) := by
  classical
  obtain ⟨C, hC⟩ := exists_card_thinCand
  refine ⟨12 * C + 1, by positivity, fun M h0 hM => ?_⟩
  set δ := 4 / Real.pi - M with hδ
  have hd : 0 < δ := sub_pos.mpr hM
  have hd2 : δ ≤ 2 := by
    have : 4 / Real.pi ≤ 2 := by
      rw [div_le_iff₀ Real.pi_pos]; linarith [Real.pi_gt_three]
    linarith
  set s := √δ with hs
  have hs0 : 0 < s := Real.sqrt_pos.mpr hd
  have hss : s ^ 2 = δ := Real.sq_sqrt hd.le
  have hs2 : s ≤ 2 := by nlinarith
  obtain ⟨n, hn1, hn2⟩ : ∃ n : ℕ, 3 / s < n ∧ (n : ℝ) ≤ 3 / s + 1 :=
    ⟨⌊3 / s⌋₊ + 1, by push_cast; exact Nat.lt_floor_add_one _,
      by push_cast; linarith [Nat.floor_le (show 0 ≤ 3 / s by positivity)]⟩
  have hnpos : (0 : ℝ) < n := lt_trans (by positivity) hn1
  have hn0 : 0 < n := by exact_mod_cast hnpos
  have hn : 9 < (n : ℝ) ^ 2 * δ := by
    have h1 : (3 / s) ^ 2 < (n : ℝ) ^ 2 := pow_lt_pow_left₀ hn1 (by positivity) two_ne_zero
    rw [div_pow, div_lt_iff₀ (by positivity), hss] at h1
    linarith
  set M' := M + δ / 2
  have hM'0 : 0 ≤ M' := by positivity
  have hM'4 : M' < 4 / Real.pi := by simp only [M', δ]; linarith
  have hfail : ¬ SchurBound (pathF n) (M' ^ 2) := by
    intro hP
    have hq := pathF_lower_quad n hn0 hP
    have hpi4 := Real.pi_lt_four
    have hsmall : Real.pi / ((n : ℝ) + 1) ^ 2 < δ / 2 := by
      rw [div_lt_iff₀ (by positivity)]
      nlinarith
    have hgt : M' < 4 / Real.pi - Real.pi / ((n : ℝ) + 1) ^ 2 := by
      simp only [M', δ] at *; linarith
    have := pow_lt_pow_left₀ hgt hM'0 two_ne_zero
    linarith
  have hsub := norms_subset (F := thinCand (2 * n)) (mem_insert_self _ _)
    (show M < M' by simp only [M']; linarith) fun A hA => by
      classical
      exact rnorm_mem_thinCand (sq_nonneg M') (pow_le_pow_left₀ hM'0 hM'4.le 2) hfail hA
  refine ⟨(thinCand (2 * n)).finite_toSet.subset hsub, ?_⟩
  have h1 : (normSet ∩ Set.Iic M).ncard ≤ C * (2 * n + 1) := by
    refine (Set.ncard_le_ncard hsub (thinCand (2 * n)).finite_toSet).trans ?_
    rw [Set.ncard_coe_finset]; exact hC _
  have h2 : ((normSet ∩ Set.Iic M).ncard : ℝ) ≤ C * (2 * n + 1) := by exact_mod_cast h1
  refine h2.trans ?_
  have h3 : 1 ≤ 2 / s := by rw [le_div_iff₀ hs0]; linarith
  have h4 : 2 * (n : ℝ) + 1 ≤ 12 / s := by
    calc 2 * (n : ℝ) + 1 ≤ 6 / s + 3 := by
          have : 6 / s = 2 * (3 / s) := by ring
          linarith
      _ ≤ 6 / s + 3 * (2 / s) := by linarith
      _ = 12 / s := by ring
  calc (C : ℝ) * (2 * n + 1) ≤ C * (12 / s) := mul_le_mul_of_nonneg_left h4 (Nat.cast_nonneg C)
    _ = 12 * C / s := by ring
    _ ≤ (12 * C + 1) / s := by gcongr; linarith

end SchurIdempotents
