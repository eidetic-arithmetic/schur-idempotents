import SchurIdempotents.Bands
import Mathlib.GroupTheory.Perm.Basic
/-!
# Finite biregular graphs that look like trees up to a given distance

Rows are `Fin b × K` and columns `Fin a × K`, where `K` is a finite group with involutions
`s i j`. Row `(i, k)` is joined to column `(j, k * s i j)`. A nonbacktracking path multiplies the
`K`-coordinate by a product of the `s i j` with consecutive factors different. We take for `K` the
permutations of the words of length at most `N` without equal consecutive letters, where no such
product of length at most `N` is trivial.
-/
namespace SchurIdempotents
set_option linter.unusedSectionVars false
open Finset SimpleGraph

/-! ### Involutions without short relations -/

/-- Words of length at most `N` without equal consecutive letters. -/
abbrev Wd (ι : Type) (N : ℕ) := {l : List ι // l.length ≤ N ∧ l.IsChain (· ≠ ·)}

instance (ι : Type) [Finite ι] (N : ℕ) : Finite (Wd ι N) :=
  Set.Finite.to_subtype (s := {l : List ι | l.length ≤ N ∧ l.IsChain (· ≠ ·)})
    ((List.finite_length_le ι N).subset fun _ h => h.1)

section Wd
variable {ι : Type} [DecidableEq ι] {N : ℕ}

/-- Append a letter in front, or cancel it. -/
def Wd.act (i : ι) (w : Wd ι N) : Wd ι N :=
  match w with
  | ⟨[], h⟩ => if h0 : 1 ≤ N then ⟨[i], by simpa using h0, by simp⟩ else ⟨[], h⟩
  | ⟨j :: l, h⟩ =>
    if hij : i = j then ⟨l, by have := h.1; simp at this; omega, h.2.tail⟩
    else if h0 : l.length + 2 ≤ N then
      ⟨i :: j :: l, by simp only [List.length_cons]; omega, List.isChain_cons_cons.mpr ⟨hij, h.2⟩⟩
    else ⟨j :: l, h⟩

lemma Wd.act_act (i : ι) (w : Wd ι N) : Wd.act i (Wd.act i w) = w := by
  obtain ⟨l, h⟩ := w
  rcases l with _ | ⟨j, l⟩
  · by_cases h0 : 1 ≤ N
    · simp [Wd.act, h0]
    · simp [Wd.act, h0]
  · by_cases hij : i = j
    · subst hij
      rcases l with _ | ⟨k, l⟩
      · have : 1 ≤ N := by simpa using h.1
        simp [Wd.act, this]
      · have h1 : i ≠ k := (List.isChain_cons_cons.mp h.2).1
        have h2 : l.length + 2 ≤ N := by have := h.1; simp only [List.length_cons] at this; omega
        simp [Wd.act, h1, h2]
    · by_cases h0 : l.length + 2 ≤ N
      · simp [Wd.act, hij, h0]
      · simp [Wd.act, hij, h0]

/-- The involution of the words given by a letter. -/
def Wd.perm (N : ℕ) (i : ι) : Equiv.Perm (Wd ι N) :=
  ⟨Wd.act i, Wd.act i, Wd.act_act i, Wd.act_act i⟩

lemma Wd.perm_mul_self (i : ι) : Wd.perm N i * Wd.perm N i = 1 :=
  Equiv.ext fun w => Wd.act_act i w

lemma Wd.prod_apply (l : List ι) (h : l.length ≤ N ∧ l.IsChain (· ≠ ·)) :
    (l.map (Wd.perm N)).prod ⟨[], by simp⟩ = ⟨l, h⟩ := by
  induction l with
  | nil => simp
  | cons i l ih =>
    have hl : l.length ≤ N ∧ l.IsChain (· ≠ ·) := ⟨by have := h.1; simp at this; omega, h.2.tail⟩
    rw [List.map_cons, List.prod_cons, Equiv.Perm.mul_apply, ih hl]
    change Wd.act i ⟨l, hl⟩ = _
    rcases l with _ | ⟨j, l⟩
    · have : 1 ≤ N := by simpa using h.1
      simp [Wd.act, this]
    · have h1 : i ≠ j := (List.isChain_cons_cons.mp h.2).1
      have h2 : l.length + 2 ≤ N := by have := h.1; simp only [List.length_cons] at this; omega
      simp [Wd.act, h1, h2]

/-- There are no short relations. -/
lemma Wd.prod_ne_one (l : List ι) (h : l.length ≤ N ∧ l.IsChain (· ≠ ·)) (h0 : l ≠ []) :
    (l.map (Wd.perm N)).prod ≠ 1 := by
  intro h1
  have := Wd.prod_apply l h
  rw [h1] at this
  exact h0 (congrArg Subtype.val this).symm

end Wd

/-! ### The graph -/

section Lift
variable (a b N : ℕ)

/-- The finite group. -/
abbrev LK := Equiv.Perm (Wd (Fin b × Fin a) N)

noncomputable instance : Fintype (Wd (Fin b × Fin a) N) := Fintype.ofFinite _

/-- The `(a, b)`-biregular mask. -/
noncomputable def liftMask (x : Fin b × LK a b N) (y : Fin a × LK a b N) : Bool :=
  decide (y.2 = x.2 * Wd.perm N (x.1, y.1))

variable {a b N}

lemma liftMask_iff (x : Fin b × LK a b N) (y : Fin a × LK a b N) :
    liftMask a b N x y = true ↔ y.2 = x.2 * Wd.perm N (x.1, y.1) := by simp [liftMask]

lemma liftMask_iff' (x : Fin b × LK a b N) (y : Fin a × LK a b N) :
    liftMask a b N x y = true ↔ x.2 = y.2 * Wd.perm N (x.1, y.1) := by
  rw [liftMask_iff]
  constructor
  · intro h; rw [h, mul_assoc, Wd.perm_mul_self, mul_one]
  · intro h; rw [h, mul_assoc, Wd.perm_mul_self, mul_one]

/-- Every row has `a` ones. -/
lemma liftMask_row (x : Fin b × LK a b N) : (univ.filter fun y => liftMask a b N x y = true).card = a := by
  have : (univ.filter fun y => liftMask a b N x y = true)
      = univ.image fun j : Fin a => (j, x.2 * Wd.perm N (x.1, j)) := by
    ext ⟨j, h⟩
    simp only [mem_filter, mem_univ, true_and, liftMask_iff, mem_image, Prod.mk.injEq]
    constructor
    · intro e; exact ⟨j, rfl, e.symm⟩
    · rintro ⟨j', rfl, e⟩; exact e.symm
  rw [this, card_image_of_injective _ fun i j h => (Prod.ext_iff.mp h).1, card_univ, Fintype.card_fin]

/-- Every column has `b` ones. -/
lemma liftMask_col (y : Fin a × LK a b N) : (univ.filter fun x => liftMask a b N x y = true).card = b := by
  have : (univ.filter fun x => liftMask a b N x y = true)
      = univ.image fun i : Fin b => (i, y.2 * Wd.perm N (i, y.1)) := by
    ext ⟨i, h⟩
    simp only [mem_filter, mem_univ, true_and, liftMask_iff', mem_image, Prod.mk.injEq]
    constructor
    · intro e; exact ⟨i, rfl, e.symm⟩
    · rintro ⟨i', rfl, e⟩; exact e.symm
  rw [this, card_image_of_injective _ fun i j h => (Prod.ext_iff.mp h).1, card_univ, Fintype.card_fin]

/-- The vertices. -/
abbrev LV (a b N : ℕ) := (Fin b × LK a b N) ⊕ (Fin a × LK a b N)

/-- The group coordinate. -/
def kp : LV a b N → LK a b N := Sum.elim Prod.snd Prod.snd

/-- The label of an edge. -/
def lab [NeZero a] [NeZero b] : LV a b N → LV a b N → Fin b × Fin a
  | .inl x, .inr y => (x.1, y.1)
  | .inr y, .inl x => (x.1, y.1)
  | _, _ => (0, 0)

variable [NeZero a] [NeZero b]

lemma kp_adj {u v : LV a b N} (h : (suppG (liftMask a b N)).Adj u v) :
    kp v = kp u * Wd.perm N (lab u v) := by
  rcases u with x | y <;> rcases v with x' | y'
  · simp [suppG, symMask] at h
  · exact (liftMask_iff x y').mp h
  · exact (liftMask_iff' x' y).mp h
  · simp [suppG, symMask] at h

lemma lab_ne {u v w : LV a b N} (h1 : (suppG (liftMask a b N)).Adj u v)
    (h2 : (suppG (liftMask a b N)).Adj v w) (hne : u ≠ w) : lab u v ≠ lab v w := by
  intro hl
  apply hne
  rcases u with x | y <;> rcases v with x' | y' <;> rcases w with x'' | y'' <;>
    first
    | (simp [suppG, symMask] at h1; done)
    | (simp [suppG, symMask] at h2; done)
    | skip
  · have e1 := (liftMask_iff' x y').mp h1
    have e2 := (liftMask_iff' x'' y').mp h2
    have e3 : x.1 = x''.1 := congrArg (Prod.fst (α := Fin b) (β := Fin a)) hl
    rw [e3] at e1
    exact congrArg Sum.inl (Prod.ext e3 (e1.trans e2.symm))
  · have e1 := (liftMask_iff x' y).mp h1
    have e2 := (liftMask_iff x' y'').mp h2
    have e3 : y.1 = y''.1 := congrArg (Prod.snd (α := Fin b) (β := Fin a)) hl
    rw [e3] at e1
    exact congrArg Sum.inr (Prod.ext e3 (e1.trans e2.symm))

/-- Short nonbacktracking walks are not closed. -/
lemma not_closed (f : ℕ → LV a b N) (n : ℕ) (hn : 1 ≤ n) (hnN : n ≤ N)
    (hadj : ∀ t < n, (suppG (liftMask a b N)).Adj (f t) (f (t + 1)))
    (hnb : ∀ t, t + 2 ≤ n → f t ≠ f (t + 2)) : f 0 ≠ f n := by
  intro hclosed
  let l : List (Fin b × Fin a) := (List.range n).map fun t => lab (f t) (f (t + 1))
  have hprod : ∀ m ≤ n, kp (f m) = kp (f 0) *
      (((List.range m).map fun t => lab (f t) (f (t + 1))).map (Wd.perm N)).prod := by
    intro m
    induction m with
    | zero => intro _; simp
    | succ m ih =>
      intro hm
      rw [kp_adj (hadj m (by omega)), ih (by omega), List.range_succ]
      simp [mul_assoc]
  have h1 := hprod n le_rfl
  rw [← hclosed] at h1
  have h2 : (l.map (Wd.perm N)).prod = 1 := by
    have h3 := mul_left_cancel ((mul_one (kp (f 0))).trans h1)
    exact h3.symm
  refine Wd.prod_ne_one l ⟨by simpa [l] using hnN, ?_⟩ (by simp [l]; omega) h2
  rw [List.isChain_iff_getElem]
  intro i hi
  have hi' : i + 1 < n := by simpa [l] using hi
  simp only [l, List.getElem_map, List.getElem_range]
  exact lab_ne (hadj i (by omega)) (hadj (i + 1) hi') (hnb i (by omega))

/-- **Unique predecessors.** -/
theorem pred_unique {ρ : ℕ} (hN : 2 * ρ ≤ N) {ω v y y' : LV a b N} {k : ℕ} (hk : k + 1 ≤ ρ)
    (hv : (suppG (liftMask a b N)).dist ω v = k + 1)
    (hy : (suppG (liftMask a b N)).Reachable ω y ∧ (suppG (liftMask a b N)).dist ω y = k)
    (hy' : (suppG (liftMask a b N)).Reachable ω y' ∧ (suppG (liftMask a b N)).dist ω y' = k)
    (h1 : (suppG (liftMask a b N)).Adj y v) (h2 : (suppG (liftMask a b N)).Adj y' v) : y = y' := by
  by_contra hne
  obtain ⟨x, hx, hx1, hx2⟩ := exists_chain ω k y hy.1 hy.2
  obtain ⟨x', hx', hx1', hx2'⟩ := exists_chain ω k y' hy'.1 hy'.2
  have h0 : x 0 = ω := ((hx1 0 (by omega)).1.dist_eq_zero_iff.mp (hx1 0 (by omega)).2).symm
  have h0' : x' 0 = ω := ((hx1' 0 (by omega)).1.dist_eq_zero_iff.mp (hx1' 0 (by omega)).2).symm
  let f : ℕ → LV a b N := fun t => if t ≤ k then x t else if t = k + 1 then v else x' (2 * k + 2 - t)
  have f1 : ∀ t ≤ k, f t = x t := fun t ht => by simp [f, ht]
  have f2 : f (k + 1) = v := by simp [f]
  have f3 : ∀ t ≤ k, f (2 * k + 2 - t) = x' t := fun t ht => by
    have e1 : ¬ (2 * k + 2 - t ≤ k) := by omega
    have e2 : 2 * k + 2 - t ≠ k + 1 := by omega
    simp only [f, e1, e2, ite_false]
    congr 1; omega
  refine not_closed f (2 * k + 2) (by omega) (by omega) (fun t ht => ?_) (fun t ht => ?_) ?_
  · rcases lt_trichotomy t k with h | h | h
    · rw [f1 t h.le, f1 (t + 1) h]; exact hx2 t h
    · subst h; rw [f1 t le_rfl, f2, hx]; exact h1
    · rcases Nat.eq_or_lt_of_le (show k + 1 ≤ t from h) with h' | h'
      · subst h'
        rw [f2, show k + 1 + 1 = 2 * k + 2 - k by omega, f3 k le_rfl, hx']; exact h2.symm
      · rw [show t = 2 * k + 2 - (2 * k + 2 - t) by omega, f3 _ (by omega),
          show 2 * k + 2 - (2 * k + 2 - t) + 1 = 2 * k + 2 - (2 * k + 2 - t - 1) by omega,
          f3 _ (by omega)]
        have := hx2' (2 * k + 2 - t - 1) (by omega)
        rw [show 2 * k + 2 - t - 1 + 1 = 2 * k + 2 - t by omega] at this
        exact this.symm
  · intro he
    rcases lt_trichotomy (t + 1) (k + 1) with h | h | h
    · rcases Nat.lt_or_ge (t + 2) (k + 1) with h' | h'
      · rw [f1 t (by omega), f1 (t + 2) (by omega)] at he
        have := (hx1 t (by omega)).2
        rw [he, (hx1 (t + 2) (by omega)).2] at this; omega
      · rw [f1 t (by omega), show t + 2 = k + 1 by omega, f2] at he
        have := (hx1 t (by omega)).2
        rw [he, hv] at this; omega
    · have ht : t = k := by omega
      subst ht
      rw [f1 t le_rfl, show t + 2 = 2 * t + 2 - t by omega, f3 t le_rfl, hx, hx'] at he
      exact hne he
    · rcases Nat.eq_or_lt_of_le (show k + 1 ≤ t by omega) with h' | h'
      · subst h'
        rw [f2, show k + 1 + 2 = 2 * k + 2 - (k - 1) by omega, f3 _ (by omega)] at he
        have := (hx1' (k - 1) (by omega)).2
        rw [← he, hv] at this; omega
      · rw [show t = 2 * k + 2 - (2 * k + 2 - t) by omega, f3 _ (by omega),
          show 2 * k + 2 - (2 * k + 2 - t) + 2 = 2 * k + 2 - (2 * k + 2 - t - 2) by omega,
          f3 _ (by omega)] at he
        have := (hx1' (2 * k + 2 - t) (by omega)).2
        rw [he, (hx1' (2 * k + 2 - t - 2) (by omega)).2] at this; omega
  · rw [f1 0 (by omega), h0, show 2 * k + 2 = 2 * k + 2 - 0 by omega, f3 0 (by omega), h0']

end Lift

end SchurIdempotents
