import SchurIdempotents.Path
import SchurIdempotents.Masks
import SchurIdempotents.Components
/-!
# Reductions used in the proof of finiteness below `4/π`

* `symMask A`, the support of `A` as a symmetric mask on rows ⊕ columns, satisfies exactly the
  same Schur bounds as `A` (for nonnegative bounds).
* Twin reduction for finite masks: rows and columns may be assumed pairwise distinct.
* The path mask on `Fin N` with natural-number indices, and its comparison with `pathMask`.
-/
namespace SchurIdempotents
open Finset

variable {I J : Type} [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J]

/-- The bipartite support of `A` as a symmetric mask on `I ⊕ J`. -/
def symMask (A : I → J → Bool) : I ⊕ J → I ⊕ J → Bool
  | .inl i, .inr j => A i j
  | .inr j, .inl i => A i j
  | _, _ => false

omit [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J] in
lemma symMask_comm (A : I → J → Bool) (v w : I ⊕ J) : symMask A v w = symMask A w v := by
  cases v <;> cases w <;> rfl

omit [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J] in
lemma symMask_self (A : I → J → Bool) (v : I ⊕ J) : symMask A v v = false := by
  cases v <;> rfl

/-- `A` and its symmetric form satisfy the same nonnegative Schur bounds. -/
theorem schurBound_symMask_iff (A : I → J → Bool) {v : ℝ} (hv : 0 ≤ v) :
    SchurBound (symMask A) v ↔ SchurBound A v := by
  constructor
  · intro h
    exact h.reindex Sum.inl Sum.inr
  · intro h
    refine SchurBound.of_components (C := Bool) (fun x => x.isLeft) (fun y => !y.isLeft)
      (fun x y hxy => by cases x <;> cases y <;> simp_all [symMask]) fun c => ?_
    cases c
    · -- rows from `J`, columns from `I`: the transpose
      have h1 := (h.transpose hv).reindex
        (fun x : {x : I ⊕ J // x.isLeft = false} => Sum.getRight x.1 (by
          rcases x with ⟨(_ | _), hx⟩ <;> first | rfl | simp at hx))
        (fun y : {y : I ⊕ J // (!y.isLeft) = false} => Sum.getLeft y.1 (by
          rcases y with ⟨(_ | _), hy⟩ <;> first | rfl | simp at hy))
      convert h1 using 1
      funext x y
      rcases x with ⟨(_ | _), hx⟩ <;> rcases y with ⟨(_ | _), hy⟩ <;>
        first | rfl | simp at hx hy
    · have h1 := h.reindex
        (fun x : {x : I ⊕ J // x.isLeft = true} => Sum.getLeft x.1 (by
          rcases x with ⟨(_ | _), hx⟩ <;> first | rfl | simp at hx))
        (fun y : {y : I ⊕ J // (!y.isLeft) = true} => Sum.getRight y.1 (by
          rcases y with ⟨(_ | _), hy⟩ <;> first | rfl | simp at hy))
      convert h1 using 1
      funext x y
      rcases x with ⟨(_ | _), hx⟩ <;> rcases y with ⟨(_ | _), hy⟩ <;>
        first | rfl | simp at hx hy

/-! ### Twin reduction -/

/-- Row classes of `A`. -/
abbrev RowCls (A : I → J → Bool) := {r : J → Bool // ∃ i, A i = r}
/-- Column classes of the row-reduced mask. -/
abbrev ColCls (A : I → J → Bool) := {c : RowCls A → Bool // ∃ j, (fun r : RowCls A => r.1 j) = c}

/-- The twin-reduced mask. -/
def redMask (A : I → J → Bool) : RowCls A → ColCls A → Bool := fun r c => c.1 r

theorem schurBound_redMask_iff (A : I → J → Bool) {v : ℝ} :
    SchurBound (redMask A) v ↔ SchurBound A v := by
  classical
  have hσ (r : RowCls A) : A r.2.choose = r.1 := r.2.choose_spec
  have hτ (c : ColCls A) : (fun r : RowCls A => r.1 c.2.choose) = c.1 := c.2.choose_spec
  refine (schurBound_iff_of_factor (A := A) (B := redMask A)
    (fun i => ⟨A i, i, rfl⟩) (fun j => ⟨fun r => r.1 j, j, rfl⟩)
    (fun r => r.2.choose) (fun c => c.2.choose) (fun i j => rfl) (fun r c => ?_)).symm
  show c.1 r = A r.2.choose c.2.choose
  exact (congrFun (hτ c) r).symm.trans (congrFun (hσ r) _).symm

omit [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J] in
lemma redMask_rows_distinct (A : I → J → Bool) (r r' : RowCls A) (h : r ≠ r') :
    ∃ c, redMask A r c ≠ redMask A r' c := by
  have : r.1 ≠ r'.1 := fun e => h (Subtype.ext e)
  obtain ⟨j, hj⟩ := Function.ne_iff.mp this
  exact ⟨⟨fun r => r.1 j, j, rfl⟩, hj⟩

omit [Fintype I] [Fintype J] [DecidableEq I] [DecidableEq J] in
lemma redMask_cols_distinct (A : I → J → Bool) (c c' : ColCls A) (h : c ≠ c') :
    ∃ r, redMask A r c ≠ redMask A r c' := by
  have : c.1 ≠ c'.1 := fun e => h (Subtype.ext e)
  exact Function.ne_iff.mp this

/-! ### Paths with natural-number indices -/

/-- Diagonal and superdiagonal of an `N × N` matrix with indices in `Fin N`. -/
def pathF (N : ℕ) (i j : Fin N) : Bool := decide (j.val = i.val ∨ j.val = i.val + 1)

lemma pathMask_eq_pathF {N : ℕ} [NeZero N] (hN : 2 ≤ N) (i j : ZMod N) :
    pathMask i j = pathF N ⟨i.val, ZMod.val_lt i⟩ ⟨j.val, ZMod.val_lt j⟩ := by
  have : Fact (1 < N) := ⟨hN⟩
  obtain ⟨k, rfl⟩ : ∃ k, N = k + 1 := ⟨N - 1, by omega⟩
  have hv1 : (i + 1).val = (i.val + 1) % (k + 1) := by rw [ZMod.val_add, ZMod.val_one]
  have hneg : (-1 : ZMod (k + 1)).val = k := ZMod.val_neg_one k
  have h0 : (0 : ZMod (k + 1)).val = 0 := ZMod.val_zero
  have hi := ZMod.val_lt i
  have hj := ZMod.val_lt j
  have inj := ZMod.val_injective (k + 1)
  simp only [pathMask, pathF, decide_eq_decide]
  constructor
  · rintro ⟨h | h, hn⟩
    · left; rw [h]
    · right
      rw [h, hv1]
      by_cases hk : i.val + 1 < k + 1
      · exact Nat.mod_eq_of_lt hk
      · exfalso; apply hn
        have hik : i.val = k := by omega
        have him : i = -1 := inj (by rw [hik, hneg])
        refine ⟨him, ?_⟩
        rw [h, him]; ring
  · rintro (h | h)
    · refine ⟨Or.inl (inj h), fun ⟨h1, h2⟩ => ?_⟩
      have := congrArg ZMod.val h1; have := congrArg ZMod.val h2
      omega
    · refine ⟨Or.inr (inj ?_), fun ⟨h1, h2⟩ => ?_⟩
      · rw [hv1, Nat.mod_eq_of_lt (by omega), h]
      · have := congrArg ZMod.val h1; have := congrArg ZMod.val h2
        omega

/-- A Schur bound for `pathF` gives one for `pathMask`. -/
lemma schurBound_pathMask_of_pathF {N : ℕ} [NeZero N] (hN : 2 ≤ N) {u : ℝ}
    (h : SchurBound (pathF N) u) : SchurBound (pathMask (N := N)) u := by
  have := h.reindex (fun i : ZMod N => (⟨i.val, ZMod.val_lt i⟩ : Fin N))
    (fun j : ZMod N => (⟨j.val, ZMod.val_lt j⟩ : Fin N))
  convert this using 1
  funext i j
  exact pathMask_eq_pathF hN i j

/-- Explicit form of `exists_pathF_gt`. -/
theorem pathF_fails_of {u : ℝ} (hu : u < (4 / Real.pi) ^ 2) (n : ℕ)
    (hn : 8 / ((4 / Real.pi) ^ 2 - u) < n) : 2 ≤ 2 * n ∧ ¬ SchurBound (pathF (2 * n)) u := by
  obtain ⟨hn0, h⟩ := path_fails_of hu n hn
  have : NeZero (2 * n) := ⟨by omega⟩
  exact ⟨by omega, fun hp => h (schurBound_pathMask_of_pathF (by omega) hp)⟩

/-- For every `u < (4/π)²` some `pathF` fails the bound `u`. -/
theorem exists_pathF_gt {u : ℝ} (hu : u < (4 / Real.pi) ^ 2) :
    ∃ N : ℕ, 2 ≤ N ∧ ¬ SchurBound (pathF N) u := by
  obtain ⟨n, hn, h⟩ := exists_path_gt hu
  have : NeZero (2 * n) := ⟨by omega⟩
  exact ⟨2 * n, by omega, fun hp => h (schurBound_pathMask_of_pathF (by omega) hp)⟩

end SchurIdempotents
