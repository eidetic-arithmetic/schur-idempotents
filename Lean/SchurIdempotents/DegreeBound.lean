import SchurIdempotents.RootedPatterns
import SchurIdempotents.Triangle
namespace SchurIdempotents

/-- Squared real Schur norm bound on all finite rectangular compressions.
For a bounded Schur multiplier these inequalities follow by zero extension
of the input operator followed by compression of the output. -/
def RectBound {X Y : Type*} (A : X → Y → Bool) (u : ℝ) :=
  ∀ {I J : Type} [Fintype I] [Fintype J] (r : I → X) (c : J → Y),
    Function.Injective r → Function.Injective c → SchurBound (fun i j => A (r i) (c j)) u

/-- Proposition A.1 with an explicit constant, for patterns of size `k+1`. The hypotheses
`hfan` and `hco` say that the squared bound `u` lies below the squared norm bounds
`1 + (k/(k+1))²` and `4 (k/(k+1))²` of `F_{k+1}` and `J_{k+1} - I_{k+1}`, and `htri` excludes
the inclusive triangle of some size `m ≤ k`. -/
theorem row_degree_lt_of {u : ℝ} (k m : ℕ) (hm : 1 ≤ m) (hmk : m ≤ k)
    (htri : ¬ SchurBound (fun i j : Fin m => decide (j ≤ i)) u)
    (hfan : u * ((k : ℝ) + 1) ^ 2 < ((k : ℝ) + 1) ^ 2 + (k : ℝ) ^ 2)
    (hco : u * ((k : ℝ) + 1) ^ 2 < 4 * (k : ℝ) ^ 2)
    {X Y : Type*} (A : X → Y → Bool) (hA : RectBound A u)
    (sep : ∀ x y : Y, x ≠ y → ∃ r, A r x ≠ A r y)
    (root : X) (s : Finset Y) (hs : ∀ y ∈ s, A root y = true) :
    s.card < 2 ^ (2 * (2 * k).choose k) := by
  by_contra! hlarge
  obtain ⟨r,c,b,d,hir,hic,hr,hd,hp⟩ := rootedPatterns A root sep k s hs hlarge
  have ed (i : Fin (k+1)) : A (r i) (c i) = !b := by specialize hd i; cases b <;> simp_all
  have entry (i j : Fin (k+1)) : A (r i) (c j) = if i=j then !b else if i<j then b else d := by
    rcases lt_trichotomy i j with h|h|h
    · simp [h.ne,h,(hp i j h).1]
    · subst j; simp [ed]
    · simp [h.ne',not_lt.mpr h.le,(hp j i h).2]
  cases b <;> cases d
  · let R : Option (Fin (k+1)) → X := fun v => v.elim root r
    have hn (i : Fin (k+1)) : root ≠ r i := by
      obtain ⟨j,hj⟩ : ∃ j : Fin (k+1), j≠i := by
        have : Nontrivial (Fin (k+1)) := Fin.nontrivial_iff_two_le.mpr (by omega)
        exact exists_ne i
      intro eq
      have bad := hr j
      rw [eq,entry] at bad
      simp [Ne.symm hj] at bad
    have hR : Function.Injective R := by
      intro i j he
      cases i with
      | none => cases j with
                | none => rfl
                | some j => exact (hn j he).elim
      | some i => cases j with
                  | none => exact (hn i he.symm).elim
                  | some j => exact congrArg some (hir he)
    have he : (fun i j => A (R i) (c j))=fan (k+1) := by
      funext i j
      cases i with
      | none => exact hr j
      | some i => change A (r i) (c j)=_; rw [entry]; by_cases h : i=j <;> simp [h,fan]
    have h := hA R c hR hic
    rw [he] at h
    have h2 := fan_lower (k := k+1) (by omega) h
    push_cast at h2
    nlinarith
  · let e (i : Fin m) : Fin (k+1) := ⟨i.val,by omega⟩
    have einj : Function.Injective e := by intro i j he; exact Fin.ext (congrArg (fun z : Fin (k+1) => z.val) he)
    have he : (fun i j => A (r (e i)) (c (e j)))=fun i j : Fin m => decide (j ≤ i) := by
      funext i j
      rw [entry]
      rcases lt_trichotomy i j with h|h|h
      · have hij : e i<e j := h; simp [hij,hij.ne,not_le.mpr h]
      · subst j; simp
      · have hij : e j<e i := h; simp [not_lt.mpr hij.le,hij.ne',h.le]
    have h := hA (r ∘ e) (c ∘ e) (hir.comp einj) (hic.comp einj)
    change SchurBound (fun i j => A (r (e i)) (c (e j))) u at h
    rw [he] at h
    exact htri h
  · let e (i : Fin m) : Fin (k+1) := ⟨m-1-i.val,by omega⟩
    let f (i : Fin m) : Fin (k+1) := ⟨m-i.val,by omega⟩
    have einj : Function.Injective e := by
      intro i j h
      have hv := congrArg Fin.val h
      change m-1-i.val=m-1-j.val at hv
      apply Fin.ext; omega
    have finj : Function.Injective f := by
      intro i j h
      have hv := congrArg Fin.val h
      change m-i.val=m-j.val at hv
      apply Fin.ext; omega
    have he : (fun i j => A (r (e i)) (c (f j)))=fun i j : Fin m => decide (j ≤ i) := by
      funext i j
      rw [entry]
      have hi := i.isLt; have hj := j.isLt
      by_cases hij : j ≤ i
      · have h : e i < f j := by
          change m-1-i.val < m-j.val; have : j.val ≤ i.val := hij; omega
        simp [h,h.ne,hij]
      · have h : ¬ e i < f j := by
          change ¬ m-1-i.val < m-j.val; have : i.val < j.val := not_le.mp hij; omega
        by_cases eq : e i=f j <;> simp [eq,h,hij]
    have h := hA (r ∘ e) (c ∘ f) (hir.comp einj) (hic.comp finj)
    change SchurBound (fun i j => A (r (e i)) (c (f j))) u at h
    rw [he] at h
    exact htri h
  · have he : (fun i j => A (r i) (c j))=coMatching (k+1) := by
      funext i j; rw [entry]; by_cases h : i=j <;> simp [coMatching,h]
    have h := hA r c hir hic
    rw [he] at h
    have h2 := coMatching_lower (k := k+1) (by omega) h
    push_cast at h2
    nlinarith

/-- Proposition A.1 with an explicit constant. Patterns have size `k+1 ≥ 9`; the triangle is excluded
by the `8 × 8` certificate. -/
theorem row_degree_lt {u : ℝ} (k : ℕ) (hk : 8 ≤ k)
    (hfan : u * ((k : ℝ) + 1) ^ 2 < ((k : ℝ) + 1) ^ 2 + (k : ℝ) ^ 2)
    (hco : u * ((k : ℝ) + 1) ^ 2 < 4 * (k : ℝ) ^ 2)
    {X Y : Type*} (A : X → Y → Bool) (hA : RectBound A u)
    (sep : ∀ x y : Y, x ≠ y → ∃ r, A r x ≠ A r y)
    (root : X) (s : Finset Y) (hs : ∀ y ∈ s, A root y = true) :
    s.card < 2 ^ (2 * (2 * k).choose k) := by
  have hkR : (8 : ℝ) ≤ k := by exact_mod_cast hk
  have hu : u < 2 := by nlinarith
  exact row_degree_lt_of k 8 (by norm_num) hk
    (fun h => (not_lt_of_ge hu.le) (triangle_large h)) hfan hco A hA sep root s hs

/-- Uniform degree bound on each row of a column-separated mask. The transpose
gives the column bound. The input is the squared norm bound, hence threshold 2. -/
theorem uniform_row_degree (u : ℝ) (hu : u<2) :
    ∃ D : ℕ, ∀ {X Y : Type*} (A : X → Y → Bool), RectBound A u →
      (∀ x y : Y, x ≠ y → ∃ r, A r x ≠ A r y) →
      ∀ (root : X) (s : Finset Y), (∀ y∈s, A root y=true) → s.card < D := by
  obtain ⟨k₀,hk₀⟩ := exists_nat_gt (2/(2-u))
  let k := k₀+8
  have hkR : (8 : ℝ) ≤ k := by dsimp [k]; push_cast; linarith [(Nat.cast_nonneg k₀ : (0:ℝ) ≤ k₀)]
  have hbig : 2/(2-u) < (k : ℝ) + 1 := by dsimp [k]; push_cast; linarith
  have hpos := (div_lt_iff₀ (show 0<2-u by linarith)).mp hbig
  have hmul := mul_lt_mul_of_pos_left hpos (show 0<(k : ℝ)+1 by linarith)
  have hfan : u*((k : ℝ)+1)^2 < ((k : ℝ)+1)^2+(k : ℝ)^2 := by nlinarith
  have hco : u*((k : ℝ)+1)^2 < 4*(k : ℝ)^2 := by nlinarith [sq_nonneg ((k : ℝ)-2)]
  exact ⟨2 ^ (2 * (2 * k).choose k), fun A hA sep root s hs =>
    row_degree_lt k (by omega) hfan hco A hA sep root s hs⟩
end SchurIdempotents
