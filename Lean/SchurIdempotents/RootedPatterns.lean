import SchurIdempotents.Ramsey
namespace SchurIdempotents
open Finset
variable {X Y : Type*}

private def prepend {n : ℕ} {T : Type*} (x : T) (xs : Fin n → T) : Fin (n+1) → T :=
  Fin.cases x xs

/-- At least one Boolean fiber contains half the set, rounding up. -/
private lemma half (f : X → Bool) (s : Finset X) (n : ℕ) (hn : 2*n ≤ s.card+1) :
    ∃ b : Bool, n ≤ (s.filter (fun x => f x=b)).card := by
  classical
  cases n with
  | zero => exact ⟨false,Nat.zero_le _⟩
  | succ n =>
    obtain ⟨b,_,hb⟩ := Finset.exists_lt_card_fiber_of_mul_lt_card_of_maps_to
      (s := s) (t := (Finset.univ : Finset Bool)) (f := f) (n := n)
      (fun _ _ => Finset.mem_univ _) (by simpa using (show 2*n<s.card by omega))
    exact ⟨b,hb⟩

private lemma splitColumns (A : X → Y → Bool)
    (sep : ∀ x y : Y, x ≠ y → ∃ r, A r x ≠ A r y)
    (m : ℕ) (s : Finset Y) (large : 2^m ≤ s.card) :
    ∃ (r : Fin m → X) (c : Fin m → Y) (b : Fin m → Bool),
      (∀ i, c i ∈ s) ∧ (∀ i, A (r i) (c i) ≠ b i) ∧
      (∀ i j, i < j → A (r i) (c j)=b i) := by
  classical
  induction m generalizing s with
  | zero => exact ⟨Fin.elim0,Fin.elim0,Fin.elim0,fun i => i.elim0,fun i => i.elim0,fun i => i.elim0⟩
  | succ m ih =>
    rw [pow_succ] at large
    have pos : 0<2^m := pow_pos (by decide) _
    obtain ⟨x,hx,y,hy,hxy⟩ := Finset.one_lt_card.mp (show 1<s.card by omega)
    obtain ⟨r0,hd⟩ := sep x y hxy
    obtain ⟨b0,hb⟩ := half (A r0) s (2^m) (by omega)
    obtain ⟨c0,hc0,hc⟩ : ∃ z∈s, A r0 z ≠ b0 := by
      by_cases h : A r0 x=b0
      · exact ⟨y,hy,fun h' => hd (h.trans h'.symm)⟩
      · exact ⟨x,hx,h⟩
    obtain ⟨r,c,b,hmem,hdiag,hupper⟩ := ih _ hb
    refine ⟨prepend r0 r,prepend c0 c,prepend b0 b,?_,?_,?_⟩
    · exact Fin.cases hc0 (fun i => (Finset.mem_filter.mp (hmem i)).1)
    · exact Fin.cases hc hdiag
    · intro i j
      refine Fin.cases (motive := fun i => i < j → A (prepend r0 r i) (prepend c0 c j)=prepend b0 b i) ?_ ?_ i
      · refine Fin.cases (motive := fun j => (0 : Fin (m+1)) < j → A r0 (prepend c0 c j)=b0)
          (fun h => (lt_irrefl _ h).elim) (fun j _ => (Finset.mem_filter.mp (hmem j)).2) j
      · intro i
        exact Fin.cases (motive := fun j => i.succ < j → A (r i) (prepend c0 c j)=b i)
          (fun h => (Fin.not_lt_zero _ h).elim) (fun j h => hupper i j (Fin.succ_lt_succ_iff.mp h)) j


/-- Every sufficiently large rooted neighborhood in a matrix with distinct columns
contains an injectively indexed matching, co-matching or triangle of size `k+1`;
the root is one on every selected column. The two Boolean parameters give exactly
the four patterns. The size bound `2^(2·C(2k,k))` combines `2·C(2k,k)` halving steps
with one pigeonhole step and the two-color Ramsey bound `R(k+1,k+1) ≤ C(2k,k)`. -/
theorem rootedPatterns (A : X → Y → Bool) (root : X)
    (separate : ∀ x y : Y, x ≠ y → ∃ r, A r x ≠ A r y)
    (k : ℕ) (s : Finset Y) (rooted : ∀ c ∈ s, A root c = true)
    (large : 2 ^ (2 * (2 * k).choose k) ≤ s.card) :
    ∃ (r : Fin (k+1) → X) (c : Fin (k+1) → Y) (b d : Bool),
      Function.Injective r ∧ Function.Injective c ∧ (∀ i, A root (c i) = true) ∧
      (∀ i, A (r i) (c i) ≠ b) ∧
      (∀ i j, i < j → A (r i) (c j) = b ∧ A (r j) (c i) = d) := by
  classical
  set R := (2 * k).choose k
  obtain ⟨r, c, b, hc, hdiag, hu⟩ := splitColumns A separate (2 * R) s large
  -- one color `v` of the halving bits occurs at least `R` times
  obtain ⟨v, hvS⟩ : ∃ v : Bool, R ≤ (univ.filter fun i : Fin (2 * R) => b i = v).card := by
    by_contra! h
    have h1 := card_filter_add_card_filter_not
      (s := (univ : Finset (Fin (2 * R)))) (p := fun i => b i = true)
    have h2 : (univ.filter fun i : Fin (2 * R) => ¬ b i = true)
        = univ.filter fun i : Fin (2 * R) => b i = false := by
      congr 1; funext i; simp
    rw [h2, card_univ, Fintype.card_fin] at h1
    have := h true; have := h false
    omega
  set S := univ.filter fun i : Fin (2 * R) => b i = v
  obtain ⟨d, t, htS, htc, hth⟩ := ramsey_diag (fun i j => A (r j) (c i)) k S hvS
  let q := t.orderEmbOfFin htc
  have hqS (i : Fin (k+1)) : b (q i) = v := (mem_filter.mp (htS (t.orderEmbOfFin_mem htc i))).2
  let Rr (i : Fin (k+1)) := r (q i)
  let Cc (i : Fin (k+1)) := c (q i)
  have diag (i : Fin (k+1)) : A (Rr i) (Cc i) ≠ v := hqS i ▸ hdiag (q i)
  have pair (i j : Fin (k+1)) (h : i < j) : A (Rr i) (Cc j) = v ∧ A (Rr j) (Cc i) = d :=
    ⟨(hu _ _ (q.strictMono h)).trans (hqS i),
     hth _ (t.orderEmbOfFin_mem htc i) _ (t.orderEmbOfFin_mem htc j) (q.strictMono h)⟩
  have distinct (i j : Fin (k+1)) (h : i < j) : Rr i ≠ Rr j ∧ Cc i ≠ Cc j := by
    obtain ⟨hij, _⟩ := pair i j h
    exact ⟨fun eq => diag j (eq ▸ hij), fun eq => diag i (eq ▸ hij)⟩
  refine ⟨Rr, Cc, v, d, ?_, ?_, fun i => rooted _ (hc _), diag, pair⟩
  · intro i j e
    rcases lt_trichotomy i j with h|h|h
    · exact ((distinct _ _ h).1 e).elim
    · exact h
    · exact ((distinct _ _ h).1 e.symm).elim
  · intro i j e
    rcases lt_trichotomy i j with h|h|h
    · exact ((distinct _ _ h).2 e).elim
    · exact h
    · exact ((distinct _ _ h).2 e.symm).elim
end SchurIdempotents
