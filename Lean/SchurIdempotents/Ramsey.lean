import Mathlib
namespace SchurIdempotents
open Finset

variable {I : Type*} [LinearOrder I]

/-- Homogeneity of a two-coloring of ordered pairs on a finite set. -/
def Homog (col : I → I → Bool) (c : Bool) (t : Finset I) : Prop :=
  ∀ i ∈ t, ∀ j ∈ t, i < j → col i j = c

private lemma homog_singleton (col : I → I → Bool) (c : Bool) (x : I) : Homog col c {x} := by
  intro i hi j hj h
  rw [mem_singleton] at hi hj
  subst hi; subst hj
  exact absurd h (lt_irrefl _)

/-- Adjoining the minimum of `s` to a homogeneous subset of the vertices it sends to `c`. -/
private lemma homog_insert_min (col : I → I → Bool) (c : Bool) (s : Finset I) (hne : s.Nonempty)
    (t : Finset I) (ht : t ⊆ (s.erase (s.min' hne)).filter (fun y => col (s.min' hne) y = c))
    (hh : Homog col c t) :
    insert (s.min' hne) t ⊆ s ∧ (insert (s.min' hne) t).card = t.card + 1 ∧
      Homog col c (insert (s.min' hne) t) := by
  have hts : ∀ y ∈ t, y ∈ s.erase (s.min' hne) ∧ col (s.min' hne) y = c :=
    fun y hy => mem_filter.mp (ht hy)
  have hx : s.min' hne ∉ t := fun h => (mem_erase.mp (hts _ h).1).1 rfl
  refine ⟨?_, card_insert_of_notMem hx, ?_⟩
  · intro y hy
    rcases mem_insert.mp hy with rfl | hy
    · exact s.min'_mem hne
    · exact mem_of_mem_erase (hts y hy).1
  · intro i hi j hj hij
    rcases mem_insert.mp hi with rfl | hi <;> rcases mem_insert.mp hj with rfl | hj
    · exact absurd hij (lt_irrefl _)
    · exact (hts j hj).2
    · exact absurd hij (not_lt.mpr (s.min'_le _ (mem_of_mem_erase (hts i hi).1)))
    · exact hh i hi j hj hij

/-- Two-color Ramsey theorem for pairs, in the binomial form `R(a+1,b+1) ≤ C(a+b,a)`.
Colors are read on ordered pairs `i < j`, so no symmetry of `col` is needed. -/
theorem ramsey (col : I → I → Bool) (a b : ℕ) (s : Finset I)
    (hs : (a + b).choose a ≤ s.card) :
    (∃ t ⊆ s, t.card = a + 1 ∧ Homog col true t) ∨
    (∃ t ⊆ s, t.card = b + 1 ∧ Homog col false t) := by
  classical
  induction a generalizing b s with
  | zero =>
    obtain ⟨x, hx⟩ : s.Nonempty := card_pos.mp (by simpa using hs)
    exact Or.inl ⟨{x}, singleton_subset_iff.mpr hx, by simp, homog_singleton _ _ _⟩
  | succ a iha =>
    induction b generalizing s with
    | zero =>
      obtain ⟨x, hx⟩ : s.Nonempty := card_pos.mp (by simpa using hs)
      exact Or.inr ⟨{x}, singleton_subset_iff.mpr hx, by simp, homog_singleton _ _ _⟩
    | succ b ihb =>
      have hpos : 0 < s.card := lt_of_lt_of_le (Nat.choose_pos (by omega)) hs
      have hne : s.Nonempty := card_pos.mp hpos
      set x := s.min' hne with hxdef
      set T := (s.erase x).filter (fun y => col x y = true) with hT
      set F := (s.erase x).filter (fun y => col x y = false) with hF
      have hsplit : T.card + F.card + 1 = s.card := by
        have h1 := card_filter_add_card_filter_not
          (s := s.erase x) (p := fun y => col x y = true)
        have h2 : (s.erase x).filter (fun y => ¬ col x y = true) = F := by
          rw [hF]; congr 1; funext y; simp
        rw [h2] at h1
        rw [← hT] at h1
        have h3 := card_erase_add_one (s.min'_mem hne)
        rw [← hxdef] at h3
        omega
      have hc : (a + 1 + (b + 1)).choose (a + 1)
          = (a + (b + 1)).choose a + (a + 1 + b).choose (a + 1) := by
        rw [show a + 1 + (b + 1) = (a + (b + 1)) + 1 by omega, Nat.choose_succ_succ,
          show a + (b + 1) = a + 1 + b by omega]
      rcases (show (a + (b + 1)).choose a ≤ T.card ∨ (a + 1 + b).choose (a + 1) ≤ F.card by
        omega) with hTc | hFc
      · rcases iha (b + 1) T hTc with ⟨t, ht, hcard, hh⟩ | ⟨t, ht, hcard, hh⟩
        · obtain ⟨h1, h2, h3⟩ := homog_insert_min col true s hne t ht hh
          exact Or.inl ⟨_, h1, by rw [h2, hcard], h3⟩
        · exact Or.inr ⟨t, ht.trans ((filter_subset _ _).trans (erase_subset _ _)), hcard, hh⟩
      · rcases ihb F hFc with ⟨t, ht, hcard, hh⟩ | ⟨t, ht, hcard, hh⟩
        · exact Or.inl ⟨t, ht.trans ((filter_subset _ _).trans (erase_subset _ _)), hcard, hh⟩
        · obtain ⟨h1, h2, h3⟩ := homog_insert_min col false s hne t ht hh
          exact Or.inr ⟨_, h1, by rw [h2, hcard], h3⟩

/-- Diagonal form: among `C(2k,k)` points, a homogeneous set of size `k+1` in one color. -/
theorem ramsey_diag (col : I → I → Bool) (k : ℕ) (s : Finset I)
    (hs : (2 * k).choose k ≤ s.card) :
    ∃ d : Bool, ∃ t ⊆ s, t.card = k + 1 ∧ Homog col d t := by
  rcases ramsey col k k s (by rwa [two_mul] at hs) with ⟨t, h1, h2, h3⟩ | ⟨t, h1, h2, h3⟩
  · exact ⟨true, t, h1, h2, h3⟩
  · exact ⟨false, t, h1, h2, h3⟩

end SchurIdempotents
