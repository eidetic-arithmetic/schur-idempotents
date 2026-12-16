import SchurIdempotents.Closed
/-!
# Norm below `9/7` forces reduced degree at most four

Suppose a row of a mask with distinct columns has five ones. Either some other row splits these
five columns into two parts with at least two columns each, or every row is constant on them apart
from one column. In both cases one of finitely many small masks occurs, and each has norm at least
`9/7`. The bound `9/7` is attained by the mask `fiveStar`, which has a row with five ones.
-/
namespace SchurIdempotents
open Finset Matrix

/-! ### Integer certificates -/

section Cert
variable {m n : ℕ}

/-- The largest absolute row sum of `Tᵀ T` bounds the squared norm of `T`. -/
lemma opBound_of_rowSum (T : Fin m → Fin n → ℤ) (H : ℤ)
    (h : ∀ j, ∑ k, |∑ i, T i j * T i k| ≤ H) :
    OpBound (fun i j => (T i j : ℝ)) (H : ℝ) := by
  intro x
  let G : Fin n → Fin n → ℝ := fun j k => ∑ i, (T i j : ℝ) * T i k
  have hG : ∀ j k, G j k = G k j := fun j k => Finset.sum_congr rfl fun i _ => mul_comm _ _
  have h' : ∀ j, ∑ k, |G j k| ≤ (H : ℝ) := fun j => by
    have := h j; simp only [G]; exact_mod_cast this
  have e : energy ((fun i j => (T i j : ℝ)) *ᵥ x) = ∑ j, ∑ k, G j k * (x j * x k) := by
    have h0 : ∀ i, (∑ j, (T i j : ℝ) * x j) ^ 2
        = ∑ j, ∑ k, (T i j : ℝ) * T i k * (x j * x k) := fun i => by
      rw [sq, Finset.sum_mul_sum]
      exact Finset.sum_congr rfl fun j _ => Finset.sum_congr rfl fun k _ => by ring
    simp only [energy, Matrix.mulVec, dotProduct, G, h0, Finset.sum_mul]
    rw [Finset.sum_comm]
    exact Finset.sum_congr rfl fun j _ => Finset.sum_comm
  have h1 : ∀ j k, G j k * (x j * x k) ≤ |G j k| * x j ^ 2 / 2 + |G k j| * x k ^ 2 / 2 := by
    intro j k
    rw [hG k j]
    have h2 : |x j * x k| ≤ (x j ^ 2 + x k ^ 2) / 2 := by
      rw [abs_le]; constructor <;> nlinarith [sq_nonneg (x j + x k), sq_nonneg (x j - x k)]
    calc G j k * (x j * x k) ≤ |G j k * (x j * x k)| := le_abs_self _
      _ = |G j k| * |x j * x k| := abs_mul _ _
      _ ≤ |G j k| * ((x j ^ 2 + x k ^ 2) / 2) := mul_le_mul_of_nonneg_left h2 (abs_nonneg _)
      _ = _ := by ring
  rw [e]
  calc ∑ j, ∑ k, G j k * (x j * x k)
      ≤ ∑ j, ∑ k, (|G j k| * x j ^ 2 / 2 + |G k j| * x k ^ 2 / 2) :=
        Finset.sum_le_sum fun j _ => Finset.sum_le_sum fun k _ => h1 j k
    _ = ∑ j, (∑ k, |G j k|) * x j ^ 2 := by
        simp only [Finset.sum_add_distrib]
        rw [Finset.sum_comm (f := fun j k => |G k j| * x k ^ 2 / 2), ← Finset.sum_add_distrib]
        refine Finset.sum_congr rfl fun j _ => ?_
        rw [← Finset.sum_add_distrib, Finset.sum_mul]
        exact Finset.sum_congr rfl fun k _ => by ring
    _ ≤ ∑ j, (H : ℝ) * x j ^ 2 :=
        Finset.sum_le_sum fun j _ => mul_le_mul_of_nonneg_right (h' j) (sq_nonneg _)
    _ = H * energy x := by rw [energy, Finset.mul_sum]

/-- The integer checks that certify a norm above `9/7`. -/
def certified (A : Fin m → Fin n → Bool) (T : Fin m → Fin n → ℤ) (x : Fin n → ℤ) (H : ℤ) : Bool :=
  decide (∀ j, ∑ k, |∑ i, T i j * T i k| ≤ H) &&
    decide (81 * H * ∑ j, x j ^ 2 < 49 * ∑ i, (∑ j, if A i j then T i j * x j else 0) ^ 2) &&
    decide (0 < H * ∑ j, x j ^ 2)

lemma certified_sound {A : Fin m → Fin n → Bool} {T : Fin m → Fin n → ℤ} {x : Fin n → ℤ} {H : ℤ}
    (h : certified A T x H = true) {u : ℝ} (hu : SchurBound A u) : 81 / 49 < u := by
  simp only [certified, Bool.and_eq_true, decide_eq_true_eq] at h
  obtain ⟨⟨h1, h2⟩, h3⟩ := h
  have h4 := hu _ _ (opBound_of_rowSum T H h1) fun j => (x j : ℝ)
  have e1 : energy ((fun i j => if A i j then (T i j : ℝ) else 0) *ᵥ fun j => (x j : ℝ))
      = ((∑ i, (∑ j, if A i j then T i j * x j else 0) ^ 2 : ℤ) : ℝ) := by
    push_cast
    simp [energy, Matrix.mulVec, dotProduct, ite_mul]
  have e2 : energy (fun j => (x j : ℝ)) = ((∑ j, x j ^ 2 : ℤ) : ℝ) := by
    push_cast; rfl
  rw [e1, e2] at h4
  have h2' : (81 : ℝ) * H * ((∑ j, x j ^ 2 : ℤ) : ℝ)
      < 49 * ((∑ i, (∑ j, if A i j then T i j * x j else 0) ^ 2 : ℤ) : ℝ) := by exact_mod_cast h2
  have h3' : (0 : ℝ) < H * ((∑ j, x j ^ 2 : ℤ) : ℝ) := by exact_mod_cast h3
  by_contra hcon
  push Not at hcon
  nlinarith

end Cert

/-- The mask forced by two successive splits. -/
def splitMask (a b c d : Bool) : Fin 4 → Fin 4 → Bool :=
  ![![true, true, true, true], ![false, false, true, true], ![false, true, a, b],
    ![c, d, false, true]]

/-- The mask forced when every row has at most one exceptional column: below a row of ones, row
`i` takes the value `b i` at column `i` and the opposite value elsewhere. -/
def starMask (b : Fin 4 → Bool) : Option (Fin 4) → Fin 5 → Bool
  | none, _ => true
  | some i, k => if k = i.castSucc then b i else !b i

/-- The same mask with rows indexed by `Fin 5`. -/
def starMask' (a b c d : Bool) : Fin 5 → Fin 5 → Bool :=
  ![![true, true, true, true, true], ![a, !a, !a, !a, !a], ![!b, b, !b, !b, !b],
    ![!c, !c, c, !c, !c], ![!d, !d, !d, d, !d]]

/-- Test matrices. -/
def splitT : Bool → Bool → Bool → Bool → Fin 4 → Fin 4 → ℤ
  | false, false, false, false => ![![622, 525, 392, 429], ![-515, -258, 699, 424], ![-581, 806, -99, -53], ![-100, -92, -590, 796]]
  | false, false, false, true => ![![681, 464, 475, 310], ![-482, -295, 638, 523], ![-495, 706, 291, -414], ![-242, 447, -532, 678]]
  | false, false, true, false => ![![571, 544, 571, 228], ![-524, -230, 476, 668], ![-415, 774, -415, 236], ![476, -230, -524, 668]]
  | false, false, true, true => ![![554, 428, 705, 112], ![-503, -227, 418, 722], ![-581, 800, -5, -150], ![320, 354, -573, 666]]
  | false, true, false, false => ![![667, 471, 471, 333], ![-471, -333, 667, 471], ![-471, 667, -333, 471], ![333, -471, -471, 667]]
  | false, true, false, true => ![![546, 567, 567, 244], ![-289, -500, 500, 646], ![313, 55, -652, 688], ![-722, 652, -55, 225]]
  | false, true, true, false => ![![566, 566, 566, 200], ![-400, -400, 600, 566], ![-400, 600, -400, 566], ![600, -400, -400, 566]]
  | false, true, true, true => ![![438, 554, 699, 115], ![-217, -524, 436, 699], ![-586, 646, -217, 438], ![646, 34, -524, 554]]
  | true, false, false, false => ![![681, 475, 310, 464], ![-242, -532, 678, 447], ![-482, 638, 523, -295], ![-495, 291, -414, 706]]
  | true, false, false, true => ![![775, 365, 365, 365], ![-365, -408, 592, 592], ![-365, 592, 592, -408], ![-365, 592, -408, 592]]
  | true, false, true, false => ![![744, 336, 526, 237], ![-408, -408, 577, 577], ![-526, 815, 240, -36], ![51, 237, -576, 780]]
  | true, false, true, true => ![![794, 193, 544, 193], ![-430, -305, 489, 695], ![-430, 695, 489, -305], ![24, 622, -476, 622]]
  | true, true, false, false => ![![790, 389, 311, 358], ![-142, -609, 676, 389], ![-594, 676, 305, 311], ![-54, -142, -594, 790]]
  | true, true, false, true => ![![794, 384, 384, 272], ![-149, -587, 413, 680], ![-570, 581, 581, 24], ![-149, 413, -587, 680]]
  | true, true, true, false => ![![699, 438, 554, 115], ![-217, -586, 646, 438], ![-524, 646, 34, 554], ![436, -217, -524, 699]]
  | true, true, true, true => ![![705, 291, 647, 17], ![-111, -595, 370, 705], ![-595, 667, 340, 291], ![370, 340, -574, 647]]

/-- Test vectors. -/
def splitX : Bool → Bool → Bool → Bool → Fin 4 → ℤ
  | false, false, false, false => ![35, 49, 48, 64]
  | false, false, false, true => ![35, 56, 46, 59]
  | false, false, true, false => ![47, 44, 47, 60]
  | false, false, true, true => ![39, 54, 48, 56]
  | false, true, false, false => ![33, 47, 47, 67]
  | false, true, false, true => ![29, 50, 50, 65]
  | false, true, true, false => ![45, 45, 45, 63]
  | false, true, true, true => ![42, 47, 47, 62]
  | true, false, false, false => ![35, 46, 59, 56]
  | true, false, false, true => ![34, 54, 54, 54]
  | true, false, true, false => ![41, 41, 58, 58]
  | true, false, true, true => ![33, 54, 56, 54]
  | true, true, false, false => ![39, 44, 49, 65]
  | true, true, false, true => ![37, 51, 51, 59]
  | true, true, true, false => ![47, 42, 47, 62]
  | true, true, true, true => ![43, 48, 51, 57]

/-- Row-sum bounds. -/
def splitH : Bool → Bool → Bool → Bool → ℤ
  | false, false, false, false => 1000839
  | false, false, false, true => 1001601
  | false, false, true, false => 1002304
  | false, false, true, true => 1001100
  | false, true, false, false => 1000000
  | false, true, false, true => 1002735
  | false, true, true, false => 1001068
  | false, true, true, true => 1001762
  | true, false, false, false => 1001601
  | true, false, false, true => 1002216
  | true, false, true, false => 1000581
  | true, false, true, true => 1001780
  | true, true, false, false => 1001014
  | true, true, false, true => 1000786
  | true, true, true, false => 1001762
  | true, true, true, true => 1001812

/-- Test matrices. -/
def starT : Bool → Bool → Bool → Bool → Fin 5 → Fin 5 → ℤ
  | false, false, false, false => ![![332, 332, 332, 332, -747], ![-563, 437, 437, 437, 332], ![437, -563, 437, 437, 332], ![437, 437, -563, 437, 332], ![437, 437, 437, -563, 332]]
  | false, false, false, true => ![![534, 534, 534, 101, -368], ![-585, 415, 415, 335, 449], ![415, -585, 415, 335, 449], ![415, 415, -585, 335, 449], ![-168, -168, -168, 808, -511]]
  | false, false, true, false => ![![534, 534, 101, 534, -368], ![-585, 415, 335, 415, 449], ![415, -585, 335, 415, 449], ![-168, -168, 808, -168, -511], ![415, 415, 335, -585, 449]]
  | false, false, true, true => ![![671, 671, 221, 221, -40], ![-601, 399, 351, 351, 482], ![399, -601, 351, 351, 482], ![-121, -121, 819, -181, -517], ![-121, -121, -181, 819, -517]]
  | false, true, false, false => ![![534, 101, 534, 534, -368], ![-585, 335, 415, 415, 449], ![-168, 808, -168, -168, -511], ![415, 335, -585, 415, 449], ![415, 335, 415, -585, 449]]
  | false, true, false, true => ![![671, 221, 671, 221, -40], ![-601, 351, 399, 351, 482], ![-121, 819, -121, -181, -517], ![399, 351, -601, 351, 482], ![-121, -181, -121, 819, -517]]
  | false, true, true, false => ![![671, 221, 221, 671, -40], ![-601, 351, 351, 399, 482], ![-121, 819, -181, -121, -517], ![-121, -181, 819, -121, -517], ![399, 351, 351, -601, 482]]
  | false, true, true, true => ![![778, 338, 338, 338, 228], ![-614, 364, 364, 364, 476], ![-78, 837, -163, -163, -491], ![-78, -163, 837, -163, -491], ![-78, -163, -163, 837, -491]]
  | true, false, false, false => ![![101, 534, 534, 534, -368], ![808, -168, -168, -168, -511], ![335, -585, 415, 415, 449], ![335, 415, -585, 415, 449], ![335, 415, 415, -585, 449]]
  | true, false, false, true => ![![221, 671, 671, 221, -40], ![819, -121, -121, -181, -517], ![351, -601, 399, 351, 482], ![351, 399, -601, 351, 482], ![-181, -121, -121, 819, -517]]
  | true, false, true, false => ![![221, 671, 221, 671, -40], ![819, -121, -181, -121, -517], ![351, -601, 351, 399, 482], ![-181, -121, 819, -121, -517], ![351, 399, 351, -601, 482]]
  | true, false, true, true => ![![338, 778, 338, 338, 228], ![837, -78, -163, -163, -491], ![364, -614, 364, 364, 476], ![-163, -78, 837, -163, -491], ![-163, -78, -163, 837, -491]]
  | true, true, false, false => ![![221, 221, 671, 671, -40], ![819, -181, -121, -121, -517], ![-181, 819, -121, -121, -517], ![351, 351, -601, 399, 482], ![351, 351, 399, -601, 482]]
  | true, true, false, true => ![![338, 338, 778, 338, 228], ![837, -163, -78, -163, -491], ![-163, 837, -78, -163, -491], ![364, 364, -614, 364, 476], ![-163, -163, -78, 837, -491]]
  | true, true, true, false => ![![338, 338, 338, 778, 228], ![837, -163, -163, -78, -491], ![-163, 837, -163, -78, -491], ![-163, -163, 837, -78, -491], ![364, 364, 364, -614, 476]]
  | true, true, true, true => ![![0, 0, 0, 0, 0], ![0, 0, 0, 0, 0], ![0, 0, 0, 0, 0], ![0, 0, 0, 0, 0], ![0, 0, 0, 0, 0]]

/-- Test vectors. -/
def starX : Bool → Bool → Bool → Bool → Fin 5 → ℤ
  | false, false, false, false => ![48, 48, 48, 48, 28]
  | false, false, false, true => ![44, 44, 44, 54, 34]
  | false, false, true, false => ![44, 44, 54, 44, 34]
  | false, false, true, true => ![41, 41, 52, 52, 33]
  | false, true, false, false => ![44, 54, 44, 44, 34]
  | false, true, false, true => ![41, 52, 41, 52, 33]
  | false, true, true, false => ![41, 52, 52, 41, 33]
  | false, true, true, true => ![38, 51, 51, 51, 30]
  | true, false, false, false => ![54, 44, 44, 44, 34]
  | true, false, false, true => ![52, 41, 41, 52, 33]
  | true, false, true, false => ![52, 41, 52, 41, 33]
  | true, false, true, true => ![51, 38, 51, 51, 30]
  | true, true, false, false => ![52, 52, 41, 41, 33]
  | true, true, false, true => ![51, 51, 38, 51, 30]
  | true, true, true, false => ![51, 51, 51, 38, 30]
  | true, true, true, true => ![0, 0, 0, 0, 0]

/-- Row-sum bounds. -/
def starH : Bool → Bool → Bool → Bool → ℤ
  | false, false, false, false => 1000732
  | false, false, false, true => 1004514
  | false, false, true, false => 1004514
  | false, false, true, true => 1003290
  | false, true, false, false => 1004514
  | false, true, false, true => 1003290
  | false, true, true, false => 1003290
  | false, true, true, true => 1003536
  | true, false, false, false => 1004514
  | true, false, false, true => 1003290
  | true, false, true, false => 1003290
  | true, false, true, true => 1003536
  | true, true, false, false => 1003290
  | true, true, false, true => 1003536
  | true, true, true, false => 1003536
  | true, true, true, true => 0


theorem split_certified : ∀ a b c d : Bool,
    certified (splitMask a b c d) (splitT a b c d) (splitX a b c d) (splitH a b c d) = true := by
  decide +kernel

theorem star_certified : ∀ a b c d : Bool, (a && b && c && d) = false →
    certified (starMask' a b c d) (starT a b c d) (starX a b c d) (starH a b c d) = true := by
  decide +kernel

/-! ### The extremal mask -/

/-- A row of five ones above four rows with a single one each. -/
abbrev fiveStar : Fin 5 → Fin 5 → Bool := starMask' true true true true

/-- The extremal contraction. -/
noncomputable def fiveT : Matrix (Fin 5) (Fin 5) ℝ :=
  !![√10/7, √10/7, √10/7, √10/7, 3/7;
     6/7, -1/7, -1/7, -1/7, -√10/7;
     -1/7, 6/7, -1/7, -1/7, -√10/7;
     -1/7, -1/7, 6/7, -1/7, -√10/7;
     -1/7, -1/7, -1/7, 6/7, -√10/7]

theorem fiveStar_lower {u : ℝ} (hu : SchurBound fiveStar u) : 81 / 49 ≤ u := by
  have h10 : √10 ^ 2 = (10 : ℝ) := Real.sq_sqrt (by norm_num)
  have hT : OpBound fiveT 1 := by
    intro x
    have : energy (fiveT *ᵥ x) = energy x := by
      simp only [energy, fiveT, Matrix.mulVec, dotProduct, Fin.sum_univ_five]
      simp
      ring_nf
      rw [h10]
      ring
    rw [this, one_mul]
  have h := hu _ _ hT ![6, 6, 6, 6, √10]
  have e1 : energy ![6, 6, 6, 6, √10] = (154 : ℝ) := by
    simp only [energy, Fin.sum_univ_five]; simp; norm_num
  have e2 : energy ((fun i j => if fiveStar i j then fiveT i j else 0) *ᵥ ![6, 6, 6, 6, √10])
      = (12474 / 49 : ℝ) := by
    simp only [energy, fiveT, Matrix.mulVec, dotProduct, Fin.sum_univ_five]
    simp [starMask']
    ring_nf
    rw [h10]
    norm_num
  rw [e1, e2] at h
  linarith

/-! ### The combinatorial reduction -/

/-- The finite mask obtained from chosen rows and columns, possibly repeated. -/
lemma RectBound.pull {X Y : Type*} {A : X → Y → Bool} {u : ℝ} (h : RectBound A u) {m n : ℕ}
    (r : Fin m → X) (c : Fin n → Y) : SchurBound (fun i j => A (r i) (c j)) u := by
  have h1 : RectBound (fun i j => A (r i) (c j)) u := h.reindex r c
  exact (rectBound_iff_schurBound (fun i j => A (r i) (c j)) u).mp h1

set_option synthInstance.maxHeartbeats 400000 in
set_option synthInstance.maxSize 1000 in
/-- A row that separates two columns and does not split the five columns into two parts of size at
least two has a single exceptional column, which is one of the two. -/
lemma exception : ∀ (f : Fin 5 → Bool) (i j : Fin 5), f i ≠ f j →
    (¬ ∃ a b c d, a ≠ b ∧ c ≠ d ∧ f a = false ∧ f b = false ∧ f c = true ∧ f d = true) →
    (∀ k, k ≠ i → f k = !f i) ∨ ∀ k, k ≠ j → f k = !f j := by
  decide +kernel

/-- **Degree at most four below `9/7`.** If the columns of a mask are distinct and every finite
restriction has squared norm at most `u < 81/49`, every row has at most four ones. -/
theorem row_degree_le_four {X Y : Type*} {A : X → Y → Bool} {u : ℝ} (hu : u < 81 / 49)
    (hA : RectBound A u) (hsep : ∀ x y : Y, x ≠ y → ∃ r, A r x ≠ A r y) (root : X) (s : Finset Y)
    (hs : ∀ y ∈ s, A root y = true) : s.card ≤ 4 := by
  classical
  by_contra hcard
  obtain ⟨t, hts, ht⟩ := Finset.exists_subset_card_eq (show 5 ≤ s.card by omega)
  let e := (Fintype.equivFinOfCardEq (by simpa using ht : Fintype.card t = 5)).symm
  let c : Fin 5 → Y := fun k => (e k).1
  have hc : Function.Injective c := Subtype.val_injective.comp e.injective
  have hroot : ∀ k, A root (c k) = true := fun k => hs _ (hts (e k).2)
  by_cases hsplit : ∃ r, ∃ a b a' b' : Fin 5, a ≠ b ∧ a' ≠ b' ∧ A r (c a) = false ∧
      A r (c b) = false ∧ A r (c a') = true ∧ A r (c b') = true
  · obtain ⟨r, a, b, a', b', hab, hab', h1, h2, h3, h4⟩ := hsplit
    -- order the two pairs so that the separating rows read `0, 1`
    obtain ⟨r2, p, q, hp, hq, hp0, hq0⟩ : ∃ r2, ∃ p q, A r2 p = false ∧ A r2 q = true ∧
        (A r p = false ∧ A root p = true) ∧ (A r q = false ∧ A root q = true) := by
      obtain ⟨r2, hr2⟩ := hsep _ _ (hc.ne hab)
      rcases h : A r2 (c a) with _ | _
      · exact ⟨r2, c a, c b, h, by rw [h] at hr2; simpa using hr2.symm, ⟨h1, hroot _⟩, h2, hroot _⟩
      · exact ⟨r2, c b, c a, by rw [h] at hr2; simpa using hr2.symm, h, ⟨h2, hroot _⟩, h1, hroot _⟩
    obtain ⟨r3, p', q', hp', hq', hp1, hq1⟩ : ∃ r3, ∃ p q, A r3 p = false ∧ A r3 q = true ∧
        (A r p = true ∧ A root p = true) ∧ (A r q = true ∧ A root q = true) := by
      obtain ⟨r2, hr2⟩ := hsep _ _ (hc.ne hab')
      rcases h : A r2 (c a') with _ | _
      · exact ⟨r2, c a', c b', h, by rw [h] at hr2; simpa using hr2.symm, ⟨h3, hroot _⟩, h4, hroot _⟩
      · exact ⟨r2, c b', c a', by rw [h] at hr2; simpa using hr2.symm, h, ⟨h4, hroot _⟩, h3, hroot _⟩
    have hB : SchurBound (splitMask (A r2 p') (A r2 q') (A r3 p) (A r3 q)) u := by
      have h := hA.pull ![root, r, r2, r3] ![p, q, p', q']
      refine (congrArg (fun B => SchurBound B u) ?_).mpr h
      funext i j
      fin_cases i <;> fin_cases j <;>
        simp [splitMask, hp, hq, hp', hq', hp0.1, hp0.2, hq0.1, hq0.2, hp1.1, hp1.2, hq1.1, hq1.2]
    linarith [certified_sound (split_certified _ _ _ _) hB]
  · -- every row has at most one exceptional column
    push Not at hsplit
    have hexc : ∀ i j : Fin 5, i ≠ j → (∃ r, ∀ k, k ≠ i → A r (c k) = !A r (c i)) ∨
        ∃ r, ∀ k, k ≠ j → A r (c k) = !A r (c j) := by
      intro i j hij
      obtain ⟨r, hr⟩ := hsep _ _ (hc.ne hij)
      refine (exception (fun k => A r (c k)) i j hr ?_).imp (fun h => ⟨r, h⟩) fun h => ⟨r, h⟩
      rintro ⟨a, b, a', b', hab, hab', h1, h2, h3, h4⟩
      exact hsplit r a b a' b' hab hab' h1 h2 h3 h4
    obtain ⟨m, hm⟩ : ∃ m : Fin 5, ∀ k, k ≠ m → ∃ r, ∀ l, l ≠ k → A r (c l) = !A r (c k) := by
      by_cases hall : ∀ k : Fin 5, ∃ r, ∀ l, l ≠ k → A r (c l) = !A r (c k)
      · exact ⟨4, fun k _ => hall k⟩
      · push Not at hall
        obtain ⟨m, hm⟩ := hall
        refine ⟨m, fun k hk => ?_⟩
        rcases hexc k m hk with h | ⟨r, hr⟩
        · exact h
        · obtain ⟨l, hl, hne⟩ := hm r
          exact absurd (hr l hl) hne
    let σ : Equiv.Perm (Fin 5) := Equiv.swap m 4
    have hσ : ∀ i : Fin 4, σ i.castSucc ≠ m := by
      intro i h
      have h4 : σ 4 = m := Equiv.swap_apply_right _ _
      have := σ.injective (h.trans h4.symm)
      exact absurd (congrArg Fin.val this) (by have := i.2; simp; omega)
    choose r hr using fun i : Fin 4 => hm _ (hσ i)
    have key : ∀ (i : Fin 4) (k : Fin 5), A (r i) (c (σ k)) =
        if k = i.castSucc then A (r i) (c (σ i.castSucc)) else !A (r i) (c (σ i.castSucc)) := by
      intro i k
      split_ifs with h
      · rw [h]
      · exact hr i _ (σ.injective.ne h)
    obtain ⟨g, hg⟩ : ∃ g : Fin 5 → Y, ∀ k, g k = c (σ k) := ⟨_, fun _ => rfl⟩
    have hgroot : ∀ k, A root (g k) = true := fun k => by rw [hg]; exact hroot _
    simp only [← hg] at key
    clear_value σ
    have hB : SchurBound (starMask' (A (r 0) (g 0)) (A (r 1) (g 1)) (A (r 2) (g 2))
        (A (r 3) (g 3))) u := by
      have h := hA.pull ![root, r 0, r 1, r 2, r 3] g
      refine (congrArg (fun B => SchurBound B u) ?_).mpr h
      funext i j
      fin_cases i
      · change _ = A root (g j)
        rw [hgroot]; fin_cases j <;> rfl
      · change _ = A (r 0) (g j)
        rw [key 0 j]; fin_cases j <;> rfl
      · change _ = A (r 1) (g j)
        rw [key 1 j]; fin_cases j <;> rfl
      · change _ = A (r 2) (g j)
        rw [key 2 j]; fin_cases j <;> rfl
      · change _ = A (r 3) (g j)
        rw [key 3 j]; fin_cases j <;> rfl
    by_cases hb : (A (r 0) (g (0)) && A (r 1) (g (1)) && A (r 2) (g (2)) &&
        A (r 3) (g 3)) = false
    · linarith [certified_sound (star_certified _ _ _ _ hb) hB]
    · simp only [Bool.not_eq_false, Bool.and_eq_true] at hb
      rw [hb.1.1.1, hb.1.1.2, hb.1.2, hb.2] at hB
      linarith [fiveStar_lower hB]

/-! ### Sharpness -/

set_option maxHeartbeats 2000000 in
set_option linter.unusedTactic false in
/-- The mask `fiveStar` has squared norm at most `81/49`. -/
theorem fiveStar_upper : SchurBound fiveStar (81 / 49) := by
  have h2 : √2 ^ 2 = (2 : ℝ) := Real.sq_sqrt (by norm_num)
  have h42 : √42 ^ 2 = (42 : ℝ) := Real.sq_sqrt (by norm_num)
  let z : Fin 5 → Fin 6 → ℝ := ![![0, 0, 0, 0, 7/9, 4*√2/9],
    ![√42/6*(3/4), -(√42/6*(1/4)), -(√42/6*(1/4)), -(√42/6*(1/4)), 0, √2/4],
    ![-(√42/6*(1/4)), √42/6*(3/4), -(√42/6*(1/4)), -(√42/6*(1/4)), 0, √2/4],
    ![-(√42/6*(1/4)), -(√42/6*(1/4)), √42/6*(3/4), -(√42/6*(1/4)), 0, √2/4],
    ![-(√42/6*(1/4)), -(√42/6*(1/4)), -(√42/6*(1/4)), √42/6*(3/4), 0, √2/4]]
  let w : Fin 5 → Fin 6 → ℝ := ![
    ![√42/7*(3/4), -(√42/7*(1/4)), -(√42/7*(1/4)), -(√42/7*(1/4)), 5/7, √2/2],
    ![-(√42/7*(1/4)), √42/7*(3/4), -(√42/7*(1/4)), -(√42/7*(1/4)), 5/7, √2/2],
    ![-(√42/7*(1/4)), -(√42/7*(1/4)), √42/7*(3/4), -(√42/7*(1/4)), 5/7, √2/2],
    ![-(√42/7*(1/4)), -(√42/7*(1/4)), -(√42/7*(1/4)), √42/7*(3/4), 5/7, √2/2],
    ![0, 0, 0, 0, 9/7, 0]]
  have := SchurBound.of_factorization (A := fiveStar) z w (p := 1) (q := 81/49) zero_le_one
    (fun i => ?_) (fun j => ?_) (fun i j => ?_)
  · simpa using this
  · fin_cases i <;> simp [z, Fin.sum_univ_succ] <;> ring_nf <;> (try simp only [h2, h42]) <;> norm_num
  · fin_cases j <;> simp [w, Fin.sum_univ_succ] <;> ring_nf <;> (try simp only [h2, h42]) <;> norm_num
  · fin_cases i <;> fin_cases j <;> simp [z, w, starMask', Fin.sum_univ_succ] <;> ring_nf <;>
      (try simp only [h2, h42]) <;> norm_num

/-- **The extremal mask has norm exactly `9/7`**, and its first row has five ones. -/
theorem rnorm_fiveStar : rnorm fiveStar = 9 / 7 := by
  apply le_antisymm
  · exact rnorm_le_of_schurBound (by norm_num) (by norm_num; exact fiveStar_upper)
  · have hb : Bdd fiveStar := bdd_of_fintype _
    have h : RectBound fiveStar (rnorm fiveStar ^ 2) := rectBound_rnorm hb
    have h1 := fiveStar_lower ((rectBound_iff_schurBound _ _).mp h)
    by_contra hlt
    push Not at hlt
    nlinarith [rnorm_nonneg fiveStar]

/-- The fan `F_4`: a row of four ones above the identity. -/
def fanFour : Fin 5 → Fin 4 → Bool :=
  ![![true, true, true, true], ![true, false, false, false], ![false, true, false, false],
    ![false, false, true, false], ![false, false, false, true]]

set_option maxHeartbeats 2000000 in
set_option linter.unusedTactic false in
/-- `F_4` has squared norm at most `8/5 < (4/π)²`, so degree four does occur below `4/π`. -/
theorem fanFour_upper : SchurBound fanFour (8 / 5) := by
  have h5 : √5 ^ 2 = (5 : ℝ) := Real.sq_sqrt (by norm_num)
  let z : Fin 5 → Fin 5 → ℝ := ![![0, 0, 0, 0, 1],
    ![√5/2*(3/4), -(√5/2*(1/4)), -(√5/2*(1/4)), -(√5/2*(1/4)), 1/4],
    ![-(√5/2*(1/4)), √5/2*(3/4), -(√5/2*(1/4)), -(√5/2*(1/4)), 1/4],
    ![-(√5/2*(1/4)), -(√5/2*(1/4)), √5/2*(3/4), -(√5/2*(1/4)), 1/4],
    ![-(√5/2*(1/4)), -(√5/2*(1/4)), -(√5/2*(1/4)), √5/2*(3/4), 1/4]]
  let w : Fin 4 → Fin 5 → ℝ := ![
    ![2*√5/5*(3/4), -(2*√5/5*(1/4)), -(2*√5/5*(1/4)), -(2*√5/5*(1/4)), 1],
    ![-(2*√5/5*(1/4)), 2*√5/5*(3/4), -(2*√5/5*(1/4)), -(2*√5/5*(1/4)), 1],
    ![-(2*√5/5*(1/4)), -(2*√5/5*(1/4)), 2*√5/5*(3/4), -(2*√5/5*(1/4)), 1],
    ![-(2*√5/5*(1/4)), -(2*√5/5*(1/4)), -(2*√5/5*(1/4)), 2*√5/5*(3/4), 1]]
  have := SchurBound.of_factorization (A := fanFour) z w (p := 1) (q := 8/5) zero_le_one
    (fun i => ?_) (fun j => ?_) (fun i j => ?_)
  · simpa using this
  · fin_cases i <;> simp [z, Fin.sum_univ_succ] <;> ring_nf <;> (try simp only [h5]) <;> norm_num
  · fin_cases j <;> simp [w, Fin.sum_univ_succ] <;> ring_nf <;> simp only [h5] <;> norm_num
  · fin_cases i <;> fin_cases j <;> simp [z, w, fanFour, Fin.sum_univ_succ] <;> ring_nf <;>
      (try simp only [h5]) <;> norm_num

theorem rnorm_fanFour_lt : rnorm fanFour < 4 / Real.pi := by
  have h : rnorm fanFour ≤ √(8/5) :=
    rnorm_le_of_schurBound (Real.sqrt_nonneg _)
      (by rw [Real.sq_sqrt (by norm_num)]; exact fanFour_upper)
  refine lt_of_le_of_lt h ?_
  rw [Real.sqrt_lt' (by have := Real.pi_pos; positivity), div_pow, lt_div_iff₀ (by have := Real.pi_pos; positivity)]
  nlinarith [Real.pi_lt_d4, Real.pi_pos]

/-- **Degree four, in terms of the norm.** A bounded mask with distinct columns and norm less than
`9/7` has at most four ones in each row. -/
theorem row_degree_le_four' {X Y : Type} {A : X → Y → Bool} (hb : Bdd A) (h : rnorm A < 9 / 7)
    (hsep : ∀ x y : Y, x ≠ y → ∃ r, A r x ≠ A r y) (root : X) (s : Finset Y)
    (hs : ∀ y ∈ s, A root y = true) : s.card ≤ 4 := by
  have h1 : RectBound A (rnorm A ^ 2) := rectBound_rnorm hb
  exact row_degree_le_four (by nlinarith [rnorm_nonneg A]) h1 hsep root s hs

end SchurIdempotents
