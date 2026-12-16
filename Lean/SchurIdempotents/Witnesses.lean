import Mathlib
namespace SchurIdempotents
open Finset Matrix
open scoped Matrix BigOperators

def energy {J : Type*} [Fintype J] (x : J → ℝ) := ∑ j, x j ^ 2

/-- The squared Euclidean operator-norm upper bound, expressed on vectors. -/
def OpBound {I J : Type*} [Fintype I] [Fintype J] (T : Matrix I J ℝ) (K : ℝ) :=
  ∀ x, energy (T *ᵥ x) ≤ K*energy x

/-- A squared real Schur norm upper bound. -/
def SchurBound {I J : Type*} [Fintype I] [Fintype J] (A : I → J → Bool) (u : ℝ) :=
  ∀ T : Matrix I J ℝ, ∀ K : ℝ, OpBound T K → OpBound (fun i j => if A i j then T i j else 0) (u*K)

variable {k : ℕ}

private lemma centered (x : Fin k → ℝ) (a b : ℝ) :
    ∑ j, (a*x j-b)^2 = a^2*energy x - 2*a*b*(∑ j,x j) + (k : ℝ)*b^2 := by
  simp_rw [show ∀ j, (a*x j-b)^2=a^2*x j^2-2*a*b*x j+b^2 from fun j => by ring,
    Finset.sum_add_distrib,Finset.sum_sub_distrib,←Finset.mul_sum]
  simp [energy]

private def diff (a d : ℝ) : Matrix (Fin k) (Fin k) ℝ :=
  fun i j => (if i=j then a else 0)-d
private lemma diff_apply (a d : ℝ) (x : Fin k → ℝ) (i : Fin k) :
    (diff a d *ᵥ x) i=a*x i-d*(∑ j,x j) := by
  simp [diff,Matrix.mulVec,dotProduct,sub_mul,ite_mul,Finset.sum_sub_distrib,Finset.mul_sum]

def fan (k : ℕ) : Option (Fin k) → Fin k → Bool
  | none,_ => true
  | some i,j => decide (i=j)
def coMatching (k : ℕ) (i j : Fin k) := decide (i≠j)

theorem fan_lower (hk : 0<k) {u : ℝ} (h : SchurBound (fan k) u) :
    (k : ℝ)^2 + (k-1 : ℝ)^2 ≤ u*(k : ℝ)^2 := by
  let a := (k : ℝ)
  let T : Matrix (Option (Fin k)) (Fin k) ℝ := fun i j => match i with
    | none => Real.sqrt a
    | some t => diff a 1 t j
  have ha : 0<a := by dsimp [a]; exact_mod_cast hk
  have hT : OpBound T (a^2) := by
    intro x
    have h0 : (T *ᵥ x) none=Real.sqrt a*(∑ j,x j) := by
      simp [T,Matrix.mulVec,dotProduct,Finset.mul_sum]
    have hs (i : Fin k) : (T *ᵥ x) (some i)=a*x i-(∑ j,x j) := by
      rw [show (T *ᵥ x) (some i) = (diff a 1 *ᵥ x) i by simp only [T, Matrix.mulVec, dotProduct]]; rw [diff_apply, one_mul]
    rw [energy,Fintype.sum_option,h0]
    simp_rw [hs]
    rw [centered,mul_pow,Real.sq_sqrt ha.le]
    dsimp only [a]; linarith
  let X := fun (_ : Fin k) => (1 : ℝ)
  have hb := h T (a^2) hT X
  let B : Matrix (Option (Fin k)) (Fin k) ℝ := fun i j => if fan k i j then T i j else 0
  change energy (B *ᵥ X) ≤ _ at hb
  have e0 : (B *ᵥ X) none=a*Real.sqrt a := by simp [B,fan,T,X,a,Matrix.mulVec,dotProduct]
  have es (i : Fin k) : (B *ᵥ X) (some i)=a-1 := by
    simp [B,fan,T,diff,X,Matrix.mulVec,dotProduct]
  have ex : energy X=a := by simp [X,energy,a]
  rw [energy,Fintype.sum_option,e0,ex] at hb
  simp_rw [es,mul_pow,Real.sq_sqrt ha.le] at hb
  simp only [Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul] at hb
  apply (le_of_mul_le_mul_right (a := a) _ ha : _)
  dsimp only [a] at *
  nlinarith only [hb]

theorem coMatching_lower (hk : 0<k) {u : ℝ} (h : SchurBound (coMatching k) u) :
    4*(k-1 : ℝ)^2 ≤ u*(k : ℝ)^2 := by
  let a := (k : ℝ)
  have ha : 0<a := by dsimp [a]; exact_mod_cast hk
  have hT : OpBound (diff (k := k) a 2) (a^2) := by
    intro x
    unfold energy at *
    simp_rw [diff_apply]
    rw [centered]
    dsimp [energy,a]
    linarith
  let X := fun (_ : Fin k) => (1 : ℝ)
  let B : Matrix (Fin k) (Fin k) ℝ := fun i j => if coMatching k i j then diff a 2 i j else 0
  have he (i : Fin k) : (B *ᵥ X) i= -2*(a-1) := by
    have eq : B = diff (k := k) 2 2 := by ext s t; by_cases h : s=t <;> simp [B,coMatching,diff,h]
    rw [eq,diff_apply]
    simp [X,a]; ring
  have hb := h (diff a 2) (a^2) hT X
  change energy (B *ᵥ X) ≤ _ at hb
  have ex : energy X=a := by simp [energy,X,a]
  rw [energy,ex] at hb
  simp_rw [he] at hb
  simp only [Finset.sum_const,Finset.card_univ,Fintype.card_fin,nsmul_eq_mul] at hb
  apply (le_of_mul_le_mul_right (a := a) _ ha : _)
  dsimp only [a] at *
  nlinarith only [hb]
end SchurIdempotents
