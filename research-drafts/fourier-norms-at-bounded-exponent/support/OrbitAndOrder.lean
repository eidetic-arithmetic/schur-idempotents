import Mathlib.GroupTheory.GroupAction.Basic
import Mathlib.Order.Filter.AtTopBot.Tendsto
import Mathlib.LinearAlgebra.Matrix.PosDef
import Mathlib.Order.RelClasses

open Filter
namespace FourierOrder

/-- A subgroup whose base orbit contains every neighbour of the base is
transitive on a connected invariant graph. No local finiteness is needed. -/
theorem orbit_from_neighbours {G V : Type*} [Group G] [MulAction G V]
    (U : Subgroup G) (o : V) (edge : V → V → Prop)
    (invariant : ∀ g : G, ∀ x y, edge x y → edge (g • x) (g • y))
    (connected : ∀ v, Relation.ReflTransGen edge o v)
    (neighbours : ∀ v, edge o v → ∃ g : U, (g : G) • o = v) :
    ∀ v, ∃ g : U, (g : G) • o = v := by
  intro v
  induction connected v with
  | refl => exact ⟨1, one_smul G o⟩
  | @tail x y _ step ih =>
    obtain ⟨g,hg⟩ := ih
    have back : edge o ((g : G)⁻¹ • y) := by
      have h := invariant (g : G)⁻¹ x y step
      rwa [← hg, inv_smul_smul] at h
    obtain ⟨j,hj⟩ := neighbours _ back
    refine ⟨g*j, ?_⟩
    change ((g : G) * (j : G)) • o = y
    rw [mul_smul, hj, smul_inv_smul]

/-- A decreasing sequence cannot have an increasing-index subsequence that
is bounded above by its own limit. -/
theorem no_descent (a : ℕ → ℝ) (φ : ℕ → ℕ) (t : ℝ)
    (hφ : StrictMono φ) (converges : Tendsto (a ∘ φ) atTop (nhds t))
    (envelope : ∀ n, a (φ n) ≤ t) : ¬ StrictAnti a := by
  intro ha
  have hle : ∀ᶠ n in atTop, (a ∘ φ) n ≤ a (φ 1) := by
    filter_upwards [eventually_ge_atTop (1 : ℕ)] with n hn
    exact ha.antitone (hφ.monotone hn)
  have ht : t ≤ a (φ 1) := le_of_tendsto converges hle
  have hh : a (φ 1) < a (φ 0) := ha (hφ (by decide : 0 < 1))
  exact (not_lt_of_ge (le_trans (envelope 0) ht)) hh

#print axioms orbit_from_neighbours
#print axioms no_descent
end FourierOrder
