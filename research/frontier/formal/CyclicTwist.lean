import CyclicCascade
import CyclicIslands
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Inverse
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
The twist map and the exact coordinates used by the two interval
calculations. The cascade theorem assumes only the three enclosure
tests, positivity of the scale, and a positive return time.
-/

open Set Function Metric Filter Topology Dynamics
noncomputable section
namespace Cyclic.Twist

def update (r a B : ℝ) (p : Coord) : Coord :=
  let α := a+B*p.2.2
  let l := 1-r+r*p.1
  let m := r*p.2.1
  (r*p.2.2,Real.cos α*l-Real.sin α*m,Real.sin α*l+Real.cos α*m)

theorem continuous (r a B : ℝ) : Continuous (update r a B) := by
  unfold update
  fun_prop

def cascade (B : ℝ) := update (1/4) (-Real.arcsin (1/4)) B

/-- The order on the input side is x,y,z. Chart coordinates on the
output side are w,t₁,t₂, with the transverse scale equal to h². -/
def coordinates (p : Coord) (u v h : ℝ) (hh : 0 < h) : Coord ≃ₜ Coord where
  toFun x := ((x.2.2-p.2.2)/h,(x.1-p.1-u*(x.2.2-p.2.2))/h^2,
    (x.2.1-p.2.1-v*(x.2.2-p.2.2))/h^2)
  invFun y := (p.1+h*y.1*u+h^2*y.2.1,p.2.1+h*y.1*v+h^2*y.2.2,p.2.2+h*y.1)
  left_inv := by
    intro x
    ext <;> dsimp only <;> field_simp <;> ring
  right_inv := by
    intro y
    ext <;> dsimp only <;> field_simp <;> ring
  continuous_toFun := by fun_prop
  continuous_invFun := by fun_prop

/-- The polynomial correction in the island chart comes after the
inverse local frame. Both zero and nonzero corrections are allowed. -/
def shear (f g : ℝ → ℝ) (hf : Continuous f) (hg : Continuous g) : Coord ≃ₜ Coord where
  toFun p := (p.1,p.2.1-f p.1,p.2.2-g p.1)
  invFun p := (p.1,p.2.1+f p.1,p.2.2+g p.1)
  left_inv := by intro x; simp
  right_inv := by intro x; simp
  continuous_toFun := by fun_prop
  continuous_invFun := by fun_prop

def island_chart (frame : Coord ≃ₜ Coord) (f g : ℝ → ℝ) (hf : Continuous f) (hg : Continuous g)
    (lo hi u v : ℝ) (hw : lo < hi) (hu : 0 < u) (hv : 0 < v) : Chart Coord :=
  ⟨frame.trans (shear f g hf hg),(lo,-u,-v),(hi,u,v),hw,
    neg_lt_self hu,neg_lt_self hv⟩

theorem certified (B : ℝ) (p : Coord) (u v h : ℝ) (hh : 0 < h) (k : ℕ) (hk : 0 < k)
    (he : ∀ i, 0 < i → i < k → ∀ x ∈ (Cascade.chart (coordinates p u v h hh)).N,
      (coordinates p u v h hh ((cascade B)^[i] x)).1 ∉ Icc (-949/1000:ℝ) (2850/1000))
    (ht : ∀ x ∈ (Cascade.chart (coordinates p u v h hh)).N,
      (coordinates p u v h hh ((cascade B)^[k] x)).2 ∈
        Ioo (-75/1000:ℝ) (375/1000) ×ˢ Ioo (-8750/1000:ℝ) (650/1000))
    (hl : ∀ x ∈ (Cascade.chart (coordinates p u v h hh)).N,
      Cascade.error (coordinates p u v h hh x).1
        (coordinates p u v h hh ((cascade B)^[k] x)).1) :
    ∃ A U : Set Coord,
      A.Nonempty ∧ IsCompact A ∧ cascade B '' A = A ∧ IsOpen U ∧ A ⊆ U ∧
      (∀ V, IsOpen V → A ⊆ V →
        ∃ M : ℕ, ∀ n ≥ M, MapsTo ((cascade B)^[n]) U V) ∧
      (connectedComponentIn A '' A).ncard = k ∧
      0 < coverEntropy (cascade B) A ∧
      ((Real.log 2 / ((k*2:ℕ):ℝ) : ℝ) : EReal) ≤ coverEntropy (cascade B) A ∧
      ∃ K ⊆ A, IsCompact K ∧ (cascade B)^[k*2] '' K = K ∧
        ∃ q : Coord → ℕ → Bool, ContinuousOn q K ∧ q '' K = univ ∧
          Semiconj q ((cascade B)^[k*2]) Strips.shift := by
  let W : Cascade.Window Coord :=
    ⟨cascade B,continuous _ _ _,k,hk,coordinates p u v h hh,he,ht,hl⟩
  obtain ⟨hn,hc,hi,ho,hs,hu,hk',hp,hb⟩ := W.certified
  obtain ⟨K,hK,ha⟩ := W.symbolic
  exact ⟨W.block.attractor,W.block.neighborhood,hn,hc,hi,ho,hs,hu,hk',hp,hb,
    K,hK.trans W.block.core_sub,ha⟩

end Cyclic.Twist
