import CyclicCharts
import CyclicShift

/-!
The cascade constants as exact rational numbers. The only analytic
premises, besides continuity, the chart and the return count, are
the three inequalities checked by the Arb verifier.
-/

open Set Function Metric Filter Topology Dynamics
noncomputable section
namespace Cyclic.Cascade

def error (x y : ℝ) :=
  -32/1000 ≤ y-x*(x-191/100) ∧ y-x*(x-191/100) ≤ 125/1000

theorem scalar_return {x y : ℝ} (hx : x ∈ Icc (-949/1000:ℝ) (2850/1000))
    (h : error x y) : y ∈ Ioo (-949/1000:ℝ) (2850/1000) := by
  have hh : (x-955/1000)^2 ≤ (1904/1000)^2 :=
    sq_le_sq' (by linarith [hx.1]) (by linarith [hx.2])
  constructor
  · linarith [sq_nonneg (x-955/1000),h.1]
  · linarith [h.2]

theorem inner {x y z : ℝ} (h : error x y) (h' : error y z)
    (hx : x = 920/1000 ∨ x = 990/1000) : 2035/1000 ≤ z := by
  have hy : y ≤ -7858/10000 := by
    rcases hx with rfl|rfl <;> linarith [h.2]
  have hs : (17408/10000)^2 ≤ (955/1000-y)^2 := sq_le_sq' (by linarith) (by linarith)
  linarith [h'.1]

theorem outer {x y z : ℝ} (h : error x y) (h' : error y z)
    (hx : x = -125/1000 ∨ x = 2035/1000) : z ≤ -125/1000 := by
  have hy : (y-955/1000)^2 ≤ (732625/1000000)^2 := by
    rcases hx with rfl|rfl <;> apply sq_le_sq' <;> linarith [h.1,h.2]
  linarith [h'.2]

def chart {X : Type*} [MetricSpace X] (c : X ≃ₜ Coord) : Chart X :=
  ⟨c,(-949/1000,-75/1000,-8750/1000),(2850/1000,375/1000,650/1000),by norm_num⟩

structure Window (X : Type*) [MetricSpace X] where
  f : X → X
  continuous : Continuous f
  k : ℕ
  positive : 0 < k
  c : X ≃ₜ Coord
  early : ∀ i, 0 < i → i < k → ∀ x ∈ (chart c).N,
    (c (f^[i] x)).1 ∉ Icc (-949/1000:ℝ) (2850/1000)
  transverse : ∀ x ∈ (chart c).N, (c (f^[k] x)).2 ∈
    Ioo (-75/1000:ℝ) (375/1000) ×ˢ Ioo (-8750/1000:ℝ) (650/1000)
  longitudinal : ∀ x ∈ (chart c).N, error (c x).1 (c (f^[k] x)).1

def left (i : Bool) : ℝ := if i then 990/1000 else -125/1000
def right (i : Bool) : ℝ := if i then 2035/1000 else 920/1000

namespace Window
variable {X : Type*} [MetricSpace X] (W : Window X)

def block : Block X :=
  (chart W.c).block W.f W.continuous W.k W.positive
    (fun x hx => ⟨scalar_return hx.1 (W.longitudinal x hx),W.transverse x hx⟩)
    (fun i hi hi' x hx he => W.early i hi hi' x hx he.1)

theorem errors {x : X} (hx : x ∈ (chart W.c).N) :
    error (W.c x).1 (W.c (W.f^[W.k] x)).1 ∧
      error (W.c (W.f^[W.k] x)).1 (W.c (W.f^[W.k*2] x)).1 := by
  rw [iterate_mul]
  exact ⟨W.longitudinal _ hx,W.longitudinal _ (interior_subset (W.block.inward hx))⟩

theorem faces (i : Bool) :
    Faces (chart W.c).w (chart W.c).N (W.f^[W.k*2]) (left i) (right i)
      (-125/1000) (2035/1000) := by
  intro x hx y hy ex ey
  obtain ⟨a,b⟩ := W.errors hx
  obtain ⟨c,d⟩ := W.errors hy
  cases i
  · exact Or.inl ⟨outer a b (Or.inl ex),inner c d (Or.inl ey)⟩
  · exact Or.inr ⟨outer c d (Or.inr ey),inner a b (Or.inr ex)⟩

def strips : Strips W.block Bool :=
  (chart W.c).chains rfl left right
    (by intro i j h; cases i <;> cases j <;> norm_num [left,right] at *)
    (-125/1000) (2035/1000) (by norm_num [chart]) (by norm_num [chart]) (by norm_num)
    (by intro i; cases i <;> norm_num [left,right])
    2 1 (by decide) (by decide) (fun i => single
      (by cases i <;> norm_num [left,right]) (by norm_num) (W.faces i))

theorem certified :
    W.block.attractor.Nonempty ∧ IsCompact W.block.attractor ∧
    W.f '' W.block.attractor = W.block.attractor ∧
    IsOpen W.block.neighborhood ∧ W.block.attractor ⊆ W.block.neighborhood ∧
    (∀ V, IsOpen V → W.block.attractor ⊆ V →
      ∃ M : ℕ, ∀ n ≥ M, MapsTo (W.f^[n]) W.block.neighborhood V) ∧
    (connectedComponentIn W.block.attractor '' W.block.attractor).ncard = W.k ∧
    0 < coverEntropy W.f W.block.attractor ∧
    ((Real.log 2 / ((W.k*2:ℕ):ℝ) : ℝ) : EReal) ≤ coverEntropy W.f W.block.attractor := by
  obtain ⟨hn,hc,hi,ho,hs,hu,hk⟩ := W.block.attraction
  obtain ⟨hp,he⟩ := W.strips.attractor_entropy (by simp)
  have eq : W.strips.span = W.k*2 := Nat.mul_one _
  rw [eq,Fintype.card_bool,Nat.cast_ofNat] at he
  exact ⟨hn,hc,hi,ho,hs,hu,hk,hp,he⟩

theorem symbolic :
    ∃ K ⊆ W.block.trap.core, IsCompact K ∧ W.f^[W.k*2] '' K = K ∧
      ∃ q : X → ℕ → Bool, ContinuousOn q K ∧ q '' K = univ ∧
        Semiconj q (W.f^[W.k*2]) Strips.shift := by
  obtain ⟨K,hK,hc,he,hq,hu,hs⟩ := W.strips.full_shift
  have eq : W.strips.jump = W.f^[W.k*2] := by
    change W.f^[W.k*2*1] = _
    rw [Nat.mul_one]
  rw [eq] at he hs
  exact ⟨K,hK,hc,he,_,hq,hu,hs⟩

end Window
end Cyclic.Cascade
