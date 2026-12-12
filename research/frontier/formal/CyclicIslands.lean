import CyclicCharts
import CyclicShift

/-!
The island checker certifies one box, common-length chains of face
tests, and a common target containing every initial strip. All
coordinates here are those of the homeomorphic box chart.
-/

open Set Function Metric Filter Topology Dynamics
noncomputable section
namespace Cyclic.Islands

structure Window (X : Type*) [MetricSpace X] (D : Type*) [Fintype D] where
  f : X → X
  continuous : Continuous f
  k : ℕ
  positive : 0 < k
  C : Chart X
  inward : ∀ x ∈ C.N, C.c (f^[k] x) ∈ openBox C.L C.H
  early : ∀ j, 0 < j → j < k → ∀ x ∈ C.N, f^[j] x ∉ C.N
  choices : 2 ≤ Fintype.card D
  depth : ℕ
  depth_pos : 0 < depth
  l : D → ℕ → ℝ
  r : D → ℕ → ℝ
  gap : ∀ i j, i ≠ j → r i 0 < l j 0 ∨ r j 0 < l i 0
  ordered : ∀ i j, j ≤ depth → l i j < r i j
  a : ℝ
  b : ℝ
  target : C.L.1 ≤ a ∧ a ≤ b ∧ b ≤ C.H.1
  terminal : ∀ i, l i depth = a ∧ r i depth = b
  inside : ∀ i, a ≤ l i 0 ∧ r i 0 ≤ b
  faces : ∀ i j, j < depth → Faces C.w C.N (f^[k]) (l i j) (r i j) (l i (j+1)) (r i (j+1))

namespace Window
variable {X D : Type*} [MetricSpace X] [Fintype D] (W : Window X D)

def block : Block X := W.C.block W.f W.continuous W.k W.positive W.inward W.early

theorem chain (i : D) (n j : ℕ) (h : j+n = W.depth) :
    Chain W.C.w W.C.N (W.f^[W.k]) n (W.l i j) (W.r i j) W.a W.b := by
  induction n generalizing j with
  | zero =>
    rw [Nat.add_zero] at h
    subst j
    exact ⟨W.ordered i _ le_rfl,W.terminal i⟩
  | succ n ih =>
    exact ⟨W.ordered _ _ (by omega),_,_,W.faces i j (by omega),ih (j+1) (by omega)⟩

def strips : Strips W.block D :=
  W.C.chains rfl (fun i => W.l i 0) (fun i => W.r i 0) W.gap
    W.a W.b W.target.1 W.target.2.2 W.target.2.1 W.inside 1 W.depth (by decide)
    W.depth_pos (by intro i; rw [Nat.mul_one]; exact W.chain i _ 0 (Nat.zero_add _))

theorem certified :
    W.block.attractor.Nonempty ∧ IsCompact W.block.attractor ∧
    W.f '' W.block.attractor = W.block.attractor ∧
    IsOpen W.block.neighborhood ∧ W.block.attractor ⊆ W.block.neighborhood ∧
    (∀ V, IsOpen V → W.block.attractor ⊆ V →
      ∃ M : ℕ, ∀ n ≥ M, MapsTo (W.f^[n]) W.block.neighborhood V) ∧
    (connectedComponentIn W.block.attractor '' W.block.attractor).ncard = W.k ∧
    0 < coverEntropy W.f W.block.attractor ∧
    ((Real.log (Fintype.card D) / ((W.k*W.depth:ℕ):ℝ) : ℝ) : EReal) ≤
      coverEntropy W.f W.block.attractor := by
  obtain ⟨hn,hc,hi,ho,hs,hu,hk⟩ := W.block.attraction
  obtain ⟨hp,he⟩ := W.strips.attractor_entropy W.choices
  have eq : W.strips.span = W.k*W.depth := by
    change W.k*1*W.depth = _
    rw [Nat.mul_one]
  rw [eq] at he
  exact ⟨hn,hc,hi,ho,hs,hu,hk,hp,he⟩

theorem symbolic [TopologicalSpace D] [T1Space D] :
    ∃ K ⊆ W.block.trap.core, IsCompact K ∧ W.f^[W.k*W.depth] '' K = K ∧
      ∃ q : X → ℕ → D, ContinuousOn q K ∧ q '' K = univ ∧
        Semiconj q (W.f^[W.k*W.depth]) Strips.shift := by
  letI : Nonempty D := Fintype.card_pos_iff.mp (by have := W.choices; omega)
  obtain ⟨K,hK,hc,he,hq,hu,hs⟩ := W.strips.full_shift
  have eq : W.strips.jump = W.f^[W.k*W.depth] := by
    change W.f^[W.k*1*W.depth] = _
    rw [Nat.mul_one]
  rw [eq] at he hs
  exact ⟨K,hK,hc,he,_,hq,hu,hs⟩

end Window
end Cyclic.Islands
