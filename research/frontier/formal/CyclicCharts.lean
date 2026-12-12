import CyclicEntropy

/-!
A homeomorphic chart to three real coordinates turns the open-wall
inequalities into a compact connected trap. A horizontal segment in
the chart supplies the seed for the strip proof.
-/

open Set Function Metric Filter Topology Dynamics
noncomputable section
namespace Cyclic

abbrev Coord := ℝ × ℝ × ℝ

def closedBox (L H : Coord) :=
  Icc L.1 H.1 ×ˢ (Icc L.2.1 H.2.1 ×ˢ Icc L.2.2 H.2.2)

def openBox (L H : Coord) :=
  Ioo L.1 H.1 ×ˢ (Ioo L.2.1 H.2.1 ×ˢ Ioo L.2.2 H.2.2)

structure Chart (X : Type*) [MetricSpace X] where
  c : X ≃ₜ Coord
  L : Coord
  H : Coord
  widths : L.1 < H.1 ∧ L.2.1 < H.2.1 ∧ L.2.2 < H.2.2

namespace Chart

variable {X : Type*} [MetricSpace X] (C : Chart X)

def N := C.c ⁻¹' closedBox C.L C.H
def w (x : X) := (C.c x).1

theorem continuous : Continuous C.w := continuous_fst.comp C.c.continuous

theorem compact : IsCompact C.N := C.c.isCompact_preimage.mpr
  (isCompact_Icc.prod (isCompact_Icc.prod isCompact_Icc))

theorem connected : IsConnected C.N := C.c.isConnected_preimage.mpr
  ((isConnected_Icc C.widths.1.le).prod
    ((isConnected_Icc C.widths.2.1.le).prod (isConnected_Icc C.widths.2.2.le)))

theorem inside {x : X} (hx : C.c x ∈ openBox C.L C.H) : x ∈ interior C.N := by
  rw [N,← C.c.preimage_interior,closedBox,interior_prod_eq,interior_prod_eq,
    interior_Icc,interior_Icc,interior_Icc]
  exact hx

theorem seed {a b : ℝ} (ha : C.L.1 ≤ a) (hb : b ≤ C.H.1) (hab : a ≤ b) :
    ∃ (γ : ℝ → X) (s t : ℝ), s ≤ t ∧ Continuous γ ∧ MapsTo γ (Icc s t) C.N ∧
      Across a b (C.w (γ s)) (C.w (γ t)) := by
  let γ := fun u => C.c.symm (u,C.L.2)
  have he (u) : C.c (γ u) = (u,C.L.2) := C.c.apply_symm_apply _
  refine ⟨γ,a,b,hab,C.c.symm.continuous.comp (continuous_id.prodMk continuous_const),?_,?_⟩
  · intro u hu
    change C.c (γ u) ∈ closedBox C.L C.H
    rw [he]
    exact ⟨⟨ha.trans hu.1,hu.2.trans hb⟩,⟨le_rfl,C.widths.2.1.le⟩,⟨le_rfl,C.widths.2.2.le⟩⟩
  · rw [w,w,he,he]
    exact Or.inl ⟨le_rfl,le_rfl⟩

/-- Two interval checks, strict return and early separation, suffice. -/
def block (f : X → X) (hf : Continuous f) (k : ℕ) (hk : 0 < k)
    (hr : ∀ x ∈ C.N, C.c (f^[k] x) ∈ openBox C.L C.H)
    (hs : ∀ j, 0 < j → j < k → ∀ x ∈ C.N, f^[j] x ∉ C.N) : Block X where
  f := f
  continuous := hf
  k := k
  positive := hk
  N := C.N
  compact := C.compact
  connected := C.connected
  inward := fun x hx => C.inside (hr x hx)
  early := by
    intro i hi hj
    apply disjoint_left.mpr
    rintro _ h ⟨x,hx,rfl⟩
    exact hs i hi hj x hx h

/-- A common terminal interval admits any finite number of disjoint
initial strips, each with a chain of the same length. -/
def chains {B : Block X} (hN : B.N = C.N)
    {D : Type*} (l r : D → ℝ)
    (gap : ∀ i j, i ≠ j → r i < l j ∨ r j < l i)
    (a b : ℝ) (ha : C.L.1 ≤ a) (hb : b ≤ C.H.1) (hab : a ≤ b)
    (hi : ∀ i, a ≤ l i ∧ r i ≤ b)
    (s d : ℕ) (hs : 0 < s) (hd : 0 < d)
    (hc : ∀ i, Chain C.w C.N (B.f^[B.k * s]) d (l i) (r i) a b) : Strips B D where
  p := C.w
  continuous := C.continuous
  l := l
  r := r
  gap := gap
  low := a
  high := b
  inside := hi
  seed := by rw [hN]; exact C.seed ha hb hab
  stride := s
  depth := d
  stride_pos := hs
  depth_pos := hd
  chains := by rw [hN]; exact hc

end Chart
end Cyclic
