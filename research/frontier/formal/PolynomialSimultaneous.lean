import PolynomialHenon

/-! All centers at once in a single map. -/
open Set Function Filter Topology
noncomputable section
namespace PolynomialWindow

abbrev Param (I : Type*) := ℝ × (I → ℝ)

/-- The polynomial identities needed by the limit argument.
Here t.1 is the reciprocal of the large parameter, and t.2 the depth vector. -/
structure Family (I : Type*) where
  center : I → ℝ
  sep : ∀ i j, i ≠ j → 1 ≤ |center i-center j|
  D : I → ℝ
  nonzero : ∀ i, D i ≠ 0
  A : ℝ → ℝ
  H : Param I → ℝ → ℝ
  weight : I → ℝ → ℝ
  rem : I → Param I → ℝ → ℝ
  cw : ∀ i, Continuous (weight i)
  cr : ∀ i, Continuous (uncurry (rem i))
  norm : ∀ i, weight i (center i) = 1
  leading : ∀ i y, A y = (y-center i)^2*D i*weight i y
  hermite : ∀ i t y, H t y = center i - t.1/D i*t.2 i + (y-center i)^2*rem i t y

namespace Family
variable {I : Type*} (F : Family I)

def map (t : Param I) (z : Plane) : Plane :=
  (z.2,F.A z.2/t.1 + F.H t z.2 - t.1^3*z.1)

def data (i : I) : LocalData (Param I) where
  center := F.center i
  scale := fun t => t.1/F.D i
  depth := fun t => t.2 i
  jac := F.D i^3
  weight := F.weight i
  rem := F.rem i
  cs := by fun_prop
  cd := (continuous_apply i).comp continuous_snd
  cw := F.cw i
  cr := F.cr i
  norm := F.norm i

theorem same_map (i : I) (t : Param I) (ht : t.1 ≠ 0) :
    (F.data i).henon t = F.map t := by
  funext z
  refine Prod.ext (by rfl) ?_
  simp only [map,LocalData.henon,LocalData.P,data]
  rw [F.leading i,F.hermite i]
  have h := F.nonzero i
  field_simp
  ring

def region (i : I) : Set Plane :=
  Prod.snd ⁻¹' Ioo (F.center i - 1/2) (F.center i + 1/2)

theorem separate (i j : I) (h : i ≠ j) : Disjoint (F.region i) (F.region j) := by
  apply disjoint_left.mpr
  intro z hz hz'
  have ha := F.sep i j h
  have hb : |F.center i-F.center j| < 1 := by
    rcases hz with ⟨hl,hr⟩
    rcases hz' with ⟨hl',hr'⟩
    exact abs_lt.mpr ⟨by linarith,by linarith⟩
  exact not_lt_of_ge ha hb

def Success (k : I → ℕ) (t : Param I) :=
  ∃ A : I → Set Plane, Pairwise (fun i j => Disjoint (A i) (A j)) ∧
    ∀ i, A i ⊆ F.region i ∧ Certified (k i) (F.map t) (A i)

theorem simultaneous [Finite I] (k : I → ℕ) (hk : ∀ i, 0 < k i) :
    ∃ d : I → ℝ, (∀ i, d i ∈ Ioo 0 2) ∧
      ∀ᶠ t in 𝓝 ((0,d) : Param I), t.1 ≠ 0 → F.Success k t := by
  let W := fun i => Classical.choice (windows (k i) (hk i))
  let d := fun i => (W i).d
  let p : Param I := (0,d)
  refine ⟨d,fun i => (W i).param,?_⟩
  have he : ∀ᶠ t in 𝓝 p, ∀ i : I, t.1 ≠ 0 →
      ∃ A ⊆ F.region i, Certified (k i) (F.map t) A := by
    apply eventually_all.mpr
    intro i
    have hz : (F.data i).scale p = 0 := by simp [data,p]
    have hd : (F.data i).depth p = (W i).d := rfl
    have hv : (F.data i).center ∈ Ioo (F.center i-1/2) (F.center i+1/2) := by
      change F.center i ∈ _
      exact ⟨by linarith,by linarith⟩
    filter_upwards [(F.data i).transfer (hk i) (W i) hz hd isOpen_Ioo hv] with t ht
    intro h
    rw [← F.same_map i t h]
    exact ht (div_ne_zero h (F.nonzero i))
  filter_upwards [he] with t ht
  intro h
  choose A ha hc using fun i => ht i h
  exact ⟨A, fun i j hij => (F.separate i j hij).mono (ha i) (ha j),
    fun i => ⟨ha i,hc i⟩⟩

end Family
end PolynomialWindow
