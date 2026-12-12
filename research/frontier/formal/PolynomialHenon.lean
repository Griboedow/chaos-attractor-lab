import PolynomialTransfer

/-!
A concrete Hénon family with continuous data in a desingularized parameter space.
At δ = 0 we only use the scaled dynamics. No homeomorphism is asserted there.
-/
open Set Function Filter Topology Cyclic
noncomputable section
namespace PolynomialWindow

variable {T : Type*} [TopologicalSpace T]

structure LocalData (T : Type*) [TopologicalSpace T] where
  center : ℝ
  scale : T → ℝ
  depth : T → ℝ
  jac : ℝ
  weight : ℝ → ℝ
  rem : T → ℝ → ℝ
  cs : Continuous scale
  cd : Continuous depth
  cw : Continuous weight
  cr : Continuous (uncurry rem)
  norm : weight center = 1

namespace LocalData

variable (L : LocalData T)

def P (t : T) (y : ℝ) :=
  (y-L.center)^2/L.scale t*L.weight y + L.center - L.scale t*L.depth t +
    (y-L.center)^2*L.rem t y

def henon (t : T) (z : Plane) : Plane :=
  (z.2,L.P t z.2 - (L.scale t)^3*L.jac*z.1)

def scaled (t : T) (z : Plane) : Plane :=
  let y := L.center + L.scale t*z.2
  (y,z.2^2*L.weight y - L.depth t + L.scale t*z.2^2*L.rem t y - (L.scale t)^2*L.jac*z.1)

theorem continuous_henon (t : T) : Continuous (L.henon t) := by
  have hw := L.cw
  have hr : Continuous (L.rem t) := L.cr.comp (continuous_const.prodMk continuous_id)
  unfold henon P
  fun_prop

theorem continuous_scaled : Continuous (uncurry L.scaled) := by
  have hs := L.cs
  have hd := L.cd
  have hw := L.cw
  have hr : Continuous (fun z : T × Plane =>
      L.rem z.1 (L.center + L.scale z.1*z.2.2)) :=
    L.cr.comp (continuous_fst.prodMk (continuous_const.add
      ((hs.comp continuous_fst).mul continuous_snd.snd)))
  unfold uncurry scaled
  dsimp only
  fun_prop

def chart (t : T) (ht : L.scale t ≠ 0) : Plane ≃ₜ Plane where
  toFun z := (z.1,(z.2-L.center)/L.scale t)
  invFun z := (z.1,L.center + L.scale t*z.2)
  left_inv := by
    intro z
    refine Prod.ext (by rfl) ?_
    dsimp only
    field_simp
    ring
  right_inv := by
    intro z
    refine Prod.ext (by rfl) ?_
    dsimp only
    field_simp
    ring
  continuous_toFun := by fun_prop
  continuous_invFun := by fun_prop

theorem coordinates (t : T) (ht : L.scale t ≠ 0) :
    Semiconj (L.chart t ht) (L.henon t) (L.scaled t) := by
  intro z
  have he : L.center + L.scale t*((z.2-L.center)/L.scale t) = z.2 := by
    field_simp
    ring
  change (z.2,(L.P t z.2-(L.scale t)^3*L.jac*z.1-L.center)/L.scale t) =
    L.scaled t (z.1,(z.2-L.center)/L.scale t)
  unfold scaled
  dsimp only
  rw [he]
  refine Prod.ext (by rfl) ?_
  dsimp only
  unfold P
  field_simp
  ring

theorem at_zero {p : T} (hp : L.scale p = 0) (z : Plane) :
    L.scaled p z = (L.center,Q (L.depth p) z.2) := by
  simp [scaled,hp,L.norm,Q]

theorem localize {k : ℕ} (W : Window k) {p : T} (hp : L.scale p = 0)
    {V : Set ℝ} (ho : IsOpen V) (hv : L.center ∈ V) (M : ℝ) :
    ∀ᶠ t in 𝓝 p, ∀ j ∈ Iio k, ∀ z ∈ W.box M,
      L.center + L.scale t*((L.scaled t)^[j] z).2 ∈ V := by
  apply (eventually_all_finite (finite_Iio k)).mpr
  intro j _
  apply tube (isCompact_Icc.prod isCompact_Icc)
  · exact ho.preimage (continuous_const.add ((L.cs.comp continuous_fst).mul
      (iterates L.continuous_scaled j).snd))
  intro z _
  simpa [hp] using hv

theorem transfer {k : ℕ} (hk : 0 < k) (W : Window k) {p : T}
    (hp : L.scale p = 0) (hd : L.depth p = W.d)
    {V : Set ℝ} (ho : IsOpen V) (hv : L.center ∈ V) :
    ∀ᶠ t in 𝓝 p, L.scale t ≠ 0 →
      ∃ A ⊆ Prod.snd ⁻¹' V, Certified k (L.henon t) A := by
  let M := |L.center| + 1
  have hm : 0 < M := by unfold M; positivity
  have hc : L.center ∈ Ioo (-M) M := by
    unfold M
    exact ⟨by linarith [neg_le_abs L.center],by linarith [le_abs_self L.center]⟩
  have hq : ∀ z, L.scaled p z = (L.center,Q W.d z.2) := by
    intro z; rw [L.at_zero hp,hd]
  filter_upwards [W.robust hk L.continuous_scaled hc hq,
    L.localize W hp ho hv M] with t ht hu
  intro h
  obtain ⟨A,ha,hA⟩ := W.certified hk hm ht (L.henon t)
    (L.continuous_henon t) (L.chart t h) (L.coordinates t h)
  refine ⟨A,?_,ha⟩
  intro z hz
  obtain ⟨j,hj,x,hx,he⟩ := hA z hz
  have hz' := hu j hj x hx
  rw [← he] at hz'
  have hu' := congrArg Prod.snd ((L.chart t h).symm_apply_apply z)
  change L.center + L.scale t*((L.chart t h) z).2 = z.2 at hu'
  rw [hu'] at hz'
  exact hz'

end LocalData
end PolynomialWindow
