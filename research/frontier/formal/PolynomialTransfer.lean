import PolynomialRobust
import CyclicEntropy

/-! Transfer from scaled planar dynamics to the actual homeomorphic coordinates. -/
open Set Function Filter Topology Cyclic Dynamics
noncomputable section
namespace PolynomialWindow

def Certified (k : ℕ) (f : Plane → Plane) (A : Set Plane) :=
  A.Nonempty ∧ IsCompact A ∧ f '' A = A ∧
  (∃ U, IsOpen U ∧ A ⊆ U ∧
    ∀ V, IsOpen V → A ⊆ V → ∃ M : ℕ, ∀ n ≥ M, MapsTo f^[n] U V) ∧
  (connectedComponentIn A '' A).ncard = k ∧
  0 < coverEntropy f A ∧
  ((Real.log 2 / ((k*2:ℕ):ℝ) : ℝ) : EReal) ≤ coverEntropy f A ∧
  ∃ K ⊆ A, IsCompact K ∧ f^[k*2] '' K = K ∧
    ∃ q : Plane → ℕ → Bool, ContinuousOn q K ∧ q '' K = univ ∧
      Semiconj q (f^[k*2]) Strips.shift

namespace Window

variable {k : ℕ} (W : Window k)

theorem certified (hk : 0 < k) {M : ℝ} (hm : 0 < M) {g : Plane → Plane}
    (ht : W.Tests M g) (f : Plane → Plane) (hf : Continuous f) (C : Plane ≃ₜ Plane)
    (he : Semiconj C f g) :
    ∃ A, Certified k f A ∧
      ∀ z ∈ A, ∃ j < k, ∃ x ∈ W.box M, C z = g^[j] x := by
  have ha := W.inner.1
  have hb := W.inner.2
  have hu := W.outer
  have hpos : 0 < W.B := by linarith
  let B : Block Plane := {
    f := f
    continuous := hf
    k := k
    positive := hk
    N := C ⁻¹' W.box M
    compact := C.isCompact_preimage.mpr (isCompact_Icc.prod isCompact_Icc)
    connected := C.isConnected_preimage.mpr
      ((isConnected_Icc (by linarith)).prod (isConnected_Icc (by linarith)))
    inward := by
      rw [← C.preimage_interior]
      intro x hx
      change C (f^[k] x) ∈ interior (W.box M)
      rw [he.iterate_right k x]
      exact ht.inward _ hx
    early := by
      intro i hi hj
      apply disjoint_left.mpr
      rintro _ h ⟨x,hx,rfl⟩
      change C (f^[i] x) ∈ W.box M at h
      rw [he.iterate_right i x] at h
      exact ht.early i ⟨hi,hj⟩ _ hx h
  }
  let p := fun x => (C x).2
  have hc : Continuous p := C.continuous.snd
  have hface (i : Bool) : Faces p B.N (B.f^[B.k*2]) (W.left i) (W.right i)
      (-W.b) W.b := by
    intro x hx y hy ex ey
    change Across _ _ (C (f^[k*2] x)).2 (C (f^[k*2] y)).2
    rw [he.iterate_right _ x,he.iterate_right _ y]
    have ht' := ht.crossing i ((C x).1,(C y).1) ⟨hx.1,hy.1⟩
    change (C x).2 = _ at ex
    change (C y).2 = _ at ey
    rw [← ex,← ey] at ht'
    rcases ht' with h|h
    · exact Or.inl ⟨h.1.le,h.2.le⟩
    · exact Or.inr ⟨h.1.le,h.2.le⟩
  let S : Strips B Bool := {
    p := p
    continuous := hc
    l := W.left
    r := W.right
    gap := by
      intro i j h
      cases i <;> cases j <;> simp [left,right] at * <;> first | left; linarith | right; linarith
    low := -W.b
    high := W.b
    inside := by
      intro i
      cases i <;> simp [left,right] <;> linarith
    seed := by
      let γ := fun u => C.symm (0,u)
      have hh (u) : C (γ u) = (0,u) := C.apply_symm_apply _
      refine ⟨γ,-W.b,W.b,by linarith,C.symm.continuous.comp
        (continuous_const.prodMk continuous_id),?_,?_⟩
      · intro x hx
        change C (γ x) ∈ W.box M
        rw [hh]
        exact ⟨⟨by change -M ≤ 0; linarith,hm.le⟩,
          ⟨(neg_le_neg hu.le).trans hx.1,hx.2.trans hu.le⟩⟩
      · unfold p
        rw [hh,hh]
        exact Or.inl ⟨le_rfl,le_rfl⟩
    stride := 2
    depth := 1
    stride_pos := by decide
    depth_pos := by decide
    chains := fun i => single (by cases i <;> simp [left,right] <;> linarith)
      (by linarith) (hface i)
  }
  obtain ⟨hn,hc',hi,ho,hs,hu',hk'⟩ := B.attraction
  obtain ⟨hp,he'⟩ := S.attractor_entropy (by simp)
  have eq : S.span = k*2 := Nat.mul_one _
  rw [eq,Fintype.card_bool,Nat.cast_ofNat] at he'
  obtain ⟨K,hK,hm',he'',hq,hr,hsem⟩ := S.full_shift
  have eq' : S.jump = f^[k*2] := congrArg (fun n => f^[n]) eq
  rw [eq'] at he'' hsem
  refine ⟨B.attractor,⟨hn,hc',hi,⟨B.neighborhood,ho,hs,hu'⟩,hk',hp,he',K,
    hK.trans B.core_sub,hm',he'',_,hq,hr,hsem⟩,?_⟩
  intro z hz
  obtain ⟨i,x,hx,rfl⟩ := mem_iUnion.mp hz
  exact ⟨i.val,i.isLt,C x,B.trap.core_subset hx,he.iterate_right _ x⟩

end Window
end PolynomialWindow
