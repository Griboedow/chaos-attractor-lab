import CombFamily
import Mathlib.Topology.Baire.CompleteMetrizable
import Mathlib.Topology.Baire.Lemmas

/-!
A single dense Gδ set of observed phases works for *all* codes at once
and every initial state over a good phase, including states off the comb.
-/

open Set Function Metric Filter Topology TopologicalSpace
noncomputable section
namespace Comb

def Visits (t : ℝ) : Prop :=
  ∀ U : Set ℝ, IsOpen U → (I ∩ U).Nonempty →
    ∀ m : ℕ, ∃ n ≥ m, T^[n] t ∈ U

theorem good_phases :
    ∃ G : Set I, IsGδ G ∧ Dense G ∧ ∀ t ∈ G, Visits t := by
  letI : CompactSpace I := isCompact_iff_compactSpace.mp isCompact_Icc
  obtain ⟨B,hB,_,hb⟩ := exists_countable_basis ℝ
  let C := {U | U ∈ B ∧ (I ∩ U).Nonempty}
  have hC : C.Countable := hB.mono (fun _ h => h.1)
  letI : Countable C := hC.to_subtype
  let W := fun (k : C × ℕ) => ⋃ n ≥ k.2, {t : I | T^[n] (t:ℝ) ∈ k.1.val}
  have ho (k : C × ℕ) : IsOpen (W k) := by
    refine isOpen_iUnion (fun n => isOpen_iUnion fun _ => ?_)
    exact (hb.isOpen k.1.property.1).preimage ((T_cont.iterate n).comp continuous_subtype_val)
  have hd (k : C × ℕ) : Dense (W k) := by
    apply dense_iff_inter_open.mpr
    intro V hv hn
    obtain ⟨U,hu,rfl⟩ := isOpen_induced_iff.mp hv
    obtain ⟨x,hx⟩ := hn
    obtain ⟨m,hm⟩ := (full_interval hu ⟨x,x.property,hx⟩).1
    obtain ⟨y,hy,hy'⟩ := k.1.property.2
    obtain ⟨z,⟨hz,hz'⟩,e⟩ := hm (m+k.2) (by omega) hy
    refine ⟨⟨z,hz⟩,hz',mem_iUnion.mpr ⟨m+k.2,mem_iUnion.mpr ⟨by omega,?_⟩⟩⟩
    change T^[m+k.2] z ∈ k.1.val
    rw [e]
    exact hy'
  refine ⟨_,IsGδ.iInter_of_isOpen ho,dense_iInter_of_isOpen ho hd,?_⟩
  rintro t ht U hu ⟨x,hx,hx'⟩ m
  obtain ⟨V,hv,hv',hs⟩ := hb.exists_subset_of_mem_open hx' hu
  let c : C := ⟨V,hv,x,hx,hv'⟩
  obtain ⟨n,hn⟩ := mem_iUnion.mp (mem_iInter.mp ht (c,m))
  obtain ⟨hn',h⟩ := mem_iUnion.mp hn
  exact ⟨n,hn',hs h⟩

theorem common_visits :
    ∃ G : Set I, IsGδ G ∧ Dense G ∧ (∀ t ∈ G, Visits t) ∧
      ∀ t ∈ G, ∀ b : Code, b 0 = false →
      ∀ p : Plane, S p = t → ∀ U : Set Plane, IsOpen U → (b.K ∩ U).Nonempty →
        ∀ m : ℕ, ∃ n ≥ m, (b.map)^[n] p ∈ U := by
  obtain ⟨G,ho,hd,hv⟩ := good_phases
  refine ⟨G,ho,hd,hv,?_⟩
  rintro t ht b hb p hp U hu ⟨_,⟨s,hs,rfl⟩,hy⟩ m
  obtain ⟨ε,hε,hball⟩ := Metric.mem_nhds_iff.mp (hu.mem_nhds hy)
  let V := (b.P) ⁻¹' ball (b.P s) (ε/2)
  have vo : IsOpen V := isOpen_ball.preimage (b.P_cont)
  have vm : (I ∩ V).Nonempty := ⟨s,hs,mem_ball_self (half_pos hε)⟩
  obtain ⟨k,hk⟩ := eventually_atTop.mp
    ((decay (infDist p (b.K))).eventually (gt_mem_nhds (half_pos hε)))
  obtain ⟨n,hn,hn'⟩ := hv t ht V vo vm (k+m)
  refine ⟨n+1,by omega,hball (mem_ball.mpr ?_)⟩
  let z := b.map^[n] p
  have he : S z = T^[n] t := ((b.factor).iterate_right n p).trans (congrArg (T^[n]) hp)
  have hs' : dist (b.P (S z)) (b.P s) < ε/2 := by rw [he]; exact hn'
  have hg : infDist z (b.K) < ε/2 :=
    (b.exponential hb p n).trans_lt (hk n (by omega))
  rw [iterate_succ_apply']
  apply (dist_triangle (b.map z) (b.P (S z)) (b.P s)).trans_lt
  rw [b.error z]
  linarith [b.δ_bound hb z]

end Comb
