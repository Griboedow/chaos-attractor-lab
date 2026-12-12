import CombValence
import Mathlib.Topology.Connected.LocallyConnected

/-!
The planar continua are dendrites. Relative balls at the spine and
sufficiently small balls elsewhere are connected. Every distinct pair
is separated by a third point, so no injective circle is present.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb.Tree

variable (b : Code)

theorem nonzero_axis {p : Plane} (hp : p ∈ A b) (h : p.2 ≠ 0) : p.1 ∈ teeth := by
  rcases (mem b).mp hp with hh|⟨j,hj,_⟩
  · exact False.elim (h hh.2)
  · exact hj.symm ▸ base_teeth b j

theorem vertical_ball {p q : Plane} (hp : p ∈ A b) (hq : q ∈ A b) (he : p.1 = q.1)
    {c : Plane} {ε : ℝ} (hl : p ∈ ball c ε) (hr : q ∈ ball c ε) :
    {p.1} ×ˢ uIcc p.2 q.2 ⊆ A b ∩ ball c ε := by
  intro z hz
  refine ⟨vertical b hp hq he hz,?_⟩
  rw [mem_ball,Prod.dist_eq,max_lt_iff] at hl hr ⊢
  have hc : OrdConnected (ball c.2 ε) := by rw [Real.ball_eq_Ioo]; exact ordConnected_Ioo
  exact ⟨(show z.1 = p.1 from hz.1).symm ▸ hl.1,hc.uIcc_subset hl.2 hr.2 hz.2⟩

theorem small_balls {p : Plane} (hp : p ∈ A b) {ε : ℝ} (hε : 0 < ε) :
    ∃ η, 0 < η ∧ η ≤ ε ∧ IsPreconnected (A b ∩ ball p η) := by
  by_cases h : p.2 = 0
  · refine ⟨ε,hε,le_rfl,isPreconnected_of_forall p ?_⟩
    rintro q ⟨hq,hb⟩
    let L := uIcc p.1 q.1 ×ˢ ({0} : Set ℝ)
    have hc : IsPreconnected L := isPreconnected_uIcc.prod isPreconnected_singleton
    have hl : L ⊆ A b ∩ ball p ε := by
      intro z hz
      have hy : z.2 = 0 := hz.2
      refine ⟨(mem b).mpr (Or.inl ⟨uIcc_subset_Icc (x_mem b hp) (x_mem b hq) hz.1,hy⟩),?_⟩
      rw [mem_ball,Prod.dist_eq,max_lt_iff] at hb ⊢
      have ho : OrdConnected (ball p.1 ε) := by rw [Real.ball_eq_Ioo]; exact ordConnected_Ioo
      exact ⟨ho.uIcc_subset (mem_ball_self hε) hb.1 hz.1,by rw [hy,h,dist_self]; exact hε⟩
    have hr : (q.1,(0:ℝ)) ∈ L := ⟨right_mem_uIcc,rfl⟩
    have hs := vertical_ball b hq (hl hr).1 rfl hb (hl hr).2
    exact ⟨L ∪ stem q,union_subset hl hs,Or.inl ⟨left_mem_uIcc,h⟩,
      Or.inr ⟨rfl,left_mem_uIcc⟩,hc.union _ hr ⟨rfl,right_mem_uIcc⟩
        (isPreconnected_singleton.prod isPreconnected_uIcc)⟩
  · have ha := nonzero_axis b hp h
    let η := min ε (min (p.1/2) |p.2|)
    have hpos := (tooth_bounds' ha).1
    have ho : 0 < η := lt_min hε (lt_min (half_pos hpos) (abs_pos.mpr h))
    refine ⟨η,ho,min_le_left _ _,isPreconnected_of_forall p ?_⟩
    rintro q ⟨hq,hb⟩
    have h1 : |q.1-p.1| < p.1/2 ∧ |q.2-p.2| < |p.2| := by
      have hv := (lt_min_iff.mp (mem_ball.mp hb)).2
      rw [Prod.dist_eq,Real.dist_eq,Real.dist_eq,max_lt_iff] at hv
      exact ⟨(lt_min_iff.mp hv.1).1,(lt_min_iff.mp hv.2).2⟩
    have hn : q.2 ≠ 0 := fun e => by simpa [e] using h1.2
    obtain ⟨hl,hr⟩ := abs_lt.mp h1.1
    have he := isolated ha (nonzero_axis b hq hn) ⟨by linarith,by linarith⟩
    exact ⟨_,vertical_ball b hp hq he.symm (mem_ball_self ho) hb,
      ⟨rfl,left_mem_uIcc⟩,⟨he,right_mem_uIcc⟩,
      isPreconnected_singleton.prod isPreconnected_uIcc⟩

theorem locally_connected : LocallyConnectedSpace (A b) := by
  apply locallyConnectedSpace_iff_connected_subsets.mpr
  intro p U hu
  obtain ⟨ε,hε,hb⟩ := Metric.mem_nhds_iff.mp hu
  obtain ⟨η,ho,hη,hc⟩ := small_balls b p.property hε
  refine ⟨ball p η,ball_mem_nhds p ho,?_,(ball_subset_ball hη).trans hb⟩
  apply IsInducing.subtypeVal.isPreconnected_image.mp
  change IsPreconnected (Subtype.val '' (Subtype.val ⁻¹' ball p.val η : Set (A b)))
  rw [image_preimage_eq_inter_range,Subtype.range_coe,inter_comm]
  exact hc

def Cuts (X : Set Plane) (x y : Plane) :=
  ∃ z ∈ X, z ≠ x ∧ z ≠ y ∧ ¬Together X z x y

theorem Cuts.symm {X x y} (h : Cuts X x y) : Cuts X y x := by
  obtain ⟨z,hz,hx,hy,h⟩ := h
  refine ⟨z,hz,hy,hx,?_⟩
  rintro ⟨H,hs,hz,hy,hx,hc⟩
  exact h ⟨H,hs,hz,hx,hy,hc⟩

theorem across {x y : Plane} (hx : x ∈ A b) (hy : y ∈ A b) (h : x.1 < y.1) :
    Cuts (A b) x y := by
  obtain ⟨a,hx',hy'⟩ := exists_between h
  have ha : a ∈ I := ⟨(x_mem b hx).1.trans hx'.le,hy'.le.trans (x_mem b hy).2⟩
  refine ⟨(a,0),spine b ha,fun e => hx'.ne' (congrArg Prod.fst e),
    fun e => hy'.ne (congrArg Prod.fst e),?_⟩
  intro hc
  by_cases hj : ∃ n, a = baseX b n
  · obtain ⟨n,rfl⟩ := hj
    have e := different_directions b n hc
    simp [dir,hx',hy'.not_gt,hy'] at e
  · obtain ⟨H,hs,hp,hx,hy,hc⟩ := hc
    obtain ⟨p,hp',he⟩ := hc.intermediate_value hx hy continuous_fst.continuousOn ⟨hx'.le,hy'.le⟩
    rcases (mem b).mp (hs hp') with h|⟨j,hj',_⟩
    · exact hp ((show p = (a,0) from Prod.ext he h.2) ▸ hp')
    · exact hj ⟨j,he.symm.trans hj'⟩

/-- A continuous height function vanishing on all the other teeth. -/
def height (a : ℝ) (p : Plane) := p.2 * max (a/2 - |p.1-a|) 0

theorem at_axis {a : ℝ} (ha : a ∈ teeth) (p : Plane) (hp : p.1 = a) :
    height a p = p.2 * (a/2) := by
  simp [height,hp,max_eq_left (half_pos (tooth_bounds' ha).1).le]

theorem off_axis {a : ℝ} (ha : a ∈ teeth) (p : Plane) (hp : p ∈ A b) (hn : p.1 ≠ a) :
    height a p = 0 := by
  by_cases h : p.2 = 0
  · simp [height,h]
  have h0 := (tooth_bounds' ha).1
  have hh : a/2 - |p.1-a| ≤ 0 := by
    by_contra! h'
    have hh := abs_lt.mp (show |p.1-a| < a/2 by linarith)
    exact hn (isolated ha (nonzero_axis b hp h) ⟨by linarith [hh.1],by linarith [hh.2]⟩)
  simp [height,max_eq_right hh]

theorem along {x y : Plane} (hx : x ∈ A b) (hy : y ∈ A b) (he : x.1 = y.1) (h : x.2 < y.2) :
    Cuts (A b) x y := by
  have ha : x.1 ∈ teeth := by
    by_cases hz : x.2 = 0
    · exact he.symm ▸ nonzero_axis b hy (by linarith)
    · exact nonzero_axis b hx hz
  have ha' := half_pos (tooth_bounds' ha).1
  have hh : ∃ u, x.2 < u ∧ u < y.2 ∧ u ≠ 0 := by
    obtain ⟨v,hv,hv'⟩ := exists_between h
    by_cases h0 : v = 0
    · obtain ⟨u,hu,hu'⟩ := exists_between hv
      exact ⟨u,hu,hu'.trans hv',by linarith⟩
    · exact ⟨v,hv,hv',h0⟩
  obtain ⟨u,hu,hu',h0⟩ := hh
  have hz : (x.1,u) ∈ A b := vertical b hx hy he
    ⟨rfl,mem_uIcc.mpr (Or.inl ⟨hu.le,hu'.le⟩)⟩
  refine ⟨(x.1,u),hz,fun e => hu.ne' (congrArg Prod.snd e),
    fun e => hu'.ne (congrArg Prod.snd e),?_⟩
  rintro ⟨H,hs,hp,h1,h2,hc⟩
  have hf : Continuous (height x.1) := by unfold height; fun_prop
  have hm : u * (x.1/2) ∈ Icc (height x.1 x) (height x.1 y) := by
    rw [at_axis ha x rfl,at_axis ha y he.symm]
    exact ⟨mul_le_mul_of_nonneg_right hu.le ha'.le,mul_le_mul_of_nonneg_right hu'.le ha'.le⟩
  obtain ⟨p,hp',hv⟩ := hc.intermediate_value h1 h2 hf.continuousOn hm
  have ha'' : p.1 = x.1 := by
    by_contra hn
    rw [off_axis b ha p (hs hp') hn] at hv
    exact mul_ne_zero h0 ha'.ne' hv.symm
  rw [at_axis ha p ha''] at hv
  exact hp ((show p = (x.1,u) from Prod.ext ha'' (mul_right_cancel₀ ha'.ne' hv)) ▸ hp')

theorem separated {x y : Plane} (hx : x ∈ A b) (hy : y ∈ A b) (hn : x ≠ y) :
    Cuts (A b) x y := by
  rcases lt_trichotomy x.1 y.1 with h|h|h
  · exact across b hx hy h
  · rcases lt_or_gt_of_ne (show x.2 ≠ y.2 from fun e => hn (Prod.ext h e)) with h'|h'
    · exact along b hx hy h h'
    · exact (along b hy hx h.symm h').symm
  · exact (across b hy hx h).symm

def NoLoop (X : Set Plane) : Prop :=
  ∀ γ : ℝ → Plane, ContinuousOn γ I → MapsTo γ I X → γ 0 = γ 1 → ¬InjOn γ (Ico 0 1)

theorem no_loop : NoLoop (A b) := by
  intro γ hc hm he hi
  have hl : (0:ℝ) < 1/2 := by norm_num
  have hr : (1:ℝ)/2 < 1 := by norm_num
  have ha : γ 0 ≠ γ (1/2) := fun h =>
    hl.ne (hi (show 0 ∈ Ico (0:ℝ) 1 from ⟨le_rfl,zero_lt_one⟩) ⟨hl.le,hr⟩ h)
  obtain ⟨z,_,h0,h1,hn⟩ := separated b (hm ⟨le_rfl,zero_le_one⟩) (hm ⟨hl.le,hr.le⟩) ha
  have sub : Icc (0:ℝ) (1/2) ⊆ I := Icc_subset_Icc le_rfl hr.le
  have sub' : Icc (1/2:ℝ) 1 ⊆ I := Icc_subset_Icc hl.le le_rfl
  have has {J : Set ℝ} (hs : J ⊆ I) (hj : IsPreconnected J) (h : γ 0 ∈ γ '' J)
      (hm' : 1/2 ∈ J) : z ∈ γ '' J := by
    by_contra huz
    exact hn ⟨_,(hm.mono_left hs).image_subset,huz,h,⟨_,hm',rfl⟩,hj.image γ (hc.mono hs)⟩
  obtain ⟨x,⟨hx,hx'⟩,ex⟩ := has sub isPreconnected_Icc ⟨_,⟨le_rfl,hl.le⟩,rfl⟩ ⟨hl.le,le_rfl⟩
  obtain ⟨y,⟨hy,hy'⟩,ey⟩ := has sub' isPreconnected_Icc ⟨_,⟨hr.le,le_rfl⟩,he.symm⟩ ⟨le_rfl,hr.le⟩
  have ho : y < 1 := lt_of_le_of_ne hy' (fun h => h0 (ey.symm.trans ((congrArg γ h).trans he.symm)))
  have eq := hi (show x ∈ Ico (0:ℝ) 1 from ⟨hx,hx'.trans_lt hr⟩)
    ⟨hl.le.trans hy,ho⟩ (ex.trans ey.symm)
  exact h1 (ex.symm.trans (congrArg γ (le_antisymm hx' (hy.trans_eq eq.symm))))

def Dendrite (X : Set Plane) :=
  IsCompact X ∧ IsConnected X ∧ LocallyConnectedSpace X ∧ NoLoop X

theorem dendrite : Dendrite (A b) :=
  ⟨Code.compact _,Code.connected _,locally_connected b,no_loop b⟩

end Comb.Tree
