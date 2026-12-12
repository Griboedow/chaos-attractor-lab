import ObservationGrid

/-!
Select one dyadic scale avoiding a closed set with empty interior for
all functions in a prescribed finite family. Each scale dependence is
continuous and injective on the allowed interval.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Observation

def allowed := Ioo (7/8:ℝ) 1

def Dyadic (t : ℝ) := ∃ (m : ℤ) (n : ℕ), t = (m:ℝ) / 2^n

theorem dyadic_dense {V : Set ℝ} (ho : IsOpen V) (hn : V.Nonempty) :
    ∃ t ∈ V, Dyadic t := by
  obtain ⟨x,hx⟩ := hn
  obtain ⟨ε,hε,hb⟩ := Metric.mem_nhds_iff.mp (ho.mem_nhds hx)
  have ht := tendsto_pow_atTop_nhds_zero_of_lt_one
    (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num)
  obtain ⟨n,hn⟩ := (ht.eventually (gt_mem_nhds hε)).exists
  rw [div_pow,one_pow] at hn
  let m := ⌊x * 2^n⌋
  have hp : (0:ℝ) < 2^n := by positivity
  have hm : (m:ℝ)/2^n ≤ x := (div_le_iff₀ hp).mpr (Int.floor_le _)
  have hl : x < ((m:ℝ)+1)/2^n := (lt_div_iff₀ hp).mpr (Int.lt_floor_add_one _)
  rw [add_div] at hl
  refine ⟨_,hb ?_,m,n,rfl⟩
  rw [mem_ball,Real.dist_eq,abs_lt]
  constructor <;> linarith

theorem escape {C V : Set ℝ} (hC : interior C = ∅)
    (ho : IsOpen V) (hn : V.Nonempty) (hs : V ⊆ allowed)
    {f : ℝ → ℝ} (hc : ContinuousOn f allowed) (hi : InjOn f allowed) :
    ∃ x ∈ V, f x ∉ C := by
  by_contra! h
  obtain ⟨x,hx⟩ := hn
  obtain ⟨ε,hε,hb⟩ := Metric.mem_nhds_iff.mp (ho.mem_nhds hx)
  let y := x+ε/2
  have hy : x < y := by unfold y; linarith
  have sub : Icc x y ⊆ V := by
    intro z hz
    apply hb
    rw [mem_ball,Real.dist_eq,abs_lt]
    unfold y at hz
    constructor <;> linarith [hz.1,hz.2]
  have hne : f x ≠ f y := fun eq =>
    hy.ne (hi (hs hx) (hs (sub (right_mem_Icc.mpr hy.le))) eq)
  have ht : f '' Icc x y ⊆ C := by
    rintro _ ⟨z,hz,rfl⟩
    exact h _ (sub hz)
  have bad {a b : ℝ} (hab : a < b) (hu : Icc a b ⊆ f '' Icc x y) : False := by
    have hh := interior_maximal ((Ioo_subset_Icc_self.trans hu).trans ht) isOpen_Ioo
    rw [hC] at hh
    obtain ⟨z,hz,hz'⟩ := exists_between hab
    exact hh (show z ∈ Ioo a b from ⟨hz,hz'⟩)
  rcases lt_or_gt_of_ne hne with e|e
  · exact bad e (intermediate_value_Icc hy.le (hc.mono (sub.trans hs)))
  · exact bad e (intermediate_value_Icc' hy.le (hc.mono (sub.trans hs)))

theorem select {ι : Type*} [Fintype ι] {C : Set ℝ} (hC : IsClosed C) (he : interior C = ∅)
    (f : ι → ℝ → ℝ) (hc : ∀ i, ContinuousOn (f i) allowed) (hi : ∀ i, InjOn (f i) allowed)
    {V : Set ℝ} (ho : IsOpen V) (hn : V.Nonempty) (hs : V ⊆ allowed) :
    ∃ t ∈ V, Dyadic t ∧ ∀ i, f i t ∉ C := by
  classical
  have aux (E : Finset ι) :
      ∃ U ⊆ V, IsOpen U ∧ U.Nonempty ∧ ∀ i ∈ E, ∀ t ∈ U, f i t ∉ C := by
    induction E using Finset.induction_on with
    | empty => exact ⟨V,Subset.rfl,ho,hn,by simp⟩
    | insert i E _ ih =>
      obtain ⟨U,hu,hU,hne,hg⟩ := ih
      obtain ⟨x,hx,hx'⟩ := escape he hU hne (hu.trans hs) (hc i) (hi i)
      let W := U ∩ (f i) ⁻¹' Cᶜ
      have hw : IsOpen W := by
        apply isOpen_iff_mem_nhds.mpr
        intro y hy
        have hn := hU.mem_nhds hy.1
        exact inter_mem hn ((hc i).continuousAt (mem_of_superset hn (hu.trans hs))
          (hC.isOpen_compl.mem_nhds hy.2))
      refine ⟨W,inter_subset_left.trans hu,hw,⟨x,hx,hx'⟩,?_⟩
      intro j hj y hy
      rcases Finset.mem_insert.mp hj with rfl|h
      · exact hy.2
      · exact hg _ h _ hy.1
  obtain ⟨U,hu,hU,hn,hg⟩ := aux Finset.univ
  obtain ⟨t,ht,hd⟩ := dyadic_dense hU hn
  exact ⟨_,hu ht,hd,fun i => hg i (Finset.mem_univ _) _ ht⟩

end Observation
