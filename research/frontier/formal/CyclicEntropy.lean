import CyclicWords

/-!
Quantitative entropy for any finite alphabet. The separation occurs on
the actual attractor. The initial states can be chosen in any prescribed
component of the cycle.
-/

open Set Function Metric Filter Topology Dynamics ExpGrowth
open scoped ENNReal Uniformity
noncomputable section
namespace Cyclic.Strips

variable {X D : Type*} [MetricSpace X] {B : Block X} (S : Strips B D)

def offset (C : Block X) (j : Fin C.k) := if j.val = 0 then 0 else C.k-j.val

theorem shifted (j : Fin B.k) (w : ℕ → D) :
    ∃ x ∈ B.phase j.val, ∀ i : ℕ,
      let y := B.f^[S.span*i+(offset B j)] x
      y ∈ B.N ∧ S.p y ∈ Icc (S.l (w i)) (S.r (w i)) := by
  obtain ⟨y,hy,hw⟩ := S.itinerary w
  have he : B.f^[offset B j] '' B.phase j.val = B.trap.core := by
    rw [B.advance,offset]
    split
    · rename_i h
      rw [h,Nat.zero_add,B.phase_zero]
    · rw [Nat.sub_add_cancel j.isLt.le,B.phase_k]
  obtain ⟨x,hx,hxy⟩ := he.ge hy
  refine ⟨x,hx,fun i => ?_⟩
  rw [iterate_add_apply,hxy,iterate_mul]
  exact ⟨B.trap.core_subset (S.jump_stays.iterate i hy),hw i⟩

theorem finite_words [Nonempty D] (j : Fin B.k) (n : ℕ) (w : Fin n → D) :
    ∃ x ∈ B.phase j.val, ∀ i : Fin n,
      let y := B.f^[S.span*i.val+(offset B j)] x
      y ∈ B.N ∧ S.p y ∈ Icc (S.l (w i)) (S.r (w i)) := by
  let v := fun i : ℕ => if h : i < n then w ⟨i,h⟩ else Classical.arbitrary D
  obtain ⟨x,hx,hw⟩ := S.shifted j v
  refine ⟨x,hx,fun i => ?_⟩
  simpa only [v,dif_pos i.isLt] using hw i.val

variable [Fintype D]

theorem rate [Nonempty D] (j : Fin B.k) {U : Set X} (hu : B.phase j.val ⊆ U) :
    ENNReal.log (Fintype.card D) ≤ (S.span:EReal) * coverEntropy B.f U := by
  classical
  obtain ⟨ε,hε,hsep⟩ := S.separation
  let m := S.span
  let V := {p : X × X | dist p.1 p.2 < ε/2}
  let u := fun n => (netMaxcard B.f U V n : ℝ≥0∞)
  have hn : Monotone u := fun _ _ hle => ENat.toENNReal_mono (netMaxcard_monotone_time _ _ _ hle)
  have he : (fun n : ℕ => (Fintype.card D:ℝ≥0∞)^n) ≤ (fun n => u (m*n)) := by
    intro n
    choose g hg hw using S.finite_words j n
    have sep (a b : Fin n → D) (hne : a ≠ b) :
        ∃ l < m*n, ε ≤ dist (B.f^[l] (g a)) (B.f^[l] (g b)) := by
      obtain ⟨i,hi⟩ := Function.ne_iff.mp hne
      refine ⟨S.span*i.val+(offset B j),?_,?_⟩
      · have h : m*(i.val+1) ≤ m*n := Nat.mul_le_mul_left m i.isLt
        rw [Nat.mul_succ] at h
        have hle : B.k ≤ m := S.span_ge
        change m*i.val+(offset B j) < m*n
        have hk := B.positive
        unfold offset
        split <;> omega
      · exact hsep _ (hw a i).1 _ (hw b i).1 _ _ (hw a i).2 (hw b i).2 hi
    have inj : Injective g := by
      intro a b e
      by_contra hne
      obtain ⟨l,_,hd⟩ := sep a b hne
      rw [e,dist_self] at hd
      exact hε.not_ge hd
    let s := Finset.univ.image g
    have hc : s.card = (Fintype.card D)^n := by
      rw [show s = Finset.univ.image g from rfl,Finset.card_image_of_injective _ inj]
      simp
    have net : IsDynNetIn B.f U V (m*n) s := by
      constructor
      · intro x hx
        obtain ⟨a,_,rfl⟩ := Finset.mem_image.mp hx
        exact hu (hg a)
      · intro x hx y hy hxy
        obtain ⟨a,_,rfl⟩ := Finset.mem_image.mp hx
        obtain ⟨b,_,rfl⟩ := Finset.mem_image.mp hy
        obtain ⟨l,hl,hd⟩ := sep a b (fun e => hxy (congrArg g e))
        apply disjoint_left.mpr
        intro z hz hz'
        have h1 : dist (B.f^[l] (g a)) (B.f^[l] z) < ε/2 := mem_ball_dynEntourage.mp hz l hl
        have h2 : dist (B.f^[l] (g b)) (B.f^[l] z) < ε/2 := mem_ball_dynEntourage.mp hz' l hl
        linarith [dist_triangle_right (B.f^[l] (g a)) (B.f^[l] (g b)) (B.f^[l] z)]
    have hb := ENat.toENNReal_mono net.card_le_netMaxcard
    rw [ENat.toENNReal_coe,hc,Nat.cast_pow] at hb
    exact hb
  have hb := expGrowthSup_monotone he
  rw [expGrowthSup_pow,hn.expGrowthSup_comp_mul S.span_pos.ne'] at hb
  exact hb.trans (mul_le_mul_of_nonneg_left (netEntropyEntourage_le_coverEntropy B.f U
    (Metric.dist_mem_uniformity (half_pos hε))) (by positivity))

theorem entropy (h : 2 ≤ Fintype.card D) (j : Fin B.k) {U : Set X} (hu : B.phase j.val ⊆ U) :
    0 < coverEntropy B.f U ∧
    ((Real.log (Fintype.card D) / (S.span:ℝ) : ℝ) : EReal) ≤ coverEntropy B.f U := by
  letI : Nonempty D := Fintype.card_pos_iff.mp (by omega)
  have hc : (1:ℝ) < Fintype.card D := by exact_mod_cast (show 1 < Fintype.card D by omega)
  have hm : (0:ℝ) < S.span := by exact_mod_cast S.span_pos
  suffices hh : ((Real.log (Fintype.card D) / (S.span:ℝ) : ℝ) : EReal) ≤ coverEntropy B.f U from
    ⟨(EReal.coe_pos.mpr (div_pos (Real.log_pos hc) hm)).trans_le hh,hh⟩
  have hn := coverEntropy_nonneg B.f ((B.phase_connected _).nonempty.mono hu)
  by_cases ht : coverEntropy B.f U = ⊤
  · rw [ht]
    exact le_top
  let H := (coverEntropy B.f U).toReal
  have hH : (H:EReal) = coverEntropy B.f U :=
    EReal.coe_toReal ht (lt_of_lt_of_le (by simp : (⊥:EReal) < 0) hn).ne'
  have hl : ENNReal.log (Fintype.card D) = (Real.log (Fintype.card D) : EReal) := by
    simpa using ENNReal.log_ofReal_of_pos (zero_lt_one.trans hc)
  have hb := S.rate j hu
  rw [hl,← hH,← EReal.coe_natCast,← EReal.coe_mul,EReal.coe_le_coe_iff] at hb
  rw [← hH,EReal.coe_le_coe_iff,div_le_iff₀ hm,mul_comm]
  exact hb

theorem attractor_entropy (h : 2 ≤ Fintype.card D) :
    0 < coverEntropy B.f B.attractor ∧
    ((Real.log (Fintype.card D) / (S.span:ℝ) : ℝ) : EReal) ≤ coverEntropy B.f B.attractor :=
  S.entropy h ⟨0,B.positive⟩ (B.sub 0 B.positive)

theorem component_entropy (h : 2 ≤ Fintype.card D) (j : Fin B.k) :
    0 < coverEntropy B.f (B.phase j.val) ∧
    ((Real.log (Fintype.card D) / (S.span:ℝ) : ℝ) : EReal) ≤ coverEntropy B.f (B.phase j.val) :=
  S.entropy h j Subset.rfl

end Cyclic.Strips
