import CyclicWords

/-!
For finite alphabets the infinite itineraries define a continuous
factor onto the full one-sided shift. The domain can be made compact
and invariant with equality under the complete strip return.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Cyclic.Strips

variable {X D : Type*} [MetricSpace X] {B : Block X} (S : Strips B D)

def region (i : D) := S.p ⁻¹' Icc (S.l i) (S.r i)

def survivors :=
  B.trap.core ∩ ⋂ i : ℕ, (S.jump^[i]) ⁻¹' ⋃ d : D, S.region d

theorem jump_cont : Continuous S.jump := B.continuous.iterate _

theorem compact_survivors [Fintype D] : IsCompact S.survivors := by
  apply B.trap.core_compact.inter_right
  apply isClosed_iInter
  intro i
  exact (isClosed_iUnion_of_finite fun d =>
    isClosed_Icc.preimage S.continuous).preimage (S.jump_cont.iterate i)

theorem survives : MapsTo S.jump S.survivors S.survivors := by
  intro x hx
  exact ⟨S.jump_stays hx.1,mem_iInter.mpr fun i => mem_iInter.mp hx.2 (i+1)⟩

def shift (w : ℕ → D) (i : ℕ) := w (i+1)

variable [Nonempty D]

open Classical in
def letter (x : X) := if h : ∃ i, x ∈ S.region i then h.choose else Classical.arbitrary D

def code (x : X) (i : ℕ) := S.letter (S.jump^[i] x)

theorem commutes : Semiconj S.code S.jump shift := fun _ => rfl

omit [Nonempty D] in
theorem unique {x : X} {d e : D} (hd : x ∈ S.region d) (he : x ∈ S.region e) : d = e := by
  by_contra h
  rcases S.gap d e h with h|h
  · exact h.not_ge (he.1.trans hd.2)
  · exact h.not_ge (hd.1.trans he.2)

theorem assigned {x : X} {i : D} (h : x ∈ S.region i) : S.letter x = i := by
  have he : ∃ d, x ∈ S.region d := ⟨i,h⟩
  rw [letter,dif_pos he]
  exact S.unique he.choose_spec h

theorem recognized {x : X} (hx : x ∈ S.survivors) (i : ℕ) :
    S.jump^[i] x ∈ S.region (S.code x i) := by
  obtain ⟨d,hd⟩ := mem_iUnion.mp (mem_iInter.mp hx.2 i)
  have he : S.jump^[i] x ∈ S.region d := hd
  rw [code,S.assigned he]
  exact he

theorem codes_onto (w : ℕ → D) : ∃ x ∈ S.survivors, S.code x = w := by
  obtain ⟨x,hx,hw⟩ := S.itinerary w
  exact ⟨x,⟨hx,mem_iInter.mpr fun i => mem_iUnion.mpr ⟨_,hw i⟩⟩,
    funext fun i => S.assigned (hw i)⟩

variable [Fintype D] [TopologicalSpace D]

theorem continuous_code : ContinuousOn S.code S.survivors := by
  obtain ⟨ε,hε,hs⟩ := S.separation
  apply continuousOn_pi.mpr
  intro i x hx
  apply continuousWithinAt_const.congr_of_eventuallyEq _ rfl
  have h := (S.jump_cont.iterate i).continuousAt (x:=x)
  have hv := h.eventually (ball_mem_nhds _ hε)
  filter_upwards [self_mem_nhdsWithin,mem_nhdsWithin_of_mem_nhds hv] with y hy hn
  have mx := B.trap.core_subset (S.jump_stays.iterate i hx.1)
  have my := B.trap.core_subset (S.jump_stays.iterate i hy.1)
  exact not_not.mp fun hne => (mem_ball.mp hn).not_ge
    (hs _ my _ mx _ _ (S.recognized hy i) (S.recognized hx i) hne)

/-- A compact invariant subset of phase zero carries the full shift. -/
theorem full_shift [T1Space D] :
    ∃ K ⊆ B.trap.core, IsCompact K ∧ S.jump '' K = K ∧
      ContinuousOn S.code K ∧ S.code '' K = univ ∧ Semiconj S.code S.jump shift := by
  let g : S.survivors → S.survivors := fun x => ⟨S.jump x.val,S.survives x.property⟩
  let q : S.survivors → ℕ → D := fun x => S.code x.val
  have cg : Continuous g := (S.jump_cont.comp continuous_subtype_val).subtype_mk _
  have cq : Continuous q :=
    continuousOn_iff_continuous_restrict.mp S.continuous_code
  obtain ⟨x,hx,_⟩ := S.codes_onto (fun _ => Classical.arbitrary D)
  letI : Nonempty S.survivors := ⟨⟨x,hx⟩⟩
  letI : CompactSpace S.survivors := isCompact_iff_compactSpace.mp S.compact_survivors
  let T : Chaos.Trap S.survivors :=
    ⟨g,univ,univ_nonempty,isCompact_univ,cg.continuousOn,by simp [MapsTo]⟩
  have all (n : ℕ) (w : ℕ → D) : w ∈ q '' T.stage n := by
    induction n generalizing w with
    | zero =>
      obtain ⟨a,ha,he⟩ := S.codes_onto w
      exact ⟨⟨a,ha⟩,by rw [T.stage_zero]; exact mem_univ _,he⟩
    | succ n ih =>
      let v := fun i : ℕ => w (i-1)
      obtain ⟨a,ha,he⟩ := ih v
      rw [T.stage_succ]
      refine ⟨g a,⟨a,ha,rfl⟩,?_⟩
      change shift (q a) = w
      rw [he]
      exact funext fun _ => rfl
  let K := Subtype.val '' T.core
  have sub : K ⊆ S.survivors := by rintro _ ⟨a,_,rfl⟩; exact a.property
  refine ⟨K,sub.trans inter_subset_left,T.core_compact.image continuous_subtype_val,?_,
    S.continuous_code.mono sub,eq_univ_of_forall fun w => ?_,S.commutes⟩
  · have hh := congrArg (fun Z => Subtype.val '' Z) T.invariant
    dsimp only at hh
    rw [image_image] at hh
    rw [show K = Subtype.val '' T.core from rfl,image_image]
    exact hh
  · obtain ⟨a,ha,he⟩ := T.lift cq.continuousOn w (fun n => all n w)
    exact ⟨_,⟨a,ha,rfl⟩,he⟩

end Cyclic.Strips
