import CyclicCrossings

/-!
Arbitrary binary or larger alphabets. Paths survive through as many
returns as desired. A compact nested intersection then realizes every
infinite itinerary on the limiting connected component.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Cyclic

variable {X : Type*} [MetricSpace X]

structure Strips (B : Block X) (D : Type*) where
  p : X → ℝ
  continuous : Continuous p
  l : D → ℝ
  r : D → ℝ
  gap : ∀ i j, i ≠ j → r i < l j ∨ r j < l i
  low : ℝ
  high : ℝ
  inside : ∀ i, low ≤ l i ∧ r i ≤ high
  seed : ∃ (γ : ℝ → X) (a b : ℝ), a ≤ b ∧ Continuous γ ∧ MapsTo γ (Icc a b) B.N ∧
    Across low high (p (γ a)) (p (γ b))
  stride : ℕ
  depth : ℕ
  stride_pos : 0 < stride
  depth_pos : 0 < depth
  chains : ∀ i, Chain p B.N (B.f^[B.k * stride]) depth (l i) (r i) low high

namespace Strips

variable {B : Block X} {D : Type*} (S : Strips B D)

def span := B.k * S.stride * S.depth

def jump := B.f^[S.span]

theorem span_ge : B.k ≤ S.span := by
  rw [span,Nat.mul_assoc]
  exact Nat.le_mul_of_pos_right _ (Nat.mul_pos S.stride_pos S.depth_pos)

theorem span_pos : 0 < S.span := B.positive.trans_le S.span_ge

def bridge (W : Set X) (γ : ℝ → X) (a b : ℝ) :=
  a ≤ b ∧ Continuous γ ∧ MapsTo γ (Icc a b) W ∧
    Across S.low S.high (S.p (γ a)) (S.p (γ b))

theorem jump_stage (m : ℕ) : MapsTo S.jump (B.trap.stage m) (B.trap.stage (m+1)) := by
  let d := S.stride * S.depth
  have hd : 0 < d := Nat.mul_pos S.stride_pos S.depth_pos
  intro x hx
  have he : S.jump = B.trap.f^[d] := by
    rw [jump,span,Nat.mul_assoc,iterate_mul]
    rfl
  rw [he]
  apply B.trap.antitone (show m+1 ≤ d+m by omega)
  obtain ⟨y,hy,rfl⟩ := hx
  exact ⟨y,hy,iterate_add_apply _ _ _ _⟩

theorem jump_stays : MapsTo S.jump B.trap.core B.trap.core := by
  rw [jump,span,Nat.mul_assoc,iterate_mul]
  exact (mapsTo_iff_image_subset.mpr B.trap.invariant.le).iterate _

theorem step {m γ a b} (h : S.bridge (B.trap.stage m) γ a b) (i : D) :
    ∃ s t, Icc s t ⊆ Icc a b ∧ MapsTo (S.p ∘ γ) (Icc s t) (Icc (S.l i) (S.r i)) ∧
      S.bridge (B.trap.stage (m+1)) (S.jump ∘ γ) s t := by
  obtain ⟨hab,hc,hm,ho⟩ := h
  obtain ⟨h₁,h₂⟩ := S.inside i
  have hh : Across (S.l i) (S.r i) (S.p (γ a)) (S.p (γ b)) :=
    ho.imp (fun h => ⟨h.1.trans h₁,h₂.trans h.2⟩) (fun h => ⟨h.1.trans h₁,h₂.trans h.2⟩)
  have hr : MapsTo (B.f^[B.k * S.stride]) B.N B.N := by
    rw [iterate_mul]
    exact (B.inward.mono_right interior_subset).iterate _
  obtain ⟨s,t,hst,sub,hp,ht⟩ := follow S.continuous (B.continuous.iterate _) hr
    (S.chains i) hab hc (hm.mono_right (B.trap.stage_subset _)) hh
  refine ⟨s,t,sub,hp,hst,(B.continuous.iterate _).comp hc,
    (S.jump_stage m).comp (hm.mono_left sub),?_⟩
  rw [jump,span,iterate_mul]
  exact ht

theorem stages (d : D) (m : ℕ) :
    ∃ γ a b, S.bridge (B.trap.stage m) γ a b := by
  induction m with
  | zero =>
    rw [B.trap.stage_zero]
    exact S.seed
  | succ m ih =>
    obtain ⟨γ,a,b,h⟩ := ih
    obtain ⟨s,t,_,_,hs⟩ := S.step h d
    exact ⟨_,s,t,hs⟩

def follows (w : ℕ → D) (n : ℕ) :=
  ⋂ i < n, (S.p ∘ S.jump^[i]) ⁻¹' Icc (S.l (w i)) (S.r (w i))

theorem closed (w : ℕ → D) (n : ℕ) : IsClosed (S.follows w n) :=
  isClosed_iInter fun _ => isClosed_iInter fun _ =>
    isClosed_Icc.preimage (S.continuous.comp ((B.continuous.iterate _).iterate _))

theorem words (n : ℕ) (w : ℕ → D) {m γ a b}
    (h : S.bridge (B.trap.stage m) γ a b) :
    ∃ t ∈ Icc a b, γ t ∈ S.follows w n := by
  induction n generalizing m γ a b w with
  | zero => exact ⟨a,⟨le_rfl,h.1⟩,by simp [follows]⟩
  | succ n ih =>
    obtain ⟨s,t,sub,hp,hs⟩ := S.step h (w 0)
    obtain ⟨z,hz,hz'⟩ := ih (fun i => w (i+1)) hs
    refine ⟨z,sub hz,mem_iInter.mpr fun i => mem_iInter.mpr fun hi => ?_⟩
    cases i with
    | zero => exact hp hz
    | succ i =>
      exact mem_iInter.mp (mem_iInter.mp hz' i) (Nat.lt_of_succ_lt_succ hi)

/-- Realize an arbitrary infinite binary itinerary in the limiting
connected component. -/
theorem itinerary (w : ℕ → D) :
    ∃ x ∈ B.trap.core, ∀ i : ℕ, S.p (S.jump^[i] x) ∈ Icc (S.l (w i)) (S.r (w i)) := by
  let V := fun n => B.trap.stage n ∩ S.follows w n
  have hc (n : ℕ) : IsCompact (V n) := (B.trap.stage_compact n).inter_right (S.closed w n)
  have hn (n : ℕ) : (V n).Nonempty := by
    obtain ⟨γ,a,b,h⟩ := S.stages (w 0) n
    obtain ⟨t,ht,ht'⟩ := S.words n w h
    exact ⟨_,h.2.2.1 ht,ht'⟩
  have hs (n : ℕ) : V (n+1) ⊆ V n := by
    intro x hx
    refine ⟨B.trap.nested n hx.1,mem_iInter.mpr fun i => mem_iInter.mpr fun hi => ?_⟩
    exact mem_iInter.mp (mem_iInter.mp hx.2 i) (Nat.lt_succ_of_lt hi)
  obtain ⟨x,hx⟩ := IsCompact.nonempty_iInter_of_sequence_nonempty_isCompact_isClosed V hs hn
    (hc 0) (fun n => (hc n).isClosed)
  exact ⟨x,mem_iInter.mpr fun n => (mem_iInter.mp hx n).1,fun i =>
    mem_iInter.mp (mem_iInter.mp (mem_iInter.mp hx (i+1)).2 i) (Nat.lt_succ_self i)⟩


theorem separation [Fintype D] :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x ∈ B.N, ∀ y ∈ B.N, ∀ i j : D,
      S.p x ∈ Icc (S.l i) (S.r i) → S.p y ∈ Icc (S.l j) (S.r j) →
      i ≠ j → ε ≤ dist x y := by
  classical
  let a := fun k : ℕ => (1/2:ℝ)^k
  have ht : Tendsto a atTop (𝓝 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)
  have he : ∀ᶠ k in atTop, ∀ i ∈ (Finset.univ : Finset D), ∀ j ∈ (Finset.univ : Finset D),
      i ≠ j → a k ≤ S.l j - S.r i ∨ a k ≤ S.l i - S.r j := by
    apply Finset.univ.eventually_all.mpr
    intro i _
    apply Finset.univ.eventually_all.mpr
    intro j _
    by_cases h : i = j
    · exact Eventually.of_forall fun _ h' => False.elim (h' h)
    rcases S.gap i j h with h|h
    · filter_upwards [ht.eventually (gt_mem_nhds (sub_pos.mpr h))] with k hk
      exact fun _ => Or.inl hk.le
    · filter_upwards [ht.eventually (gt_mem_nhds (sub_pos.mpr h))] with k hk
      exact fun _ => Or.inr hk.le
  obtain ⟨k,hk⟩ := he.exists
  have hpos : 0 < a k := by unfold a; positivity
  obtain ⟨ε,hε,h⟩ := Metric.uniformContinuousOn_iff.mp
    (B.compact.uniformContinuousOn_of_continuous S.continuous.continuousOn) _ hpos
  refine ⟨ε,hε,?_⟩
  intro x hx y hy i j hi hj hne
  by_contra! hnear
  have hh := h _ hx _ hy hnear
  rw [Real.dist_eq,abs_lt] at hh
  rcases hk i (Finset.mem_univ _) j (Finset.mem_univ _) hne with hl|hr
  · linarith [hi.2,hj.1,hh.1]
  · linarith [hi.1,hj.2,hh.2]

end Strips
end Cyclic
