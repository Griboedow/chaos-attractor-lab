import CyclicCore

/-!
Restrict a continuous crossing path through any prescribed finite
chain of strip crossings. No monotonicity on the intervening arcs is
required.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Cyclic

def Across (l r x y : ℝ) := (x ≤ l ∧ r ≤ y) ∨ (y ≤ l ∧ r ≤ x)

theorem Across.symm {l r x y} (h : Across l r x y) : Across l r y x := Or.symm h

/-- Cut a path between a last hit on the left and a first hit on
the right. No monotonicity of the longitudinal coordinate is needed. -/
theorem subarc {f : ℝ → ℝ} (hf : Continuous f) {a b l r : ℝ}
    (hab : a ≤ b) (hl : f a ≤ l) (hr : r ≤ f b) (hle : l < r) :
    ∃ s t, s ≤ t ∧ Icc s t ⊆ Icc a b ∧ f s = l ∧ f t = r ∧
      MapsTo f (Icc s t) (Icc l r) := by
  obtain ⟨y,hy,ey⟩ := intermediate_value_Icc hab hf.continuousOn ⟨hl.trans hle.le,hr⟩
  obtain ⟨x,hx,ex⟩ := intermediate_value_Icc hy.1 hf.continuousOn ⟨hl,hle.le.trans_eq ey.symm⟩
  let L := Icc a y ∩ f ⁻¹' ({l} : Set ℝ)
  have hc : IsCompact L := isCompact_Icc.inter_right (isClosed_singleton.preimage hf)
  obtain ⟨s,⟨hs,es⟩,ms⟩ := hc.exists_isMaxOn ⟨x,hx,ex⟩ continuous_id.continuousOn
  change f s = l at es
  let R := Icc s y ∩ f ⁻¹' ({r} : Set ℝ)
  have hc' : IsCompact R := isCompact_Icc.inter_right (isClosed_singleton.preimage hf)
  obtain ⟨t,⟨ht,et⟩,mt⟩ := hc'.exists_isMinOn ⟨y,⟨hs.2,le_rfl⟩,ey⟩ continuous_id.continuousOn
  change f t = r at et
  refine ⟨s,t,ht.1,Icc_subset_Icc hs.1 (ht.2.trans hy.2),es,et,?_⟩
  rintro z ⟨hz,hz'⟩
  constructor
  · by_contra! h
    obtain ⟨w,hw,ew⟩ := intermediate_value_Icc hz' hf.continuousOn ⟨h.le,hle.le.trans_eq et.symm⟩
    have hu : w ≤ s := ms (show w ∈ L from ⟨⟨(hs.1.trans hz).trans hw.1,hw.2.trans ht.2⟩,ew⟩)
    exact h.ne ((congrArg f (le_antisymm (hw.1.trans hu) hz)).trans es)
  · by_contra! h
    obtain ⟨w,hw,ew⟩ := intermediate_value_Icc hz hf.continuousOn ⟨es.le.trans hle.le,h.le⟩
    have hu : t ≤ w := mt (show w ∈ R from ⟨⟨hw.1,(hw.2.trans hz').trans ht.2⟩,ew⟩)
    exact h.ne' ((congrArg f (le_antisymm hz' (hu.trans hw.2))).trans et)

theorem trim {f : ℝ → ℝ} (hf : Continuous f) {a b l r : ℝ}
    (hab : a ≤ b) (h : Across l r (f a) (f b)) (hle : l < r) :
    ∃ s t, s ≤ t ∧ Icc s t ⊆ Icc a b ∧
      ((f s = l ∧ f t = r) ∨ (f t = l ∧ f s = r)) ∧ MapsTo f (Icc s t) (Icc l r) := by
  rcases h with h|h
  · obtain ⟨s,t,hst,hs,es,et,hm⟩ := subarc hf hab h.1 h.2 hle
    exact ⟨s,t,hst,hs,Or.inl ⟨es,et⟩,hm⟩
  · obtain ⟨s,t,hst,hs,es,et,hm⟩ := subarc hf.neg hab
      (neg_le_neg h.2) (neg_le_neg h.1) (neg_lt_neg hle)
    refine ⟨s,t,hst,hs,Or.inr ⟨neg_injective et,neg_injective es⟩,?_⟩
    exact fun z hz => ⟨neg_le_neg_iff.mp (hm hz).2,neg_le_neg_iff.mp (hm hz).1⟩


variable {X : Type*} [MetricSpace X]

def Faces (p : X → ℝ) (N : Set X) (R : X → X) (l r u v : ℝ) :=
  ∀ x ∈ N, ∀ y ∈ N, p x = l → p y = r → Across u v (p (R x)) (p (R y))

/-- Each row specifies one initial interval, any number of intermediate
intervals, and a common target. Orientation can change at each step. -/
def Chain (p : X → ℝ) (N : Set X) (R : X → X) : ℕ → ℝ → ℝ → ℝ → ℝ → Prop
  | 0, l, r, u, v => l < r ∧ l = u ∧ r = v
  | n+1, l, r, u, v => l < r ∧ ∃ c d, Faces p N R l r c d ∧ Chain p N R n c d u v

omit [MetricSpace X] in
theorem single {p : X → ℝ} {N : Set X} {R : X → X} {l r u v : ℝ}
    (hl : l < r) (hu : u < v) (hf : Faces p N R l r u v) : Chain p N R 1 l r u v :=
  ⟨hl,u,v,hf,hu,rfl,rfl⟩

theorem follow {p : X → ℝ} (hp : Continuous p) {N : Set X} {R : X → X}
    (hr : Continuous R) (hm : MapsTo R N N) {n : ℕ} {l r u v : ℝ}
    (h : Chain p N R n l r u v) {a b : ℝ} {γ : ℝ → X}
    (hab : a ≤ b) (hc : Continuous γ) (hs : MapsTo γ (Icc a b) N)
    (ho : Across l r (p (γ a)) (p (γ b))) :
    ∃ s t, s ≤ t ∧ Icc s t ⊆ Icc a b ∧ MapsTo (p ∘ γ) (Icc s t) (Icc l r) ∧
      Across u v (p (R^[n] (γ s))) (p (R^[n] (γ t))) := by
  induction n generalizing l r a b γ with
  | zero =>
    rw [Chain] at h
    obtain ⟨hl,rfl,rfl⟩ := h
    obtain ⟨s,t,hst,sub,he,hv⟩ := trim (hp.comp hc) hab ho hl
    exact ⟨s,t,hst,sub,hv,he.imp (fun h => ⟨h.1.le,h.2.ge⟩) (fun h => ⟨h.1.le,h.2.ge⟩)⟩
  | succ n ih =>
    rw [Chain] at h
    obtain ⟨hl,c,d,hf,hh⟩ := h
    obtain ⟨s,t,hst,sub,he,hv⟩ := trim (hp.comp hc) hab ho hl
    have h1 := hs (sub (left_mem_Icc.mpr hst))
    have h2 := hs (sub (right_mem_Icc.mpr hst))
    have h3 : Across c d (p (R (γ s))) (p (R (γ t))) := by
      rcases he with he|he
      · exact hf _ h1 _ h2 he.1 he.2
      · exact (hf _ h2 _ h1 he.1 he.2).symm
    obtain ⟨x,y,hxy,sub',_,ho'⟩ := ih hh hst (hr.comp hc) (hm.comp (hs.mono_left sub)) h3
    exact ⟨_,_,hxy,sub'.trans sub,hv.mono_left sub',ho'⟩

end Cyclic
