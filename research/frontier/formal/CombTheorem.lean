import CombRigidity
import CombScales
import CombCounts
import CombDendrite

/-!
Main theorem. For every error tolerance, a family indexed by all binary
sequences has pairwise nonhomeomorphic attracting sets. Every pair of
maps stays within the prescribed error, simultaneously for every common
initial condition and every forward time. Their scalar observations agree
exactly. A single residual set of phases sees every attractor.
-/

open Set Function Metric Filter Topology Dynamics
noncomputable section
namespace Comb
namespace Tree

def update (b : Code) := Code.map (tiles b)

def Law (f : Plane → Plane) (X : Set Plane) : Prop :=
  Continuous f ∧ X.Nonempty ∧ Dendrite X ∧
  X ⊆ interior N ∧ MapsTo f N (interior N) ∧ f '' X = X ∧
  (⋂ n : ℕ, f^[n] '' N) = X ∧
  (∀ p : Plane, ∀ n : ℕ, infDist (f^[n] p) X ≤ (1/4)^n * infDist p X) ∧
  (∀ M : ℝ, ∀ U, IsOpen U → X ⊆ U →
    ∃ k : ℕ, ∀ n ≥ k, ∀ p : Plane, infDist p X ≤ M → f^[n] p ∈ U) ∧
  (∀ U, IsOpen U → (X ∩ U).Nonempty →
    (∃ k : ℕ, ∀ n ≥ k, f^[n] '' (X ∩ U) = X) ∧
    (∃ p ∈ X ∩ U, ∃ n : ℕ, 0 < n ∧ f^[n] p = p)) ∧
  (∀ n : ℕ, BijOn S {p ∈ X | f^[n+1] p = p} {s ∈ I | T^[n+1] s = s}) ∧
  (∀ n : ℕ, 0 < n → {p | f^[n] p = p}.ncard = 4^n - 3^n + 1) ∧
  coverEntropy f X = (Real.log 4 : EReal) ∧ 0 < coverEntropy f X ∧
  {p | Fork X p 3}.Infinite

theorem law (b : Code) : Law (update b) (A b) := by
  let c : Code := tiles b
  have hc : c 0 = false := first_tile b
  refine ⟨c.cont,c.nonempty,dendrite b,c.inside hc,c.inward hc,c.invariant hc,
    c.core hc,c.exponential hc,fun M _ => c.basin hc M,fun _ => c.exact_periodic hc,
    c.fixed_bijection hc,fun _ => c.global_count hc,c.entropy hc,?_,infinitely_many b⟩
  change 0 < coverEntropy c.map c.K
  rw [c.entropy hc,EReal.coe_pos]
  exact Real.log_pos (by norm_num)

def embed (a : Code) (m : ℕ) (b : Code) : Code :=
  fun i => if i < m then a i else b (i-m)

theorem embed_injective (a : Code) (m : ℕ) : Injective (embed a m) := by
  intro b c h
  funext i
  have he := congrFun h (i+m)
  simpa [embed] using he

theorem arbitrary_precision (a : Code) {ε : ℝ} (hε : 0 < ε) :
    ∃ m : ℕ, ∀ b c : Code, ∀ p : Plane, ∀ n : ℕ,
      dist ((update (embed a m b))^[n] p) ((update (embed a m c))^[n] p) < ε := by
  obtain ⟨m,hm⟩ := (r_tendsto.eventually (gt_mem_nhds hε)).exists
  refine ⟨m,fun b c p n => ?_⟩
  have hh : ∀ i < m, embed a m b i = embed a m c i := fun i hi => by simp [embed,hi]
  apply (Code.orbit_gap _ _ _ (common_prefix _ _ m hh) p n).trans_lt
  rw [r_succ (m+1),r_succ m]
  linarith

theorem codes_uncountable : Uncountable Code := by
  apply uncountable_iff_forall_not_surjective.mpr
  intro f h
  obtain ⟨i,hi⟩ := h (fun n => !(f n n))
  have he := congrFun hi i
  change f i i = !(f i i) at he
  cases e : f i i <;> simp [e] at he

theorem continuum (a : Code) {ε : ℝ} (hε : 0 < ε) :
    IsCompact N ∧ Uncountable Code ∧ ∃ (f : Code → Plane → Plane) (X : Code → Set Plane),
    (∀ b, Law (f b) (X b)) ∧
    (∀ b c, b ≠ c → ¬Nonempty (X b ≃ₜ X c)) ∧
    (∀ b c, ∀ p : Plane, ∀ n : ℕ,
      S ((f b)^[n] p) = S ((f c)^[n] p) ∧ dist ((f b)^[n] p) ((f c)^[n] p) < ε) ∧
    (∀ b c, range (fun p : Plane => dist (f b p) (f c p)) =
      Icc 0 (hausdorffDist (X b) (X c))) ∧
    (∃ G : Set I, IsGδ G ∧ Dense G ∧ ∀ t ∈ G, ∀ p : Plane, S p = t →
      (∀ b, ∀ U, IsOpen U → (X b ∩ U).Nonempty → ∀ m : ℕ, ∃ n ≥ m, (f b)^[n] p ∈ U) ∧
      (∀ b c, let u := fun n => dist ((f b)^[n] p) ((f c)^[n] p)
              {z | Code.Accumulates u z} = Icc 0 (hausdorffDist (X b) (X c)) ∧
              limsup u atTop = hausdorffDist (X b) (X c))) ∧
    (∃ d, X d = A a ∧ f d = update a) := by
  obtain ⟨m,hm⟩ := arbitrary_precision a hε
  obtain ⟨G,ho,hd,hs,hv⟩ := common_visits
  have he : embed a m (fun i => a (i+m)) = a := by
    funext i
    unfold embed
    split
    · rfl
    · rename_i h
      simp only [Nat.sub_add_cancel (not_lt.mp h)]
  refine ⟨isCompact_Icc.prod isCompact_Icc,codes_uncountable,
    fun b => update (embed a m b),fun b => A (embed a m b),fun _ => law _,
    fun _ _ h => different (fun e => h (embed_injective a m e)),
    fun b c p n => ⟨Code.same_observation _ _ p n,hm b c p n⟩,
    fun _ _ => Code.one_step _ _,⟨G,ho,hd,?_⟩,
    ⟨fun i => a (i+m),congrArg A he,congrArg update he⟩⟩
  intro t ht p hp
  have ht' : S p ∈ I := hp.symm ▸ t.property
  have hu : Visits (S p) := hp.symm ▸ hs t ht
  have first (b : Code) := first_tile (embed a m b)
  refine ⟨fun b => hv t ht _ (first b) p hp,fun b c => ?_⟩
  exact ⟨Code.spectrum _ _ (first b) (first c) p ht' hu,
    Code.sharp_limsup _ _ (first b) (first c) p ht' hu⟩

end Tree
end Comb
