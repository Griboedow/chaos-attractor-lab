import Attraction
import Mathlib.Topology.Connected.Clopen
import Mathlib.Dynamics.TopologicalEntropy.NetEntropy
import Mathlib.Tactic.Linarith

/-!
Cyclic trapping from a single return block. No invertibility of the
ambient map is required. Early separation is tested only against the
initial block, even when the return time is large.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Cyclic

structure Block (X : Type*) [MetricSpace X] where
  f : X → X
  continuous : Continuous f
  k : ℕ
  positive : 0 < k
  N : Set X
  compact : IsCompact N
  connected : IsConnected N
  inward : MapsTo f^[k] N (interior N)
  early : ∀ i : ℕ, 0 < i → i < k → Disjoint N (f^[i] '' N)

namespace Block

variable {X : Type*} [MetricSpace X] (B : Block X)

def trap : Chaos.Trap X :=
  ⟨B.f^[B.k],B.N,B.connected.nonempty,B.compact,(B.continuous.iterate _).continuousOn,B.inward⟩

def phase (i : ℕ) := B.f^[i] '' B.trap.core

def attractor := ⋃ i : Fin B.k, B.phase i.val

def neighborhood := ⋃ j ≤ B.k, B.f^[j] ⁻¹' interior B.N

/-- Uniform entry in every neighborhood of a compact trapping core
rules out a splitting of the core if the original block is connected. -/
theorem core_connected : IsConnected B.trap.core := by
  refine ⟨B.trap.core_nonempty,isPreconnected_iff_subset_of_disjoint_closed.mpr ?_⟩
  intro u v hu hv hc hd
  have cc := B.trap.core_compact.isClosed
  have hs : Disjoint (B.trap.core ∩ u) (B.trap.core ∩ v) := by
    refine disjoint_left.mpr fun x hx hy => ?_
    have h : x ∈ B.trap.core ∩ (u ∩ v) := ⟨hx.1,hx.2,hy.2⟩
    rwa [hd] at h
  obtain ⟨U,V,ho,ho',su,sv,sep⟩ := normal_separation (cc.inter hu) (cc.inter hv) hs
  have cov : B.trap.core ⊆ U ∪ V := by
    intro x hx
    exact (hc hx).imp (fun h => su ⟨hx,h⟩) (fun h => sv ⟨hx,h⟩)
  obtain ⟨n,hn⟩ := B.trap.uniform _ (ho.union ho') cov
  have st : IsConnected (B.trap.stage n) :=
    B.connected.image _ (((B.continuous.iterate _).iterate n).continuousOn)
  have he : B.trap.stage n ∩ (U ∩ V) = ∅ :=
    eq_empty_of_forall_notMem fun _ h => disjoint_left.mp sep h.2.1 h.2.2
  have sub : B.trap.core ⊆ B.trap.stage n := iInter_subset _ _
  rcases isPreconnected_iff_subset_of_disjoint.mp st.2 U V ho ho'
      (hn n le_rfl).image_subset he with h|h
  · exact Or.inl fun x hx => (hc hx).resolve_right
      (fun he => disjoint_left.mp sep (h (sub hx)) (sv ⟨hx,he⟩))
  · exact Or.inr fun x hx => (hc hx).resolve_left
      (fun he => disjoint_left.mp sep (su ⟨hx,he⟩) (h (sub hx)))

theorem phase_connected (i : ℕ) : IsConnected (B.phase i) :=
  B.core_connected.image _ (B.continuous.iterate _).continuousOn

theorem phase_compact (i : ℕ) : IsCompact (B.phase i) :=
  B.trap.core_compact.image (B.continuous.iterate _)

theorem compact_attractor : IsCompact B.attractor :=
  isCompact_iUnion fun i => B.phase_compact i.val

theorem phase_zero : B.phase 0 = B.trap.core := by simp [phase]

theorem phase_k : B.phase B.k = B.trap.core := B.trap.invariant

theorem advance (i j : ℕ) : B.f^[i] '' B.phase j = B.phase (i+j) := by
  rw [phase,image_image,phase,iterate_add]
  rfl

theorem cycle (i : ℕ) : B.phase (i+B.k) = B.phase i := by
  rw [← B.advance,B.phase_k]
  rfl

theorem phase_step (i : ℕ) : B.f '' B.phase i = B.phase (i+1) := by
  rw [Nat.add_comm]
  exact B.advance 1 i

theorem sub (i : ℕ) (hi : i < B.k) : B.phase i ⊆ B.attractor :=
  subset_iUnion (fun j : Fin B.k => B.phase j.val) ⟨i,hi⟩

theorem core_sub : B.trap.core ⊆ B.attractor := B.phase_zero ▸ B.sub 0 B.positive

theorem invariant : B.f '' B.attractor = B.attractor := by
  rw [attractor,image_iUnion]
  apply Subset.antisymm
  · apply iUnion_subset
    intro i
    rw [phase_step]
    rcases (show i.val+1 ≤ B.k from i.isLt).eq_or_lt with he|hl
    · rw [he,phase_k]
      exact B.core_sub
    · exact B.sub _ hl
  · apply iUnion_subset
    rintro ⟨i,hi⟩
    cases i with
    | zero =>
      have hk := B.positive
      let j : Fin B.k := ⟨B.k-1,by omega⟩
      apply subset_iUnion_of_subset j
      rw [phase_step,show j.val+1 = B.k by dsimp [j]; omega,phase_k]
      exact B.phase_zero.le
    | succ i =>
      apply subset_iUnion_of_subset (⟨i,by omega⟩ : Fin B.k)
      rw [phase_step]

theorem disjoint_ordered {i j : ℕ} (h : i < j) (hj : j < B.k) :
    Disjoint (B.phase i) (B.phase j) := by
  apply disjoint_left.mpr
  intro x hx hy
  let d := B.k-j
  have h1 : B.f^[d] x ∈ B.phase (d+i) := (B.advance _ _).le ⟨x,hx,rfl⟩
  have h2 : B.f^[d] x ∈ B.phase (d+j) := (B.advance _ _).le ⟨x,hy,rfl⟩
  rw [show d+j = B.k by dsimp [d]; omega,B.phase_k] at h2
  have hd := B.early (d+i) (by dsimp [d]; omega) (by dsimp [d]; omega)
  exact disjoint_left.mp hd (B.trap.core_subset h2) (image_mono B.trap.core_subset h1)

theorem disjoint {i j : Fin B.k} (h : i ≠ j) :
    Disjoint (B.phase i.val) (B.phase j.val) := by
  rcases lt_or_gt_of_ne h with hl|hl
  · exact B.disjoint_ordered hl j.isLt
  · exact (B.disjoint_ordered hl i.isLt).symm

theorem component (i : Fin B.k) {x : X} (hx : x ∈ B.phase i.val) :
    connectedComponentIn B.attractor x = B.phase i.val := by
  let K := connectedComponentIn B.attractor x
  let L := ⋃ j : {j : Fin B.k // j ≠ i}, B.phase j.val.val
  have hL : IsClosed L := isClosed_iUnion_of_finite fun j => (B.phase_compact _).isClosed
  have sub : K ⊆ B.attractor := connectedComponentIn_subset _ _
  have mem : x ∈ K := mem_connectedComponentIn (B.sub _ i.isLt hx)
  have split : Disjoint L (B.phase i.val) := by
    refine disjoint_left.mpr ?_
    intro z hz h
    obtain ⟨j,hj⟩ := mem_iUnion.mp hz
    exact disjoint_left.mp (B.disjoint j.property) hj h
  have cov : K ⊆ L ∪ B.phase i.val := by
    intro z hz
    obtain ⟨j,hj⟩ := mem_iUnion.mp (sub hz)
    by_cases h : j = i
    · exact Or.inr (h ▸ hj)
    · exact Or.inl (mem_iUnion.mpr ⟨⟨j,h⟩,hj⟩)
  have sep : K ∩ (L ∩ B.phase i.val) = ∅ :=
    eq_empty_of_forall_notMem fun _ h => disjoint_left.mp split h.2.1 h.2.2
  have h := isPreconnected_iff_subset_of_disjoint_closed.mp
    (show IsPreconnected K from isPreconnected_connectedComponentIn) L _ hL
    (B.phase_compact _).isClosed cov sep
  exact Subset.antisymm (h.resolve_left fun hl => disjoint_left.mp split (hl mem) hx)
    ((B.phase_connected _).2.subset_connectedComponentIn hx (B.sub _ i.isLt))

theorem component_count :
    (connectedComponentIn B.attractor '' B.attractor).ncard = B.k := by
  let f := fun i : Fin B.k => B.phase i.val
  have inj : Injective f := by
    intro i j e
    by_contra h
    obtain ⟨x,hx⟩ := (B.phase_connected i.val).nonempty
    exact disjoint_left.mp (B.disjoint h) hx (show x ∈ f j from e ▸ (show x ∈ f i from hx))
  have he : connectedComponentIn B.attractor '' B.attractor = f '' univ := by
    apply Subset.antisymm
    · rintro _ ⟨x,hx,rfl⟩
      obtain ⟨i,hi⟩ := mem_iUnion.mp hx
      exact ⟨i,mem_univ _,(B.component i hi).symm⟩
    · rintro _ ⟨i,_,rfl⟩
      obtain ⟨x,hx⟩ := (B.phase_connected i.val).nonempty
      exact ⟨x,B.sub _ i.isLt hx,B.component i hx⟩
  rw [he,ncard_image_of_injective _ inj,ncard_univ,Nat.card_eq_fintype_card,Fintype.card_fin]

theorem open_neighborhood : IsOpen B.neighborhood :=
  isOpen_iUnion fun j => isOpen_iUnion fun _ =>
    isOpen_interior.preimage (B.continuous.iterate j)

theorem inside : B.attractor ⊆ B.neighborhood := by
  intro x hx
  obtain ⟨i,hi⟩ := mem_iUnion.mp hx
  have he : B.f^[B.k-i.val] x ∈ B.phase (B.k-i.val+i.val) :=
    (B.advance _ _).le ⟨x,hi,rfl⟩
  rw [Nat.sub_add_cancel i.isLt.le,B.phase_k] at he
  exact mem_iUnion.mpr ⟨_,mem_iUnion.mpr ⟨Nat.sub_le B.k i.val,B.trap.core_inside he⟩⟩

theorem uniform (V : Set X) (ho : IsOpen V) (hv : B.attractor ⊆ V) :
    ∃ M : ℕ, ∀ n ≥ M, MapsTo (B.f^[n]) B.neighborhood V := by
  let W := ⋂ i : Fin B.k, B.f^[i.val] ⁻¹' V
  have hw : IsOpen W := isOpen_iInter_of_finite fun i => ho.preimage (B.continuous.iterate _)
  have hc : B.trap.core ⊆ W :=
    fun x hx => mem_iInter.mpr fun i => hv (B.sub _ i.isLt ⟨x,hx,rfl⟩)
  obtain ⟨m,hm⟩ := B.trap.uniform W hw hc
  refine ⟨m*B.k+B.k,?_⟩
  intro n hn x hx
  obtain ⟨j,hj⟩ := mem_iUnion.mp hx
  obtain ⟨hj,hx⟩ := mem_iUnion.mp hj
  let a := (n-j)/B.k
  let i : Fin B.k := ⟨(n-j)%B.k,Nat.mod_lt _ B.positive⟩
  have ha : m ≤ a := (Nat.le_div_iff_mul_le B.positive).mpr (by omega)
  have hs : B.f^[i.val] ((B.f^[B.k])^[a] (B.f^[j] x)) ∈ V :=
    mem_iInter.mp (hm a ha (interior_subset hx)) i
  have he : i.val + B.k*a + j = n := by
    change (n-j)%B.k+B.k*((n-j)/B.k)+j = n
    rw [Nat.mod_add_div,Nat.sub_add_cancel (by omega)]
  rw [← iterate_mul,← iterate_add_apply,← iterate_add_apply,he] at hs
  exact hs

theorem attraction :
    B.attractor.Nonempty ∧ IsCompact B.attractor ∧ B.f '' B.attractor = B.attractor ∧
    IsOpen B.neighborhood ∧ B.attractor ⊆ B.neighborhood ∧
    (∀ V, IsOpen V → B.attractor ⊆ V →
      ∃ M : ℕ, ∀ n ≥ M, MapsTo (B.f^[n]) B.neighborhood V) ∧
    (connectedComponentIn B.attractor '' B.attractor).ncard = B.k :=
  ⟨B.trap.core_nonempty.mono B.core_sub,B.compact_attractor,B.invariant,
    B.open_neighborhood,B.inside,B.uniform,B.component_count⟩

end Block
end Cyclic
