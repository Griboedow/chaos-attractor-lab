import PolynomialWindow
import CyclicShift

/-! Compactness transfers every inequality to nearby planar maps. -/
open Set Function Filter Topology Cyclic
noncomputable section
namespace PolynomialWindow

abbrev Plane := ℝ × ℝ

variable {T : Type*} [TopologicalSpace T] {p : T}

theorem tube {X : Type*} [TopologicalSpace X] {K : Set X} (hk : IsCompact K)
    {P : T → X → Prop} (ho : IsOpen {z : T × X | P z.1 z.2})
    (hp : ∀ x ∈ K, P p x) : ∀ᶠ t in 𝓝 p, ∀ x ∈ K, P t x := by
  obtain ⟨U,V,hu,_,hs,ht,hc⟩ := generalized_tube_lemma isCompact_singleton hk ho
    (by rintro ⟨x,y⟩ ⟨(rfl : x = p),hy⟩; exact hp y hy)
  filter_upwards [hu.mem_nhds (hs (mem_singleton p))] with t ht'
  exact fun x hx => hc (show (t,x) ∈ U ×ˢ V from ⟨ht',ht hx⟩)

theorem iterates {F : T → Plane → Plane} (hc : Continuous (uncurry F)) (n : ℕ) :
    Continuous (fun z : T × Plane => (F z.1)^[n] z.2) := by
  induction n with
  | zero => exact continuous_snd
  | succ n ih =>
    simp only [iterate_succ_apply']
    exact hc.comp (continuous_fst.prodMk ih)

namespace Window

variable {k : ℕ} (W : Window k)

def box (M : ℝ) : Set Plane := Icc (-M) M ×ˢ Icc (-W.B) W.B

def left (i : Bool) := if i then W.a else -W.b
def right (i : Bool) := if i then W.b else -W.a

def strict (x y : ℝ) := (x < -W.b ∧ W.b < y) ∨ (y < -W.b ∧ W.b < x)

theorem strict_faces (hk : 0 < k) (i : Bool) :
    W.strict ((Q W.d)^[k*2] (W.left i)) ((Q W.d)^[k*2] (W.right i)) := by
  have he (x : ℝ) : (Q W.d)^[k*2] (-x) = (Q W.d)^[k*2] x := by
    obtain ⟨j,hj⟩ := Nat.exists_eq_succ_of_ne_zero (show k*2 ≠ 0 by omega)
    rw [hj,iterate_succ_apply,iterate_succ_apply, show Q W.d (-x) = Q W.d x by
      unfold Q; ring]
  cases i
  · simp only [left,right,Bool.false_eq_true,if_false,he,strict]
    rcases W.faces with h|h
    · exact Or.inr h
    · exact Or.inl ⟨h.2,h.1⟩
  · simp only [left,right,if_true,strict]
    rcases W.faces with h|h
    · exact Or.inl h
    · exact Or.inr ⟨h.2,h.1⟩

structure Tests (M : ℝ) (f : Plane → Plane) : Prop where
  inward : ∀ x ∈ W.box M, f^[k] x ∈ interior (W.box M)
  early : ∀ j ∈ Ioo 0 k, ∀ x ∈ W.box M, f^[j] x ∉ W.box M
  crossing : ∀ i, ∀ z ∈ Icc (-M) M ×ˢ Icc (-M) M,
    W.strict (f^[k*2] (z.1,W.left i)).2 (f^[k*2] (z.2,W.right i)).2

theorem robust (hk : 0 < k) {F : T → Plane → Plane} (hc : Continuous (uncurry F))
    {M c : ℝ} (hm : c ∈ Ioo (-M) M) (he : ∀ z, F p z = (c,Q W.d z.2)) :
    ∀ᶠ t in 𝓝 p, W.Tests M (F t) := by
  have proj (n : ℕ) (z : Plane) : ((F p)^[n] z).2 = (Q W.d)^[n] z.2 :=
    (show Semiconj Prod.snd (F p) (Q W.d) from fun z => by rw [he]).iterate_right n z
  have fst (n : ℕ) (hn : 0 < n) (z : Plane) : ((F p)^[n] z).1 = c := by
    cases n with
    | zero => omega
    | succ n => rw [iterate_succ_apply',he]
  have hK : IsCompact (W.box M) := isCompact_Icc.prod isCompact_Icc
  have h1 : ∀ᶠ t in 𝓝 p, ∀ z ∈ W.box M, (F t)^[k] z ∈ interior (W.box M) := by
    apply tube hK
    · exact (isOpen_interior.preimage (iterates hc k))
    intro z hz
    rw [box,interior_prod_eq,interior_Icc,interior_Icc,mem_prod,fst k hk,proj]
    exact ⟨hm,(W.trap z.2 hz.2).1⟩
  have h2 : ∀ᶠ t in 𝓝 p, ∀ j ∈ Ioo 0 k, ∀ z ∈ W.box M, (F t)^[j] z ∉ W.box M := by
    apply (eventually_all_finite (finite_Ioo 0 k)).mpr
    intro j hj
    apply tube hK
    · exact (hK.isClosed.isOpen_compl.preimage (iterates hc j))
    intro z hz h
    have hh := h.2
    rw [proj] at hh
    exact (W.trap z.2 hz.2).2 j hj.1 hj.2 hh
  have h3 : ∀ᶠ t in 𝓝 p, ∀ i, ∀ z ∈ Icc (-M) M ×ˢ Icc (-M) M,
      W.strict ((F t)^[k*2] (z.1,W.left i)).2 ((F t)^[k*2] (z.2,W.right i)).2 := by
    apply eventually_all.mpr
    intro i
    apply tube (isCompact_Icc.prod isCompact_Icc)
    · have hL : Continuous (fun z : T × Plane =>
          ((F z.1)^[k*2] (z.2.1,W.left i)).2) :=
        ((iterates hc _).comp (continuous_fst.prodMk (continuous_snd.fst.prodMk
          continuous_const))).snd
      have hR : Continuous (fun z : T × Plane =>
          ((F z.1)^[k*2] (z.2.2,W.right i)).2) :=
        ((iterates hc _).comp (continuous_fst.prodMk (continuous_snd.snd.prodMk
          continuous_const))).snd
      exact ((isOpen_lt hL continuous_const).inter (isOpen_lt continuous_const hR)).union
        ((isOpen_lt hR continuous_const).inter (isOpen_lt continuous_const hL))
    intro z _
    rw [proj,proj]
    exact W.strict_faces hk i
  filter_upwards [h1,h2,h3] with t h₁ h₂ h₃
  exact ⟨h₁,h₂,h₃⟩

end Window
end PolynomialWindow
