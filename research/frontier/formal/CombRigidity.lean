import CombValence

/-!
Topology recovers the bits. Homeomorphisms preserve the components of
punctured spaces. Deleting any interior joint separates all earlier
joints from all later ones. Betweenness determines their order because
a reversed infinite sequence of natural numbers is impossible.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb.Tree

section Intrinsic

variable {X Y : Set Plane} (h : X ≃ₜ Y)

open Classical in
def ext (x : Plane) : Plane := if hx : x ∈ X then (h ⟨x,hx⟩).val else 0

theorem ext_eq {x} (hx : x ∈ X) : ext h x = (h ⟨x,hx⟩).val := dif_pos hx

theorem ext_mem {x} (hx : x ∈ X) : ext h x ∈ Y := by
  rw [ext_eq h hx]
  exact Subtype.property _

theorem reverse {x} (hx : x ∈ X) : ext h.symm (ext h x) = x := by
  rw [ext_eq h hx,ext_eq h.symm (h ⟨x,hx⟩).property]
  exact congrArg Subtype.val (h.symm_apply_apply ⟨x,hx⟩)

theorem ext_inj : InjOn (ext h) X := by
  intro x hx y hy he
  rw [← reverse h hx,← reverse h hy,he]

theorem ext_cont : ContinuousOn (ext h) X := by
  rw [continuousOn_iff_continuous_restrict]
  have he : X.restrict (ext h) = fun x => (h x).val := funext (fun x => ext_eq h x.property)
  rw [he]
  exact continuous_subtype_val.comp h.continuous

theorem carry {p x y} (hp : p ∈ X) (hc : Together X p x y) :
    Together Y (ext h p) (ext h x) (ext h y) := by
  obtain ⟨H,hs,hn,hx,hy,hc⟩ := hc
  refine ⟨ext h '' H,image_subset_iff.mpr (fun _ hz => ext_mem h (hs hz)),?_,
    mem_image_of_mem _ hx,mem_image_of_mem _ hy,hc.image _ ((ext_cont h).mono hs)⟩
  rintro ⟨z,hz,he⟩
  exact hn ((ext_inj h (hs hz) hp he) ▸ hz)

theorem carry_fork {p k} (hf : Fork X p k) : Fork Y (ext h p) k := by
  obtain ⟨hp,f,hf,hs⟩ := hf
  refine ⟨ext_mem h hp,ext h ∘ f,fun i => ⟨ext_mem h (hf i).1,
    fun he => (hf i).2 (ext_inj h (hf i).1 hp he)⟩,?_⟩
  intro i j hc
  have hn := carry h.symm (ext_mem h hp) hc
  rw [reverse h hp,comp_apply,comp_apply,reverse h (hf i).1,reverse h (hf j).1] at hn
  exact hs i j hn

end Intrinsic

theorem split_joint (b : Code) {i j k : ℕ} (hij : i < j) (hjk : j < k) :
    ¬Together (A b) (joint b j) (joint b i) (joint b k) := by
  intro hc
  have he := different_directions b j hc
  have h1 := base_anti b hij
  have h2 := base_anti b hjk
  simp [joint,dir,h1,h2,h1.not_gt] at he

variable {b c : Code}

theorem index_map (h : A b ≃ₜ A c) :
    ∃ f : ℕ → ℕ, ∀ i, ext h (joint b i) = joint c (f i) := by
  choose f hf using fun i => (branch_iff c _).mp (carry_fork h (third_direction b i))
  exact ⟨f,hf⟩

theorem ordered (h : A b ≃ₜ A c) (f : ℕ → ℕ)
    (hf : ∀ i, ext h (joint b i) = joint c (f i)) : StrictMono f := by
  have inj : Injective f := by
    intro i j he
    apply joint_inj b
    apply ext_inj h (joint_mem b i) (joint_mem b j)
    rw [hf i,hf j,he]
  intro i j hij
  by_contra hn
  have hji : f j < f i := lt_of_le_of_ne (not_lt.mp hn) (fun e => hij.ne (inj e.symm))
  let g := fun k => f (k+j+1)
  have hg : Injective g := fun x y he => by
    have := inj (show f (x+j+1) = f (y+j+1) from he)
    omega
  obtain ⟨_,⟨k,rfl⟩,hk⟩ := (infinite_range_of_injective hg).exists_gt (f i)
  let l := k+j+1
  have hjl : j < l := by unfold l; omega
  have hlt : f j < f l := hji.trans hk
  have hc : Together (A c) (joint c (f j)) (joint c (f i)) (joint c (f l)) :=
    side c (joint_mem _ _) (joint_mem _ _) (Or.inl ⟨base_anti c hji,base_anti c hlt⟩)
  rw [← hf j,← hf i,← hf l] at hc
  have hr := carry h.symm (ext_mem h (joint_mem b j)) hc
  rw [reverse h (joint_mem _ _),reverse h (joint_mem _ _),reverse h (joint_mem _ _)] at hr
  exact split_joint b hij hjl hr

theorem joint_fixed (h : A b ≃ₜ A c) (i : ℕ) :
    ext h (joint b i) = joint c i := by
  obtain ⟨f,hf⟩ := index_map h
  obtain ⟨g,hg⟩ := index_map h.symm
  have he : g (f i) = i := by
    apply joint_inj b
    rw [← hg,← hf,reverse h (joint_mem b i)]
  have fi : i ≤ f i := (ordered h f hf).id_le i
  have gi : f i ≤ g (f i) := (ordered h.symm g hg).id_le (f i)
  rw [hf i,le_antisymm (gi.trans_eq he) fi]

theorem carries_bit (h : A b ≃ₜ A c) (i : ℕ) (hi : b i = true) : c i = true := by
  have hh := carry_fork h ((fourth_direction b i).mpr hi)
  rw [joint_fixed h i] at hh
  exact (fourth_direction c i).mp hh

theorem rigid (h : A b ≃ₜ A c) : b = c := by
  funext i
  have h1 := carries_bit h i
  have h2 := carries_bit h.symm i
  cases hb : b i <;> cases hc : c i <;> simp_all

theorem different (h : b ≠ c) : ¬Nonempty (A b ≃ₜ A c) :=
  fun ⟨homeo⟩ => h (rigid homeo)

end Comb.Tree
