import CombSeparation

/-! Recover the prescribed third and fourth directions at each joint. -/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb.Tree

variable (b : Code)

theorem one_side {H : Set Plane} (hc : IsPreconnected H) {f : Plane → ℝ}
    (hf : Continuous f) {a : ℝ} (h : ∀ p ∈ H, f p ≠ a) :
    (∀ p ∈ H, f p < a) ∨ ∀ p ∈ H, a < f p := by
  apply (isPreconnected_iff_subset_of_disjoint.mp hc) {x | f x < a} {x | a < f x}
    (isOpen_lt hf continuous_const) (isOpen_lt continuous_const hf)
  · exact fun p hp => lt_or_gt_of_ne (h p hp)
  · exact eq_empty_of_forall_notMem (fun x hx => lt_asymm (show f x < a from hx.2.1) hx.2.2)

theorem different_directions (n : ℕ) {x y : Plane} (h : Together (A b) (joint b n) x y) :
    dir (baseX b n) x = dir (baseX b n) y := by
  obtain ⟨H,hs,hp,hx,hy,hc⟩ := h
  let a := baseX b n
  let V := {z : Plane | z.1 ∈ Ioo (a/2) (2*a) ∧ z.2 ≠ 0}
  let W := {z : Plane | z.1 ≠ a}
  have vo : IsOpen V :=
    (isOpen_Ioo.preimage continuous_fst).inter (isOpen_ne_fun continuous_snd continuous_const)
  have wo : IsOpen W := isOpen_ne_fun continuous_fst continuous_const
  have axis {z} (hz : z ∈ H) (hv : z ∈ V) : z.1 = a := by
    rcases (mem b).mp (hs hz) with h|⟨j,hj,_⟩
    · exact False.elim (hv.2 h.2)
    · exact isolated (base_teeth b n) (hj.symm ▸ base_teeth b j) hv.1
  have cover : H ⊆ V ∪ W := by
    intro z hz
    by_cases h : z.1 = a
    · have h0 : 0 < a := base_pos b n
      exact Or.inl ⟨⟨by linarith, by linarith⟩,fun e =>
        hp ((show z = joint b n from Prod.ext h e) ▸ hz)⟩
    · exact Or.inr h
  have sep : H ∩ (V ∩ W) = ∅ :=
    eq_empty_of_forall_notMem (fun _ h => h.2.2 (axis h.1 h.2.1))
  change dir a x = dir a y
  rcases (isPreconnected_iff_subset_of_disjoint.mp hc) V W vo wo cover sep with hv|hw
  · have ex := axis hx (hv hx)
    have ey := axis hy (hv hy)
    rcases one_side hc continuous_snd (fun _ hz => (hv hz).2) with hn|hn
    · simp [dir,ex,ey,(hn x hx).not_gt,(hn y hy).not_gt]
    · simp [dir,ex,ey,hn x hx,hn y hy]
  · rcases one_side hc continuous_fst (a:=a) (fun _ hz => hw hz) with hn|hn
    · simp [dir,hn x hx,hn y hy]
    · simp [dir,hn x hx,hn y hy,(hn x hx).not_gt,(hn y hy).not_gt]

theorem witnesses (n : ℕ) (d : Fin 4) (h : d.val < 3 ∨ b n = true) :
    ∃ x ∈ A b, x ≠ joint b n ∧ dir (baseX b n) x = d := by
  have h0 := base_pos b n
  have h1 := base_lt b n
  fin_cases d
  · exact ⟨(0,0),spine b ⟨le_rfl,zero_le_one⟩,
      fun e => h0.ne (congrArg Prod.fst e),by simp [dir,h0]⟩
  · exact ⟨(1,0),spine b ⟨zero_le_one,le_rfl⟩,
      fun e => h1.ne' (congrArg Prod.fst e),by simp [dir,h1,h1.not_gt]⟩
  · exact ⟨(baseX b n,baseX b n),(fiber b n rfl).mpr ⟨(low b n).trans h0.le,le_rfl⟩,
      fun e => h0.ne' (congrArg Prod.snd e),by simp [dir,h0]⟩
  · have hh : b n = true := h.resolve_left (by decide)
    have hn : lower b n < 0 := by rw [lower,if_pos hh]; exact neg_neg_of_pos (r_pos _)
    exact ⟨(baseX b n,lower b n),(fiber b n rfl).mpr ⟨le_rfl,hn.le.trans h0.le⟩,
      fun e => hn.ne (congrArg Prod.snd e),by simp [dir,hn.not_gt]⟩

theorem third_direction (n : ℕ) : Fork (A b) (joint b n) 3 := by
  have g (i : Fin 3) := witnesses b n ⟨i.val,by omega⟩ (Or.inl i.isLt)
  choose f hf hn hd using g
  refine ⟨joint_mem b n,f,fun i => ⟨hf i,hn i⟩,fun i j h => Fin.ext ?_⟩
  have e := different_directions b n h
  rw [hd i,hd j] at e
  exact congrArg (fun z : Fin 4 => z.val) e

theorem branch_iff (p : Plane) : Fork (A b) p 3 ↔ ∃ n, p = joint b n := by
  constructor
  · intro h
    have hz : p.2 = 0 := by
      by_contra he
      exact nonzero_valence b he h
    have he : p = (p.1,0) := Prod.ext rfl hz
    by_contra! hne
    exact plain_valence b (a:=p.1) (fun n e => hne n (Prod.ext e hz)) (he ▸ h)
  · rintro ⟨n,rfl⟩
    exact third_direction b n

theorem fourth_direction (n : ℕ) : Fork (A b) (joint b n) 4 ↔ b n = true := by
  constructor
  · rintro ⟨_,f,hf,h⟩
    have hi : Injective (dir (baseX b n) ∘ f) := fun i j he => h i j
      (same_dir b (hf i).1 (hf j).1 (hf i).2 (hf j).2 he)
    obtain ⟨i,he⟩ := Finite.surjective_of_injective hi 3
    have hd : (f i).1 = baseX b n ∧ ¬ 0 < (f i).2 := by
      simp only [comp_apply,dir] at he
      split_ifs at he <;> first | omega | grind
    have hn : (f i).2 ≠ 0 := fun h => (hf i).2 (Prod.ext hd.1 h)
    have hl := ((fiber b n hd.1).mp (hf i).1).1
    rw [lower] at hl
    split at hl
    · assumption
    · exact False.elim (hn (le_antisymm (not_lt.mp hd.2) hl))
  · intro h
    choose f hf hn hd using fun d => witnesses b n d (Or.inr h)
    refine ⟨joint_mem b n,f,fun i => ⟨hf i,hn i⟩,fun i j h => ?_⟩
    have e := different_directions b n h
    rwa [hd i,hd j] at e

theorem no_fifth (n : ℕ) : ¬Fork (A b) (joint b n) 5 :=
  at_most (dir (baseX b n)) fun _ hx hn _ hy hm => same_dir b hx hy hn hm

theorem infinitely_many : {p | Fork (A b) p 3}.Infinite := by
  apply (infinite_range_of_injective (joint_inj b)).mono
  rintro _ ⟨n,rfl⟩
  exact third_direction b n

end Comb.Tree
