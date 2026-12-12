import CombBranches
import CombUpper

/-!
Repeat arbitrary words in the return branches on J. This gives
4^(n·k) separated orbits of length (n+3)k for all k and a fixed
resolution depending only on n. Hence the lower bound log 4.
-/

open Set Function Metric Filter Topology Dynamics ExpGrowth
open scoped ENNReal Uniformity
noncomputable section
namespace Comb

theorem words {A : Type} {m : ℕ} {f : A → ℝ → ℝ}
    (h : Family m f (fun _ => J)) (k : ℕ) (w : Fin k → A) :
    ∃ x ∈ J, ∀ i : Fin k, T^[m*i.val] x ∈ f (w i) '' J := by
  induction k with
  | zero => exact ⟨5/8,⟨le_rfl,by norm_num⟩,fun i => Fin.elim0 i⟩
  | succ k ih =>
    obtain ⟨x,hx,he⟩ := ih (fun i => w i.succ)
    refine ⟨f (w 0) x,h.2.1 (w 0) hx,fun i => ?_⟩
    cases i using Fin.cases with
    | zero => exact ⟨x,hx,by simp⟩
    | succ i =>
      rw [Fin.val_succ,Nat.mul_succ,iterate_add_apply,h.2.2.1 _ _ hx]
      exact he i

theorem rate (n : ℕ) :
    (n:EReal) * ENNReal.log 4 ≤ ((n+3:ℕ):EReal) * coverEntropy T I := by
  classical
  obtain ⟨A,ha,hA,f,hf⟩ := returns n
  obtain ⟨ε,hε,hsep⟩ := separation hf
  let m := n+3
  have hm : 0 < m := by unfold m; omega
  let U := {p : ℝ × ℝ | dist p.1 p.2 < ε/2}
  let u := fun k => (netMaxcard T I U k : ℝ≥0∞)
  have hn : Monotone u := fun _ _ hle => ENat.toENNReal_mono (netMaxcard_monotone_time _ _ _ hle)
  have he : (fun k : ℕ => ((4:ℝ≥0∞)^n)^k) ≤ (fun k => u (m*k)) := by
    intro k
    choose g hg hw using words hf k
    have sep (i j : Fin k → A) (hne : i ≠ j) :
        ∃ l < m*k, ε ≤ dist (T^[l] (g i)) (T^[l] (g j)) := by
      obtain ⟨l,hl⟩ := Function.ne_iff.mp hne
      obtain ⟨x,hx,ex⟩ := hw i l
      obtain ⟨y,hy,ey⟩ := hw j l
      refine ⟨m*l.val,Nat.mul_lt_mul_of_pos_left l.isLt hm,?_⟩
      rw [← ex,← ey]
      exact hsep _ _ hl _ hx _ hy
    have inj : Injective g := by
      intro i j e
      by_contra hne
      obtain ⟨l,_,hd⟩ := sep i j hne
      rw [e,dist_self] at hd
      exact hε.not_ge hd
    let s := Finset.univ.image g
    have hc : s.card = (4^n)^k := by
      rw [show s = Finset.univ.image g from rfl,Finset.card_image_of_injective _ inj]
      simp [hA]
    have net : IsDynNetIn T I U (m*k) s := by
      constructor
      · intro x hx
        obtain ⟨i,_,rfl⟩ := Finset.mem_image.mp hx
        exact cell_sub _ (local_sub _ (J_sub (hg i)))
      · intro x hx y hy hxy
        obtain ⟨i,_,rfl⟩ := Finset.mem_image.mp hx
        obtain ⟨j,_,rfl⟩ := Finset.mem_image.mp hy
        obtain ⟨l,hl,hd⟩ := sep i j (fun e => hxy (congrArg g e))
        apply Set.disjoint_left.mpr
        intro z hz hz'
        have h1 : dist (T^[l] (g i)) (T^[l] z) < ε/2 := mem_ball_dynEntourage.mp hz l hl
        have h2 : dist (T^[l] (g j)) (T^[l] z) < ε/2 := mem_ball_dynEntourage.mp hz' l hl
        linarith [dist_triangle_right (T^[l] (g i)) (T^[l] (g j)) (T^[l] z)]
    have hb := ENat.toENNReal_mono net.card_le_netMaxcard
    rw [ENat.toENNReal_coe,hc,Nat.cast_pow,Nat.cast_pow,Nat.cast_ofNat] at hb
    exact hb
  have hb := expGrowthSup_monotone he
  rw [expGrowthSup_pow,ENNReal.log_pow,hn.expGrowthSup_comp_mul hm.ne'] at hb
  exact hb.trans (mul_le_mul_of_nonneg_left (netEntropyEntourage_le_coverEntropy T I
    (Metric.dist_mem_uniformity (half_pos hε))) (by positivity))

theorem log_four : ENNReal.log 4 = (Real.log 4 : EReal) := by
  simpa using ENNReal.log_ofReal_of_pos (by norm_num : (0:ℝ) < 4)

theorem scalar_entropy : coverEntropy T I = (Real.log 4 : EReal) := by
  have hu := upper.trans_eq log_four
  apply le_antisymm hu
  let H := (coverEntropy T I).toReal
  have hn := coverEntropy_nonneg T (show I.Nonempty from ⟨0,le_rfl,zero_le_one⟩)
  have hH : (H:EReal) = coverEntropy T I := EReal.coe_toReal
    (hu.trans_lt (EReal.coe_lt_top _)).ne (lt_of_lt_of_le (by simp : (⊥:EReal) < 0) hn).ne'
  have bound (n : ℕ) : (n:ℝ)*Real.log 4 ≤ (n+3)*H := by
    have h := rate n
    rw [log_four,← hH,← EReal.coe_natCast,← EReal.coe_natCast,← EReal.coe_mul,
      ← EReal.coe_mul,EReal.coe_le_coe_iff] at h
    push_cast at h
    exact h
  rw [← hH,EReal.coe_le_coe_iff]
  by_contra! h
  obtain ⟨n,hn⟩ := exists_nat_gt (3*H/(Real.log 4-H))
  have hl := (div_lt_iff₀ (sub_pos.mpr h)).mp hn
  linarith [bound n]

theorem entropy : coverEntropy F D = (Real.log 4 : EReal) := by
  have hl := coverEntropy_image_le_of_uniformContinuous factor S_uniform D
  have hu := coverEntropy_image_le_of_uniformContinuousOn_invariant path_factor
    ((show IsCompact I from isCompact_Icc).uniformContinuousOn_of_continuous path_cont.continuousOn)
    Subset.rfl T_stays
  rw [S_onto,scalar_entropy] at hl
  rw [path_onto,scalar_entropy] at hu
  exact le_antisymm hu hl

theorem entropy_positive : 0 < coverEntropy F D := by
  rw [entropy,EReal.coe_pos]
  exact Real.log_pos (by norm_num)

end Comb
