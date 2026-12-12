import CombCodes
import CombEntropy

/-!
The same exact scalar factor governs the whole family. Each code here
starts with the upper tooth, b 0 = false. This keeps both endpoints of
the spine free of teeth and fixes a single common trapping box.
-/

open Set Function Metric Filter Topology Dynamics
noncomputable section
namespace Comb
namespace Code
variable (b : Code)

def map (p : Plane) : Plane :=
  let q := P b (S p)
  (q.1 + δ p / 4, q.2 - δ p / 4)

theorem cont : Continuous (map b) := by
  have hc := (P_cont b).comp S_uniform.continuous
  exact (hc.fst.add (δ_cont.div_const 4)).prodMk (hc.snd.sub (δ_cont.div_const 4))

theorem factor : Semiconj S (map b) T := by
  intro p
  rw [← sum b (S p)]
  unfold map S
  dsimp only
  ring

theorem same_observation (c : Code) (p : Plane) (n : ℕ) :
    S ((map b)^[n] p) = S ((map c)^[n] p) :=
  ((factor b).iterate_right n p).trans ((factor c).iterate_right n p).symm

theorem δ_lipschitz (p q : Plane) : |δ p - δ q| ≤ dist p q := by
  have dir (x y : Plane) : δ x ≤ δ y + dist x y := by
    unfold δ
    rw [← min_add_add_right]
    refine le_min ((min_le_left _ _).trans ?_) ((min_le_right _ _).trans ?_)
    · have h : dist x.2 y.2 ≤ dist x y := by rw [Prod.dist_eq]; exact le_max_right _ _
      rw [Real.dist_eq] at h
      linarith [abs_sub_abs_le_abs_sub x.2 y.2]
    · have h : dist x.1 y.1 ≤ dist x y := by rw [Prod.dist_eq]; exact le_max_left _ _
      exact infDist_le_infDist_add_dist.trans (add_le_add le_rfl h)
  rw [abs_le]
  have h := dir q p
  rw [dist_comm] at h
  constructor <;> linarith [dir p q]

theorem path_gap (c : Code) (m : ℕ) (hm : ∀ i < m, b i = c i) (s : ℝ) :
    dist (P b s) (P c s) ≤ r (m+1) := by
  simp only [P,Prod.dist_eq,Real.dist_eq,add_sub_add_left_eq_sub,sub_sub_sub_cancel_left,
    abs_sub_comm (drift c s) (drift b s),max_self]
  exact drift_gap b c m hm s

theorem step_gap (c : Code) (m : ℕ) (hm : ∀ i < m, b i = c i) {p q : Plane} (hs : S p = S q) :
    dist (map b p) (map c q) ≤ r (m+1) + dist p q / 4 := by
  let z : Plane := ((P c (S q)).1 + δ p/4,(P c (S q)).2 - δ p/4)
  have he : dist (map b p) z = dist (P b (S q)) (P c (S q)) := by
    simp only [z,map,hs,Prod.dist_eq,Real.dist_eq,add_sub_add_right_eq_sub,
      sub_sub_sub_cancel_right]
  have hf : dist z (map c q) = |δ p - δ q|/4 := by
    simp only [z,map,Prod.dist_eq,Real.dist_eq,add_sub_add_left_eq_sub,sub_sub_sub_cancel_left,
      ← sub_div,abs_div,abs_sub_comm (δ q) (δ p),max_self]
    norm_num
  apply (dist_triangle _ z _).trans
  rw [he,hf]
  exact add_le_add (path_gap b c m hm _) (by linarith [δ_lipschitz p q])

/-- Uniform in the common starting point and in all forward times. -/
theorem orbit_gap (c : Code) (m : ℕ) (hm : ∀ i < m, b i = c i) (p : Plane) (n : ℕ) :
    dist ((map b)^[n] p) ((map c)^[n] p) ≤ (4/3)*r (m+1) := by
  induction n with
  | zero => simp only [iterate_zero_apply,dist_self]; linarith [r_pos (m+1)]
  | succ n ih =>
    rw [iterate_succ_apply',iterate_succ_apply']
    exact (step_gap b c m hm (same_observation b c p n)).trans (by linarith)

theorem location (hb : b 0 = false) {p : Plane} (hp : p ∈ K b) :
    p.1 ∈ I ∧ p.2 ∈ Icc (-1/4:ℝ) 1 ∧ (p.2 = 0 ∨ p.1 ∈ teeth) := by
  rcases (image b).le hp with ⟨hx,hy⟩ | ⟨n,h|h⟩
  · exact ⟨hx,⟨by linarith,by linarith⟩,Or.inl hy⟩
  · obtain ⟨_,he,h0,h1⟩ := h
    exact ⟨⟨by linarith [r_pos (n+1)],by linarith [r_le (n+1)]⟩,
      ⟨by linarith,h1.trans (r_le _)⟩,Or.inr (he.symm ▸ tooth_mem n)⟩
  · obtain ⟨h,he,h0,h1⟩ := h
    cases n with
    | zero => simp [hb] at h
    | succ n =>
      have hr : r (n+1+1) ≤ 1/4 := by
        rw [r_succ (n+1)]
        linarith [(tooth_bounds' (tooth_mem n)).2]
      exact ⟨⟨by linarith [r_pos (n+1)],by linarith [r_le (n+1)]⟩,
        ⟨by linarith,by linarith⟩,Or.inr (he.symm ▸ tooth_mem n)⟩

theorem δ_bound (hb : b 0 = false) (p : Plane) : δ p ≤ infDist p (K b) := by
  apply (le_infDist (nonempty b)).mpr
  intro q hq
  rw [Prod.dist_eq]
  rcases (location b hb hq).2.2 with he|ha
  · apply le_max_of_le_right
    rw [Real.dist_eq,he,sub_zero]
    exact min_le_left _ _
  · exact le_max_of_le_left ((min_le_right _ _).trans (infDist_le_dist_of_mem ha))

theorem restriction (hb : b 0 = false) {p : Plane} (hp : p ∈ K b) : map b p = P b (S p) := by
  have hz : δ p = 0 := le_antisymm ((δ_bound b hb p).trans_eq (infDist_zero_of_mem hp))
    (δ_nonneg p)
  simp [map,hz]

theorem path_factor (hb : b 0 = false) : Semiconj (P b) T (map b) := by
  intro x
  rw [restriction b hb (member b x),sum]

theorem invariant (hb : b 0 = false) : map b '' K b = K b := by
  calc map b '' K b = (P b ∘ S) '' K b := image_congr (fun _ hp => restriction b hb hp)
       _ = K b := by rw [image_comp,onto,K]

theorem error (p : Plane) : dist (map b p) (P b (S p)) = δ p / 4 := by
  have he (x : ℝ) : x - δ p / 4 - x = -(δ p / 4) := by ring
  simp only [map,Prod.dist_eq,Real.dist_eq,add_sub_cancel_left,he,abs_neg,
    abs_of_nonneg (div_nonneg (δ_nonneg p) (by norm_num : (0:ℝ) ≤ 4)),max_self]

theorem contraction (hb : b 0 = false) (p : Plane) :
    infDist (map b p) (K b) ≤ (1/4) * infDist p (K b) := by
  apply (infDist_le_dist_of_mem (member b (S p))).trans
  rw [error]
  linarith [δ_bound b hb p]

theorem exponential (hb : b 0 = false) (p : Plane) (n : ℕ) :
    infDist ((map b)^[n] p) (K b) ≤ (1/4)^n * infDist p (K b) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [iterate_succ_apply',pow_succ',mul_assoc]
    exact (contraction b hb _).trans (mul_le_mul_of_nonneg_left ih (by norm_num))

theorem basin (hb : b 0 = false) (M : ℝ) {U : Set Plane} (ho : IsOpen U) (hu : K b ⊆ U) :
    ∃ k : ℕ, ∀ n ≥ k, ∀ p : Plane, infDist p (K b) ≤ M → (map b)^[n] p ∈ U := by
  obtain ⟨ε,hε,hb'⟩ := (compact b).exists_thickening_subset_open ho hu
  obtain ⟨k,hk⟩ := eventually_atTop.mp ((decay M).eventually (gt_mem_nhds hε))
  refine ⟨k,fun n hn p hp => hb' ((mem_thickening_iff_infDist_lt (nonempty b)).mpr ?_)⟩
  exact ((exponential b hb p n).trans
    (mul_le_mul_of_nonneg_left hp (by positivity))).trans_lt (hk n hn)

theorem strict (hb : b 0 = false) {p : Plane} (hp : infDist p (K b) ≤ 1/2) : p ∈ interior N := by
  obtain ⟨q,hq,hd⟩ := (infDist_lt_iff (nonempty b)).mp (hp.trans_lt (by norm_num : (1:ℝ)/2 < 3/4))
  obtain ⟨⟨hx,hx'⟩,⟨hy,hy'⟩,_⟩ := location b hb hq
  rw [Prod.dist_eq,max_lt_iff,Real.dist_eq,Real.dist_eq,abs_lt,abs_lt] at hd
  rw [N,interior_prod_eq,interior_Icc]
  exact ⟨⟨by linarith [hd.1.1],by linarith [hd.1.2]⟩,⟨by linarith [hd.2.1],by linarith [hd.2.2]⟩⟩

theorem inside (hb : b 0 = false) : K b ⊆ interior N :=
  fun _ h => strict b hb (by rw [infDist_zero_of_mem h]; norm_num)

theorem bound {p : Plane} (hp : p ∈ N) : infDist p (K b) ≤ 2 := by
  apply (infDist_le_dist_of_mem (zero_mem b)).trans
  rw [Prod.dist_eq,Real.dist_eq,Real.dist_eq,Prod.fst_zero,Prod.snd_zero,
      sub_zero,sub_zero,max_le_iff,abs_le,abs_le]
  exact ⟨⟨by linarith [hp.1.1],hp.1.2⟩,⟨by linarith [hp.2.1],hp.2.2⟩⟩

theorem inward (hb : b 0 = false) : MapsTo (map b) N (interior N) := by
  intro x hx
  exact strict b hb ((contraction b hb x).trans (by linarith [bound b hx]))

theorem core (hb : b 0 = false) : (⋂ n : ℕ, (map b)^[n] '' N) = K b := by
  ext x
  rw [mem_iInter]
  constructor
  · intro h
    by_contra hn
    have hd := ((compact b).isClosed.notMem_iff_infDist_pos (nonempty b)).mp hn
    obtain ⟨k,hk⟩ := ((decay 2).eventually (gt_mem_nhds hd)).exists
    obtain ⟨y,hy,he⟩ := h k
    rw [← he] at hk
    exact hk.not_ge ((exponential b hb y k).trans (mul_le_mul_of_nonneg_left
      (bound b hy) (by positivity)))
  · intro hx n
    exact image_mono ((inside b hb).trans interior_subset)
      ((show SurjOn (map b) (K b) (K b) from (invariant b hb).ge).iterate n hx)

theorem exact_periodic (hb : b 0 = false) {U : Set Plane} (ho : IsOpen U) (hu : (K b ∩ U).Nonempty) :
    (∃ k : ℕ, ∀ n ≥ k, (map b)^[n] '' (K b ∩ U) = K b) ∧
    (∃ p ∈ K b ∩ U, ∃ n : ℕ, 0 < n ∧ (map b)^[n] p = p) := by
  have hv : (I ∩ (P b) ⁻¹' U).Nonempty := by
    obtain ⟨p,⟨s,hs,rfl⟩,h⟩ := hu
    exact ⟨s,hs,h⟩
  obtain ⟨⟨k,hk⟩,⟨s,⟨_,hs⟩,m,hm,he⟩⟩ := full_interval (ho.preimage (P_cont b)) hv
  refine ⟨⟨k,fun n hn => ?_⟩,⟨P b s,⟨member _ _,hs⟩,m,hm,?_⟩⟩
  · have hf : MapsTo (map b) (K b) (K b) := mapsTo_iff_image_subset.mpr (invariant b hb).le
    refine Subset.antisymm ((hf.iterate n).mono_left inter_subset_left).image_subset ?_
    rintro _ ⟨y,hy,rfl⟩
    obtain ⟨x,⟨_,hx⟩,rfl⟩ := hk n hn hy
    exact ⟨P b x,⟨member _ _,hx⟩,((path_factor b hb).iterate_right n x).symm⟩
  · rw [← (path_factor b hb).iterate_right m s, he]

theorem fixed_bijection (hb : b 0 = false) (n : ℕ) :
    BijOn S {p ∈ K b | (map b)^[n+1] p = p} {s ∈ I | T^[n+1] s = s} := by
  constructor
  · rintro p ⟨hp,he⟩
    exact ⟨(onto b).le ⟨p,hp,rfl⟩,by rw [← (factor b).iterate_right (n+1) p,he]⟩
  constructor
  · rintro p ⟨hp,ep⟩ q ⟨hq,eq⟩ e
    have h : map b p = map b q := by rw [restriction b hb hp,restriction b hb hq,e]
    rw [← ep,← eq,iterate_succ_apply,iterate_succ_apply,h]
  · rintro s ⟨_,hs⟩
    refine ⟨P b (T^[n] s),⟨member _ _,?_⟩,?_⟩
    · rw [← (path_factor b hb).iterate_right (n+1) _,← iterate_add_apply,Nat.add_comm,
          iterate_add_apply,hs]
    · rw [sum,← iterate_succ_apply' T n s,hs]

theorem entropy (hb : b 0 = false) : coverEntropy (map b) (K b) = (Real.log 4 : EReal) := by
  have hl := coverEntropy_image_le_of_uniformContinuous (factor b) S_uniform (K b)
  have hu := coverEntropy_image_le_of_uniformContinuousOn_invariant (path_factor b hb)
    ((show IsCompact I from isCompact_Icc).uniformContinuousOn_of_continuous (P_cont b).continuousOn)
    Subset.rfl T_stays
  rw [onto,scalar_entropy] at hl
  rw [scalar_entropy] at hu
  exact le_antisymm hu hl

end Code
end Comb
