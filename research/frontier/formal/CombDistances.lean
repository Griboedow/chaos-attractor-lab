import CombVisits

/-!
Sharp metric separation. For any two distinct switching sequences
the maximum path separation is the Hausdorff distance of the combs.
For every good common phase the whole interval from zero to that
distance is the set of accumulation values of simultaneous orbit gaps.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb.Code

variable (b c : Code)

theorem farther {m : ℕ} (hb : b m = true) (hc : c m = false) :
    ∃ x ∈ b.K, ∀ y ∈ c.K, r (m+1) ≤ dist x y := by
  refine ⟨(r m,-r (m+1)),b.image.ge (Or.inr ⟨m,Or.inr
    ⟨hb,rfl,le_rfl,neg_nonpos.mpr (r_pos _).le⟩⟩),?_⟩
  intro y hy
  rw [Prod.dist_eq,Real.dist_eq,Real.dist_eq]
  by_cases hn : 0 ≤ y.2
  · exact le_max_of_le_right (neg_le_abs _ |>.trans' (by dsimp; linarith))
  rcases c.image.le hy with hi|⟨j,h|h⟩
  · exact False.elim (hn (by rw [hi.2]))
  · exact False.elim (hn h.2.2.1)
  apply le_max_of_le_left
  dsimp only
  rw [h.2.1,r_succ]
  rcases lt_trichotomy j m with hl|he|hg
  · have hh := r_anti (show j+1 ≤ m from hl)
    rw [r_succ] at hh
    exact (neg_le_abs _).trans' (by linarith [r_pos j])
  · exact False.elim (by simp [he,hc] at h)
  · have hh := r_anti (show m+1 ≤ j from hg)
    rw [r_succ] at hh
    exact (le_abs_self _).trans' (by linarith)

theorem witness {m : ℕ} (hb : b m = true) (hc : c m = false) :
    r (m+1) ≤ hausdorffDist b.K c.K ∧ ∃ x ∈ I, r (m+1) ≤ dist (b.P x) (c.P x) := by
  obtain ⟨x,hx,hy⟩ := b.farther c hb hc
  have hf := hausdorffEdist_ne_top_of_nonempty_of_bounded b.nonempty c.nonempty
    b.compact.isBounded c.compact.isBounded
  refine ⟨((le_infDist c.nonempty).mpr hy).trans (infDist_le_hausdorffDist_of_mem hx hf),?_⟩
  obtain ⟨s,hs,rfl⟩ := hx
  exact ⟨s,hs,hy _ (c.member _)⟩

theorem sharp {m : ℕ} (hm : ∀ i < m, b i = c i) (hd : b m ≠ c m) :
    hausdorffDist b.K c.K = r (m+1) ∧ ∃ x ∈ I, dist (b.P x) (c.P x) = r (m+1) := by
  have hu : hausdorffDist b.K c.K ≤ r (m+1) := by
    apply hausdorffDist_le_of_mem_dist (r_pos _).le
    · rintro _ ⟨s,_,rfl⟩
      exact ⟨_,c.member s,b.path_gap c m hm _⟩
    · rintro _ ⟨s,_,rfl⟩
      exact ⟨_,b.member s,(dist_comm _ _).trans_le (b.path_gap c m hm _)⟩
  cases h : b m
  · have hc : c m = true := by cases e : c m <;> simp_all
    obtain ⟨hl,x,hx,hx'⟩ := c.witness b hc h
    rw [hausdorffDist_comm] at hl
    rw [dist_comm] at hx'
    exact ⟨le_antisymm hu hl,x,hx,le_antisymm (b.path_gap c _ hm x) hx'⟩
  · have hc : c m = false := by cases e : c m <;> simp_all
    obtain ⟨hl,x,hx,hx'⟩ := b.witness c h hc
    exact ⟨le_antisymm hu hl,x,hx,le_antisymm (b.path_gap c _ hm x) hx'⟩

def spread (s : ℝ) := dist (b.P s) (c.P s)

theorem spread_cont : Continuous (b.spread c) := b.P_cont.dist c.P_cont

theorem spread_range : b.spread c '' I = Icc 0 (hausdorffDist b.K c.K) := by
  have zero : b.spread c 1 = 0 := by
    have h : (1:ℝ) ∈ cell 0 := by norm_num [cell,r]
    rw [spread,b.top h,c.top h,dist_self]
  have h1 : (1:ℝ) ∈ I := ⟨zero_le_one,le_rfl⟩
  by_cases he : b = c
  · subst c
    rw [hausdorffDist_self_zero,Icc_self]
    exact Subset.antisymm (by rintro _ ⟨x,_,rfl⟩; simp [spread])
      (singleton_subset_iff.mpr ⟨1,h1,zero⟩)
  have ex := Function.ne_iff.mp he
  let m := Nat.find ex
  have hm : ∀ i < m, b i = c i := fun i hi => not_not.mp (Nat.find_min ex hi)
  obtain ⟨hh,x,hx,hx'⟩ := b.sharp c hm (Nat.find_spec ex)
  rw [hh]
  apply Subset.antisymm
  · rintro _ ⟨x,_,rfl⟩
    exact ⟨dist_nonneg,b.path_gap c _ hm x⟩
  · have h := (show IsPreconnected I from isPreconnected_Icc).intermediate_value h1 hx
      (b.spread_cont c).continuousOn
    change b.spread c x = _ at hx'
    rwa [zero,hx'] at h

theorem one_step : range (fun p : Plane => dist (b.map p) (c.map p)) =
    Icc 0 (hausdorffDist b.K c.K) := by
  have he (p : Plane) : dist (b.map p) (c.map p) = b.spread c (S p) := by
    simp only [map,spread,Prod.dist_eq,Real.dist_eq,add_sub_add_right_eq_sub,
      sub_sub_sub_cancel_right]
  rw [← b.spread_range c]
  apply Subset.antisymm
  · rintro _ ⟨p,rfl⟩
    dsimp only
    rw [he]
    by_cases h : S p ∈ I
    · exact ⟨_,h,rfl⟩
    have hz : b.spread c (S p) = 0 := by
      rcases lt_or_ge (S p) 0 with hl|hl
      · simp [spread,P,b.drift_nonpos hl.le,c.drift_nonpos hl.le]
      · have hu : 1 ≤ S p := le_of_not_gt (fun h' => h ⟨hl,h'.le⟩)
        simp [spread,P,b.drift_ge_one hu,c.drift_ge_one hu]
    refine ⟨1,⟨zero_le_one,le_rfl⟩,?_⟩
    have h1 : (1:ℝ) ∈ cell 0 := by norm_num [cell,r]
    rw [hz,spread,b.top h1,c.top h1,dist_self]
  · rintro _ ⟨s,_,rfl⟩
    exact ⟨(s,0),by simp [he,S]⟩

def gap (p : Plane) (n : ℕ) := dist (b.map^[n] p) (c.map^[n] p)

def Accumulates (u : ℕ → ℝ) (z : ℝ) : Prop :=
  ∀ ε > 0, ∀ m : ℕ, ∃ n ≥ m, dist (u n) z < ε

theorem tracks (hb : b 0 = false) (p : Plane) (n : ℕ) :
    dist (b.map^[n+1] p) (b.P (T^[n] (S p))) ≤ (1/4)^n * infDist p b.K := by
  rw [iterate_succ_apply',← (b.factor.iterate_right n).eq p,b.error]
  exact ((show δ (b.map^[n] p) / 4 ≤ δ (b.map^[n] p) from by linarith [δ_nonneg (b.map^[n] p)]).trans
    (b.δ_bound hb _)).trans (b.exponential hb _ _)

theorem discrepancy (hb : b 0 = false) (hc : c 0 = false) (p : Plane)
    {ε : ℝ} (hε : 0 < ε) : ∀ᶠ n in atTop,
    dist (b.gap c p (n+1)) (b.spread c (T^[n] (S p))) < ε := by
  filter_upwards [(decay (infDist p b.K)).eventually (gt_mem_nhds (half_pos hε)),
    (decay (infDist p c.K)).eventually (gt_mem_nhds (half_pos hε))] with n hn hm
  let x := b.map^[n+1] p
  let y := c.map^[n+1] p
  let u := b.P (T^[n] (S p))
  let v := c.P (T^[n] (S p))
  have h1 : dist x u < ε/2 := (b.tracks hb p n).trans_lt hn
  have h2 : dist y v < ε/2 := (c.tracks hc p n).trans_lt hm
  have hl := dist_triangle4_right x y u v
  have hr := dist_triangle4_right u v x y
  rw [dist_comm u x,dist_comm v y] at hr
  change dist (dist x y) (dist u v) < ε
  rw [Real.dist_eq,abs_lt]
  constructor <;> linarith

theorem tail_bound (hb : b 0 = false) (hc : c 0 = false) (p : Plane) (hs : S p ∈ I)
    {z : ℝ} (hz : hausdorffDist b.K c.K < z) : ∀ᶠ n in atTop, b.gap c p n ≤ z := by
  obtain ⟨k,hk⟩ := eventually_atTop.mp (b.discrepancy c hb hc p (sub_pos.mpr hz))
  apply eventually_atTop.mpr
  refine ⟨k+1,?_⟩
  rintro (_|n) hn
  · omega
  · have hh := hk n (by omega)
    rw [Real.dist_eq,abs_lt] at hh
    have hu := ((b.spread_range c).le ⟨_,T_stays.iterate n hs,rfl⟩).2
    linarith [hh.2]

theorem spectrum (hb : b 0 = false) (hc : c 0 = false) (p : Plane) (hs : S p ∈ I)
    (hv : Visits (S p)) : {z | Accumulates (b.gap c p) z} = Icc 0 (hausdorffDist b.K c.K) := by
  ext z
  constructor
  · intro h
    constructor
    · by_contra! hz
      obtain ⟨n,_,hn⟩ := h (-z) (by linarith) 0
      rw [Real.dist_eq,abs_lt] at hn
      have hh : 0 ≤ b.gap c p n := dist_nonneg
      linarith [hn.2]
    · by_contra! hz
      obtain ⟨a,ha,ha'⟩ := exists_between hz
      obtain ⟨m,hm⟩ := eventually_atTop.mp (b.tail_bound c hb hc p hs ha)
      obtain ⟨n,h1,h2⟩ := h (z-a) (sub_pos.mpr ha') m
      rw [Real.dist_eq,abs_lt] at h2
      linarith [hm n h1,h2.1]
  · intro h ε hε m
    obtain ⟨x,hx,rfl⟩ := (b.spread_range c).ge h
    obtain ⟨k,hk⟩ := eventually_atTop.mp (b.discrepancy c hb hc p (half_pos hε))
    obtain ⟨n,hn,hn'⟩ := hv _ (isOpen_ball.preimage (b.spread_cont c))
      ⟨x,hx,mem_ball_self (half_pos hε)⟩ (k+m)
    have hx' : dist (b.spread c (T^[n] (S p))) (b.spread c x) < ε/2 := hn'
    refine ⟨n+1,by omega,?_⟩
    exact (dist_triangle _ _ _).trans_lt
      ((add_lt_add (hk n (by omega)) hx').trans_eq (add_halves ε))

theorem sharp_limsup (hb : b 0 = false) (hc : c 0 = false) (p : Plane) (hs : S p ∈ I)
    (hv : Visits (S p)) : limsup (b.gap c p) atTop = hausdorffDist b.K c.K := by
  let a := hausdorffDist b.K c.K
  have ha : Accumulates (b.gap c p) a :=
    (b.spectrum c hb hc p hs hv).ge ⟨hausdorffDist_nonneg,le_rfl⟩
  rw [limsup_eq]
  refine IsGLB.csInf_eq ⟨?_,?_⟩ ⟨a+1,b.tail_bound c hb hc p hs (show a < a+1 by linarith)⟩
  · intro z hz
    by_contra! h
    obtain ⟨m,hm⟩ := eventually_atTop.mp hz
    obtain ⟨n,hn,hn'⟩ := ha (a-z) (sub_pos.mpr h) m
    rw [Real.dist_eq,abs_lt] at hn'
    linarith [hm n hn,hn'.1]
  · intro z hz
    by_contra! h
    obtain ⟨y,hy,hy'⟩ := exists_between h
    exact hy'.not_ge (hz (b.tail_bound c hb hc p hs hy))

end Comb.Code
