import Comb
import Mathlib.Topology.MetricSpace.Thickening

/-! The invariant set, its strict compact block, and exponential attraction
from the whole plane. The sum of the coordinates is an exact factor. -/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb

def S (p : Plane) := p.1 + p.2
def T (s : ℝ) := S (path s)
def δ (p : Plane) := min |p.2| (infDist p.1 teeth)
def F (p : Plane) : Plane :=
  let q := path (S p)
  (q.1 + δ p / 4, q.2 - δ p / 4)

def N : Set Plane := Icc (-1:ℝ) 2 ×ˢ Icc (-1:ℝ) 2

theorem tooth_mem (n : ℕ) : r (n+1) ∈ teeth := ⟨n,rfl⟩
theorem tooth_bounds' {a : ℝ} (ha : a ∈ teeth) : 0 < a ∧ a ≤ 1/2 := by
  obtain ⟨n,rfl⟩ := ha
  exact ⟨r_pos _,by change r (n+1) ≤ 1/2; rw [r_succ]; linarith [r_le n]⟩

theorem mem_spine {x : ℝ} (hx : x ∈ I) : (x,0) ∈ D := ⟨hx,Or.inl rfl⟩
theorem zero_mem : (0:Plane) ∈ D := mem_spine ⟨le_rfl,zero_le_one⟩
theorem nonempty : D.Nonempty := ⟨_,zero_mem⟩

theorem path_top {s : ℝ} (hs : s ∈ cell 0) : path s = (2-2*s,0) := by
  rw [path_cell hs,piece]

theorem path_mem (s : ℝ) : path s ∈ D := by
  rcases le_or_gt s 0 with h|h
  · rw [path_nonpos h]; exact zero_mem
  rcases le_or_gt s 1 with h'|h'
  · obtain ⟨n,hs⟩ := cover h h'
    cases n with
    | zero =>
      rw [path_top hs]
      have h0 : 1/2 ≤ s := by simpa [r] using hs.1
      exact mem_spine ⟨by linarith,by linarith⟩
    | succ n =>
      obtain ⟨h0,h1,h2,h3,h4⟩ := tail_bounds hs
      refine ⟨⟨(r_pos _).le.trans h0,?_⟩, h4.imp_right fun he => ?_⟩
      · rw [r_succ] at h1
        linarith [r_le n]
      · exact ⟨he.symm ▸ tooth_mem n,h2,h3.trans h0⟩
  · rw [path_ge_one h'.le]; exact zero_mem

theorem path_onto : path '' I = D := by
  refine Subset.antisymm (image_subset_iff.mpr (fun x _ => path_mem x)) ?_
  rintro ⟨x,y⟩ ⟨hx,hy⟩
  change x ∈ I at hx
  obtain ⟨h0,h1⟩ := hx
  change y = 0 ∨ x ∈ teeth ∧ 0 ≤ y ∧ y ≤ x at hy
  rcases hy with he|⟨⟨n,hn⟩,hy0,hy1⟩
  · subst y
    have hc : 1-x/2 ∈ cell 0 := by
      change r 1 ≤ 1-x/2 ∧ 1-x/2 ≤ r 0
      norm_num [r]
      constructor <;> linarith
    refine ⟨_,cell_sub 0 hc,?_⟩
    rw [path_top hc]
    congr 1
    ring
  · subst x
    let s := (y+3*r (n+1))/6
    have hc : s ∈ cell (n+1) := by
      change r (n+1+1) ≤ s ∧ s ≤ r (n+1)
      rw [r_succ (n+1)]
      unfold s
      constructor <;> linarith
    refine ⟨s,cell_sub _ hc,?_⟩
    rw [path_cell hc,piece,up (by unfold s; linarith) (by unfold s; linarith)]
    congr 1
    unfold s
    ring

theorem compact : IsCompact D := by rw [← path_onto]; exact isCompact_Icc.image path_cont
theorem connected : IsConnected D := by
  rw [← path_onto]
  exact (isConnected_Icc zero_le_one).image path path_cont.continuousOn

theorem S_onto : S '' D = I := by
  refine Subset.antisymm (image_subset_iff.mpr ?_) ?_
  · intro p hp
    obtain ⟨⟨h0,h1⟩,h2⟩ := hp
    change 0 ≤ p.1 + p.2 ∧ p.1 + p.2 ≤ 1
    rcases h2 with he | ⟨hx,hy,hy'⟩
    · simpa [he] using And.intro h0 h1
    · constructor <;> linarith [(tooth_bounds' hx).2]
  · intro s hs
    exact ⟨_,mem_spine hs,add_zero _⟩

theorem T_onto : T '' I = I := by
  change (S ∘ path) '' I = I
  rw [image_comp,path_onto,S_onto]

theorem S_uniform : UniformContinuous S := uniformContinuous_fst.add uniformContinuous_snd
theorem T_cont : Continuous T := S_uniform.continuous.comp path_cont

theorem δ_cont : Continuous δ :=
  continuous_snd.abs.min ((continuous_infDist_pt teeth).comp continuous_fst)
theorem F_cont : Continuous F := by
  have hc := path_cont.comp S_uniform.continuous
  exact (hc.fst.add (δ_cont.div_const 4)).prodMk (hc.snd.sub (δ_cont.div_const 4))

theorem factor : Semiconj S F T := by
  intro p
  change ((path (S p)).1 + δ p / 4) + ((path (S p)).2 - δ p / 4) =
    (path (S p)).1 + (path (S p)).2
  ring

theorem δ_nonneg (p : Plane) : 0 ≤ δ p := le_min (abs_nonneg _) infDist_nonneg

theorem δ_le (p : Plane) : δ p ≤ infDist p D := by
  apply (le_infDist nonempty).mpr
  intro q hq
  rw [Prod.dist_eq]
  rcases hq.2 with he|⟨ha,_⟩
  · apply le_max_of_le_right
    rw [Real.dist_eq,he,sub_zero]
    exact min_le_left _ _
  · exact le_max_of_le_left ((min_le_right _ _).trans (infDist_le_dist_of_mem ha))

theorem F_on_D {p : Plane} (hp : p ∈ D) : F p = path (S p) := by
  have hz : δ p = 0 := le_antisymm ((δ_le p).trans_eq (infDist_zero_of_mem hp)) (δ_nonneg p)
  simp [F,hz]

theorem path_factor : Semiconj path T F := fun s => (F_on_D (path_mem s)).symm

theorem invariant : F '' D = D := by
  calc F '' D = (path ∘ S) '' D := image_congr (fun _ hp => F_on_D hp)
       _ = D := by rw [image_comp,S_onto,path_onto]

theorem error (p : Plane) : dist (F p) (path (S p)) = δ p / 4 := by
  simp only [F,Prod.dist_eq,Real.dist_eq,add_sub_cancel_left,sub_right_comm,
    sub_self,zero_sub,abs_neg,abs_of_nonneg (div_nonneg (δ_nonneg p) (by norm_num : (0:ℝ) ≤ 4)),max_self]

theorem contraction (p : Plane) : infDist (F p) D ≤ (1/4) * infDist p D := by
  apply (infDist_le_dist_of_mem (path_mem (S p))).trans
  rw [error]
  linarith [δ_le p]

theorem exponential (p : Plane) (n : ℕ) :
    infDist (F^[n] p) D ≤ (1/4)^n * infDist p D := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [iterate_succ_apply',pow_succ',mul_assoc]
    exact (contraction _).trans (mul_le_mul_of_nonneg_left ih (by norm_num))

theorem decay (M : ℝ) : Tendsto (fun n : ℕ => (1/4)^n * M) atTop (𝓝 0) := by
  simpa only [zero_mul] using
    (tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num : (0:ℝ) ≤ 1/4)
      (by norm_num)).mul_const M

theorem basin (M : ℝ) {U : Set Plane} (ho : IsOpen U) (hu : D ⊆ U) :
    ∃ k : ℕ, ∀ n ≥ k, ∀ p : Plane, infDist p D ≤ M → F^[n] p ∈ U := by
  obtain ⟨ε,hε,hb⟩ := compact.exists_thickening_subset_open ho hu
  obtain ⟨k,hk⟩ := eventually_atTop.mp ((decay M).eventually (gt_mem_nhds hε))
  refine ⟨k,fun n hn p hp => hb ((mem_thickening_iff_infDist_lt nonempty).mpr ?_)⟩
  exact ((exponential p n).trans (mul_le_mul_of_nonneg_left hp (by positivity))).trans_lt (hk n hn)

theorem coords {p : Plane} (hp : p ∈ D) : p.1 ∈ I ∧ p.2 ∈ I := by
  refine ⟨hp.1,?_⟩
  rcases hp.2 with h|⟨_,h0,h1⟩
  · rw [h]; exact ⟨le_rfl,zero_le_one⟩
  · exact ⟨h0,h1.trans hp.1.2⟩

theorem strict {p : Plane} (hp : infDist p D ≤ 1/2) : p ∈ interior N := by
  obtain ⟨q,hq,hd⟩ := (infDist_lt_iff nonempty).mp (hp.trans_lt (by norm_num : (1:ℝ)/2 < 1))
  obtain ⟨⟨hx,hx'⟩,⟨hy,hy'⟩⟩ := coords hq
  rw [Prod.dist_eq,max_lt_iff,Real.dist_eq,Real.dist_eq,abs_lt,abs_lt] at hd
  rw [N,interior_prod_eq,interior_Icc]
  exact ⟨⟨by linarith [hd.1.1],by linarith [hd.1.2]⟩,⟨by linarith [hd.2.1],by linarith [hd.2.2]⟩⟩

theorem inside : D ⊆ interior N := fun _ h => strict (by rw [infDist_zero_of_mem h]; norm_num)
theorem box_bound {p : Plane} (hp : p ∈ N) : infDist p D ≤ 2 := by
  apply (infDist_le_dist_of_mem zero_mem).trans
  rw [Prod.dist_eq,Real.dist_eq,Real.dist_eq,Prod.fst_zero,Prod.snd_zero,
      sub_zero,sub_zero,max_le_iff,abs_le,abs_le]
  exact ⟨⟨by linarith [hp.1.1],hp.1.2⟩,⟨by linarith [hp.2.1],hp.2.2⟩⟩

theorem inward : MapsTo F N (interior N) := by
  intro x hx
  exact strict ((contraction x).trans (by linarith [box_bound hx]))

theorem core : (⋂ n : ℕ, F^[n] '' N) = D := by
  ext x
  rw [mem_iInter]
  constructor
  · intro h
    by_contra hn
    have hd := (compact.isClosed.notMem_iff_infDist_pos nonempty).mp hn
    obtain ⟨k,hk⟩ := ((decay 2).eventually (gt_mem_nhds hd)).exists
    obtain ⟨y,hy,he⟩ := h k
    rw [← he] at hk
    exact hk.not_ge ((exponential y k).trans (mul_le_mul_of_nonneg_left
      (box_bound hy) (by positivity)))
  · intro hx n
    exact image_mono (inside.trans interior_subset)
      ((show SurjOn F D D from invariant.ge).iterate n hx)
end Comb
