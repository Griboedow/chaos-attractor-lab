import CombAttraction

/-!
The scalar factor has countably many laps. A finite inverse itinerary
has diameter at most 2⁻ⁿ and maps onto a whole dyadic cell. No point at
the accumulation endpoint has to choose a nonexistent last cell.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb

def reset (s : ℝ) := 1 - s/2
def leg₁ (a s : ℝ) := (s + 2*a)/6
def leg₂ (a s : ℝ) := a - s/6
def leg₃ (a s : ℝ) := (s + 4*a)/6

def Branch (V W : Set ℝ) (u : ℝ → ℝ) : Prop :=
  Continuous u ∧ MapsTo u V W ∧ (∀ s ∈ V, T (u s) = s) ∧
    ∀ x y, dist (u x) (u y) ≤ (1/2:ℝ)*dist x y

theorem top_branch : Branch I (cell 0) reset := by
  have hm : MapsTo reset I (cell 0) := by
    rintro x ⟨hl,hu⟩
    change r 1 ≤ 1 - x/2 ∧ 1 - x/2 ≤ r 0
    norm_num [r]
    constructor <;> linarith
  refine ⟨by unfold reset; fun_prop,hm,fun s hs => ?_,fun x y => ?_⟩
  · rw [T,path_top (hm hs)]
    change (2-2*(1-s/2))+0 = s
    ring
  · rw [reset,reset,Real.dist_eq,Real.dist_eq,sub_sub_sub_cancel_left,← sub_div,abs_div,abs_sub_comm y x]
    norm_num
    linarith

theorem cell_bounds {i : ℕ} {s : ℝ} (hs : s ∈ cell i) :
    r (i+1) ≤ s ∧ s ≤ 2*r (i+1) := by
  exact ⟨hs.1,by rw [r_succ]; linarith [hs.2]⟩

theorem leg₁_branch (i : ℕ) : Branch (cell i) (cell (i+1)) (leg₁ (r (i+1))) := by
  let a := r (i+1)
  have h0 : 0 < a := r_pos _
  have bound {s} (hs : s ∈ cell i) : a ≤ s ∧ s ≤ 2*a := cell_bounds hs
  have hm : MapsTo (leg₁ a) (cell i) (cell (i+1)) := by
    intro x hx
    change r (i+1+1) ≤ (x+2*a)/6 ∧ (x+2*a)/6 ≤ a
    rw [r_succ (i+1)]
    change a/2 ≤ _ ∧ _
    constructor <;> linarith [(bound hx).1,(bound hx).2]
  refine ⟨by unfold leg₁; fun_prop,hm,fun s hs => ?_,fun x y => ?_⟩
  · change T (leg₁ a s) = s
    rw [T,path_cell (hm hs),piece]
    change S (excursion a ((s+2*a)/6)) = s
    rw [up (by linarith [(bound hs).1]) (by linarith [(bound hs).2])]
    unfold S
    dsimp only
    ring
  · rw [leg₁,leg₁,Real.dist_eq,Real.dist_eq,← sub_div,add_sub_add_right_eq_sub,abs_div]
    norm_num
    linarith [abs_nonneg (x-y)]

theorem leg₂_branch (i : ℕ) : Branch (cell i) (cell (i+1)) (leg₂ (r (i+1))) := by
  let a := r (i+1)
  have h0 : 0 < a := r_pos _
  have bound {s} (hs : s ∈ cell i) : a ≤ s ∧ s ≤ 2*a := cell_bounds hs
  have hm : MapsTo (leg₂ a) (cell i) (cell (i+1)) := by
    intro x hx
    change r (i+1+1) ≤ a - x/6 ∧ a - x/6 ≤ a
    rw [r_succ (i+1)]
    change a/2 ≤ _ ∧ _
    constructor <;> linarith [(bound hx).1,(bound hx).2]
  refine ⟨by unfold leg₂; fun_prop,hm,fun s hs => ?_,fun x y => ?_⟩
  · change T (leg₂ a s) = s
    rw [T,path_cell (hm hs),piece]
    change S (excursion a (a-s/6)) = s
    rw [down (by linarith [(bound hs).2]) (by linarith [(bound hs).1])]
    unfold S
    dsimp only
    ring
  · rw [leg₂,leg₂,Real.dist_eq,Real.dist_eq,sub_sub_sub_cancel_left,← sub_div,abs_div,abs_sub_comm y x]
    norm_num
    linarith [abs_nonneg (x-y)]

theorem leg₃_branch (i : ℕ) : Branch (cell i) (cell (i+1)) (leg₃ (r (i+1))) := by
  let a := r (i+1)
  have h0 : 0 < a := r_pos _
  have bound {s} (hs : s ∈ cell i) : a ≤ s ∧ s ≤ 2*a := cell_bounds hs
  have hm : MapsTo (leg₃ a) (cell i) (cell (i+1)) := by
    intro x hx
    change r (i+1+1) ≤ (x+4*a)/6 ∧ (x+4*a)/6 ≤ a
    rw [r_succ (i+1)]
    change a/2 ≤ _ ∧ _
    constructor <;> linarith [(bound hx).1,(bound hx).2]
  refine ⟨by unfold leg₃; fun_prop,hm,fun s hs => ?_,fun x y => ?_⟩
  · change T (leg₃ a s) = s
    rw [T,path_cell (hm hs),piece]
    change S (excursion a ((s+4*a)/6)) = s
    rw [right (by linarith [(bound hs).1]) (by linarith [(bound hs).2])]
    unfold S
    dsimp only
    ring
  · rw [leg₃,leg₃,Real.dist_eq,Real.dist_eq,← sub_div,add_sub_add_right_eq_sub,abs_div]
    norm_num
    linarith [abs_nonneg (x-y)]

theorem cells_onto (n : ℕ) : SurjOn T^[n+1] (cell n) I := by
  induction n with
  | zero =>
    intro x hx
    exact ⟨_,top_branch.2.1 hx,top_branch.2.2.1 x hx⟩
  | succ n ih =>
    intro x hx
    obtain ⟨s,hs,rfl⟩ := ih hx
    refine ⟨_,(leg₁_branch n).2.1 hs,?_⟩
    rw [iterate_succ_apply, (leg₁_branch n).2.2.1 s hs]

theorem subcell {U : Set ℝ} (ho : IsOpen U) (hu : (I ∩ U).Nonempty) :
    ∃ n, (cell n ∩ U).Nonempty := by
  obtain ⟨x,⟨hx,hx'⟩,h⟩ := hu
  rcases hx.eq_or_lt with he|hl
  · subst x
    obtain ⟨n,hn⟩ := (r_tendsto.eventually (ho.mem_nhds h)).exists
    exact ⟨n,r n,⟨r_anti (Nat.le_succ n),le_rfl⟩,hn⟩
  · obtain ⟨n,hn⟩ := cover hl hx'
    exact ⟨n,x,hn,h⟩

theorem leg_through {i : ℕ} {x : ℝ} (hx : x ∈ cell (i+1)) :
    ∃ u, Branch (cell i) (cell (i+1)) u ∧ x ∈ u '' cell i := by
  let a := r (i+1)
  have h0 : 0 < a := r_pos _
  have h1 : a/2 ≤ x := by unfold a; rw [← r_succ]; exact hx.1
  have h2 : x ≤ a := hx.2
  have mem (s : ℝ) (hs : a ≤ s) (hs' : s ≤ 2*a) : s ∈ cell i := by
    exact ⟨hs, by unfold a at hs'; rw [r_succ] at hs'; linarith⟩
  rcases le_total x (2*a/3) with u|u
  · refine ⟨_,leg₁_branch i,6*x-2*a,mem _ (by linarith) (by linarith),?_⟩
    change leg₁ a _ = x
    unfold leg₁
    ring
  rcases le_total x (5*a/6) with v|v
  · refine ⟨_,leg₂_branch i,6*a-6*x,mem _ (by linarith) (by linarith),?_⟩
    change leg₂ a _ = x
    unfold leg₂
    ring
  · refine ⟨_,leg₃_branch i,6*x-4*a,mem _ (by linarith) (by linarith),?_⟩
    change leg₃ a _ = x
    unfold leg₃
    ring

theorem pullback {i : ℕ} {U : Set ℝ} (ho : IsOpen U) (hu : (cell i ∩ U).Nonempty) :
    ∃ j u, Branch (cell j) (cell i) u ∧ (cell j ∩ u ⁻¹' U).Nonempty := by
  obtain ⟨x,hx,h⟩ := hu
  cases i with
  | zero =>
    have hv : (I ∩ reset ⁻¹' U).Nonempty := by
      have h0 : 1/2 ≤ x := by simpa [r] using hx.1
      have h1 : x ≤ 1 := (cell_sub _ hx).2
      refine ⟨2-2*x,⟨by linarith,by linarith⟩,?_⟩
      change reset (2-2*x) ∈ U
      rw [show reset (2-2*x) = x by unfold reset; ring]
      exact h
    obtain ⟨j,hj⟩ := subcell (ho.preimage top_branch.1) hv
    exact ⟨j,reset,⟨top_branch.1,top_branch.2.1.mono_left (cell_sub j),
      fun x hx => top_branch.2.2.1 x (cell_sub _ hx),top_branch.2.2.2⟩,hj⟩
  | succ i =>
    obtain ⟨u,hu,y,hy,he⟩ := leg_through hx
    exact ⟨i,u,hu,y,hy,show u y ∈ U from he.symm ▸ h⟩

theorem cylinders (n : ℕ) {i : ℕ} {U : Set ℝ} (ho : IsOpen U)
    (hu : (cell i ∩ U).Nonempty) :
    ∃ (j : ℕ) (u : ℝ → ℝ), MapsTo u (cell j) (cell i) ∧ (cell j ∩ u ⁻¹' U).Nonempty ∧
      (∀ s ∈ cell j, T^[n] (u s) = s) ∧ ∀ x y, dist (u x) (u y) ≤ r n * dist x y := by
  induction n generalizing i U with
  | zero => exact ⟨i,id,mapsTo_id _,hu,fun _ _ => rfl,fun _ _ => by simp⟩
  | succ n ih =>
    obtain ⟨j,u,hu,hv⟩ := pullback ho hu
    obtain ⟨k,v,hm,hh,he,hd⟩ := ih (ho.preimage hu.1) hv
    refine ⟨k,u ∘ v,hu.2.1.comp hm,hh,fun s hs => ?_,fun x y => ?_⟩
    · rw [comp_apply,iterate_succ_apply,hu.2.2.1 _ (hm hs),he s hs]
    · apply (hu.2.2.2 _ _).trans
      rw [r_succ]
      linarith [hd x y]

/-- Every open set meeting the interval maps onto it at all sufficiently
late times. The same open set contains a periodic point. -/
theorem full_interval {U : Set ℝ} (ho : IsOpen U) (hu : (I ∩ U).Nonempty) :
    (∃ k : ℕ, ∀ n ≥ k, SurjOn T^[n] (I ∩ U) I) ∧
    (∃ x ∈ I ∩ U, ∃ n : ℕ, 0 < n ∧ T^[n] x = x) := by
  obtain ⟨x,hx,h⟩ := hu
  obtain ⟨ε,hε,hb⟩ := Metric.mem_nhds_iff.mp (ho.mem_nhds h)
  obtain ⟨i,hi⟩ := subcell isOpen_ball ⟨x,hx,mem_ball_self (half_pos hε)⟩
  obtain ⟨k,hk⟩ := (r_tendsto.eventually (gt_mem_nhds (half_pos hε))).exists
  obtain ⟨j,u,hm,⟨z,hz,hb'⟩,he,hd⟩ := cylinders k isOpen_ball hi
  have hz' : dist (u z) x < ε/2 := hb'
  let m := j+1+k
  let V := I ∩ ball x ε
  have coverV : SurjOn T^[m] V I := by
    intro y hy
    obtain ⟨s,hs,rfl⟩ := cells_onto j hy
    refine ⟨u s,⟨cell_sub _ (hm hs),?_⟩,by rw [show m = j+1+k from rfl,iterate_add_apply,he _ hs]⟩
    have d : dist s z ≤ 1 := by
      rw [Real.dist_eq,abs_le]
      obtain ⟨s0,s1⟩ := cell_sub _ hs
      obtain ⟨z0,z1⟩ := cell_sub _ hz
      constructor <;> linarith
    have dd := (hd s z).trans (mul_le_of_le_one_right (r_pos _).le d)
    rw [mem_ball]
    linarith [dist_triangle (u s) (u z) x]
  have sub : V ⊆ I ∩ U := inter_subset_inter_right I hb
  constructor
  · refine ⟨m,fun n hn y hy => ?_⟩
    obtain ⟨s,hs,rfl⟩ := (show SurjOn T I I from T_onto.ge).iterate (n-m) hy
    obtain ⟨t,ht,rfl⟩ := coverV hs
    exact ⟨t,sub ht,by rw [← iterate_add_apply,Nat.sub_add_cancel hn]⟩
  · have hc : IsPreconnected V := by
      unfold V I
      rw [Real.ball_eq_Ioo]
      exact (ordConnected_Icc.inter ordConnected_Ioo).isPreconnected
    obtain ⟨a,ha,ha'⟩ := coverV (show 0 ∈ I from ⟨le_rfl,zero_le_one⟩)
    obtain ⟨b,hb,hb'⟩ := coverV (show 1 ∈ I from ⟨zero_le_one,le_rfl⟩)
    obtain ⟨z,hz,hz'⟩ := hc.intermediate_value₂ ha hb (T_cont.iterate m).continuousOn
      continuous_id.continuousOn (ha'.le.trans ha.1.1) (hb.1.2.trans_eq hb'.symm)
    exact ⟨z,sub hz,m,by unfold m; omega,hz'⟩

theorem full_comb {U : Set Plane} (ho : IsOpen U) (hu : (D ∩ U).Nonempty) :
    (∃ k : ℕ, ∀ n ≥ k, F^[n] '' (D ∩ U) = D) ∧
    (∃ p ∈ D ∩ U, ∃ n : ℕ, 0 < n ∧ F^[n] p = p) := by
  have hv : (I ∩ path ⁻¹' U).Nonempty := by
    obtain ⟨p,hp,h⟩ := hu
    obtain ⟨s,hs,rfl⟩ := path_onto.ge hp
    exact ⟨s,hs,h⟩
  obtain ⟨⟨k,hk⟩,⟨s,⟨_,hs⟩,m,hm,he⟩⟩ := full_interval (ho.preimage path_cont) hv
  refine ⟨⟨k,fun n hn => ?_⟩,⟨path s,⟨path_mem _,hs⟩,m,hm,?_⟩⟩
  · have hf : MapsTo F D D := mapsTo_iff_image_subset.mpr invariant.le
    refine Subset.antisymm ((hf.iterate n).mono_left inter_subset_left).image_subset ?_
    intro p hp
    obtain ⟨y,hy,rfl⟩ := path_onto.ge hp
    obtain ⟨x,⟨_,hx⟩,rfl⟩ := hk n hn hy
    exact ⟨path x,⟨path_mem _,hx⟩,((path_factor.iterate_right n).eq x).symm⟩
  · rw [← (path_factor.iterate_right m).eq s, he]

end Comb
