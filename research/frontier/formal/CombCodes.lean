import CombDynamics

/-!
Switch each excursion independently. A switch moves a tooth from
the left endpoint above the spine to the right endpoint below it.
The sum S of the two coordinates is unchanged by every switch.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb
abbrev Code := ℕ → Bool
namespace Code

variable (b : Code)

def bump (a s : ℝ) := min (6*s-3*a) (min a (6*a-6*s))
def correction : ℕ → ℝ → ℝ
  | 0 => fun _ => 0
  | n+1 => if b n then bump (r (n+1)) else fun _ => 0

open Classical in
def drift (s : ℝ) :=
  if h : ∃ n, s ∈ cell n then correction b h.choose s else 0

def P (s : ℝ) : Plane := ((path s).1 + drift b s,(path s).2 - drift b s)
def K := P b '' I

/-- The order of the tiles starts at n = 0, with the largest tooth. -/
def shape : Set Plane := {p | (p.1 ∈ I ∧ p.2 = 0) ∨ ∃ n,
  (b n = false ∧ p.1 = r (n+1) ∧ 0 ≤ p.2 ∧ p.2 ≤ r (n+1)) ∨
  (b n = true ∧ p.1 = r n ∧ -r (n+1) ≤ p.2 ∧ p.2 ≤ 0)}

theorem correction_left (n : ℕ) : correction b n (r (n+1)) = 0 := by
  cases n with
  | zero => rfl
  | succ n =>
    rw [correction,r_succ (n+1)]
    split
    · have h := r_pos (n+1)
      unfold bump
      rw [min_eq_left (le_min (by linarith) (by linarith))]
      ring
    · rfl

theorem correction_right (n : ℕ) : correction b n (r n) = 0 := by
  cases n with
  | zero => rfl
  | succ n =>
    rw [correction]
    split
    · have h := r_pos (n+1)
      unfold bump
      rw [min_eq_right (by apply le_trans (min_le_right _ _); linarith),
        min_eq_right (by linarith)]
      ring
    · rfl

theorem agree {s : ℝ} {i j : ℕ} (hi : s ∈ cell i) (hj : s ∈ cell j) (h : i < j) :
    correction b i s = correction b j s := by
  have he : s = r (i+1) := le_antisymm (hj.2.trans (r_anti h)) hi.1
  have he' : j = i+1 := by
    by_contra ht
    exact (r_strict (show i+1 < j by omega)).not_ge (hi.1.trans hj.2)
  rw [he,he',correction_left,correction_right]

theorem drift_cell {n : ℕ} {s : ℝ} (hs : s ∈ cell n) :
    drift b s = correction b n s := by
  have h : ∃ i, s ∈ cell i := ⟨n,hs⟩
  rw [drift,dif_pos h]
  rcases lt_trichotomy h.choose n with hl|he|hg
  · exact agree _ h.choose_spec hs hl
  · rw [he]
  · exact (agree _ hs h.choose_spec hg).symm

theorem drift_nonpos {s : ℝ} (h : s ≤ 0) : drift b s = 0 := by
  rw [drift,dif_neg]
  rintro ⟨n,hn⟩
  exact (r_pos (n+1)).not_ge (hn.1.trans h)

theorem drift_ge_one {s : ℝ} (h : 1 ≤ s) : drift b s = 0 := by
  rcases h.eq_or_lt with he|hl
  · rw [← he,drift_cell b (n:=0) (by norm_num [cell,r])]; rfl
  · rw [drift,dif_neg]
    rintro ⟨n,hn⟩
    exact hl.not_ge (cell_sub _ hn).2

theorem correction_cont (n : ℕ) : ContinuousOn (drift b) (cell n) := by
  have hc : Continuous (correction b n) := by
    cases n with
    | zero => rw [correction]; fun_prop
    | succ i =>
      rw [correction]
      split
      · unfold bump; fun_prop
      · fun_prop
  exact hc.continuousOn.congr fun _ hx => drift_cell b hx

theorem finite_drift_cont (n : ℕ) : ContinuousOn (drift b) (Ici (r n)) := by
  induction n with
  | zero =>
    rw [r_zero]
    exact (continuous_const (y:=(0:ℝ))).continuousOn.congr fun _ h => drift_ge_one b h
  | succ n ih =>
    rw [← Icc_union_Ici_eq_Ici (r_anti (Nat.le_succ n))]
    exact (correction_cont b n).union_of_isClosed ih isClosed_Icc isClosed_Ici

theorem drift_bounds {n : ℕ} {s : ℝ} (hs : s ∈ cell (n+1)) :
    0 ≤ drift b s ∧ drift b s ≤ r (n+1) := by
  have hx := hs.1
  rw [r_succ (n+1)] at hx
  have hy := hs.2
  have h0 := r_pos (n+1)
  rw [drift_cell _ hs,correction]
  split
  · exact ⟨le_min (by linarith) (le_min h0.le (by linarith)),
      (min_le_right _ _).trans (min_le_left _ _)⟩
  · exact ⟨le_rfl,h0.le⟩

theorem drift_size (s : ℝ) : |drift b s| ≤ 2*|s| := by
  by_cases h : ∃ n, s ∈ cell n
  · obtain ⟨n,hn⟩ := h
    cases n with
    | zero => rw [drift_cell b hn,correction,abs_zero]; positivity
    | succ n =>
      obtain ⟨h0,h1⟩ := drift_bounds b hn
      have hh := hn.1
      rw [r_succ (n+1)] at hh
      rw [abs_of_nonneg h0]
      linarith [le_abs_self s]
  · rw [drift,dif_neg h,abs_zero]; positivity

theorem drift_cont : Continuous (drift b) := by
  apply continuous_iff_continuousAt.mpr
  intro s
  rcases lt_trichotomy s 0 with hn|hz|hp
  · apply (continuous_const (y:=(0:ℝ))).continuousAt.congr
    exact (eventually_lt_nhds hn).mono (fun x hx => (drift_nonpos b hx.le).symm)
  · subst s
    apply Metric.continuousAt_iff.mpr
    intro ε hε
    refine ⟨ε/2,by positivity,?_⟩
    intro x hx
    rw [Real.dist_eq,sub_zero] at hx
    rw [drift_nonpos b le_rfl,Real.dist_eq,sub_zero]
    linarith [drift_size b x]
  · obtain ⟨n,hn⟩ := (r_tendsto.eventually (gt_mem_nhds hp)).exists
    exact (finite_drift_cont b n).continuousAt (Ici_mem_nhds hn)

theorem P_cont : Continuous (P b) :=
  (path_cont.fst.add (drift_cont b)).prodMk (path_cont.snd.sub (drift_cont b))

theorem sum (s : ℝ) : S (P b s) = T s := by simp [S,P,T]

theorem top {s : ℝ} (hs : s ∈ cell 0) : P b s = (2-2*s,0) := by
  simp [P,drift_cell b hs,correction,path_top hs]

theorem first {n : ℕ} {s : ℝ} (hs : s ∈ cell (n+1)) (h : s ≤ 2*r (n+1)/3) :
    P b s = if b n then (6*s-2*r (n+1),0) else (r (n+1),6*s-3*r (n+1)) := by
  have hf : r (n+1)/2 ≤ s := by rw [← r_succ]; exact hs.1
  simp only [P,path_cell hs,piece,up hf h,drift_cell _ hs,correction]
  split
  · unfold bump
    rw [min_eq_left (le_min (by linarith) (by linarith))]
    congr 1 <;> ring
  · simp

theorem second {n : ℕ} {s : ℝ} (hs : s ∈ cell (n+1))
    (h : 2*r (n+1)/3 ≤ s) (h' : s ≤ 5*r (n+1)/6) :
    P b s = if b n then (2*r (n+1),4*r (n+1)-6*s) else (r (n+1),5*r (n+1)-6*s) := by
  simp only [P,path_cell hs,piece,down h h',drift_cell _ hs,correction]
  split
  · unfold bump
    rw [min_eq_left (show r (n+1) ≤ 6*r (n+1)-6*s by linarith),min_eq_right (by linarith)]
    congr 1 <;> ring
  · simp

theorem third {n : ℕ} {s : ℝ} (hs : s ∈ cell (n+1)) (h : 5*r (n+1)/6 ≤ s) :
    P b s = if b n then (2*r (n+1),6*s-6*r (n+1)) else (6*s-4*r (n+1),0) := by
  have h' := hs.2
  simp only [P,path_cell hs,piece,right h h',drift_cell _ hs,correction]
  split
  · unfold bump
    rw [min_eq_right (show 6*r (n+1)-6*s ≤ r (n+1) by linarith),min_eq_right (by linarith)]
    congr 1 <;> ring
  · simp

theorem in_shape (s : ℝ) : P b s ∈ shape b := by
  by_cases h : ∃ n, s ∈ cell n
  · obtain ⟨i,hi⟩ := h
    cases i with
    | zero =>
      rw [top _ hi]
      obtain ⟨hl,hr⟩ := hi
      norm_num [r] at hl hr
      left
      exact ⟨⟨by linarith,by linarith⟩,rfl⟩
    | succ i =>
      have h0 := r_pos (i+1)
      have h1 := (tooth_bounds' (tooth_mem i)).2
      have he : 2*r (i+1) = r i := by rw [r_succ]; ring
      have hf : r (i+1)/2 ≤ s := by rw [← r_succ]; exact hi.1
      have ht := hi.2
      rcases le_total s (2*r (i+1)/3) with u|u
      · rw [first _ hi u]
        split
        · exact Or.inl ⟨⟨by linarith,by linarith⟩,rfl⟩
        · rename_i h
          exact Or.inr ⟨i,Or.inl ⟨by simpa using h,rfl,by linarith,by linarith⟩⟩
      rcases le_total s (5*r (i+1)/6) with v|v
      · rw [second _ hi u v]
        split
        · rename_i h
          exact Or.inr ⟨i,Or.inr ⟨h,he,by linarith,by linarith⟩⟩
        · rename_i h
          exact Or.inr ⟨i,Or.inl ⟨by simpa using h,rfl,by linarith,by linarith⟩⟩
      · rw [third _ hi v]
        split
        · rename_i h
          exact Or.inr ⟨i,Or.inr ⟨h,he,by linarith,by linarith⟩⟩
        · exact Or.inl ⟨⟨by linarith,by linarith⟩,rfl⟩
  · rw [P,drift,dif_neg h,path,dif_neg h]
    exact Or.inl ⟨by simp [I],by simp⟩

theorem image : K b = shape b := by
  refine Subset.antisymm (image_subset_iff.mpr (fun x _ => in_shape b x)) ?_
  rintro ⟨x,y⟩ h
  rcases h with ⟨⟨hx,hx'⟩,hy⟩ | ⟨n,h|h⟩
  · change y = 0 at hy
    subst y
    have hc : 1-x/2 ∈ cell 0 := by
      change 0 ≤ x at hx
      change x ≤ 1 at hx'
      norm_num [cell,r]
      constructor <;> linarith
    refine ⟨_,cell_sub 0 hc,?_⟩
    rw [top b hc]
    congr 1
    ring
  · change b n = false ∧ x = r (n+1) ∧ 0 ≤ y ∧ y ≤ r (n+1) at h
    obtain ⟨hb,rfl,hy,hy'⟩ := h
    let s := (y+3*r (n+1))/6
    have hc : s ∈ cell (n+1) := by
      change r (n+1+1) ≤ s ∧ s ≤ r (n+1)
      rw [r_succ (n+1)]
      unfold s
      constructor <;> linarith
    refine ⟨s,cell_sub _ hc,?_⟩
    rw [first b hc (by unfold s; linarith),if_neg (by simp [hb])]
    congr 1
    unfold s
    ring
  · change b n = true ∧ x = r n ∧ -r (n+1) ≤ y ∧ y ≤ 0 at h
    obtain ⟨hb,rfl,hy,hy'⟩ := h
    let s := (y+6*r (n+1))/6
    have hc : s ∈ cell (n+1) := by
      change r (n+1+1) ≤ s ∧ s ≤ r (n+1)
      rw [r_succ (n+1)]
      unfold s
      constructor <;> linarith [r_pos (n+1)]
    refine ⟨s,cell_sub _ hc,?_⟩
    rw [third b hc (by unfold s; linarith),if_pos hb]
    congr 1
    · rw [r_succ]; ring
    · unfold s; ring

theorem member (s : ℝ) : P b s ∈ K b := (image b).ge (in_shape b s)

theorem compact : IsCompact (K b) := isCompact_Icc.image (P_cont b)
theorem connected : IsConnected (K b) :=
  (isConnected_Icc zero_le_one).image _ (P_cont b).continuousOn
theorem zero_mem : (0:Plane) ∈ K b := (image b).ge (Or.inl ⟨⟨le_rfl,zero_le_one⟩,rfl⟩)
theorem nonempty : (K b).Nonempty := ⟨_,zero_mem b⟩

theorem onto : S '' K b = I := by
  rw [K,image_image,show (fun x => S (P b x)) = T from funext (sum b),T_onto]

theorem drift_gap (c : Code) (m : ℕ) (hm : ∀ i < m, b i = c i) (s : ℝ) :
    |drift b s - drift c s| ≤ r (m+1) := by
  have hp := r_pos (m+1)
  by_cases h : ∃ n, s ∈ cell n
  · obtain ⟨i,hi⟩ := h
    cases i with
    | zero => simp [drift_cell _ hi,correction,hp.le]
    | succ i =>
      rcases lt_or_ge i m with hl|hg
      · simp [drift_cell _ hi,correction,hm i hl,hp.le]
      obtain ⟨h1,h2⟩ := drift_bounds b hi
      obtain ⟨h3,h4⟩ := drift_bounds c hi
      have h5 := r_anti (Nat.succ_le_succ hg)
      rw [abs_le]
      constructor <;> linarith
  · simp [drift,h,hp.le]

end Code
end Comb
