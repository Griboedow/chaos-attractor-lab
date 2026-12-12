import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Topology.MetricSpace.HausdorffDistance
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.Ring

/-!
A continuous map of the plane with an attracting comb. The parametrization
makes three straight traversals in each of countably many dyadic intervals.
All metric estimates use the product maximum distance.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb

abbrev Plane := ℝ × ℝ
def I := Icc (0:ℝ) 1
def r (n : ℕ) : ℝ := (1/2:ℝ)^n
def cell (n : ℕ) := Icc (r (n+1)) (r n)
def teeth := range (fun n : ℕ => r (n+1))

/-- The specified set, independently of any dynamics. -/
def D : Set Plane := {p | p.1 ∈ I ∧
  (p.2 = 0 ∨ (p.1 ∈ teeth ∧ 0 ≤ p.2 ∧ p.2 ≤ p.1))}

@[simp] theorem r_zero : r 0 = 1 := pow_zero _
theorem r_pos (n : ℕ) : 0 < r n := by unfold r; positivity
theorem r_succ (n : ℕ) : r (n+1) = r n / 2 := by rw [r,r,pow_succ]; ring
theorem r_anti : Antitone r :=
  fun _ _ h => pow_le_pow_of_le_one (by norm_num) (by norm_num) h
theorem r_le (n : ℕ) : r n ≤ 1 := by simpa using r_anti (Nat.zero_le n)
theorem r_strict : StrictAnti r := by
  intro i j h
  have hh : r (i+1) < r i := by rw [r_succ]; linarith [r_pos i]
  exact (r_anti (show i+1 ≤ j from h)).trans_lt hh

theorem r_tendsto : Tendsto r atTop (𝓝 0) :=
  tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num) (by norm_num)

theorem cell_sub (n : ℕ) : cell n ⊆ I :=
  Icc_subset_Icc (r_pos _).le (r_le _)

theorem cover {s : ℝ} (h : 0 < s) (h' : s ≤ 1) : ∃ n, s ∈ cell n := by
  obtain ⟨n,h1,h2⟩ := exists_nat_pow_near_of_lt_one h h'
    (by norm_num : (0:ℝ) < 1/2) (by norm_num)
  exact ⟨n,h1.le,h2⟩

/-- On the cell [a/2,a], travel up the tooth, back down, then right. -/
def excursion (a s : ℝ) : Plane :=
  let v := 6*s - 3*a
  (a + max 0 (v-2*a), max 0 (min v (2*a-v)))

theorem up {a s : ℝ} (h : a/2 ≤ s) (h' : s ≤ 2*a/3) :
    excursion a s = (a,6*s-3*a) := by
  unfold excursion
  dsimp only
  rw [max_eq_left (by linarith),add_zero,min_eq_left (by linarith),max_eq_right (by linarith)]

theorem down {a s : ℝ} (h : 2*a/3 ≤ s) (h' : s ≤ 5*a/6) :
    excursion a s = (a,5*a-6*s) := by
  unfold excursion
  dsimp only
  rw [max_eq_left (by linarith), add_zero, min_eq_right (by linarith),
    max_eq_right (by linarith)]
  congr 1
  ring

theorem right {a s : ℝ} (h : 5*a/6 ≤ s) (h' : s ≤ a) :
    excursion a s = (6*s-4*a,0) := by
  unfold excursion
  dsimp only
  rw [max_eq_right (by linarith), min_eq_right (by linarith),
    max_eq_left (by linarith)]
  congr 1
  ring

def piece : ℕ → ℝ → Plane
  | 0 => fun s => (2-2*s,0)
  | n+1 => excursion (r (n+1))

theorem piece_left (n : ℕ) : piece n (r (n+1)) = (r n,0) := by
  cases n with
  | zero => norm_num [piece,r]
  | succ n =>
    rw [piece,r_succ (n+1),up le_rfl (by linarith [r_pos (n+1)])]
    congr 1
    ring

theorem piece_right (n : ℕ) : piece (n+1) (r (n+1)) = (r n,0) := by
  rw [piece,right (by linarith [r_pos (n+1)]) le_rfl,r_succ]
  congr 1
  ring

theorem glue {s : ℝ} {i j : ℕ} (hi : s ∈ cell i) (hj : s ∈ cell j) (h : i < j) :
    piece i s = piece j s := by
  have he : s = r (i+1) := le_antisymm (hj.2.trans (r_anti h)) hi.1
  have he' : j = i+1 := by
    by_contra ht
    exact (r_strict (show i+1 < j by omega)).not_ge (hi.1.trans hj.2)
  rw [he,he',piece_left,piece_right]

open Classical in
def path (s : ℝ) : Plane :=
  if h : ∃ n, s ∈ cell n then piece h.choose s else 0

theorem path_cell {n : ℕ} {s : ℝ} (hs : s ∈ cell n) : path s = piece n s := by
  have h : ∃ i, s ∈ cell i := ⟨n,hs⟩
  rw [path,dif_pos h]
  rcases lt_trichotomy h.choose n with hl|he|hg
  · exact glue h.choose_spec hs hl
  · rw [he]
  · exact (glue hs h.choose_spec hg).symm

theorem path_nonpos {s : ℝ} (h : s ≤ 0) : path s = 0 := by
  rw [path,dif_neg]
  rintro ⟨n,hn⟩
  exact (r_pos (n+1)).not_ge (hn.1.trans h)

theorem path_ge_one {s : ℝ} (h : 1 ≤ s) : path s = 0 := by
  rcases h.eq_or_lt with he|hl
  · rw [← he,path_cell (n:=0) (by norm_num [cell,r])]
    norm_num [piece,Prod.ext_iff]
  · rw [path,dif_neg]
    rintro ⟨n,hn⟩
    exact hl.not_ge (cell_sub _ hn).2

theorem continuous_pieces (n : ℕ) : ContinuousOn path (cell n) := by
  have hc : Continuous (piece n) := by
    cases n with
    | zero => rw [piece]; fun_prop
    | succ i => rw [piece]; unfold excursion; fun_prop
  exact hc.continuousOn.congr fun _ hx => path_cell hx

theorem finite_cont (n : ℕ) : ContinuousOn path (Ici (r n)) := by
  induction n with
  | zero =>
    rw [r_zero]
    exact (continuous_const (y:=(0:Plane))).continuousOn.congr fun _ h => path_ge_one h
  | succ n ih =>
    rw [← Icc_union_Ici_eq_Ici (r_anti (Nat.le_succ n))]
    exact (continuous_pieces n).union_of_isClosed ih isClosed_Icc isClosed_Ici

theorem tooth_bounds {a s : ℝ} (h0 : 0 < a) (h : a/2 ≤ s) (h' : s ≤ a) :
    a ≤ (excursion a s).1 ∧ (excursion a s).1 ≤ 2*a ∧
      0 ≤ (excursion a s).2 ∧ (excursion a s).2 ≤ a ∧
      ((excursion a s).2 = 0 ∨ (excursion a s).1 = a) := by
  rcases le_total s (2*a/3) with u|u
  · rw [up h u]
    exact ⟨le_rfl,by linarith,by linarith,by linarith,Or.inr rfl⟩
  rcases le_total s (5*a/6) with v|v
  · rw [down u v]
    exact ⟨le_rfl,by linarith,by linarith,by linarith,Or.inr rfl⟩
  · rw [right v h']
    exact ⟨by linarith,by linarith,le_rfl,h0.le,Or.inl rfl⟩

theorem tail_bounds {n : ℕ} {s : ℝ} (hs : s ∈ cell (n+1)) :
    r (n+1) ≤ (path s).1 ∧ (path s).1 ≤ 2*r (n+1) ∧
      0 ≤ (path s).2 ∧ (path s).2 ≤ r (n+1) ∧
      ((path s).2 = 0 ∨ (path s).1 = r (n+1)) := by
  rw [path_cell hs,piece]
  exact tooth_bounds (r_pos _) (by rw [← r_succ]; exact hs.1) hs.2

theorem path_small {s : ℝ} (h : s < 1/2) : dist (path s) 0 ≤ 4*|s| := by
  rcases le_or_gt s 0 with hs|hs
  · rw [path_nonpos hs,dist_self]; positivity
  obtain ⟨n,hn⟩ := cover hs (by linarith)
  cases n with
  | zero =>
    have : 1/2 ≤ s := by simpa [r] using hn.1
    linarith
  | succ n =>
    obtain ⟨hx,hx',hy,hy',_⟩ := tail_bounds hn
    have ha := hn.1
    rw [r_succ (n+1)] at ha
    rw [Prod.dist_eq,Real.dist_eq,Real.dist_eq,Prod.fst_zero,Prod.snd_zero,
      sub_zero,sub_zero,abs_of_pos hs,abs_of_nonneg hy,abs_of_nonneg ((r_pos _).le.trans hx)]
    exact max_le (by linarith) (by linarith)

theorem path_cont : Continuous path := by
  apply continuous_iff_continuousAt.mpr
  intro s
  rcases lt_trichotomy s 0 with hn|hz|hp
  · apply (continuous_const (y:=(0:Plane))).continuousAt.congr
    exact (eventually_lt_nhds hn).mono (fun x hx => (path_nonpos hx.le).symm)
  · subst s
    apply Metric.continuousAt_iff.mpr
    intro ε hε
    refine ⟨min (1/2) (ε/4),by positivity,?_⟩
    intro x hx
    rw [Real.dist_eq,sub_zero,lt_min_iff] at hx
    rw [path_nonpos le_rfl]
    exact (path_small ((le_abs_self x).trans_lt hx.1)).trans_lt (by linarith [hx.2])
  · obtain ⟨n,hn⟩ := (r_tendsto.eventually (gt_mem_nhds hp)).exists
    exact (finite_cont n).continuousAt (Ici_mem_nhds hn)
end Comb
