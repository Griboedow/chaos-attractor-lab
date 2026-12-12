import PolynomialBranch

/-!
Product normalization removes the spurious zero at h = 0.
-/
open Set Function Filter Topology
noncomputable section
namespace PolynomialWindow

def S (d h : ℝ) : ℕ → ℝ
  | 0 => 1
  | r+1 => (G d h (r+1) + G d (-h) (r+1))*S d h r

theorem G_nonneg (d x : ℝ) (r : ℕ) : 0 ≤ G d x (r+1) := Real.sqrt_nonneg _

theorem back {d x : ℝ} (hd : 1 ≤ d) (hx : -1 ≤ x) (r : ℕ) :
    G d x (r+1)^2 = d+G d x r := by
  apply Real.sq_sqrt
  cases r with
  | zero => rw [G]; linarith
  | succ r => linarith [G_nonneg d x r]

theorem S_pos {d h : ℝ} (hd : 1 ≤ d) (hh : 0 ≤ h) (r : ℕ) : 0 < S d h r := by
  induction r with
  | zero => norm_num [S]
  | succ r ih =>
    rw [S]
    exact mul_pos (by linarith [G_one hd hh r, G_nonneg d (-h) r]) ih

theorem S_difference {d h : ℝ} (hd : 1 ≤ d) (hh : 0 ≤ h) (hb : h ≤ 1) (r : ℕ) :
    (G d h r-G d (-h) r)*S d h r = 2*h := by
  induction r with
  | zero => simp only [G,S]; ring
  | succ r ih =>
    rw [S,← mul_assoc,mul_comm (G _ _ _ - _),← sq_sub_sq,back hd (show -1 ≤ h by linarith),
      back hd (show -1 ≤ -h by linarith),add_sub_add_left_eq_sub]
    exact ih

def gap (r : ℕ) (h : ℝ) := 2-h*(2*D r h-h^2)*S (D r h) h r

theorem gap_cont (r : ℕ) : ContinuousOn (gap r) (Icc 0 (H r)) := by
  have ha (j : ℕ) : ContinuousOn (fun x => S (D r x) x j) (Icc 0 (H r)) := by
    induction j with
    | zero => exact continuousOn_const
    | succ j ih =>
      exact ((G_cont (D_cont r) continuousOn_id (j+1)).add
        (G_cont (D_cont r) continuousOn_id.neg (j+1))).mul ih
  unfold gap
  have hb := D_cont r
  have hc := ha r
  fun_prop

theorem gap_identity (r : ℕ) {h : ℝ} (hh : h ∈ Icc 0 (H r)) :
    (Q (D r h) (Q (D r h) h) - G (D r h) (-h) r) * S (D r h) h r = h*gap r h := by
  have he := S_difference ((bounds r).2.2.1.trans (root r hh).1.1) hh.1
    (hh.2.trans (bounds r).2.1.le) r
  rw [← (root r hh).2] at he
  unfold gap Q
  linarith

theorem gap_end (r : ℕ) : gap r (H r) < 0 := by
  have he := root r (right_mem_Icc.mpr (bounds r).1.le)
  have hd := (bounds r).2.2.1.trans he.1.1
  cases r with
  | zero =>
    have hh := he.2
    rw [G] at hh
    change D 0 (H 0) ^2 - D 0 (H 0) = 85/100 at hh
    have hu : 154/100 < D 0 (H 0) := by
      by_contra! h
      nlinarith
    unfold gap
    rw [S]
    unfold H at *
    norm_num at *
    linarith
  | succ r =>
    let j := r+1
    let d := D j (H j)
    have hh : H j = 1/2 := by simp [j,H]
    have hl : 17/10 ≤ d := by simpa [j,L,d] using he.1.1
    have hu : d ≤ 2 := he.1.2
    have hb : -1/2 ≤ G d (-(H j)) r := by
      cases r with
      | zero => rw [G,hh]; norm_num
      | succ r => linarith [G_nonneg d (-(H j)) r]
    have hx : 17/16 < G d (-(H j)) j := by
      apply (Real.lt_sqrt (by norm_num)).2
      linarith
    have hq : Q d (Q d (H j)) ≤ 17/16 := by
      unfold Q
      rw [hh]
      nlinarith
    have hp := S_pos hd (bounds j).1.le j
    have hv := mul_neg_of_neg_of_pos (sub_neg.mpr (hq.trans_lt hx)) hp
    rw [gap_identity j (right_mem_Icc.mpr (bounds j).1.le)] at hv
    exact neg_of_mul_neg_right hv (bounds j).1.le

theorem first (r : ℕ) :
    ∃ a ∈ Ioo 0 (H r), gap r a = 0 ∧ ∀ h ∈ Ioo 0 a, 0 < gap r h := by
  have h0 : 0 < gap r 0 := by norm_num [gap]
  have hH := gap_end r
  have hc := gap_cont r
  let Z := {x | x ∈ Icc 0 (H r) ∧ gap r x = 0}
  have hz : IsCompact Z :=
    isCompact_Icc.of_isClosed_subset (isClosed_Icc.isClosed_eq hc continuousOn_const) fun _ hx => hx.1
  obtain ⟨x,hx,hx'⟩ := intermediate_value_Icc' (bounds r).1.le hc
    (show (0:ℝ) ∈ Icc _ _ from ⟨hH.le,h0.le⟩)
  obtain ⟨a,⟨ha,he⟩,hmin⟩ := hz.exists_isLeast ⟨x,hx,hx'⟩
  have hp := lt_of_le_of_ne ha.1 (by rintro h; rw [← h] at he; linarith)
  have hb := lt_of_le_of_ne ha.2 (by rintro h; rw [h] at he; linarith)
  refine ⟨a,⟨hp,hb⟩,he,?_⟩
  intro u hu
  by_contra! hn
  have ht := (hu.2.trans hb).le
  obtain ⟨v,hv,hv'⟩ := intermediate_value_Icc' hu.1.le (hc.mono (Icc_subset_Icc_right ht))
    (show (0:ℝ) ∈ Icc _ _ from ⟨hn,h0.le⟩)
  exact (not_le_of_gt (hv.2.trans_lt hu.2)) (hmin (show v ∈ Z from
    ⟨⟨hv.1,hv.2.trans ht⟩,hv'⟩))

end PolynomialWindow
