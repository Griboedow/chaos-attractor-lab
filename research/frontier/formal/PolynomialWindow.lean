import PolynomialItinerary

/-! Every return count has strict box and strip inequalities. -/
open Set Function Filter Topology
noncomputable section
namespace PolynomialWindow

theorem Q_cont (d : ℝ) : Continuous (Q d) := by unfold Q; fun_prop

theorem param_cont {f g : ℝ → ℝ} {s : Set ℝ} (hf : ContinuousOn f s)
    (hg : ContinuousOn g s) (r : ℕ) :
    ContinuousOn (fun t => (Q (f t))^[r] (g t)) s := by
  induction r with
  | zero => exact hg
  | succ r ih =>
    simp only [iterate_succ_apply',Q]
    unfold Q at ih
    fun_prop

theorem crossing_at_seam (r : ℕ) {h : ℝ} (hh : h ∈ Ioo 0 (H r)) (hz : gap r h = 0) :
    ∃ b ∈ Ioo 0 h, ∃ a ∈ Ioo 0 b,
      (Q (D r h))^[(r+2)*2] a < -b ∧ b < (Q (D r h))^[(r+2)*2] b := by
  let R := (Q (D r h))^[r+2]
  have hc : Continuous R := (Q_cont _).iterate _
  have h0 : R 0 = h := critical_value r (Ioo_subset_Icc_self hh)
  have he : R h = -h := critical_endpoint r (Ioo_subset_Icc_self hh) hz
  obtain ⟨b,hb,hb'⟩ := intermediate_value_Icc' hh.1.le hc.continuousOn
    (show (0:ℝ) ∈ Icc (R h) (R 0) from ⟨by linarith [hh.1],by linarith [hh.1]⟩)
  have hbp := lt_of_le_of_ne hb.1 (by rintro h'; rw [← h'] at hb'; linarith [hh.1])
  have hbu := lt_of_le_of_ne hb.2 (by rintro h'; rw [h'] at hb'; linarith [hh.1])
  have hv : (R ∘ R) 0 < -b := by simp only [comp_apply,h0,he]; linarith
  have ha := ((hc.comp hc).continuousAt (x:=0)).tendsto.eventually_lt_const hv
  have hg : ∀ᶠ a in 𝓝[>] (0:ℝ), a ∈ Ioo 0 b := Ioo_mem_nhdsGT hbp
  obtain ⟨a,hal,har⟩ := (hg.and (ha.filter_mono nhdsWithin_le_nhds)).exists
  refine ⟨b,⟨hbp,hbu⟩,a,hal,?_⟩
  rw [iterate_mul]
  change R (R a) < -b ∧ b < R (R b)
  rw [hb',h0]
  exact ⟨har,hbu⟩

theorem strict_crossing (r : ℕ) :
    ∃ h ∈ Ioo 0 (H r), 0 < gap r h ∧ ∃ b ∈ Ioo 0 h, ∃ a ∈ Ioo 0 b,
      (Q (D r h))^[(r+2)*2] a < -b ∧ b < (Q (D r h))^[(r+2)*2] b := by
  obtain ⟨u,hu,hz,hpos⟩ := first r
  obtain ⟨b,hb,a,ha,hl,hr⟩ := crossing_at_seam r hu hz
  have he : 𝓝[<] u ≤ 𝓝[Icc 0 (H r)] u := by
    apply nhdsWithin_le_of_mem
    exact mem_of_superset (Ioo_mem_nhdsLT hu.1) fun _ hx =>
      ⟨hx.1.le,(hx.2.trans hu.2).le⟩
  have hc (x : ℝ) : Tendsto (fun t => (Q (D r t))^[(r+2)*2] x)
      (𝓝[<] u) (𝓝 ((Q (D r u))^[(r+2)*2] x)) :=
    ((param_cont (D_cont r) continuousOn_const ((r+2)*2)) u (Ioo_subset_Icc_self hu)).mono_left he
  have hg : ∀ᶠ t in 𝓝[<] u, t ∈ Ioo b u := Ioo_mem_nhdsLT hb.2
  obtain ⟨h,hh,hl',hr'⟩ := (hg.and (((hc a).eventually_lt_const hl).and
    ((hc b).eventually_const_lt hr))).exists
  have h0 := hb.1.trans hh.1
  exact ⟨h,⟨h0,hh.2.trans hu.2⟩,hpos h ⟨h0,hh.2⟩,b,⟨hb.1,hh.1⟩,a,ha,hl',hr'⟩

/-- Two symmetric strips [-b,-a] and [a,b]. -/
structure Window (k : ℕ) where
  d : ℝ
  B : ℝ
  a : ℝ
  b : ℝ
  param : d ∈ Ioo 0 2
  inner : a ∈ Ioo 0 b
  outer : b < B
  trap : ∀ x ∈ Icc (-B) B, (Q d)^[k] x ∈ Ioo (-B) B ∧
    ∀ j, 0 < j → j < k → (Q d)^[j] x ∉ Icc (-B) B
  faces : ((Q d)^[k*2] a < -b ∧ b < (Q d)^[k*2] b) ∨
    (b < (Q d)^[k*2] a ∧ (Q d)^[k*2] b < -b)

def one : Window 1 where
  d := 194/100
  B := 195/100
  a := 1/10
  b := 7/5
  param := by norm_num
  inner := by norm_num
  outer := by norm_num
  trap := by
    intro x hx
    refine ⟨?_,by intro j hj hk; omega⟩
    change x^2-194/100 ∈ _
    refine ⟨by linarith [sq_nonneg x],?_⟩
    linarith [sq_le_sq' hx.1 hx.2]
  faces := by
    right
    norm_num [iterate_succ_apply,Q]

theorem windows (k : ℕ) (hk : 0 < k) : Nonempty (Window k) := by
  match k with
  | 0 => omega
  | 1 => exact ⟨one⟩
  | r+2 =>
    obtain ⟨h,hh,hz,b,hb,a,ha,ht⟩ := strict_crossing r
    obtain ⟨B,hB,htrap⟩ := trap r hh hz
    obtain ⟨hd,he⟩ := root r (Ioo_subset_Icc_self hh)
    have hu := lt_of_le_of_ne hd.2 (by
      intro hx
      rw [hx] at he
      linarith [G_two (r:=r) (show h < 2 by linarith [hh.2,(bounds r).2.1])])
    exact ⟨⟨D r h,B,a,b,⟨by linarith [hd.1,(bounds r).2.2.1],hu⟩,
      ha,hb.2.trans hB.1,htrap,Or.inl ht⟩⟩

end PolynomialWindow
