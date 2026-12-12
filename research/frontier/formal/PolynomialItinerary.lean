import PolynomialGap

/-! Quadratic images, endpoint equations, and strict exclusion. -/
open Set Function Filter Topology
noncomputable section
namespace PolynomialWindow

theorem G_return {d x : ℝ} (hd : 1 ≤ d) (hx : -1 ≤ x) (r : ℕ) :
    (Q d)^[r] (G d x r) = x := by
  induction r with
  | zero => rfl
  | succ r ih =>
    rw [iterate_succ_apply,show Q d (G d x (r+1)) = G d x r by
      unfold Q; rw [back hd hx]; ring]
    exact ih

theorem critical_value (r : ℕ) {h : ℝ} (hh : h ∈ Icc 0 (H r)) :
    (Q (D r h))^[r+2] 0 = h := by
  have he : Q (D r h) (Q (D r h) 0) = G (D r h) h r := by
    rw [← (root r hh).2]; unfold Q; ring
  rw [iterate_succ_apply,iterate_succ_apply,he]
  exact G_return ((bounds r).2.2.1.trans (root r hh).1.1) (by linarith [hh.1]) r

theorem critical_endpoint (r : ℕ) {h : ℝ} (hh : h ∈ Icc 0 (H r)) (hz : gap r h = 0) :
    (Q (D r h))^[r+2] h = -h := by
  have hd := (bounds r).2.2.1.trans (root r hh).1.1
  have he := gap_identity r hh
  rw [hz,mul_zero] at he
  have ht := sub_eq_zero.mp ((mul_eq_zero.mp he).resolve_right (S_pos hd hh.1 r).ne')
  rw [iterate_succ_apply,iterate_succ_apply,ht]
  exact G_return hd (by linarith [hh.2,(bounds r).2.1]) r

theorem strict_lower (r : ℕ) {h : ℝ} (hh : h ∈ Ioo 0 (H r)) (hz : 0 < gap r h) :
    Q (D r h) h < -h ∧ G (D r h) (-h) r < Q (D r h) (Q (D r h) h) := by
  have hc := Ioo_subset_Icc_self hh
  have hd := (bounds r).2.2.1.trans (root r hc).1.1
  have hq := mul_pos hh.1 hz
  rw [← gap_identity r hc] at hq
  have ht := sub_pos.mp (pos_of_mul_pos_left hq (S_pos hd hh.1.le r).le)
  refine ⟨?_,ht⟩
  cases r with
  | zero =>
    rw [G] at ht
    let d := D 0 h
    have hu := hh.2.trans (bounds 0).2.1
    have he : 0 < (Q d h+h)*(h^2-d-h+1) := by
      change -h < Q d (Q d h) at ht
      unfold Q at *
      linarith
    have hlo : 1 ≤ d := hd
    have hh' : h^2-d-h+1 < 0 := by nlinarith [hh.1]
    by_contra! hn
    exact (not_le_of_gt he) (mul_nonpos_of_nonneg_of_nonpos (by change 0 ≤ Q (D 0 h) h+h; linarith)
      hh'.le)
  | succ r =>
    have hl := (root (r+1) hc).1.1
    have hu := hh.2
    simp only [H,L,Nat.succ_ne_zero,if_false] at hl hu
    unfold Q
    nlinarith [hh.1]

theorem G_above {d h : ℝ} (hd : 17/10 ≤ d) (hh : h ≤ 1/2) (r : ℕ) :
    1 ≤ G d (-h) (r+1) := by
  have he : -1/2 ≤ G d (-h) r := by
    cases r with
    | zero => rw [G]; linarith
    | succ r => linarith [G_nonneg d (-h) r]
  apply (Real.le_sqrt (by norm_num) (by linarith)).2
  linarith

theorem itinerary {d h x : ℝ} (hd : 1 ≤ d) (hh : 0 ≤ h) (hu : h < 1)
    (r : ℕ) (hb : r ≠ 0 → 17/10 ≤ d ∧ h ≤ 1/2)
    (hl : G d (-h) r < x) (hr : x ≤ G d h r) :
    ((Q d)^[r] x ∈ Ioc (-h) h) ∧ (∀ j < r, 1 < (Q d)^[j] x) := by
  induction r generalizing x with
  | zero => exact ⟨⟨hl,hr⟩,by simp⟩
  | succ r ih =>
    obtain ⟨hd',hu'⟩ := hb (by simp)
    have h1 := G_above hd' hu' r
    have hl' : G d (-h) r < Q d x := by
      unfold Q
      nlinarith [back hd (show -1 ≤ -h by linarith) r]
    have hr' : Q d x ≤ G d h r := by
      unfold Q
      nlinarith [back hd (show -1 ≤ h by linarith) r]
    obtain ⟨ha,hb'⟩ := ih (fun _ => ⟨hd',hu'⟩) hl' hr'
    rw [iterate_succ_apply]
    refine ⟨ha,?_⟩
    rintro (_|j) hj
    · exact h1.trans_lt hl
    rw [iterate_succ_apply]
    exact hb' j (by omega)

theorem enlarge (r : ℕ) {h : ℝ} (hh : h ∈ Ioo 0 (H r)) (hz : 0 < gap r h) :
    ∃ B ∈ Ioo h 1, Q (D r h) B < -B ∧ G (D r h) (-h) r <
      Q (D r h) (Q (D r h) B) := by
  obtain ⟨hl,hr⟩ := strict_lower r hh hz
  have hc : Continuous (Q (D r h)) := by unfold Q; fun_prop
  have he := (hc.continuousAt (x:=h)).tendsto.eventually_lt
    (continuousAt_id.neg.tendsto (x:=h)) hl
  have hf := ((hc.comp hc).continuousAt (x:=h)).tendsto.eventually_const_lt hr
  have hg : ∀ᶠ B in 𝓝[>] h, B ∈ Ioo h 1 :=
    Ioo_mem_nhdsGT (hh.2.trans (bounds r).2.1)
  exact (hg.and ((he.and hf).filter_mono nhdsWithin_le_nhds)).exists

theorem trap (r : ℕ) {h : ℝ} (hh : h ∈ Ioo 0 (H r)) (hz : 0 < gap r h) :
    ∃ B ∈ Ioo h 1, ∀ x ∈ Icc (-B) B,
      (Q (D r h))^[r+2] x ∈ Ioo (-B) B ∧
        ∀ j, 0 < j → j < r+2 → (Q (D r h))^[j] x ∉ Icc (-B) B := by
  obtain ⟨B,hB,hq,hg⟩ := enlarge r hh hz
  refine ⟨B,hB,?_⟩
  intro x hx
  let d := D r h
  have hc := Ioo_subset_Icc_self hh
  have hd : 1 ≤ d := (bounds r).2.2.1.trans (root r hc).1.1
  have hu : Q d x ≤ Q d B := sub_le_sub (sq_le_sq' hx.1 hx.2) (le_refl d)
  have ht : Q d x < -B := hu.trans_lt hq
  have hl : -d ≤ Q d x := by unfold Q; linarith [sq_nonneg x]
  have hb : 0 < B := hh.1.trans hB.1
  have hs : G d (-h) r < Q d (Q d x) := by
    refine lt_of_lt_of_le hg ?_
    change Q d (Q d B) ≤ Q d (Q d x)
    change Q d B < -B at hq
    unfold Q at *
    nlinarith
  have hv : Q d (Q d x) ≤ G d h r := by
    have he : d^2-d = G d h r := (root r hc).2
    rw [← he]
    exact sub_le_sub (sq_le_sq' hl (by linarith)) (le_refl d)
  have hc' : r ≠ 0 → 17/10 ≤ d ∧ h ≤ 1/2 := by
    intro hn
    have hlo : L r ≤ d := (root r hc).1.1
    exact ⟨by simpa [L,hn] using hlo,by simpa [H,hn] using hc.2⟩
  obtain ⟨ha,hi⟩ := itinerary hd hh.1.le (hh.2.trans (bounds r).2.1) r hc' hs hv
  change (Q d)^[r+2] x ∈ _ ∧ ∀ j, 0 < j → j < r+2 → (Q d)^[j] x ∉ _
  rw [iterate_succ_apply,iterate_succ_apply]
  refine ⟨⟨by linarith [ha.1,hB.1],ha.2.trans_lt hB.1⟩,?_⟩
  rintro (_|_|j) hj hk hm
  · omega
  · exact (not_le_of_gt ht) hm.1
  rw [iterate_succ_apply,iterate_succ_apply] at hm
  exact (not_le_of_gt (hB.2.trans (hi j (by omega)))) hm.2

end PolynomialWindow
