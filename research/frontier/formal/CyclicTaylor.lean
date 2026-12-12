import CyclicTwist

/-!
Sharp real Taylor envelopes for the moving-frame calculation.
Double-angle identities make a calculus import unnecessary.
-/

open Filter Topology
noncomputable section
namespace Cyclic.Taylor

theorem sin_size (x : ℝ) : |Real.sin x| ≤ |x| := by
  rcases le_total |x| 1 with h|h
  · have h4 : |x|^4 ≤ |x|^3 := pow_le_pow_of_le_one (abs_nonneg _) h (by decide)
    have h2 : |x|^2 ≤ 1 := by simpa using pow_le_pow_left₀ (abs_nonneg _) h 2
    have hh := abs_sub_le (Real.sin x) (x-x^3/6) 0
    rw [sub_zero,sub_zero] at hh
    have he : |x-x^3/6| = |x| * (1-|x|^2/6) := by
      rw [show x-x^3/6 = x*(1-|x|^2/6) by rw [sq_abs]; ring,
        abs_mul,abs_of_nonneg (show 0 ≤ 1-|x|^2/6 by linarith)]
    rw [he] at hh
    linarith [Real.sin_bound h,show 0 ≤ |x|^3 by positivity]
  · exact (Real.abs_sin_le_one _).trans h

theorem cos_size (x : ℝ) : |Real.cos x - 1| ≤ x^2/2 := by
  have he : Real.cos x - 1 = -(2*Real.sin (x/2)^2) := by
    have hh := Real.cos_two_mul (x/2)
    rw [show 2*(x/2) = x by ring] at hh
    linarith [Real.cos_sq_add_sin_sq (x/2)]
  rw [he,abs_neg,abs_of_nonneg (by positivity)]
  linarith [sq_le_sq.mpr (sin_size (x/2))]

theorem crude (x : ℝ) : |Real.sin x - x| ≤ |x|^3/6 + 2*|x|^4 := by
  rcases le_total |x| 1 with h|h
  · have hh := abs_sub_le (Real.sin x) (x-x^3/6) x
    rw [show x-x^3/6-x = -(x^3/6) by ring,abs_neg,abs_div,abs_pow,abs_of_pos (by norm_num : (0:ℝ) < 6)] at hh
    linarith [Real.sin_bound h,show 0 ≤ |x|^4 by positivity]
  · have hh := abs_sub_le (Real.sin x) 0 x
    rw [sub_zero,zero_sub,abs_neg] at hh
    have h4 : |x| ≤ |x|^4 := by simpa using pow_le_pow_right₀ h (by decide : 1 ≤ 4)
    linarith [sin_size x,show 0 ≤ |x|^3 by positivity]

theorem doubled (x : ℝ) :
    |Real.sin (2*x) - 2*x| ≤ 2*|Real.sin x-x| + |x|^3 := by
  have hh := abs_sub_le (Real.sin (2*x)) (2*Real.sin x) (2*x)
  rw [Real.sin_two_mul,
    show 2*Real.sin x*Real.cos x - 2*Real.sin x = 2*Real.sin x*(Real.cos x-1) by ring,
    ← mul_sub,abs_mul,abs_mul,abs_mul,abs_of_pos (by norm_num : (0:ℝ) < 2)] at hh
  have hc : |Real.cos x-1| ≤ |x|^2/2 := by rw [sq_abs]; exact cos_size _
  have hm := mul_le_mul (sin_size x) hc (abs_nonneg _) (abs_nonneg _)
  rw [Real.sin_two_mul]
  linarith

theorem sharpen (n : ℕ) (x : ℝ) :
    |Real.sin x-x| ≤ |x|^3/6 + (1/8:ℝ)^n * (2*|x|^4) := by
  induction n generalizing x with
  | zero => simpa using crude x
  | succ n ih =>
    have hd := doubled (x/2)
    have hh := ih (x/2)
    rw [show 2*(x/2) = x by ring] at hd
    rw [abs_div,abs_of_pos (by norm_num : (0:ℝ) < 2)] at hd hh
    rw [pow_succ (1/8:ℝ) n]
    linarith

theorem sin_error (x : ℝ) : |Real.sin x - x| ≤ |x|^3/6 := by
  by_contra! h
  have ht := tendsto_pow_atTop_nhds_zero_of_lt_one
    (by norm_num : (0:ℝ) ≤ 1/8) (by norm_num)
  have he := ht.mul_const (2*|x|^4)
  rw [zero_mul] at he
  obtain ⟨n,hn⟩ := (he.eventually (gt_mem_nhds (sub_pos.mpr h))).exists
  linarith [sharpen n x]

theorem cos_error (x : ℝ) : |Real.cos x - (1 - x^2/2)| ≤ |x|^4/24 := by
  let y := x/2
  have he : Real.cos x - (1 - x^2/2) = 2*((y-Real.sin y)*(y+Real.sin y)) := by
    have hh := Real.cos_two_mul y
    rw [show 2*y = x by unfold y; ring] at hh
    have hs : (y-Real.sin y)*(y+Real.sin y) = x^2/4 - Real.sin y^2 := by
      unfold y
      ring
    rw [hs]
    linarith [Real.cos_sq_add_sin_sq y]
  rw [he,abs_mul,abs_mul,abs_sub_comm y (Real.sin y),abs_of_pos (by norm_num : (0:ℝ) < 2)]
  have ha : |y+Real.sin y| ≤ 2*|y| := by linarith [abs_add_le y (Real.sin y),sin_size y]
  have hm := mul_le_mul (sin_error y) ha (abs_nonneg _) (by positivity)
  have he' : |y| = |x|/2 := by unfold y; rw [abs_div]; norm_num
  rw [he'] at hm
  linarith

/-- The interval code represents the two signed errors by arbitrary
numbers of modulus at most one times the displayed radii. -/
theorem rotation {h : ℝ} (hh : 0 < h) (L : ℝ) :
    ∃ S T : ℝ, |S| ≤ h * |L|^3 / 6 ∧ |T| ≤ h^2 * |L|^4 / 24 ∧
      Real.sin (h*L) = h*L + h^2*S ∧ Real.cos (h*L) = 1 - h^2*L^2/2 + h^2*T := by
  let S := (Real.sin (h*L) - h*L)/h^2
  let T := (Real.cos (h*L) - (1 - (h*L)^2/2))/h^2
  refine ⟨S,T,?_,?_,?_,?_⟩
  · have hs := sin_error (h*L)
    rw [abs_mul,abs_of_pos hh] at hs
    unfold S
    rw [abs_div,abs_of_pos (sq_pos_of_pos hh),div_le_iff₀ (sq_pos_of_pos hh)]
    linarith
  · have ht := cos_error (h*L)
    rw [abs_mul,abs_of_pos hh] at ht
    unfold T
    rw [abs_div,abs_of_pos (sq_pos_of_pos hh),div_le_iff₀ (sq_pos_of_pos hh)]
    linarith
  · unfold S
    field_simp
    ring
  · unfold T
    field_simp
    ring

end Cyclic.Taylor
