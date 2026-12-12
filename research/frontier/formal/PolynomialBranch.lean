import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
The increasing inverse branch and the continuously selected critical itinerary.
-/
open Set Function Filter Topology
noncomputable section
namespace PolynomialWindow

def Q (d x : ℝ) := x^2-d

def G (d x : ℝ) : ℕ → ℝ
  | 0 => x
  | r+1 => Real.sqrt (d+G d x r)

theorem G_cont {f g : ℝ → ℝ} {s : Set ℝ} (hf : ContinuousOn f s)
    (hg : ContinuousOn g s) (r : ℕ) : ContinuousOn (fun x => G (f x) (g x) r) s := by
  induction r with
  | zero => exact hg
  | succ r ih => exact (hf.add ih).sqrt

theorem G_one {d x : ℝ} (hd : 1 ≤ d) (hx : 0 ≤ x) (r : ℕ) : 1 ≤ G d x (r+1) := by
  induction r with
  | zero =>
    simp only [G]
    exact (Real.le_sqrt (by norm_num) (by linarith)).2 (by linarith)
  | succ r ih =>
    rw [G]
    exact (Real.le_sqrt (by norm_num) (by linarith)).2 (by linarith)

theorem G_two {x : ℝ} (hx : x < 2) (r : ℕ) : G 2 x r < 2 := by
  induction r with
  | zero => exact hx
  | succ r ih =>
    rw [G]
    by_cases h : 0 ≤ 2 + G 2 x r
    · exact (Real.sqrt_lt h (by norm_num)).2 (by linarith)
    rw [Real.sqrt_eq_zero_of_nonpos (not_le.mp h).le]
    norm_num

theorem G_difference {d e x y : ℝ} (he : 1 ≤ e) (h : e ≤ d) (hy : 0 ≤ y)
    (hs : x-y ≤ d-e) (r : ℕ) : G d x r-G e y r ≤ d-e := by
  induction r with
  | zero => exact hs
  | succ r ih =>
    have hb := G_one he hy r
    have hc : 0 ≤ e+G e y r := by
      cases r with
      | zero => rw [G]; linarith
      | succ r => linarith [G_one he hy r]
    have ha : G d x (r+1) ≤ G e y (r+1) + (d-e) := by
      rw [G]
      apply Real.sqrt_le_iff.mpr
      refine ⟨by linarith, ?_⟩
      have hh : G e y (r+1)^2=e+G e y r := Real.sq_sqrt hc
      nlinarith [mul_nonneg (sub_nonneg.mpr hb) (sub_nonneg.mpr h),sq_nonneg (d-e)]
    linarith

def H (r : ℕ) : ℝ := if r = 0 then 85/100 else 1/2

def L (r : ℕ) : ℝ := if r = 0 then 1 else 17/10

theorem bounds (r : ℕ) : 0 < H r ∧ H r < 1 ∧ 1 ≤ L r ∧ L r < 2 := by
  cases r <;> norm_num [H,L]

theorem root_exists (r : ℕ) {h : ℝ} (hh : h ∈ Icc 0 (H r)) :
    ∃ d ∈ Icc (L r) 2, d^2-d = G d h r := by
  have hb := bounds r
  have ha : L r ^2 - L r ≤ G (L r) h r := by
    cases r with
    | zero => simpa [L,G] using hh.1
    | succ r =>
      have hx : 0 ≤ G (17/10) h r := by
        cases r with
        | zero => exact hh.1
        | succ r => linarith [G_one (d:=17/10) (by norm_num) hh.1 r]
      simp only [L, Nat.succ_ne_zero, if_false]
      rw [G]
      apply (Real.le_sqrt (by norm_num) (by linarith)).2
      linarith
  have hc : G 2 h r ≤ 2^2-(2:ℝ) := by
    linarith [G_two (r:=r) (show h < 2 by linarith [hh.2,hb.2.1])]
  exact isPreconnected_Icc.intermediate_value₂ (left_mem_Icc.mpr hb.2.2.2.le)
    (right_mem_Icc.mpr hb.2.2.2.le) (f:=fun d => d^2-d) (g:=fun d => G d h r)
    (by fun_prop) (G_cont continuousOn_id continuousOn_const r) ha hc

open Classical in
def D (r : ℕ) (h : ℝ) : ℝ :=
  if hh : h ∈ Icc 0 (H r) then (root_exists r hh).choose else 1

theorem root (r : ℕ) {h : ℝ} (hh : h ∈ Icc 0 (H r)) :
    D r h ∈ Icc (L r) 2 ∧ (D r h)^2-D r h = G (D r h) h r := by
  simp only [D, dif_pos hh]
  exact (root_exists r hh).choose_spec

theorem D_bound (r : ℕ) {x y : ℝ} (hx : x ∈ Icc 0 (H r)) (hy : y ∈ Icc 0 (H r)) :
    D r x-D r y ≤ |x-y| := by
  by_contra! h
  have h1 := (bounds r).2.2.1.trans (root r hy).1.1
  have h2 := (abs_nonneg _).trans_lt h
  have ha := G_difference h1 (show D r y ≤ D r x by linarith)
    hy.1 ((le_abs_self _).trans h.le) r
  rw [← (root r hx).2,← (root r hy).2] at ha
  nlinarith [mul_pos h2 (show 0 < D r x+D r y-2 by linarith)]

theorem D_cont (r : ℕ) : ContinuousOn (D r) (Icc 0 (H r)) := by
  apply LipschitzOnWith.continuousOn (K:=1)
  apply LipschitzOnWith.of_dist_le_mul
  intro x hx y hy
  simp only [Real.dist_eq, NNReal.coe_one, one_mul]
  have h := D_bound r hy hx
  rw [abs_sub_comm y x] at h
  exact abs_le.mpr ⟨by linarith,D_bound r hx hy⟩

end PolynomialWindow
