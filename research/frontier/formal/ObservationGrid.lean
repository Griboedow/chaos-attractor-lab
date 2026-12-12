import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Topology.MetricSpace.Basic
import Mathlib.Tactic.NormNum
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring
import Mathlib.Tactic.Positivity

/-!
Sharp time to the zero phase for binary64 inputs. Phase arithmetic in
this statement is exact. The entire signed integer lattice is allowed.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Observation

def T (t : ℝ) := Int.fract (4*t)

def phase (t : ℝ) (n : ℕ) := T^[n] (Int.fract t)

def Grid (t : ℝ) := ∃ m : ℤ, t = (m:ℝ) / 2^1074

/-- The signed significand includes the implicit leading bit for
normal numbers. A raw exponent of zero denotes subnormals or zero.
No upper bounds on these integers are needed for the inclusion. -/
theorem binary_grid (m : ℤ) (e : ℕ) :
    Grid ((m:ℝ) * 2^(e-1) / 2^1074) :=
  ⟨m * 2^(e-1),by push_cast; rfl⟩

theorem advance (t : ℝ) (n : ℕ) : phase t (n+1) = T (phase t n) :=
  iterate_succ_apply' _ _ _

theorem zero : T 0 = 0 := by simp [T]

theorem formula (t : ℝ) (n : ℕ) : phase t n = Int.fract (4^n*t) := by
  induction n with
  | zero => simp [phase]
  | succ n ih =>
    rw [advance,ih,T]
    have he (x : ℝ) : 4*Int.fract x = 4*x-((4*⌊x⌋:ℤ):ℝ) := by
      rw [Int.fract]
      push_cast
      ring
    rw [he,Int.fract_sub_intCast,pow_succ',mul_assoc]

theorem powers (n : ℕ) : (4:ℝ)^n = 2^(2*n) := by rw [pow_mul]; norm_num

theorem reset {t : ℝ} (ht : Grid t) : phase t 537 = 0 := by
  obtain ⟨m,rfl⟩ := ht
  rw [formula,powers,show 2*537=1074 by decide,mul_div_cancel₀ _ (by positivity),Int.fract_intCast]

theorem stays {t : ℝ} {m n : ℕ} (hm : phase t m = 0) (hn : m ≤ n) : phase t n = 0 := by
  obtain ⟨d,rfl⟩ := Nat.exists_eq_add_of_le hn
  rw [Nat.add_comm,phase,iterate_add_apply]
  exact (congrArg (T^[d]) hm).trans (iterate_fixed zero d)

theorem late {t : ℝ} (ht : Grid t) {n : ℕ} (hn : 537 ≤ n) : phase t n = 0 :=
  stays (reset ht) hn

theorem sharp : Grid (1 / 2^1074) ∧ phase (1 / 2^1074) 537 = 0 ∧
    ∀ n : ℕ, n < 537 → phase (1 / 2^1074) n ≠ 0 := by
  have hg : Grid (1 / 2^1074) := ⟨1,by rw [Int.cast_one]⟩
  refine ⟨hg,reset hg,fun n hn he => ?_⟩
  have hh := stays he (show n ≤ 536 by omega)
  have he' : (4:ℝ)^536 * (1/2^1074) = 1/4 := by
    rw [powers,show 1074 = 2*536+2 by decide,pow_add]
    field_simp
    ring
  rw [formula,he',Int.fract_eq_self.mpr (by norm_num)] at hh
  norm_num at hh

end Observation
