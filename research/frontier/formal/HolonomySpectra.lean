import HolonomyGroup
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Fintype.EquivFin
import Mathlib.Tactic.Ring

/-! Spectral identities at arbitrary odd scales for the two binary actions. -/
namespace Holonomy

def mask (i : Fin 8) : Bits :=
  (decide (i.val % 2 = 1), decide (i.val / 2 % 2 = 1), decide (i.val / 4 = 1))

theorem mask_bijective : Function.Bijective mask := by
  constructor
  · show ∀ i j : Fin 8, mask i = mask j → i = j
    decide
  · show ∀ a : Bits, ∃ i : Fin 8, mask i = a
    decide

def circuit (i : Fin 8) : Base :=
  ((mask i).1.toNat, (mask i).2.1.toNat, (mask i).2.2.toNat)

def shiftWeight (i : Fin 8) :=
  (mask i).1.toNat + (mask i).2.1.toNat + (mask i).2.2.toNat

def signAt (C : Columns) (i : Fin 8) (j : Fin 6) := rev (C j) (circuit i)

def weight (C : Columns) (i : Fin 8) :=
  (signAt C i 0).toNat + (signAt C i 1).toNat + (signAt C i 2).toNat +
  (signAt C i 3).toNat + (signAt C i 4).toNat + (signAt C i 5).toNat

def partner : Fin 8 ≃ Fin 8 := Equiv.swap 5 6

def perm (i : Fin 8) : Fin 6 → Fin 6 :=
  if i = 1 ∨ i = 2 then ![0,1,4,2,5,3]
  else if i = 5 ∨ i = 6 then ![2,3,4,0,1,5]
  else id

theorem perm_bijective (i : Fin 8) : Function.Bijective (perm i) := by
  apply Finite.injective_iff_bijective.mp
  have tbl : ∀ l : Fin 8, ∀ j k : Fin 6, perm l j = perm l k → j = k := by decide
  exact tbl i

theorem pair_sign : ∀ (i : Fin 8) (j : Fin 6),
    signAt A i j = signAt B (partner i) (perm i j) := by decide

theorem pair_shift : ∀ i : Fin 8,
    mask (partner i) = if i = 5 ∨ i = 6 then
      ((mask i).2.1,(mask i).1,(mask i).2.2) else mask i := by decide

theorem pair_weights : ∀ i : Fin 8,
    shiftWeight i = shiftWeight (partner i) ∧ weight A i = weight B (partner i) := by
  decide

/-- Applies to the trace on each upstairs eigenspace once its dependence
on the two counts has been established. -/
theorem sum_equal {R : Type*} [AddCommMonoid R] (f : ℕ → ℕ → R) :
    ∑ i, f (shiftWeight i) (weight A i) = ∑ i, f (shiftWeight i) (weight B i) := by
  apply Fintype.sum_equiv partner
  intro i
  exact congrArg₂ f (pair_weights i).1 (pair_weights i).2

theorem reversal_sum {R : Type*} [AddCommMonoid R] (C : Columns) (hc : C = A ∨ C = B)
    (f : ℕ → R) :
    ∑ i, f (weight C i) = f 0 + 3 • f 2 + 3 • f 4 + f 6 := by
  have eq : ∑ i, f (weight C i) = ∑ i, f (weight A i) := by
    rcases hc with rfl | rfl
    · rfl
    · exact (sum_equal (fun _ => f)).symm
  have tab : ∀ i : Fin 8, weight A i = ![0,4,2,6,2,4,2,4] i := by decide
  rw [eq]
  simp only [tab, Fin.sum_univ_succ, Fin.sum_univ_zero, Nat.succ_eq_add_one]
  change f 0 + (f 4 + (f 2 + (f 6 + (f 2 + (f 4 + (f 2 + (f 4 + 0))))))) = _
  simp [three_nsmul, add_assoc, add_comm, add_left_comm]



/-- Number of fixed points associated to one parity with r sign changes,
where q = 2t + 1. -/
def contribution (t r : ℕ) := t^3 * (2*t)^(6-r) * (2*t+2)^r

theorem fixed_count (C : Columns) (hc : C = A ∨ C = B) (t : ℕ) :
    ∑ i, contribution t (weight C i) = (2*t*((2*t+1)^2+1))^3 := by
  rw [reversal_sum C hc]
  simp only [smul_eq_mul, contribution]
  ring

def fixedByType (C : Columns) (t r : ℕ) : ℕ :=
  ∑ i, if weight C i = r then contribution t r else 0

theorem fixed_equal (t r : ℕ) : fixedByType A t r = fixedByType B t r :=
  sum_equal (fun _ s => if s = r then contribution t r else 0)

theorem triple_count : (2 * 1 * ((2 * 1 + 1)^2 + 1))^3 = (8000 : ℕ) := by decide

abbrev Census := ℕ → Fin 7 → ℕ

/-- A k-cycle contributes k points if its signs, repeated n/k times,
produce r negative directions in the fiber. -/
def old (P : Census) (n : ℕ) (r : Fin 7) : ℕ :=
  ∑ k ∈ Finset.range n, if k ∣ n then
    ∑ s : Fin 7, if (if (n / k) % 2 = 0 then 0 else s) = r then k * P k s else 0
  else 0

def Realizes (C : Columns) (d : ℕ) (P : Census) : Prop :=
  ∀ n : ℕ, 0 < n → ∀ r : Fin 7,
    n * P n r + old P n r = fixedByType C ((d^n - 1)/2) r.val

theorem old_equal (P Q : Census) (n : ℕ)
    (ih : ∀ k < n, 0 < k → ∀ s, P k s = Q k s) (r : Fin 7) :
    old P n r = old Q n r := by
  apply Finset.sum_congr rfl
  intro k hk
  by_cases h : k = 0
  · simp [h]
  · simp only [ih k (Finset.mem_range.mp hk) (Nat.pos_of_ne_zero h)]

theorem primitive_equal {P Q : Census} {d : ℕ}
    (hp : Realizes A d P) (hq : Realizes B d Q) (n : ℕ) (hn : 0 < n) :
    ∀ r : Fin 7, P n r = Q n r := by
  induction n using Nat.strong_induction_on with
  | h n ih =>
    intro r
    have eq := hp n hn r
    rw [fixed_equal, ← hq n hn r, old_equal P Q n ih r] at eq
    exact Nat.eq_of_mul_eq_mul_left hn (Nat.add_right_cancel eq)

/-- Integer polynomial behind the zero-character subset counts. -/
theorem subset_polynomial (C : Columns) (hc : C = A ∨ C = B) (s : ℤ) :
    ∑ i, (1+s)^(6-weight C i) * (1-s)^(weight C i) = 8*(1+s^2)^3 := by
  rw [reversal_sum C hc (fun r => (1+s)^(6-r) * (1-s)^r)]
  simp only [nsmul_eq_mul]
  ring

end Holonomy
