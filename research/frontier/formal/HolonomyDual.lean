import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.EquivFin
import Mathlib.Data.Fintype.Pi
import Mathlib.Tactic.Ring

/-! Binary weight enumerators and duality, in arbitrary finite length. -/
namespace Holonomy.Binary

open Finset
open scoped Classical

variable {I : Type} [Fintype I]

abbrev Word (I : Type) := I → Bool
abbrev Words (I : Type) := Finset (Word I)

def zero : Word I := fun _ => false
def plus (x y : Word I) : Word I := fun i => xor (x i) (y i)
def wt (x : Word I) : ℤ := ∑ i, if x i then 1 else 0
def sgn (b : Bool) : ℤ := if b then -1 else 1
def chi (x y : Word I) : ℤ := ∏ i, sgn (x i && y i)

structure Linear (C : Words I) : Prop where
  hasZero : zero ∈ C
  add : ∀ x ∈ C, ∀ y ∈ C, plus x y ∈ C

def Same (C D : Words I) : Prop :=
  ∀ f : ℤ → ℤ, ∑ x ∈ C, f (wt x) = ∑ x ∈ D, f (wt x)

def Matches (C D : Words I) : Prop :=
  ∃ e : (↥C ≃ ↥D), ∀ x, wt x.val = wt (e x).val

def Equivalent (C D : Words I) : Prop :=
  ∃ σ : Equiv.Perm I, ∀ x : Word I, x ∈ C ↔ (x ∘ σ.symm) ∈ D

theorem matching {X Y T : Type} [Fintype X] [Fintype Y] (p : X → T) (q : Y → T)
    (h : ∀ f : T → ℤ, ∑ x, f (p x) = ∑ y, f (q y)) :
    ∃ e : X ≃ Y, ∀ x, p x = q (e x) := by
  have hc : ∀ t, Fintype.card {x // p x = t} = Fintype.card {y // q y = t} := by
    intro t
    have hh := h (fun u => if u = t then 1 else 0)
    rw [Fintype.card_subtype, Fintype.card_subtype]
    simp only [sum_boole] at hh
    exact Int.ofNat_inj.mp hh
  let e := fun t => Fintype.equivOfCardEq (hc t)
  exact ⟨Equiv.ofFiberEquiv e, fun x => (Equiv.ofFiberEquiv_map e x).symm⟩

theorem matched {C D : Words I} (h : Same C D) : Matches C D := by
  refine matching (fun x : ↥C => wt x.val) (fun y : ↥D => wt y.val) ?_
  intro f
  rw [← sum_subtype C (fun _ => Iff.rfl) (fun x => f (wt x)),
      ← sum_subtype D (fun _ => Iff.rfl) (fun x => f (wt x))]
  exact h f

theorem coord_match {x y : Word I} (h : wt x = wt y) :
    ∃ σ : Equiv.Perm I, ∀ i, x i = y (σ i) := by
  apply matching
  intro f
  have formula (z : Word I) : ∑ i, f (z i) =
      Fintype.card I * f false + wt z * (f true - f false) := by
    unfold wt
    rw [sum_mul]
    have eq : (Fintype.card I : ℤ) * f false = ∑ _i : I, f false := by simp
    rw [eq, ← sum_add_distrib]
    apply sum_congr rfl
    intro i _
    cases z i <;> simp
  rw [formula, formula, h]

theorem chi_symm (x y : Word I) : chi x y = chi y x := by
  simp [chi, Bool.and_comm]

@[simp] theorem chi_zero (x : Word I) : chi x zero = 1 := by simp [chi, zero, sgn]

theorem chi_add (x y z : Word I) : chi x (plus y z) = chi x y * chi x z := by
  unfold chi
  rw [← prod_mul_distrib]
  apply prod_congr rfl
  intro i _
  unfold plus
  cases x i <;> cases y i <;> cases z i <;> decide

omit [Fintype I] in
theorem plus_cancel (x y : Word I) : plus x (plus x y) = y := by
  funext i
  simp [plus]

theorem sign_sum {C : Words I} (lc : Linear C) (f : Word I → ℤ)
    (hf : ∀ x ∈ C, ∀ y ∈ C, f (plus x y) = f x * f y) :
    ∑ y ∈ C, f y = if ∀ y ∈ C, f y = 1 then (C.card : ℤ) else 0 := by
  split
  next h => simp [sum_eq_card_nsmul h]
  next h =>
    push_neg at h
    obtain ⟨x,hx,ne⟩ := h
    have ht : ∑ y ∈ C, f y = f x * ∑ y ∈ C, f y := by
      rw [mul_sum]
      symm
      exact sum_bij' (fun y _ => plus x y) (fun y _ => plus x y)
        (lc.add x hx) (lc.add x hx) (fun y _ => plus_cancel x y)
        (fun y _ => plus_cancel x y) (fun y hy => (hf x hx y hy).symm)
    have hz : (f x - 1) * (∑ y ∈ C, f y) = 0 := by
      rw [sub_mul, one_mul, ← ht, sub_self]
    exact (mul_eq_zero.mp hz).resolve_left (sub_ne_zero.mpr ne)

noncomputable def dual (C : Words I) : Words I :=
  univ.filter fun x => ∀ y ∈ C, chi x y = 1

@[simp] theorem in_dual (x : Word I) (C : Words I) : x ∈ dual C ↔ ∀ y ∈ C, chi x y = 1 :=
  by simp [dual]

theorem dual_linear (C : Words I) : Linear (dual C) := by
  constructor
  · rw [in_dual]
    intro y _
    rw [chi_symm, chi_zero]
  · intro x hx z hz
    rw [in_dual] at *
    intro y hy
    rw [chi_symm, chi_add, chi_symm y x, chi_symm y z, hx y hy, hz y hy, one_mul]



theorem projection {C : Words I} (lc : Linear C) (f : Word I → ℤ) :
    (C.card : ℤ) * ∑ x ∈ dual C, f x = ∑ y ∈ C, ∑ x, chi x y * f x := by
  rw [sum_comm (s := C), dual, sum_filter, mul_sum]
  apply sum_congr rfl
  intro x _
  rw [← sum_mul, sign_sum lc (chi x) (fun u _ v _ => chi_add x u v)]
  split <;> simp

theorem chi_test (x : Word I) : (∀ y : Word I, chi x y = 1) ↔ x = zero := by
  constructor
  · intro h
    funext j
    have hh := h (fun i => decide (i = j))
    unfold chi at hh
    rw [prod_eq_single j] at hh
    · cases hj : x j
      · rfl
      · simp [hj, sgn] at hh
    · intro i _ ne
      simp [ne, sgn]
    · simp
  · rintro rfl y
    rw [chi_symm, chi_zero]

theorem dual_size {C : Words I} (lc : Linear C) :
    C.card * (dual C).card = 2 ^ Fintype.card I := by
  have lu : Linear (univ : Words I) := ⟨mem_univ _, fun _ _ _ _ => mem_univ _⟩
  have hi (y : Word I) : ∑ x, chi x y * 1 =
      if y = zero then ((univ : Words I).card : ℤ) else 0 := by
    simp only [mul_one, chi_symm _ y]
    rw [sign_sum lu (chi y) (fun u _ v _ => chi_add y u v)]
    simp [chi_test]
  have h := projection lc (fun _ => 1)
  simp only [hi] at h
  simp [lc.hasZero, Word] at h
  exact_mod_cast h

theorem double_dual {C : Words I} (lc : Linear C) : dual (dual C) = C := by
  symm
  apply eq_of_subset_of_card_le
  · intro y hy
    rw [in_dual]
    intro x hx
    rw [chi_symm]
    exact (in_dual _ _).mp hx y hy
  · have hh := (dual_size (dual_linear C)).trans (dual_size lc).symm
    rw [Nat.mul_comm C.card] at hh
    exact (Nat.eq_of_mul_eq_mul_left (card_pos.mpr ⟨_,(dual_linear C).hasZero⟩) hh).le

theorem chi_permute (x y : Word I) (σ : Equiv.Perm I) :
    chi (x ∘ σ.symm) (y ∘ σ.symm) = chi x y := by
  exact Fintype.prod_equiv σ.symm _ _ (fun _ => rfl)

theorem wt_permute (x : Word I) (σ : Equiv.Perm I) :
    wt (x ∘ σ.symm) = wt x := Fintype.sum_equiv σ.symm _ _ (fun _ => rfl)

theorem dual_same {C D : Words I} (lc : Linear C) (ld : Linear D) (hist : Same C D) :
    Same (dual C) (dual D) := by
  obtain ⟨e,he⟩ := matched hist
  have size : C.card = D.card := by simpa using Fintype.card_congr e
  intro f
  apply mul_left_cancel₀ (show (C.card : ℤ) ≠ 0 by
    exact_mod_cast (card_pos.mpr ⟨_, lc.hasZero⟩).ne')
  rw [projection lc (fun x => f (wt x)), size, projection ld (fun x => f (wt x))]
  rw [sum_subtype C (fun _ => Iff.rfl), sum_subtype D (fun _ => Iff.rfl)]
  apply Fintype.sum_equiv e
  intro y
  obtain ⟨σ,hσ⟩ := coord_match (he y)
  have eq : (e y).val = y.val ∘ σ.symm := by
    funext i
    simp [hσ]
  rw [eq]
  apply Fintype.sum_equiv (Equiv.arrowCongr σ (Equiv.refl Bool))
  intro x
  change chi x y.val * f (wt x) = chi (x ∘ σ.symm) _ * f (wt (x ∘ σ.symm))
  rw [chi_permute, wt_permute]

theorem dual_equivalent {C D : Words I} (eq : Equivalent C D) :
    Equivalent (dual C) (dual D) := by
  obtain ⟨σ,hσ⟩ := eq
  refine ⟨σ,fun x => ?_⟩
  rw [in_dual, in_dual]
  constructor
  · intro h y hy
    have hy' : y ∘ σ ∈ C := by
      apply (hσ _).mpr
      simpa [Function.comp_def] using hy
    simpa [Function.comp_def] using (chi_permute x (y ∘ σ) σ).trans (h _ hy')
  · intro h y hy
    rw [← chi_permute x y σ]
    exact h _ ((hσ y).mp hy)

end Holonomy.Binary
