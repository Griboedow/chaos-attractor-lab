import Mathlib.Data.ZMod.Basic
import Mathlib.Data.Finset.Max
import Mathlib.Data.Fintype.Pi
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.Group.Pi.Basic
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fintype.EquivFin

/-! Common conjugacies of small families of permutations on binary triangular sheets. -/

namespace Marked

abbrev F := ZMod 2
abbrev V (k : ℕ) := Fin k → F
abbrev M (k : ℕ) := Fin k → V k

variable {k : ℕ}

def upper (C : M k) := ∀ i j, j < i → C i j = 0

def tr (C : M k) := ∑ i, C i i

def dot (l v : V k) := ∑ j, l j * v j

def mul (C : M k) (v : V k) : V k := fun i => dot (C i) v

theorem upper_zero : upper (0 : M k) := fun _ _ _ => rfl

theorem upper_add {C D : M k} (h : upper C) (g : upper D) : upper (C+D) := by
  intro i j hji
  simp [h i j hji, g i j hji]

theorem upper_sub {C D : M k} (h : upper C) (g : upper D) : upper (C-D) := by
  intro i j hji
  simp [h i j hji, g i j hji]

@[simp] theorem tr_zero : tr (0 : M k) = 0 := by simp [tr]

@[simp] theorem tr_add (C D : M k) : tr (C+D) = tr C + tr D := by
  simp [tr, Finset.sum_add_distrib]

@[simp] theorem tr_sub (C D : M k) : tr (C-D) = tr C - tr D := by
  simp [tr, Finset.sum_sub_distrib]

@[simp] theorem mul_zero_matrix (v : V k) : mul 0 v = 0 := by
  funext i
  simp [mul, dot]

@[simp] theorem mul_add_matrix (C D : M k) (v : V k) : mul (C+D) v = mul C v + mul D v := by
  funext i
  simp [mul, dot, add_mul, Finset.sum_add_distrib]

theorem dot_sub (l h v : V k) : dot (l-h) v = dot l v - dot h v := by
  simp [dot, sub_mul, Finset.sum_sub_distrib]

variable {J : Type} [Fintype J]

/-- More possible functionals than lists of J responses. -/
theorem annihilator (v : J → V k) (small : Fintype.card J < k) :
    ∃ l : V k, l ≠ 0 ∧ ∀ j, dot l (v j) = 0 := by
  classical
  let f := fun (l : V k) j => dot l (v j)
  have hn : ¬ Function.Injective f := by
    intro hi
    have le := Fintype.card_le_of_injective f hi
    simp only [V, F, Fintype.card_fun, Fintype.card_fin, ZMod.card] at le
    exact (Nat.not_le_of_lt (Nat.pow_lt_pow_right (by decide : 1 < 2) small)) le
  unfold Function.Injective at hn
  push_neg at hn
  obtain ⟨l,h,he,ne⟩ := hn
  refine ⟨l-h, sub_ne_zero.mpr ne, ?_⟩
  intro j
  rw [dot_sub, sub_eq_zero]
  exact congrFun he j

def row (i : Fin k) (l : V k) : M k := fun j => if j = i then l else 0

theorem correction (v : J → V k) (small : Fintype.card J < k) :
    ∃ D : M k, upper D ∧ tr D = 1 ∧ ∀ j, mul D (v j) = 0 := by
  obtain ⟨l,ne,h⟩ := annihilator v small
  let s := Finset.univ.filter fun i => l i ≠ 0
  have hs : s.Nonempty := by
    by_contra ht
    apply ne
    funext j
    exact Classical.byContradiction fun hj => ht ⟨j,Finset.mem_filter.mpr ⟨Finset.mem_univ _,hj⟩⟩
  let i := s.min' hs
  have li : l i ≠ 0 := (Finset.mem_filter.mp (s.min'_mem hs)).2
  have one : ∀ a : F, a ≠ 0 → a = 1 := by decide
  refine ⟨row i l, ?_, ?_, ?_⟩
  · intro j m hlt
    by_cases hj : j = i
    · subst j
      have hm : l m = 0 := by
        by_contra hm
        have le : i ≤ m := s.min'_le m (Finset.mem_filter.mpr ⟨Finset.mem_univ _,hm⟩)
        exact (not_le_of_gt hlt) le
      simp [row, hm]
    · simp [row,hj]
  · unfold tr
    rw [Finset.sum_eq_single i]
    · simp [row, one _ li]
    · intro j _ hj
      simp [row,hj]
    · simp
  · intro j
    funext m
    by_cases hm : m = i
    · simp [mul, row, hm, h]
    · simp [mul, row, hm, dot]



structure Shift (k : ℕ) where
  v : V k
  w : V k
  B : M k
  triangular : upper B
  traceZero : tr B = 0

structure Sheet (k : ℕ) (t : F) where
  C : M k
  u : V k
  triangular : upper C
  trace : tr C = t

variable {t : F}

theorem Sheet.ext {x y : Sheet k t} (hc : x.C = y.C) (hu : x.u = y.u) : x = y := by
  cases x
  cases y
  simp only at hc hu
  subst_vars
  rfl

/-- Each shift is an actual permutation, including its inverse. -/
def move (a : Shift k) (t : F) : Equiv.Perm (Sheet k t) where
  toFun x := ⟨x.C + a.B, x.u + a.w + mul (x.C + a.B) a.v,
    upper_add x.triangular a.triangular, by simp [x.trace, a.traceZero]⟩
  invFun x := ⟨x.C - a.B, x.u - mul x.C a.v - a.w,
    upper_sub x.triangular a.triangular, by simp [x.trace, a.traceZero]⟩
  left_inv x := by
    apply Sheet.ext
    · exact add_sub_cancel_right _ _
    · change x.u + a.w + mul (x.C + a.B) a.v - mul (x.C + a.B) a.v - a.w = x.u
      simp
  right_inv x := by
    apply Sheet.ext
    · exact sub_add_cancel _ _
    · change x.u - mul x.C a.v - a.w + a.w + mul (x.C - a.B + a.B) a.v = x.u
      rw [sub_add_cancel, sub_add_cancel, sub_add_cancel]

def changeTrace (D : M k) (hd : upper D) (ht : tr D = 1) (t : F) :
    Sheet k t ≃ Sheet k (t+1) where
  toFun x := ⟨x.C+D, x.u, upper_add x.triangular hd, by simp [x.trace, ht]⟩
  invFun x := ⟨x.C-D, x.u, upper_sub x.triangular hd, by simp [x.trace, ht]⟩
  left_inv x := Sheet.ext (add_sub_cancel_right _ _) rfl
  right_inv x := Sheet.ext (sub_add_cancel _ _) rfl

theorem intertwines {D : M k} (hd : upper D) (ht : tr D = 1)
    (a : Shift k) (h : mul D a.v = 0) (x : Sheet k t) :
    changeTrace D hd ht t (move a t x) = move a (t+1) (changeTrace D hd ht t x) := by
  apply Sheet.ext
  · exact add_right_comm _ _ _
  · change x.u + a.w + mul (x.C+a.B) a.v = x.u + a.w + mul (x.C+D+a.B) a.v
    simp [h]

theorem simultaneous (a : J → Shift k) (small : Fintype.card J < k) (t : F) :
    ∃ e : Sheet k t ≃ Sheet k (t+1), ∀ j x, e (move (a j) t x) = move (a j) (t+1) (e x) := by
  obtain ⟨D,hd,ht,h⟩ := correction (fun j => (a j).v) small
  exact ⟨changeTrace D hd ht t, fun j => intertwines hd ht (a j) (h j)⟩

def unit (i : Fin k) : V k := fun j => if i = j then 1 else 0
def basisShift (i : Fin k) : Shift k := ⟨unit i,0,0,upper_zero,tr_zero⟩

@[simp] theorem mul_unit (C : M k) (i j : Fin k) : mul C (unit i) j = C j i := by
  simp [mul, dot, unit]

theorem common_fixed (x : Sheet k t) :
    (∀ i, move (basisShift i) t x = x) ↔ x.C = 0 := by
  constructor
  · intro h
    funext j i
    have hu := congrArg (fun y => y.u j) (h i)
    change (x.u + 0 + mul (x.C + 0) (unit i)) j = x.u j at hu
    simpa using hu
  · intro h i
    apply Sheet.ext
    · exact add_zero _
    · change x.u + 0 + mul (x.C + 0) (unit i) = x.u
      simp [h]

theorem basis_detects (k : ℕ) (t : F) :
    (∃ x : Sheet k t, ∀ i, move (basisShift i) t x = x) ↔ t = 0 := by
  constructor
  · rintro ⟨x,h⟩
    rw [← x.trace, (common_fixed x).mp h, tr_zero]
  · rintro rfl
    exact ⟨⟨0,0,upper_zero,tr_zero⟩,(common_fixed _).mpr rfl⟩

theorem no_conjugacy (k : ℕ) :
    ¬ ∃ e : Sheet k 0 ≃ Sheet k 1,
      ∀ i x, e (move (basisShift i) 0 x) = move (basisShift i) 1 (e x) := by
  rintro ⟨e,he⟩
  obtain ⟨x,hx⟩ := (basis_detects k 0).mpr rfl
  have bad : (1 : F) = 0 :=
    (basis_detects k 1).mp ⟨e x,fun i => (he i x).symm.trans (congrArg e (hx i))⟩
  exact one_ne_zero bad



/-- In trace zero all and only the free choices of u are fixed. -/
noncomputable def fixedEnumeration (k : ℕ) :
    Fin (2^k) ≃ {x : Sheet k 0 // ∀ i, move (basisShift i) 0 x = x} :=
  let e : V k ≃ {x : Sheet k 0 // ∀ i, move (basisShift i) 0 x = x} := {
    toFun := fun u => ⟨⟨0,u,upper_zero,tr_zero⟩,(common_fixed _).mpr rfl⟩
    invFun := fun x => x.val.u
    left_inv := fun _ => rfl
    right_inv := fun x => Subtype.ext (Sheet.ext ((common_fixed _).mp x.property).symm rfl) }
  (Fintype.equivFinOfCardEq (α := V k)
    (show Fintype.card (V k) = 2^k by simp [V,F,ZMod.card])).symm.trans e

/-- False selects an inverse letter, true the forward permutation. -/
def run (a : J → Shift k) (t : F) : List (J × Bool) → Sheet k t → Sheet k t
  | [], x => x
  | (j,true) :: w, x => run a t w (move (a j) t x)
  | (j,false) :: w, x => run a t w ((move (a j) t).symm x)

theorem all_words (a : J → Shift k) (small : Fintype.card J < k) (t : F) :
    ∃ e : Sheet k t ≃ Sheet k (t+1),
    ∀ w x, e (run a t w x) = run a (t+1) w (e x) := by
  obtain ⟨e,he⟩ := simultaneous a small t
  refine ⟨e,?_⟩
  intro w
  induction w with
  | nil => intro x; rfl
  | cons j w ih =>
    intro x
    rcases j with ⟨j,b⟩
    cases b
    · have h : e ((move (a j) t).symm x) = (move (a j) (t+1)).symm (e x) := by
        apply (move (a j) (t+1)).injective
        rw [← he, Equiv.apply_symm_apply, Equiv.apply_symm_apply]
      simp only [run, ih, h]
    · simp only [run, ih, he]

end Marked
