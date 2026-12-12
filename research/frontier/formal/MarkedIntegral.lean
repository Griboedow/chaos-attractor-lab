import Marked
import MarkedNorm
import Mathlib.Algebra.Group.TypeTags.Basic
import Mathlib.Data.Fintype.Sum

/-! No integral equivalence, including any number of extra trivial axes. -/
namespace Marked

open Lattice
open scoped Classical

variable {k n : ℕ} {t : F}

noncomputable instance sheetFinite : Fintype (Sheet k t) :=
  Fintype.ofInjective (fun x => (x.C, x.u)) (by
    intro x y he
    exact Sheet.ext (congrArg Prod.fst he) (congrArg Prod.snd he))

abbrev H (k : ℕ) := Multiplicative (V k)
instance groupFinite : Fintype (H k) := inferInstanceAs (Fintype (V k))
abbrev Axis (k : ℕ) (t : F) (n : ℕ) := Sheet k t ⊕ Fin n

def push (v : V k) (x : Sheet k t) : Sheet k t :=
  ⟨x.C,x.u + mul x.C v,x.triangular,x.trace⟩

theorem mul_vec_add (C : M k) (v w : V k) : mul C (v+w) = mul C v + mul C w := by
  funext i
  simp [mul,dot,mul_add,Finset.sum_add_distrib]

instance axisAction : MulAction (H k) (Axis k t n) where
  smul g := Sum.map (push g.toAdd) id
  one_smul x := by
    cases x with
    | inr j => rfl
    | inl x =>
      change Sum.inl (push 0 x) = Sum.inl x
      have hz : mul x.C 0 = 0 := by
        funext i
        simp [mul,dot]
      exact congrArg Sum.inl (Sheet.ext rfl (by simp [push,hz]))
  mul_smul g h x := by
    cases x with
    | inr j => rfl
    | inl x =>
      change Sum.inl (push (g.toAdd+h.toAdd) x) = Sum.inl (push g.toAdd (push h.toAdd x))
      congr 1
      refine Sheet.ext rfl ?_
      simp only [push,mul_vec_add]
      ac_rfl

theorem fixed_sheet (x : Sheet k t) :
    Fixed (H k) (Sum.inl x : Axis k t n) ↔ x.C = 0 := by
  constructor
  · intro h
    funext j i
    have eq : push (unit i) x = x := Sum.inl.inj (h (Multiplicative.ofAdd (unit i)))
    have hh := congrArg (fun y => y.u j) eq
    simpa [push] using hh
  · intro h g
    change Sum.inl (push g.toAdd x) = Sum.inl x
    congr 1
    refine Sheet.ext rfl ?_
    simp [push,h]

theorem fixed_extra (j : Fin n) : Fixed (H k) (Sum.inr j : Axis k t n) := fun _ => rfl

abbrev Singletons (k : ℕ) (t : F) (n : ℕ) := {x : Axis k t n // Fixed (H k) x}

def leftLifts (k n : ℕ) : V k ⊕ Fin n → Singletons k 0 n
  | .inl u => ⟨Sum.inl ⟨0,u,upper_zero,tr_zero⟩,(fixed_sheet _).mpr rfl⟩
  | .inr j => ⟨Sum.inr j,fixed_extra j⟩

theorem fixed_left (k n : ℕ) : Fintype.card (Singletons k 0 n) = 2^k + n := by
  have bi : Function.Bijective (leftLifts k n) := by
    constructor
    · intro a b h
      have he := congrArg Subtype.val h
      cases a <;> cases b <;> simp [leftLifts] at he ⊢ <;> exact he
    · rintro ⟨x,hx⟩
      cases x with
      | inr j => exact ⟨.inr j,rfl⟩
      | inl x =>
        refine ⟨.inl x.u,Subtype.ext ?_⟩
        exact congrArg Sum.inl (Sheet.ext ((fixed_sheet x).mp hx).symm rfl)
  rw [← Fintype.card_congr (Equiv.ofBijective _ bi)]
  simp [V,F,ZMod.card]

theorem fixed_right (k n : ℕ) : Fintype.card (Singletons k 1 n) = n := by
  let f : Fin n → Singletons k 1 n := fun j => ⟨.inr j,fixed_extra j⟩
  have bi : Function.Bijective f := by
    constructor
    · intro i j h
      exact Sum.inr.inj (congrArg Subtype.val h)
    · rintro ⟨x,hx⟩
      cases x with
      | inr j => exact ⟨j,rfl⟩
      | inl x =>
        have bad := x.trace
        rw [(fixed_sheet x).mp hx,tr_zero] at bad
        exact False.elim (zero_ne_one bad)
  rw [← Fintype.card_congr (Equiv.ofBijective _ bi), Fintype.card_fin]

theorem integral_obstruction (k n : ℕ) (hk : 0 < k) (e : H k ≃ H k)
    (φ : (Axis k 0 n → ℤ) ≃+ (Axis k 1 n → ℤ)) : ¬ Compatible (H k) e φ := by
  intro h
  have size : Fintype.card (H k) = 2^(k-1+1) := by
    rw [Nat.sub_add_cancel hk]
    change Fintype.card (V k) = _
    simp [V,F,ZMod.card]
  have eq := fixed_invariant (H k) size h
  change Fintype.card (Singletons k 0 n) = Fintype.card (Singletons k 1 n) at eq
  rw [fixed_left, fixed_right] at eq
  have pos : 0 < 2^k := Nat.pow_pos (by decide)
  omega

end Marked
