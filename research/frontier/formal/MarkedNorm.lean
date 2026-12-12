import Mathlib.GroupTheory.GroupAction.Quotient
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Algebra.BigOperators.Pi
import Mathlib.Data.Fintype.Pi
import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Nat.Prime.Basic
import Mathlib.Data.ZMod.Basic

/-! Integral norm on permutation lattices. -/
namespace Marked.Lattice

open MulAction Finset
open scoped Classical

variable (H : Type) [Group H] [Fintype H] {X : Type} [Fintype X] [MulAction H X]

def norm (a : X → ℤ) (x : X) := ∑ h : H, a (h • x)
def Invariant (a : X → ℤ) := ∀ h : H, ∀ x : X, a (h • x) = a x
def Fixed (x : X) := ∀ h : H, h • x = x
noncomputable def stab (x : X) := Fintype.card (stabilizer H x)

theorem norm_formula (a : X → ℤ) (x : X) :
    norm H a x = (stab H x : ℤ) * ∑ y : orbit H x, a y.val := by
  calc
    _ = ∑ p : orbit H x × stabilizer H x, a p.1.val :=
      Fintype.sum_equiv (orbitProdStabilizerEquivGroup H x).symm _ _ (fun h => rfl)
    _ = _ := by
      rw [Fintype.sum_prod_type, mul_sum]
      apply sum_congr rfl
      intro y _
      simp [stab]

omit [Fintype X] in
theorem norm_invariant (a : X → ℤ) : Invariant H (norm H a) := by
  intro g x
  exact Fintype.sum_equiv (Equiv.mulRight g) _ _ (fun h => by simp [mul_smul])

noncomputable def rep (x : X) : X :=
  (show (orbit H x).Nonempty from ⟨x,mem_orbit_self _⟩).some

omit [Fintype H] [Fintype X] in
theorem rep_mem (x : X) : rep H x ∈ orbit H x := Set.Nonempty.some_mem _

omit [Fintype H] [Fintype X] in
theorem rep_eq {x y : X} (h : y ∈ orbit H x) : rep H y = rep H x := by
  unfold rep
  generalize_proofs
  grind [orbit_eq_iff]

theorem stab_eq {x y : X} (h : y ∈ orbit H x) : stab H y = stab H x := by
  have he := (card_orbit_mul_card_stabilizer_eq_card_group H y).trans
    (card_orbit_mul_card_stabilizer_eq_card_group H x).symm
  have sz : Fintype.card (orbit H y) = Fintype.card (orbit H x) :=
    Fintype.card_congr (Equiv.setCongr (orbit_eq_iff.mpr h))
  rw [sz] at he
  exact Nat.eq_of_mul_eq_mul_left (Fintype.card_pos_iff.mpr ⟨⟨x, mem_orbit_self _⟩⟩) he

theorem norm_image {u : X → ℤ} (hu : Invariant H u) :
    (∃ a : X → ℤ, norm H a = u) ↔ ∀ x, (stab H x : ℤ) ∣ u x := by
  constructor
  · rintro ⟨a,rfl⟩ x
    rw [norm_formula]
    exact dvd_mul_right _ _
  · intro h
    choose b hb using h
    let a := fun x => if x = rep H x then b x else 0
    refine ⟨a,?_⟩
    funext x
    rw [norm_formula, sum_eq_single (⟨rep H x, rep_mem H x⟩ : orbit H x)]
    · have hrep := rep_mem H x
      have ha : a (rep H x) = b (rep H x) := if_pos (rep_eq H hrep).symm
      change _ * a (rep H x) = _
      rw [ha, ← stab_eq H hrep, ← hb]
      obtain ⟨g,hg⟩ := hrep
      rw [← hg, hu]
    · intro y _ hy
      have ne : y.val ≠ rep H y.val := by
        intro he
        exact hy (Subtype.ext (he.trans (rep_eq H y.property)))
      exact if_neg ne
    · simp


theorem full_stabilizer (x : X) : stab H x = Fintype.card H ↔ Fixed H x := by
  have eq := card_orbit_mul_card_stabilizer_eq_card_group H x
  change _ * stab H x = _ at eq
  constructor
  · intro h
    rw [h] at eq
    have one : Fintype.card (orbit H x) = 1 :=
      Nat.eq_of_mul_eq_mul_right Fintype.card_pos (eq.trans (one_mul _).symm)
    obtain ⟨y,hy⟩ := Fintype.card_eq_one_iff.mp one
    intro g
    exact congrArg Subtype.val
      ((hy ⟨g • x,mem_orbit _ g⟩).trans (hy ⟨x,mem_orbit_self _⟩).symm)
  · intro h
    have one : Fintype.card (orbit H x) = 1 := by
      apply Fintype.card_eq_one_iff.mpr
      refine ⟨⟨x,mem_orbit_self _⟩,?_⟩
      rintro ⟨y,g,rfl⟩
      exact Subtype.ext (h g)
    rwa [one, one_mul] at eq

theorem proper_stabilizer {r : ℕ} (size : Fintype.card H = 2^(r+1)) {x : X}
    (h : ¬ Fixed H x) : stab H x ∣ 2^r := by
  have dvd : stab H x ∣ 2^(r+1) :=
    ⟨_, ((card_orbit_mul_card_stabilizer_eq_card_group H x).trans size).symm.trans (mul_comm _ _)⟩
  obtain ⟨m,le,eq⟩ := (Nat.dvd_prime_pow Nat.prime_two).mp dvd
  have ne : m ≠ r+1 := fun e => h ((full_stabilizer H x).mp (eq.trans (e ▸ size.symm)))
  rw [eq]
  exact pow_dvd_pow _ (by omega)

theorem top_norm {r : ℕ} (size : Fintype.card H = 2^(r+1))
    {u : X → ℤ} (hu : Invariant H u) :
    (∃ a : X → ℤ, norm H a = fun x => 2^r * u x) ↔
      ∀ x : X, Fixed H x → 2 ∣ u x := by
  rw [norm_image H (show Invariant H (fun x => 2^r * u x) from fun g x => congrArg (fun z => 2^r * z) (hu g x))]
  constructor
  · intro h x hx
    have dvd := h x
    rw [(full_stabilizer H x).mpr hx, size, Nat.cast_pow, Nat.cast_ofNat, pow_succ] at dvd
    exact Int.dvd_of_mul_dvd_mul_left (pow_ne_zero _ (by decide)) dvd
  · intro h x
    by_cases hx : Fixed H x
    · rw [(full_stabilizer H x).mpr hx, size, Nat.cast_pow, Nat.cast_ofNat, pow_succ]
      exact mul_dvd_mul_left _ (h x hx)
    · apply dvd_mul_of_dvd_left
      exact_mod_cast proper_stabilizer H size hx


abbrev InvVec (X : Type) [MulAction H X] := {u : X → ℤ // Invariant H u}
abbrev Bits (X : Type) [MulAction H X] := {x : X // Fixed H x} → ZMod 2

def tag (u : InvVec H X) : Bits H X := fun x => (u.val x.val : ZMod 2)

omit [Fintype H] [Fintype X] in
theorem tag_surjective : Function.Surjective (tag H (X := X)) := by
  intro b
  let u := fun x : X => if h : Fixed H x then ((b ⟨x,h⟩).val : ℤ) else 0
  have inv : Invariant H u := by
    intro g x
    by_cases h : Fixed H x
    · rw [h g]
    · have h' : ¬ Fixed H (g • x) := by
        intro bad
        have eq := bad g⁻¹
        rw [inv_smul_smul] at eq
        exact h (eq.symm ▸ bad)
      simp [u,h,h']
  refine ⟨⟨u,inv⟩,?_⟩
  funext x
  simp [tag,u,x.property]

/-- Equality in the image of multiplication by 2^r on the norm quotient
is precisely equality of the parity vectors on singleton orbits. -/
theorem tag_eq {r : ℕ} (size : Fintype.card H = 2^(r+1)) (u v : InvVec H X) :
    tag H u = tag H v ↔ ∃ a : X → ℤ, norm H a = (2^r : ℤ) • (v.val - u.val) := by
  have inv : Invariant H (v.val - u.val) := by
    intro g x
    simp [v.property g x, u.property g x]
  have eq : (2^r : ℤ) • (v.val - u.val) = fun x => 2^r * (v.val - u.val) x := by
    funext x
    simp
  rw [eq,top_norm H size inv]
  constructor
  · intro h x hx
    have e := congrFun h ⟨x,hx⟩
    change (↑(u.val x) : ZMod 2) = ↑(v.val x) at e
    simpa [ZMod.intCast_eq_intCast_iff,Int.modEq_iff_dvd] using e
  · intro h
    funext x
    simp only [tag, ZMod.intCast_eq_intCast_iff, Int.modEq_iff_dvd, Nat.cast_ofNat]
    exact h x.val x.property

variable {K : Type} [Group K] [Fintype K] {Y : Type} [Fintype Y] [MulAction K Y]

def Compatible (e : H ≃ K) (φ : (X → ℤ) ≃+ (Y → ℤ)) :=
  ∀ (h : H) (a : X → ℤ), φ (fun x => a (h • x)) = fun y => φ a (e h • y)

omit [Fintype H] [Fintype K] [Fintype X] [Fintype Y] in
theorem compatible_symm {e : H ≃ K} {φ : (X → ℤ) ≃+ (Y → ℤ)}
    (h : Compatible H e φ) : Compatible K e.symm φ.symm := by
  intro k b
  apply φ.injective
  rw [AddEquiv.apply_symm_apply,h]
  simp

omit [Fintype H] [Fintype K] [Fintype X] [Fintype Y] in
theorem map_invariant {e : H ≃ K} {φ : (X → ℤ) ≃+ (Y → ℤ)}
    (h : Compatible H e φ) {u : X → ℤ} (hu : Invariant H u) : Invariant K (φ u) := by
  intro k y
  obtain ⟨g,rfl⟩ := e.surjective k
  have he := h g u
  rw [show (fun x => u (g • x)) = u from funext (hu g)] at he
  exact (congrFun he y).symm

omit [Fintype X] [Fintype Y] in
theorem map_norm {e : H ≃ K} {φ : (X → ℤ) ≃+ (Y → ℤ)} (h : Compatible H e φ) (a : X → ℤ) :
    φ (norm H a) = norm K (φ a) := by
  have eq {G A : Type} [Group G] [Fintype G] [MulAction G A] (b : A → ℤ) :
      norm G b = ∑ g : G, (fun x => b (g • x)) := by
    funext x
    simp [norm,sum_apply]
  rw [eq,eq,map_sum]
  exact Fintype.sum_equiv e _ _ fun g => h g a



theorem fixed_le {e : H ≃ K} {φ : (X → ℤ) ≃+ (Y → ℤ)} {r : ℕ}
    (size : Fintype.card H = 2^(r+1)) (h : Compatible H e φ) :
    Fintype.card {x : X // Fixed H x} ≤ Fintype.card {y : Y // Fixed K y} := by
  have sk := (Fintype.card_congr e).symm.trans size
  choose lift right using tag_surjective H (X := X)
  let send (b : Bits H X) : InvVec K Y :=
    ⟨φ (lift b).val,map_invariant H h (lift b).property⟩
  have inj : Function.Injective (fun b => tag K (send b)) := by
    intro b c eq
    obtain ⟨a,ha⟩ := (tag_eq K sk _ _).mp eq
    have hh := congrArg φ.symm ha
    rw [map_norm K (compatible_symm H h), map_zsmul, map_sub] at hh
    simp only [send, AddEquiv.symm_apply_apply] at hh
    have eqtag := (tag_eq H size (lift b) (lift c)).mpr ⟨_,hh⟩
    rwa [right,right] at eqtag
  have le := Fintype.card_le_of_injective _ inj
  simp only [Bits, Fintype.card_fun, ZMod.card] at le
  by_contra ht
  exact Nat.not_lt_of_le le (Nat.pow_lt_pow_right (by decide : 1 < 2) (Nat.lt_of_not_ge ht))

/-- The number of singleton orbits is intrinsic to the integral action,
even allowing an arbitrary relabeling of group elements. -/
theorem fixed_invariant {e : H ≃ K} {φ : (X → ℤ) ≃+ (Y → ℤ)} {r : ℕ}
    (size : Fintype.card H = 2^(r+1)) (h : Compatible H e φ) :
    Fintype.card {x : X // Fixed H x} = Fintype.card {y : Y // Fixed K y} :=
  le_antisymm (fixed_le H size h)
    (fixed_le K ((Fintype.card_congr e).symm.trans size) (compatible_symm H h))

end Marked.Lattice
