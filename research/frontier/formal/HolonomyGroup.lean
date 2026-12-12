import Mathlib.Algebra.Group.Equiv.Defs
import Mathlib.Data.Fintype.Card
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Fin.Basic
import Mathlib.Algebra.Group.Int.Defs
import Mathlib.Algebra.Group.Prod
import Mathlib.Tactic.SplitIfs

/-! No injective homomorphism exists between the two displayed deck groups. -/
namespace Holonomy

abbrev Bits := Bool × Bool × Bool
abbrev Base := ℤ × ℤ × ℤ
abbrev Columns := Fin 6 → Bits

def A (i : Fin 6) : Bits :=
  if i.val ≤ 2 then (true,false,false)
  else if i.val = 3 then (false,true,false)
  else if i.val = 4 then (true,false,true)
  else (false,true,true)

def B (i : Fin 6) : Bits :=
  if i.val ≤ 1 then (true,false,false)
  else if i.val ≤ 3 then (false,true,false)
  else (true,false,true)

def dot (c : Bits) (a : Base) : ℤ :=
  (if c.1 then a.1 else 0) + (if c.2.1 then a.2.1 else 0) +
  (if c.2.2 then a.2.2 else 0)

def rev (c : Bits) (a : Base) : Bool := decide (dot c a % 2 = 1)

def flip (b : Bool) (x : ℤ) := if b then -x else x

@[simp] theorem dot_zero (c : Bits) : dot c 0 = 0 := by simp [dot]
@[simp] theorem rev_zero (c : Bits) : rev c 0 = false := by simp [rev]

theorem dot_add (c : Bits) (a b : Base) : dot c (a+b) = dot c a + dot c b := by
  rcases c with ⟨x,y,z⟩
  cases x <;> cases y <;> cases z <;> simp [dot] <;> omega

theorem flip_add (b : Bool) (x y : ℤ) : flip b (x+y) = flip b x + flip b y := by
  cases b <;> simp [flip]
  omega

theorem flip_twice (c : Bits) (a b : Base) (x : ℤ) :
    flip (rev c (a+b)) x = flip (rev c a) (flip (rev c b) x) := by
  simp [flip, rev, dot_add]
  split_ifs <;> omega

structure Deck (C : Columns) where
  x : Fin 6 → ℤ
  a : Base

namespace Deck
variable {C : Columns}

@[ext] theorem ext {p q : Deck C} (ex : ∀ j, p.x j = q.x j) (ea : p.a = q.a) : p = q := by
  cases p; cases q
  exact congrArg₂ Deck.mk (funext ex) ea

instance : Mul (Deck C) := ⟨fun p q => ⟨fun i => p.x i + flip (rev (C i) p.a) (q.x i), p.a + q.a⟩⟩
instance : One (Deck C) := ⟨⟨fun _ => 0,0⟩⟩
instance : Inv (Deck C) := ⟨fun p => ⟨fun i => -flip (rev (C i) (-p.a)) (p.x i), -p.a⟩⟩

@[simp] theorem one_x (i : Fin 6) : (1 : Deck C).x i = 0 := rfl
@[simp] theorem one_a : (1 : Deck C).a = 0 := rfl
@[simp] theorem mul_x (p q : Deck C) (i : Fin 6) :
    (p*q).x i = p.x i + flip (rev (C i) p.a) (q.x i) := rfl
@[simp] theorem mul_a (p q : Deck C) : (p*q).a = p.a + q.a := rfl
@[simp] theorem inv_x (p : Deck C) (i : Fin 6) :
    (p⁻¹).x i = -flip (rev (C i) (-p.a)) (p.x i) := rfl
@[simp] theorem inv_a (p : Deck C) : (p⁻¹).a = -p.a := rfl

instance : Group (Deck C) where
  mul_assoc p q r := by apply ext <;> simp [flip_add, flip_twice, add_assoc]
  one_mul p := by apply ext <;> simp [flip]
  mul_one p := by apply ext <;> simp [flip]
  inv_mul_cancel p := by apply ext <;> simp



def axis (C : Columns) (i : Fin 6) : Deck C := ⟨fun j => if i = j then 1 else 0, 0⟩
def shift (C : Columns) (a : Base) : Deck C := ⟨fun _ => 0, a⟩
def act (b : Bool) (z : Deck C) := if b then z⁻¹ else z

theorem axis_ne (C : Columns) (i : Fin 6) : axis C i ≠ 1 := by
  intro h
  have := congrArg (fun z => z.x i) h
  simp [axis] at this

theorem commute (p : Deck C) (i : Fin 6) :
    p * axis C i = act (rev (C i) p.a) (axis C i) * p := by
  apply ext
  · intro j
    by_cases h : i = j
    · subst j
      cases he : rev (C i) p.a <;> simp [act, axis, he, flip, add_comm]
    · cases he : rev (C i) p.a <;> simp [act, axis, h, flip]
  · cases he : rev (C i) p.a <;> simp [act, axis]

variable {D : Columns}

theorem image_commute (φ : Deck C →* Deck D) (p : Deck C) (i : Fin 6) :
    φ p * φ (axis C i) = act (rev (C i) p.a) (φ (axis C i)) * φ p := by
  rw [← map_mul, commute, map_mul]
  cases he : rev (C i) p.a <;> simp [act]

theorem twisted_zero (p z : Deck D) (h : p * z = z⁻¹ * p) : z.a = 0 := by
  have eq := congrArg Deck.a h
  simp only [mul_a, inv_a] at eq
  have ee : z.a = -z.a := add_left_cancel (eq.trans (add_comm _ _))
  rcases z with ⟨x,a,b,c⟩
  change (a,b,c) = (-a,-b,-c) at ee
  simp only [Prod.mk.injEq] at ee
  change (a,b,c) = (0,0,0)
  simp only [Prod.mk.injEq]
  omega

theorem same_sign {m n : Bool} (p z : Deck D) (j : Fin 6)
    (hz : z.a = 0) (hj : z.x j ≠ 0)
    (h : p * z = act m z * p) (e : rev (D j) p.a = n) : m = n := by
  have eq := congrArg (fun t => t.x j) h
  cases m <;> cases n <;> simp [act, e, hz, flip] at eq ⊢ <;> omega

/-- Pulling back characters requires no assumed form of the homomorphism. -/
theorem match_column (φ : Deck C →* Deck D) (hinj : Function.Injective φ)
    (i : Fin 6) (hi : ∃ a : Base, rev (C i) a = true) :
    ∃ j : Fin 6, ∀ p : Deck C, rev (C i) p.a = rev (D j) (φ p).a := by
  let z := φ (axis C i)
  obtain ⟨a, ha⟩ := hi
  have hz : z.a = 0 := by
    apply twisted_zero (φ (shift C a))
    simpa [act, shift, ha] using image_commute φ (shift C a) i
  have hnon : ∃ j, z.x j ≠ 0 := by
    by_contra h
    apply axis_ne C i
    apply hinj
    rw [map_one]
    apply Deck.ext
    · intro j
      exact Classical.byContradiction fun hj => h ⟨j,hj⟩
    · exact hz
  obtain ⟨j, hj⟩ := hnon
  exact ⟨j,fun p => same_sign (φ p) z j hz hj (image_commute φ p i) rfl⟩

end Deck

open Deck

def representative (i : Fin 4) : Fin 6 :=
  ⟨if i.val = 0 then 0 else i.val + 2, by split <;> omega⟩

def block (j : Fin 6) : Fin 3 := ⟨j.val / 2, by omega⟩

theorem nonzero_A (i : Fin 6) : ∃ a : Base, rev (A i) a = true := by
  have tbl : ∀ j : Fin 6, rev (A j) (1,0,0) = true ∨ rev (A j) (0,1,0) = true := by decide
  rcases tbl i with h | h
  · exact ⟨(1,0,0),h⟩
  · exact ⟨(0,1,0),h⟩

theorem distinguish (i k : Fin 4)
    (h : ∀ a : Base, rev (A (representative i)) a = rev (A (representative k)) a) :
    i = k := by
  have tbl : ∀ l m : Fin 4,
      rev (A (representative l)) (1,0,0) = rev (A (representative m)) (1,0,0) →
      rev (A (representative l)) (0,1,0) = rev (A (representative m)) (0,1,0) →
      rev (A (representative l)) (0,0,1) = rev (A (representative m)) (0,0,1) →
      l = m := by decide
  exact tbl i k (h (1,0,0)) (h (0,1,0)) (h (0,0,1))

/-- The first deck group does not even embed into the second. -/
theorem no_embedding (φ : Deck A →* Deck B) : ¬ Function.Injective φ := by
  intro hi
  have h := fun i => match_column φ hi (representative i) (nonzero_A _)
  let j := fun i => Classical.choose (h i)
  have hj : ∀ i p, rev (A (representative i)) p.a = rev (B (j i)) (φ p).a :=
    fun i => Classical.choose_spec (h i)
  have same : ∀ l m : Fin 6, block l = block m → B l = B m := by decide
  have hinj : Function.Injective (fun i => block (j i)) := by
    intro l m he
    apply distinguish
    intro a
    exact (hj l (shift A a)).trans
      ((congrArg (fun c => rev c (φ (shift A a)).a) (same _ _ he)).trans (hj m (shift A a)).symm)
  have card := Fintype.card_le_of_injective _ hinj
  simp at card

theorem no_isomorphism : ¬ Nonempty (Deck A ≃* Deck B) := by
  rintro ⟨e⟩
  exact no_embedding e.toMonoidHom e.injective

end Holonomy
