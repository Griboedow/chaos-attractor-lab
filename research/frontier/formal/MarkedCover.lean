import Mathlib.Algebra.BigOperators.Ring.Finset
import Mathlib.Data.Fin.VecNotation
import Mathlib.Data.Fintype.Prod
import Mathlib.Data.Fintype.Pi
import Mathlib.Tactic.Ring
import Mathlib.Algebra.BigOperators.Fin
import Mathlib.Data.Fintype.Card
import Mathlib.Algebra.Group.Pi.Basic
import Mathlib.Tactic.FinCases
import Mathlib.Data.Fintype.BigOperators
import Mathlib.Data.Fintype.Sum

/-! The integral six-axis block and the divisibility step in the covering bound. -/
namespace Marked.Cover

abbrev Vec := Fin 6 → ℤ
abbrev Residue := Fin 2 × Fin 2 × Fin 2

def block (x : Vec) : Vec :=
  ![x 0 + x 1 + x 4, x 2 + x 3 + x 4,
    x 0 + x 2 + x 5, x 1 + x 3 + x 5,
    x 0 + x 3, x 1 + x 2]

def representative (r : Residue) : Vec :=
  ![(r.1.val : ℤ) + r.2.2.val, -(r.2.2.val : ℤ), r.2.1.val, 0, 0, 0]

def bit (a : ℤ) : Fin 2 := ⟨(a%2).toNat, by omega⟩

def first (y : Vec) := y 0 + y 1 - y 4 - y 5
def second (y : Vec) := y 2 + y 3 - y 4 - y 5
def third (y : Vec) :=
  y 0 - first y / 2 - (first y % 2) + y 2 - second y / 2 - (second y % 2) - y 5

def reduce (y : Vec) : Vec × Residue :=
  let p := first y / 2
  let q := second y / 2
  let a := third y / 2
  let b := y 0 - p - a - first y % 2 - third y % 2
  let c := y 2 - q - a - second y % 2
  let d := y 4 - a
  (![a,b,c,d,p,q],bit (first y),bit (second y),bit (third y))

def encode (z : Vec × Residue) : Vec := block z.1 + representative z.2

theorem block_add (x y : Vec) : block (x+y) = block x + block y := by
  funext i
  fin_cases i <;> simp [block] <;> omega

theorem decode_encode (z : Vec × Residue) : reduce (encode z) = z := by
  rcases z with ⟨x,a,b,c⟩
  apply Prod.ext
  · funext i
    fin_cases i <;> simp [reduce,third,first,second,encode,block,representative] <;> omega
  · simp [reduce,third,first,second,encode,block,representative,bit,Prod.ext_iff,Fin.ext_iff]
    omega

theorem encode_decode (y : Vec) : encode (reduce y) = y := by
  funext i
  fin_cases i <;> simp [reduce,third,first,second,encode,block,representative,bit] <;> omega

theorem residue_card : Fintype.card Residue = 8 := by simp [Residue]

theorem exact_representatives (y : Vec) :
    ∃! z : Vec × Residue, block z.1 + representative z.2 = y := by
  refine ⟨reduce y,encode_decode y,?_⟩
  intro z hz
  change encode z = y at hz
  rw [← hz,decode_encode]

def left₁ (x : Vec) : Vec := ![x 1,x 0,x 3,x 2,x 4,x 5]
def left₂ (x : Vec) : Vec := ![x 2,x 3,x 0,x 1,x 4,x 5]
def right₁ (y : Vec) : Vec := ![y 0,y 1,y 3,y 2,y 5,y 4]
def right₂ (y : Vec) : Vec := ![y 1,y 0,y 2,y 3,y 5,y 4]

theorem equivariant (x : Vec) :
    block (left₁ x) = right₁ (block x) ∧ block (left₂ x) = right₂ (block x) := by
  constructor <;> funext i <;> fin_cases i <;>
    simp [block,left₁,left₂,right₁,right₂] <;> omega



theorem block_injective : Function.Injective block := by
  intro x y he
  let r : Residue := (0,0,0)
  have eq : encode (x,r) = encode (y,r) := by simp [encode, he]
  exact congrArg Prod.fst ((decode_encode (x,r)).symm.trans
    ((congrArg reduce eq).trans (decode_encode (y,r))))

theorem coset_criterion (y z : Vec) :
    (reduce y).2 = (reduce z).2 ↔ ∃ x, y = block x + z := by
  constructor
  · intro eq
    refine ⟨(reduce y).1 - (reduce z).1,?_⟩
    have hz : block (reduce z).1 + representative (reduce z).2 = z := encode_decode z
    have hy : block (reduce y).1 + representative (reduce z).2 = y := by
      rw [← eq]
      exact encode_decode y
    conv_rhs => rhs; rw [← hz]
    rw [← add_assoc, ← block_add, sub_add_cancel]
    exact hy.symm
  · rintro ⟨x,rfl⟩
    have he : block x + z = encode (x + (reduce z).1, (reduce z).2) := by
      change _ = block (x + (reduce z).1) + representative (reduce z).2
      rw [block_add, add_assoc]
      exact congrArg (block x + ·) (encode_decode z).symm
    rw [he,decode_encode]

def Paired (a : Fin 4 → ℤ) :=
  (a 0 = a 1 ∧ a 2 = a 3) ∨ (a 0 = a 2 ∧ a 1 = a 3) ∨ (a 0 = a 3 ∧ a 1 = a 2)

def signed (a : Fin 4 → ℤ) (s : Fin 4 → Bool) :=
  (if s 0 then -a 0 else a 0) + (if s 1 then -a 1 else a 1) +
  (if s 2 then -a 2 else a 2) + (if s 3 then -a 3 else a 3)

theorem signed_even (a : Fin 4 → ℤ) (h : Paired a) (s : Fin 4 → Bool) :
    2 ∣ signed a s := by
  unfold signed
  unfold Paired at h
  split_ifs <;> omega

abbrev Col := Fin 8 ⊕ Fin 16
abbrev Mat := Fin 24 → Col → ℤ

/-- The first eight columns are signed sums over the two free orbits.
For each target row the four entries agree in pairs. -/
def RegularColumns (M : Mat) : Prop :=
  ∀ i j, ∃ a : Fin 4 → ℤ, Paired a ∧ ∃ s, M i (Sum.inl j) = signed a s

theorem product_divisor (M : Mat) (h : RegularColumns M) (p : Col → Fin 24) :
    256 ∣ ∏ j, M (p j) j := by
  rw [Fintype.prod_sum_type]
  apply dvd_mul_of_dvd_left
  have pow : (256 : ℤ) = ∏ _j : Fin 8, (2 : ℤ) := by
    rw [Finset.prod_const, Finset.card_univ, Fintype.card_fin]
    decide
  rw [pow]
  apply Finset.prod_dvd_prod_of_dvd
  intro j _
  obtain ⟨a,ha,s,he⟩ := h (p (.inl j)) j
  rw [he]
  exact signed_even a ha s

/-- No cancellation analysis is needed. The bound holds even if the
Leibniz summands have arbitrary integer weights in place of signs. -/
theorem degree_divisor (M : Mat) (h : RegularColumns M)
    (perms : Finset (Col ≃ Fin 24)) (sign : (Col ≃ Fin 24) → ℤ)
    (d : ℤ) (change_basis : 4*d = ∑ p ∈ perms, sign p * ∏ j, M (p j) j) :
    64 ∣ d := by
  have div : 4 * (64 : ℤ) ∣ 4*d := by
    rw [change_basis]
    apply Finset.dvd_sum
    intro p _
    exact dvd_mul_of_dvd_right (product_divisor M h p) _
  exact Int.dvd_of_mul_dvd_mul_left (by decide : (4 : ℤ) ≠ 0) div



/-- The two generators of the target Klein action either fix a row
individually or send it to the same partner. -/
structure PairAction where
  p : Equiv.Perm (Fin 24)
  q : Equiv.Perm (Fin 24)
  square : ∀ i, p (p i) = i
  commute : ∀ i, p (q i) = q (p i)
  short : ∀ i, p i = i ∨ q i = i ∨ p i = q i

def four (a : PairAction) (v : Fin 24 → ℤ) (i : Fin 24) : Fin 4 → ℤ :=
  ![v i,v (a.p i),v (a.q i),v (a.p (a.q i))]

theorem four_paired (a : PairAction) (v : Fin 24 → ℤ) (i : Fin 24) :
    Paired (four a v i) := by
  rcases a.short i with h | h | h
  · left
    simp [four,a.commute i,h]
  · right; left
    simp [four,h]
  · right; right
    simp [four,← h,a.square]

/-- Images of two chosen regular-orbit generators suffice. For each
character column choose one image and the signs of its character.
The selected coordinate reads off a coefficient in the target eigenbasis. -/
theorem covering_divisor (M : Mat) (a : PairAction)
    (v : Fin 2 → Fin 24 → ℤ) (orbits : Fin 8 → Fin 2)
    (sg : Fin 8 → Fin 4 → Bool) (read : Fin 24 → Fin 24)
    (columns : ∀ i j, M i (Sum.inl j) = signed (four a (v (orbits j)) (read i)) (sg j))
    (perms : Finset (Col ≃ Fin 24)) (sign : (Col ≃ Fin 24) → ℤ)
    (d : ℤ)
    (basis : (16^2 * 2^2)*d = 2^8 * (∑ p ∈ perms, sign p * ∏ j, M (p j) j)) :
    64 ∣ d := by
  have reg : RegularColumns M := fun i j =>
    ⟨_,four_paired a (v (orbits j)) (read i),sg j,columns i j⟩
  apply degree_divisor M reg perms sign
  apply mul_left_cancel₀ (by decide : (2 : ℤ)^8 ≠ 0)
  rw [← basis,← mul_assoc]
  rfl



def transposeBlock (x : Vec) : Vec :=
  ![x 0 + x 2 + x 4, x 0 + x 3 + x 5,
    x 1 + x 2 + x 5, x 1 + x 3 + x 4, x 0 + x 1, x 2 + x 3]

def turn (x : Vec) : Vec := ![x 0,x 2,x 3,x 1,x 4,x 5]
def unturn (x : Vec) : Vec := ![x 0,x 3,x 1,x 2,x 4,x 5]

theorem turn_inverse (x : Vec) : turn (unturn x) = x ∧ unturn (turn x) = x := by
  constructor <;> funext i <;> fin_cases i <;> rfl

theorem transpose_relation (x : Vec) : transposeBlock x = turn (block (turn x)) := by
  funext i
  fin_cases i <;> simp [transposeBlock,turn,block,add_comm]

theorem transpose_identity (x y : Vec) :
    ∑ i, block x i * y i = ∑ i, x i * transposeBlock y i := by
  simp [Fin.sum_univ_succ,block,transposeBlock]
  ring

def coordinates : Vec × Residue ≃ Vec :=
  ⟨encode,reduce,decode_encode,encode_decode⟩

def reorder : Equiv.Perm Vec :=
  ⟨turn,unturn,fun x => (turn_inverse x).2,fun x => (turn_inverse x).1⟩

def transposeCoordinates : Vec × Residue ≃ Vec :=
  ((reorder.prodCongr (Equiv.refl _)).trans coordinates).trans reorder

theorem transpose_coordinates (x : Vec) (r : Residue) :
    transposeCoordinates (x,r) = transposeBlock x + turn (representative r) := by
  rw [transpose_relation]
  change turn (block (turn x) + representative r) = _
  funext i
  fin_cases i <;> rfl

theorem many_blocks (m : ℕ) (e : Vec × Residue ≃ Vec) (y : Fin m → Vec) :
    ∃! z : (Fin m → Vec) × (Fin m → Residue), ∀ i, e (z.1 i,z.2 i) = y i := by
  refine ⟨(fun i => (e.symm (y i)).1,fun i => (e.symm (y i)).2),?_,?_⟩
  · intro i
    exact e.apply_symm_apply _
  · intro z hz
    apply Prod.ext
    · funext i
      exact congrArg Prod.fst ((e.symm_apply_apply _).symm.trans (congrArg e.symm (hz i)))
    · funext i
      exact congrArg Prod.snd ((e.symm_apply_apply _).symm.trans (congrArg e.symm (hz i)))

theorem many_residues (m : ℕ) : Fintype.card (Fin m → Residue) = 8^m := by
  rw [Fintype.card_fun,Fintype.card_fin,residue_card]

end Marked.Cover
