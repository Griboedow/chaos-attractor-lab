import HolonomyGroup
import Mathlib.Algebra.Group.Hom.Basic
import Mathlib.Algebra.Ring.Int.Defs

namespace Holonomy
open Deck

theorem fiber_power {C : Columns} (z : Deck C) (hz : z.a = 0) (m : ℤ) :
    (z^m).a = 0 ∧ ∀ j, (z^m).x j = m*z.x j := by
  induction m using Int.induction_on with
  | zero => simp
  | succ n ih =>
    rw [zpow_add,zpow_one]
    simp only [mul_a,mul_x,ih.1,ih.2,hz]
    simp [flip,add_mul]
  | pred n ih =>
    rw [zpow_sub,zpow_one]
    simp only [mul_a,mul_x,ih.1,ih.2,inv_a,inv_x,hz,sub_mul]
    simp [flip,sub_eq_add_neg]

variable (φ : Deck B →* Deck A)

theorem b_zero (i : Fin 6) : (φ (axis B i)).a = 0 := by
  have tbl : ∀ j : Fin 6, rev (B j) (1,0,0) = true ∨ rev (B j) (0,1,0) = true := by decide
  have non : ∃ a : Base, rev (B i) a = true := by
    rcases tbl i with h | h
    · exact ⟨(1,0,0),h⟩
    · exact ⟨(0,1,0),h⟩
  obtain ⟨a,ha⟩ := non
  apply twisted_zero (φ (shift B a))
  simpa [act,shift,ha] using image_commute φ (shift B a) i

theorem label_exists (c : Bits) : ∃ l : Fin 3, ∀ i j : Fin 6, A j = c →
    (φ (axis B i)).x j ≠ 0 → block i = l := by
  by_cases h : ∃ i j : Fin 6, A j = c ∧ (φ (axis B i)).x j ≠ 0
  · obtain ⟨r,s,hs,hr⟩ := h
    refine ⟨block r,?_⟩
    intro i j hj hi
    have eq (a : Base) : rev (B i) a = rev (B r) a := by
      have ex := same_sign _ _ _ (b_zero φ i) hi (image_commute φ (shift B a) i) rfl
      have ey := same_sign _ _ _ (b_zero φ r) hr (image_commute φ (shift B a) r) rfl
      rw [hj] at ex
      rw [hs] at ey
      exact ex.trans ey.symm
    have tbl : ∀ i r : Fin 6, rev (B i) (1,0,0) = rev (B r) (1,0,0) →
        rev (B i) (0,0,1) = rev (B r) (0,0,1) → block i = block r := by decide
    exact tbl i r (eq (1,0,0)) (eq (0,0,1))
  · exact ⟨0,fun i j he hn => False.elim (h ⟨i,j,he,hn⟩)⟩

theorem sparse (l : Bits → Fin 3) : ∃ i r t : Fin 6, i ≠ r ∧ block i = block r ∧
    ∀ j : Fin 6, block i = l (A j) → j = t := by
  have tbl : ∀ a b c d : Fin 3, ∃ z : Fin 3, z ≠ a ∧
      (z = b → z ≠ c ∧ z ≠ d) ∧ (z = c → z ≠ d) := by decide
  obtain ⟨z,ha,hb,hc⟩ := tbl (l (A 0)) (l (A 3)) (l (A 4)) (l (A 5))
  have pairs : ∀ z : Fin 3, ∃ i r : Fin 6, i ≠ r ∧ block i = z ∧ block r = z := by decide
  obtain ⟨i,r,ne,hi,hr⟩ := pairs z
  refine ⟨i,r,if z = l (A 3) then 3 else if z = l (A 4) then 4 else 5,ne,hi.trans hr.symm,?_⟩
  intro j hj
  rw [hi] at hj
  have cases' : ∀ j : Fin 6, A j = A 0 ∨ j = 3 ∨ j = 4 ∨ j = 5 := by decide
  rcases cases' j with eq | rfl | rfl | rfl
  · rw [eq] at hj
    exact False.elim (ha hj)
  · simp [hj]
  · have ne3 : z ≠ l (A 3) := fun h => (hb h).1 hj
    rw [if_neg ne3,if_pos hj]
  · have ne3 : z ≠ l (A 3) := fun h => (hb h).2 hj
    have ne4 : z ≠ l (A 4) := fun h => hc h hj
    simp [ne3,ne4]



theorem no_reverse_embedding : ¬ Function.Injective φ := by
  intro hi
  choose l hl using label_exists φ
  obtain ⟨i,r,t,ne,eq,slot⟩ := sparse l
  let x := φ (axis B i)
  let y := φ (axis B r)
  have xz : x.a = 0 := b_zero φ i
  have yz : y.a = 0 := b_zero φ r
  have zero_x (j) (h : j ≠ t) : x.x j = 0 := by
    by_contra hn
    exact h (slot j (hl _ _ _ rfl hn))
  have zero_y (j) (h : j ≠ t) : y.x j = 0 := by
    by_contra hn
    exact h (slot j (eq.trans (hl _ _ _ rfl hn)))
  have relation : axis B i ^ (y.x t) = axis B r ^ (x.x t) := by
    apply hi
    rw [map_zpow, map_zpow]
    apply Deck.ext
    · intro j
      rw [(fiber_power x xz _).2,(fiber_power y yz _).2]
      by_cases hj : j = t
      · subst j
        exact mul_comm _ _
      · simp [zero_x j hj, zero_y j hj]
    · rw [(fiber_power x xz _).1,(fiber_power y yz _).1]
  have at_i := congrArg (fun z => z.x i) relation
  dsimp only at at_i
  rw [(fiber_power _ (show (axis B i).a = 0 from rfl) _).2,
      (fiber_power _ (show (axis B r).a = 0 from rfl) _).2] at at_i
  simp [axis,Ne.symm ne] at at_i
  apply axis_ne B r
  apply hi
  rw [map_one]
  apply Deck.ext
  · intro j
    by_cases hj : j = t
    · subst j
      exact at_i
    · exact zero_y j hj
  · exact yz

end Holonomy
