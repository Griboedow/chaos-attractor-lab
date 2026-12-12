import CombEncoding
import Mathlib.Tactic.FinCases

/-!
Intrinsic tests for a branch point and its order. Two points of a
punctured set are in the same component exactly when they lie together
in some connected subset of that punctured set.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb.Tree

def Together (X : Set Plane) (p x y : Plane) :=
  ∃ H ⊆ X, p ∉ H ∧ x ∈ H ∧ y ∈ H ∧ IsPreconnected H

def Fork (X : Set Plane) (p : Plane) (k : ℕ) :=
  p ∈ X ∧ ∃ f : Fin k → Plane, (∀ i, f i ∈ X ∧ f i ≠ p) ∧
    ∀ i j, Together X p (f i) (f j) → i = j

theorem at_most {X : Set Plane} {p : Plane} {k : ℕ} (u : Plane → Fin k)
    (hu : ∀ x ∈ X, x ≠ p → ∀ y ∈ X, y ≠ p → u x = u y → Together X p x y) :
    ¬Fork X p (k+1) := by
  rintro ⟨_,f,hf,h⟩
  have inj : Injective (u ∘ f) := fun i j he =>
    h _ _ (hu _ (hf i).1 (hf i).2 _ (hf j).1 (hf j).2 he)
  simpa using Fintype.card_le_of_injective _ inj

variable (b : Code)

def stem (x : Plane) := {x.1} ×ˢ uIcc x.2 0

theorem same_vertical {p x y : Plane} (hx : x ∈ A b) (hy : y ∈ A b)
    (he : x.1 = y.1) (h : p.2 ∉ uIcc x.2 y.2) : Together (A b) p x y :=
  ⟨_,vertical b hx hy he,fun hh => h hh.2,⟨rfl,left_mem_uIcc⟩,
    ⟨he.symm,right_mem_uIcc⟩,isPreconnected_singleton.prod isPreconnected_uIcc⟩

theorem via_spine {p x y : Plane} (hx : x ∈ A b) (hy : y ∈ A b)
    (h1 : p ∉ stem x) (h2 : p ∉ stem y)
    (h3 : p.2 ≠ 0 ∨ p.1 ∉ uIcc x.1 y.1) : Together (A b) p x y := by
  let L : Set Plane := uIcc x.1 y.1 ×ˢ {0}
  have hl : L ⊆ A b := by
    intro z hz
    exact (mem b).mpr (Or.inl ⟨uIcc_subset_Icc (x_mem b hx) (x_mem b hy) hz.1,hz.2⟩)
  have hc : IsPreconnected L := isPreconnected_uIcc.prod isPreconnected_singleton
  have hv (z : Plane) : IsPreconnected (stem z) :=
    isPreconnected_singleton.prod isPreconnected_uIcc
  have hs {z} (hz : z ∈ A b) : stem z ⊆ A b :=
    vertical b hz (spine b (x_mem b hz)) rfl
  have hp : p ∉ L := fun hh => h3.elim (fun h => h hh.2) (fun h => h hh.1)
  have he : IsPreconnected (L ∪ stem x) :=
    hc.union (x.1,0) ⟨left_mem_uIcc,rfl⟩ ⟨rfl,right_mem_uIcc⟩ (hv x)
  refine ⟨_,union_subset (union_subset hl (hs hx)) (hs hy),?_,
    Or.inl (Or.inr ⟨rfl,left_mem_uIcc⟩),Or.inr ⟨rfl,left_mem_uIcc⟩,
    he.union (y.1,0) (Or.inl ⟨right_mem_uIcc,rfl⟩) ⟨rfl,right_mem_uIcc⟩ (hv y)⟩
  exact fun h => h.elim (fun k => k.elim hp h1) h2

theorem side {a : ℝ} {x y : Plane} (hx : x ∈ A b) (hy : y ∈ A b)
    (h : (x.1 < a ∧ y.1 < a) ∨ (a < x.1 ∧ a < y.1)) :
    Together (A b) (a,0) x y := by
  have h0 : a ∉ uIcc x.1 y.1 := by
    rw [mem_uIcc]
    rintro (hh|hh) <;> rcases h with h|h <;> linarith [hh.1,hh.2,h.1,h.2]
  apply via_spine b hx hy _ _ (Or.inr h0)
  · intro hn
    exact h0 ((show a = x.1 from hn.1).symm ▸ left_mem_uIcc)
  · intro hn
    exact h0 ((show a = y.1 from hn.1).symm ▸ right_mem_uIcc)

theorem nonzero_valence {p : Plane} (hp : p.2 ≠ 0) : ¬Fork (A b) p 3 := by
  classical
  let f := fun x => if p ∈ stem x then (0 : Fin 2) else 1
  apply at_most f
  intro x hx hxp y hy hyp he
  by_cases h1 : p ∈ stem x
  · have h2 : p ∈ stem y := by
      by_contra h2
      simp [f,h1,h2] at he
    have ux : p.1 = x.1 := h1.1
    have uy : p.1 = y.1 := h2.1
    have nx : p.2 ≠ x.2 := fun e => hxp (Prod.ext ux e).symm
    have ny : p.2 ≠ y.2 := fun e => hyp (Prod.ext uy e).symm
    apply same_vertical b hx hy (ux.symm.trans uy)
    have h3 := mem_uIcc.mp h1.2
    have h4 := mem_uIcc.mp h2.2
    rw [mem_uIcc]
    grind
  · have h2 : p ∉ stem y := by
      intro h2
      simp [f,h1,h2] at he
    exact via_spine b hx hy h1 h2 (Or.inl hp)

theorem plain_valence {a : ℝ} (ha : ∀ n, a ≠ baseX b n) : ¬Fork (A b) (a,0) 3 := by
  let f := fun x : Plane => if x.1 < a then (0 : Fin 2) else 1
  have h {x : Plane} (hx : x ∈ A b) (he : x ≠ (a,0)) : x.1 ≠ a := by
    intro e
    rcases (mem b).mp hx with hh|⟨i,hi,_⟩
    · exact he (Prod.ext e hh.2)
    · exact ha i (e.symm.trans hi)
  apply at_most f
  intro x hx hxp y hy hyp he
  apply side b hx hy
  rcases lt_or_gt_of_ne (h hx hxp) with hl | hl <;>
    rcases lt_or_gt_of_ne (h hy hyp) with hr | hr
  · exact Or.inl ⟨hl,hr⟩
  · simp [f,hl,hr.not_gt] at he
  · simp [f,hl.not_gt,hr] at he
  · exact Or.inr ⟨hl,hr⟩

/-- Direction labels at an active joint. -/
def dir (a : ℝ) (x : Plane) : Fin 4 :=
  if x.1 < a then 0 else if a < x.1 then 1 else if 0 < x.2 then 2 else 3

theorem same_dir {a : ℝ} {x y : Plane} (hx : x ∈ A b) (hy : y ∈ A b)
    (hn : x ≠ (a,0)) (hm : y ≠ (a,0)) (he : dir a x = dir a y) :
    Together (A b) (a,0) x y := by
  have ex (p : Plane) (hp : p ≠ (a,0)) : p.1 = a → p.2 ≠ 0 :=
    fun e e' => hp (Prod.ext e e')
  rcases lt_trichotomy x.1 a with hl|hl|hl
  · have hr : y.1 < a := by
      by_contra h
      unfold dir at he
      simp only [if_pos hl,if_neg h] at he
      split_ifs at he <;> omega
    exact side b hx hy (Or.inl ⟨hl,hr⟩)
  · have hr : y.1 = a := by
      rcases lt_trichotomy y.1 a with h|h|h
      · simp [dir,hl,h] at he
        split at he <;> omega
      · exact h
      · simp [dir,hl,h,h.not_gt] at he
        split at he <;> omega
    apply same_vertical b hx hy (hl.trans hr.symm)
    change (0:ℝ) ∉ uIcc x.2 y.2
    rw [mem_uIcc]
    simp only [dir,hl,hr,lt_self_iff_false,if_false] at he
    have h1 := ex x hn hl
    have h2 := ex y hm hr
    split_ifs at he <;> first | omega | grind
  · have hr : a < y.1 := by
      by_contra h
      simp only [dir,if_pos hl,if_neg hl.not_gt,if_neg h] at he
      split_ifs at he <;> omega
    exact side b hx hy (Or.inr ⟨hl,hr⟩)

end Comb.Tree
