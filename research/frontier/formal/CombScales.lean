import CombDistances
import CombEncoding

/-!
Sharp Hausdorff distances in terms of branch orders. Prepending a
trivalent or four-valent joint acts by a similarity of ratio 1/2 or 1/4.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb.Tree

def separation (b c : Code) := hausdorffDist (A b) (A c)

variable (b c : Code)

theorem first_difference (m : ℕ) (h : ∀ i < m, b i = c i) (hd : b m ≠ c m) :
    separation b c = r (slot b m + 1 + 1) := by
  have ht : tiles b (slot b m+1) ≠ tiles c (slot b m+1) := by
    rw [next_tile,slots b c m h m le_rfl,next_tile]
    exact hd
  exact (Code.sharp _ _ (shared_tiles b c m h) ht).1

theorem diameter_bound : separation b c ≤ r 2 := by
  by_cases h : b = c
  · subst c
    rw [separation,hausdorffDist_self_zero]
    exact (r_pos 2).le
  have ex := Function.ne_iff.mp h
  have hm : ∀ i < Nat.find ex, b i = c i := fun i hi => not_not.mp (Nat.find_min ex hi)
  rw [first_difference b c _ hm (Nat.find_spec ex)]
  exact r_anti (by omega)

def prepend (d : Bool) (x : Code) : Code
  | 0 => d
  | i+1 => x i

def tail (x : Code) : Code := fun i => x (i+1)

theorem split (x : Code) : prepend (x 0) (tail x) = x := by
  funext i
  cases i <;> rfl

theorem slot_prepend (d : Bool) (m : ℕ) :
    slot (prepend d b) (m+1) = slot b m + if d then 2 else 1 := by
  induction m with
  | zero => rw [slot,slot,slot,prepend]
  | succ m ih =>
    rw [slot,ih,slot,prepend]
    omega

theorem scale (d : Bool) :
    separation (prepend d b) (prepend d c) = separation b c * r (if d then 2 else 1) := by
  by_cases h : b = c
  · subst c
    simp [separation,hausdorffDist_self_zero]
  have ex := Function.ne_iff.mp h
  let m := Nat.find ex
  have hm : ∀ i < m, b i = c i := fun i hi => not_not.mp (Nat.find_min ex hi)
  have he : ∀ i < m+1, prepend d b i = prepend d c i := by
    rintro (_|i) hi
    · rfl
    · exact hm i (by omega)
  rw [first_difference _ _ _ he (Nat.find_spec ex),first_difference _ _ _ hm (Nat.find_spec ex),
    slot_prepend,show slot b m + (if d then 2 else 1) + 1 + 1 =
      slot b m + 1 + 1 + (if d then 2 else 1) by omega]
  exact pow_add _ _ _

theorem same_first (d : Bool) (hb : b 0 = d) (hc : c 0 = d) :
    separation b c = separation (tail b) (tail c) * r (if d then 2 else 1) := by
  rw [← scale]
  have h1 := split b
  have h2 := split c
  rw [hb] at h1
  rw [hc] at h2
  rw [h1,h2]

theorem other_first (h : b 0 ≠ c 0) : separation b c = r 2 :=
  first_difference b c 0 (by simp) h

/-- The sequence 1, 1, 2, 3, 5, ... counts equivalence classes at
closed Hausdorff radii r (n+1), measured within the family. -/
def counts : ℕ → ℕ
  | 0 => 1
  | 1 => 1
  | n+2 => counts n + counts (n+1)

def Partition (n : ℕ) : Prop :=
  ∃ (L : Type) (_ : Fintype L), Fintype.card L = counts n ∧
    ∃ f : Code → L, Surjective f ∧
      ∀ x y, f x = f y ↔ separation x y ≤ r (n+1)

theorem base_partition {n : ℕ} (h : n ≤ 1) : Partition n := by
  have he : counts n = 1 := by rcases (show n = 0 ∨ n = 1 by omega) with rfl|rfl <;> rfl
  refine ⟨Unit,inferInstance,by simp [he],fun _ => (),fun _ => ⟨fun _ => false,rfl⟩,
    fun x y => ⟨fun _ => ?_,fun _ => rfl⟩⟩
  exact (diameter_bound x y).trans (r_anti (by omega))

theorem join_partition {n : ℕ} (h₁ : Partition n) (h₂ : Partition (n+1)) :
    Partition (n+2) := by
  obtain ⟨L,_,hL,f,hf,hf'⟩ := h₁
  obtain ⟨M,_,hM,g,hg,hg'⟩ := h₂
  let h := fun x : Code => if x 0 then Sum.inl (f (tail x)) else Sum.inr (g (tail x))
  refine ⟨L ⊕ M,inferInstance,by rw [Fintype.card_sum,hL,hM,counts],h,?_,?_⟩
  · rintro (a|a)
    · obtain ⟨w,rfl⟩ := hf a
      exact ⟨prepend true w,rfl⟩
    · obtain ⟨w,rfl⟩ := hg a
      exact ⟨prepend false w,rfl⟩
  · intro x y
    have hl : r (n+2+1) < r 2 := r_strict (by omega)
    cases hx : x 0 <;> cases hy : y 0
    · simp only [h,hx,hy,Bool.false_eq_true,if_false,Sum.inr.injEq,hg']
      rw [same_first x y false hx hy,show r (n+2+1) = r (n+1+1)*r 1 from pow_add _ _ _]
      exact (mul_le_mul_iff_left₀ (r_pos 1)).symm
    · simp [h,hx,hy,other_first x y (by simp [hx,hy]),hl.not_ge]
    · simp [h,hx,hy,other_first x y (by simp [hx,hy]),hl.not_ge]
    · simp only [h,hx,hy,if_true,Sum.inl.injEq,hf']
      rw [same_first x y true hx hy,show r (n+2+1) = r (n+1)*r 2 from pow_add (1/2:ℝ) (n+1) 2]
      exact (mul_le_mul_iff_left₀ (r_pos 2)).symm

theorem fibonacci_partition (n : ℕ) : Partition n := by
  suffices h : ∀ i, Partition i ∧ Partition (i+1) from (h n).1
  intro i
  induction i with
  | zero => exact ⟨base_partition (by omega),base_partition (by omega)⟩
  | succ i ih => exact ⟨ih.2,join_partition ih.1 ih.2⟩

/-- The exact minimum number of centers from the family required to
cover all its members by closed balls at this scale. -/
theorem sharp_cover (n : ℕ) :
    (∃ (L : Type) (_ : Fintype L), Fintype.card L = counts n ∧
      ∃ f : L → Code, ∀ b : Code, ∃ i, separation b (f i) ≤ r (n+1)) ∧
    (∀ (L : Type) [Fintype L], ∀ f : L → Code,
      (∀ b : Code, ∃ i, separation b (f i) ≤ r (n+1)) → counts n ≤ Fintype.card L) := by
  obtain ⟨J,hJ,hc,f,hs,he⟩ := fibonacci_partition n
  constructor
  · choose s ht using hs
    exact ⟨J,hJ,hc,s,fun x => ⟨f x,(he _ _).mp (ht _).symm⟩⟩
  · intro L _ g hg
    rw [← hc]
    apply Fintype.card_le_of_surjective (f ∘ g)
    intro j
    obtain ⟨x,rfl⟩ := hs j
    obtain ⟨i,hi⟩ := hg x
    exact ⟨i,((he _ _).mpr hi).symm⟩

end Comb.Tree
