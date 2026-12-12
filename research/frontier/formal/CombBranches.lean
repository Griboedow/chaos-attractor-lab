import CombDynamics
import Mathlib.Tactic.FinCases

/-!
A full inverse tree on J. Four inverse choices at each step remain in
interiors of cells. Three fixed additional inverse steps put the entire
range back in J, uniformly in the chosen word and its length.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb

def J := Icc (5/8:ℝ) (3/4)
def localCell (i : ℕ) := Ioo (r (i+1)) (r i)
theorem J_sub : J ⊆ localCell 0 := by
  rintro x ⟨hl,hr⟩
  norm_num [localCell,r]
  constructor <;> linarith

theorem local_sub (i : ℕ) : localCell i ⊆ cell i := Ioo_subset_Icc_self

def back (i : ℕ) (d : Fin 4) (x : ℝ) :=
  if d.val = 0 then reset x else if d.val = 1 then leg₁ (r (i+1)) x
  else if d.val = 2 then leg₂ (r (i+1)) x else leg₃ (r (i+1)) x

def prev (i : ℕ) (d : Fin 4) := if d.val = 0 then 0 else i+1

theorem back_cont (i : ℕ) (d : Fin 4) : Continuous (back i d) := by
  change Continuous (fun x => back i d x)
  fin_cases d <;> norm_num [back,reset,leg₁,leg₂,leg₃] <;> fun_prop

theorem back_inv (i : ℕ) (d : Fin 4) {x : ℝ} (hx : x ∈ localCell i) :
    T (back i d x) = x := by
  have hc := local_sub _ hx
  unfold back
  split
  · exact top_branch.2.2.1 _ (cell_sub _ hc)
  split
  · exact (leg₁_branch i).2.2.1 _ hc
  split
  · exact (leg₂_branch i).2.2.1 _ hc
  · exact (leg₃_branch i).2.2.1 _ hc

theorem back_inner (i : ℕ) (d : Fin 4) {x : ℝ} (hx : x ∈ localCell i) :
    back i d x ∈ localCell (prev i d) := by
  have h0 := r_pos i
  have h1 := r_le i
  obtain ⟨hl,hr⟩ := hx
  rw [r_succ] at hl
  fin_cases d <;> norm_num [back,prev,reset,leg₁,leg₂,leg₃,localCell,r_succ] <;>
    constructor <;> linarith

theorem back_injective (i : ℕ) {x : ℝ} (hx : x ∈ localCell i) :
    Injective (fun d => back i d x) := by
  have h0 := r_pos i
  have h1 := r_le i
  obtain ⟨hl,hr⟩ := hx
  rw [r_succ] at hl
  intro b c e
  fin_cases b <;> fin_cases c <;> norm_num [back,reset,leg₁,leg₂,leg₃,r_succ] at e ⊢ <;> linarith

def Family (n : ℕ) {A : Type} (f : A → ℝ → ℝ) (C : A → Set ℝ) : Prop :=
  (∀ a, Continuous (f a)) ∧ (∀ a, MapsTo (f a) J (C a)) ∧
  (∀ a, ∀ x ∈ J, T^[n] (f a x) = x) ∧
  ∀ a b, ∀ x ∈ J, ∀ y ∈ J, f a x = f b y → a = b

theorem tree (n : ℕ) : ∃ (A : Type) (_ : Fintype A), Fintype.card A = 4^n ∧
    ∃ (f : A → ℝ → ℝ) (c : A → ℕ), Family n f (fun a => localCell (c a)) := by
  induction n with
  | zero =>
    exact ⟨Unit,inferInstance,by simp,fun _ => id,fun _ => 0,
      fun _ => continuous_id,fun _ _ h => J_sub h,fun _ _ _ => rfl,
      fun _ _ _ _ _ _ _ => Subsingleton.elim _ _⟩
  | succ n ih =>
    obtain ⟨A,ha,hA,f,c,hc,hm,ht,hi⟩ := ih
    let g := fun d : A × Fin 4 => back (c d.1) d.2 ∘ f d.1
    let e := fun d : A × Fin 4 => prev (c d.1) d.2
    have eq (d : A × Fin 4) {x} (hx : x ∈ J) : T (g d x) = f d.1 x :=
      back_inv _ _ (hm d.1 hx)
    refine ⟨A × Fin 4,inferInstance,by simp [Fintype.card_prod,hA,pow_succ],g,e,
      fun d => (back_cont _ _).comp (hc d.1),
      fun d _ h => back_inner _ _ (hm d.1 h),?_,?_⟩
    · intro d x hx
      rw [iterate_succ_apply,eq d hx,ht _ _ hx]
    · rintro ⟨a,b⟩ ⟨a',b'⟩ x hx y hy hxy
      have hh := congrArg T hxy
      rw [eq _ hx,eq _ hy] at hh
      have h : a = a' := hi _ _ _ hx _ hy hh
      subst a'
      have h' : x = y := by
        have := congrArg (T^[n]) hh
        simpa [ht _ _ hx,ht _ _ hy] using this
      subst y
      exact Prod.ext rfl (back_injective _ (hm a hx) hxy)

def close (s : ℝ) := reset (reset (reset s))

theorem close_mem {s : ℝ} (hs : s ∈ I) : close s ∈ J := by
  obtain ⟨hl,hr⟩ := hs
  unfold close reset J
  constructor <;> linarith

theorem close_inv {s : ℝ} (hs : s ∈ I) : T^[3] (close s) = s := by
  have h1 := cell_sub _ (top_branch.2.1 hs)
  have h2 := cell_sub _ (top_branch.2.1 h1)
  change T (T (T (reset (reset (reset s))))) = s
  rw [top_branch.2.2.1 _ h2,top_branch.2.2.1 _ h1,top_branch.2.2.1 _ hs]

theorem returns (n : ℕ) : ∃ (A : Type) (_ : Fintype A), Fintype.card A = 4^n ∧
    ∃ (f : A → ℝ → ℝ), Family (n+3) f (fun _ => J) := by
  obtain ⟨A,ha,hA,f,c,hc,hm,ht,hi⟩ := tree n
  have hI (a : A) {x} (hx : x ∈ J) : f a x ∈ I := cell_sub _ (local_sub _ (hm a hx))
  refine ⟨A,ha,hA,fun a => close ∘ f a,
    fun a => (show Continuous close by unfold close reset; fun_prop).comp (hc a),
    fun a _ h => close_mem (hI a h),?_,?_⟩
  · intro a x hx
    change T^[n+3] (close (f a x)) = x
    rw [iterate_add_apply,close_inv (hI a hx),ht a x hx]
  · intro a b x hx y hy he
    have h := congrArg (T^[3]) he
    change T^[3] (close (f a x)) = T^[3] (close (f b y)) at h
    rw [close_inv (hI a hx),close_inv (hI b hy)] at h
    exact hi _ _ _ hx _ hy h

theorem separation {A : Type} [Fintype A] {f : A → ℝ → ℝ} {n : ℕ}
    (h : Family n f (fun _ => J)) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ i j, i ≠ j → ∀ x ∈ J, ∀ y ∈ J, ε ≤ dist (f i x) (f j y) := by
  classical
  have hn : J.Nonempty := ⟨5/8,le_rfl,by norm_num⟩
  have hc : IsCompact J := isCompact_Icc
  have he : ∀ᶠ k : ℕ in atTop, ∀ i ∈ (Finset.univ : Finset A),
      ∀ j ∈ (Finset.univ : Finset A), i ≠ j → ∀ x ∈ J, ∀ y ∈ J,
        r k ≤ dist (f i x) (f j y) := by
    apply (Finset.univ : Finset A).eventually_all.mpr
    intro i _
    apply (Finset.univ : Finset A).eventually_all.mpr
    intro j _
    by_cases hne : i = j
    · exact Eventually.of_forall fun _ h => False.elim (h hne)
    let d := fun p : Plane => dist (f i p.1) (f j p.2)
    have hd : Continuous d := ((h.1 i).comp continuous_fst).dist ((h.1 j).comp continuous_snd)
    obtain ⟨⟨x,y⟩,⟨hx,hy⟩,hmin⟩ :=
      (hc.prod hc).exists_isMinOn (hn.prod hn) hd.continuousOn
    have hp : 0 < d (x,y) := dist_pos.mpr (fun e => hne (h.2.2.2 i j x hx y hy e))
    filter_upwards [r_tendsto.eventually (gt_mem_nhds hp)] with k hk
    exact fun _ a ha b hb => (le_of_lt hk).trans (hmin (show (a,b) ∈ J ×ˢ J from ⟨ha,hb⟩))
  obtain ⟨k,hk⟩ := he.exists
  exact ⟨r k,r_pos k,fun i j => hk i (Finset.mem_univ _) j (Finset.mem_univ _)⟩

end Comb
