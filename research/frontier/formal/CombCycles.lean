import CombFamily

/-!
Inverse words. Nonzero periodic orbits miss every cell endpoint and
determine a unique word. An inverse word containing a reset closes up on
one determined cell, and is a strict contraction there.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb.Cycles

abbrev Word (n : ℕ) := Fin n → Fin 4

def valid (n : ℕ) : Set (Word n) := {w | ∃ i, w i = 0}

def index : {n : ℕ} → Word n → ℕ → ℕ
  | 0, _, i => i
  | _+1, w, i => prev (index (Fin.tail w) i) (w 0)

def decode : {n : ℕ} → Word n → ℕ → ℝ → ℝ
  | 0, _, _ => id
  | _+1, w, i => back (index (Fin.tail w) i) (w 0) ∘ decode (Fin.tail w) i

variable {n : ℕ}

theorem uniq_cell {i j : ℕ} {x : ℝ} (hi : x ∈ localCell i) (hj : x ∈ localCell j) : i = j := by
  rcases lt_trichotomy i j with hl|he|hg
  · exact False.elim (hi.1.not_ge (hj.2.le.trans (r_anti hl)))
  · exact he
  · exact False.elim (hj.1.not_ge (hi.2.le.trans (r_anti hg)))

theorem index_same (w : Word n) (hw : w ∈ valid n) (i j : ℕ) :
    index w i = index w j := by
  obtain ⟨k,hk⟩ := hw
  induction n with
  | zero => exact Fin.elim0 k
  | succ n ih =>
    rw [index,index]
    cases k using Fin.cases with
    | zero => simp [prev,hk]
    | succ k => rw [ih (Fin.tail w) k hk]

theorem index_grows (w : Word n) (hw : w ∉ valid n) (i : ℕ) :
    index w i = i+n := by
  induction n with
  | zero => rfl
  | succ n ih =>
    have h : (w 0).val ≠ 0 := fun h => hw ⟨0,Fin.ext h⟩
    have ht : Fin.tail w ∉ valid n := fun ⟨j,hj⟩ => hw ⟨j.succ,hj⟩
    rw [index,ih _ ht,prev,if_neg h,Nat.add_assoc]

theorem single (i : ℕ) (d : Fin 4) :
    Branch (cell i) (cell (prev i d)) (back i d) := by
  unfold back prev
  split
  · exact ⟨top_branch.1,top_branch.2.1.mono_left (cell_sub i),
      fun x hx => top_branch.2.2.1 x (cell_sub i hx),top_branch.2.2.2⟩
  split
  · exact leg₁_branch _
  split
  · exact leg₂_branch _
  · exact leg₃_branch _

theorem inverse (w : Word n) (i : ℕ) :
    Continuous (decode w i) ∧ MapsTo (decode w i) (cell i) (cell (index w i)) ∧
    (∀ x ∈ cell i, T^[n] (decode w i x) = x) ∧
    ∀ x y, dist (decode w i x) (decode w i y) ≤ r n * dist x y := by
  induction n with
  | zero => exact ⟨continuous_id,mapsTo_id _,fun _ _ => rfl,fun _ _ => by simp [decode]⟩
  | succ n ih =>
    obtain ⟨hc,hm,hi,hd⟩ := ih (Fin.tail w)
    have h := single (index (Fin.tail w) i) (w 0)
    rw [decode,index]
    refine ⟨h.1.comp hc,h.2.1.comp hm,?_,?_⟩
    · intro x hx
      rw [comp_apply,iterate_succ_apply,h.2.2.1 _ (hm hx),hi _ hx]
    · intro x y
      apply (h.2.2.2 _ _).trans
      rw [r_succ]
      linarith [hd x y]

theorem inner (w : Word n) (i : ℕ) {x : ℝ} (hx : x ∈ localCell i) :
    decode w i x ∈ localCell (index w i) := by
  induction n with
  | zero => exact hx
  | succ n ih => exact back_inner _ _ (ih (Fin.tail w))

theorem unique_word (i : ℕ) {x : ℝ} (hx : x ∈ localCell i) :
    Injective (fun w : Word n => decode w i x) := by
  induction n with
  | zero => exact fun _ _ _ => Subsingleton.elim _ _
  | succ n ih =>
    intro v w h
    change decode v i x = decode w i x at h
    rw [decode,decode,comp_apply,comp_apply] at h
    have ht : Fin.tail v = Fin.tail w := by
      have hh := congrArg T h
      rw [back_inv _ _ (inner _ _ hx),back_inv _ _ (inner _ _ hx)] at hh
      exact ih hh
    rw [ht] at h
    have h0 := back_injective _ (inner _ _ hx) h
    exact (Fin.cons_self_tail v).symm.trans (by rw [ht,h0,Fin.cons_self_tail])

theorem terminal (i : ℕ) (x : ℝ) (hx : x ∈ I) (ht : T x ∈ localCell i) :
    ∃ d : Fin 4, back i d (T x) = x := by
  have hp : 0 < x := by
    rcases hx.1.eq_or_lt with h|h
    · have h' := (r_pos _).trans ht.1
      rw [← h,T,path_nonpos le_rfl] at h'
      simp [S] at h'
    · exact h
  obtain ⟨j,hj⟩ := cover hp hx.2
  cases j with
  | zero =>
    refine ⟨0,?_⟩
    rw [T,path_top hj]
    norm_num [back,reset,S]
    ring
  | succ j =>
    obtain ⟨hm,hd⟩ := inverse_cases hj
    have e : j = i := by
      rcases lt_trichotomy i j with h|h|h
      · exact False.elim (ht.1.not_ge (hm.2.trans (r_anti h)))
      · exact h.symm
      · exact False.elim (ht.2.not_ge ((r_anti h).trans hm.1))
    subst j
    rcases hd with h|h|h
    · exact ⟨1,h.symm⟩
    · exact ⟨2,h.symm⟩
    · exact ⟨3,h.symm⟩

theorem lift (i : ℕ) (x : ℝ) (hx : x ∈ I) (ht : T^[n] x ∈ localCell i) :
    ∃ w : Word n, decode w i (T^[n] x) = x := by
  induction n generalizing x with
  | zero => exact ⟨fun _ => 0,rfl⟩
  | succ n ih =>
    rw [iterate_succ_apply] at ht ⊢
    obtain ⟨w,hw⟩ := ih (T x) (T_mem _) ht
    have hin := inner w i ht
    rw [hw] at hin
    obtain ⟨d,hd⟩ := terminal _ _ hx hin
    refine ⟨Fin.cons (α:=fun _ => Fin 4) d w,?_⟩
    rw [decode,comp_apply,Fin.tail_cons,Fin.cons_zero,hw,hd]

end Comb.Cycles
