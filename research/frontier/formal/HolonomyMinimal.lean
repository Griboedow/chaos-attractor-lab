import HolonomyDual

/-! Reconstruction of binary codes of dimension or codimension at most two. -/
namespace Holonomy.Binary

open Finset
open scoped Classical

variable {I : Type} [Fintype I] {C D : Words I}

theorem wt_zero (x : Word I) : wt x = 0 ↔ x = zero := by
  constructor
  · intro h
    simp [wt, sum_boole] at h
    funext j
    exact @h j
  · rintro rfl
    simp [wt, zero]

def origin (lc : Linear C) : ↥C := ⟨zero, lc.hasZero⟩
def op (lc : Linear C) (x y : ↥C) : ↥C := ⟨plus x.val y.val, lc.add _ x.property _ y.property⟩

omit [Fintype I] in
@[simp] theorem op_left (lc : Linear C) (x : ↥C) : op lc (origin lc) x = x := by
  apply Subtype.ext
  funext i
  simp [op,origin,plus,zero]

omit [Fintype I] in
@[simp] theorem op_right (lc : Linear C) (x : ↥C) : op lc x (origin lc) = x := by
  apply Subtype.ext
  funext i
  simp [op,origin,plus,zero]

omit [Fintype I] in
@[simp] theorem op_self (lc : Linear C) (x : ↥C) : op lc x x = origin lc := by
  apply Subtype.ext
  funext i
  simp [op,origin,plus,zero]

omit [Fintype I] in
theorem op_cancel (lc : Linear C) (x y : ↥C) : op lc x (op lc x y) = y :=
  Subtype.ext (plus_cancel _ _)

omit [Fintype I] in
theorem op_distinct (lc : Linear C) {x y : ↥C}
    (hx : x ≠ origin lc) (hy : y ≠ origin lc) (hne : x ≠ y) :
    op lc x y ≠ origin lc ∧ op lc x y ≠ x ∧ op lc x y ≠ y := by
  refine ⟨fun h => hne ?_, fun h => hy ?_, fun h => hx ?_⟩
  · rw [← op_cancel lc x y, h, op_right]
  · rw [← op_cancel lc x y, h, op_self]
  · have comm : op lc y x = op lc x y := by
      apply Subtype.ext
      funext i
      simp [op,plus,Bool.xor_comm]
    rw [← op_cancel lc y x, comm, h, op_self]

theorem weight_preserves_op (lc : Linear C) (ld : Linear D) (small : C.card ≤ 4)
    (e : ↥C ≃ ↥D) (he : ∀ x, wt x.val = wt (e x).val) (x y : ↥C) :
    e (op lc x y) = op ld (e x) (e y) := by
  have ez : e (origin lc) = origin ld := by
    apply Subtype.ext
    apply (wt_zero _).mp
    rw [← he]
    exact (wt_zero _).mpr rfl
  by_cases hx : x = origin lc
  · simp [hx,ez]
  by_cases hy : y = origin lc
  · simp [hy,ez]
  by_cases hne : x = y
  · simp [hne,ez]
  obtain ⟨ha,hb,hc⟩ := op_distinct lc hx hy hne
  have full : ({op lc x y,x,y,origin lc} : Finset ↥C) = univ := by
    apply eq_of_subset_of_card_le (subset_univ _)
    simp [ha,hb,hc,hne,hx,hy,small]
  obtain ⟨w,hw⟩ := e.surjective (op ld (e x) (e y))
  have mem : w ∈ ({op lc x y,x,y,origin lc} : Finset ↥C) := by rw [full]; exact mem_univ _
  have hx' : e x ≠ origin ld := by rw [← ez]; exact e.injective.ne hx
  have hy' : e y ≠ origin ld := by rw [← ez]; exact e.injective.ne hy
  obtain ⟨ha',hb',hc'⟩ := op_distinct ld hx' hy' (e.injective.ne hne)
  simp only [mem_insert, mem_singleton] at mem
  rcases mem with rfl | rfl | rfl | rfl
  · exact hw
  · exact False.elim (hb' hw.symm)
  · exact False.elim (hc' hw.symm)
  · exact False.elim (ha' (hw.symm.trans ez))



def Character (lc : Linear C) (f : ↥C → Bool) : Prop :=
  ∀ x y, f (op lc x y) = xor (f x) (f y)

omit [Fintype I] in
theorem orthogonal (lc : Linear C) {f g : ↥C → Bool} (hf : Character lc f)
    (hg : Character lc g) :
    ∑ y, sgn (f y) * sgn (g y) = if f = g then (C.card : ℤ) else 0 := by
  by_cases eq : f = g
  · subst g
    have hh (y : ↥C) : sgn (f y) * sgn (f y) = 1 := by cases f y <;> decide
    simp [hh]
  · have ne : ∃ x, f x ≠ g x := by
      by_contra h
      exact eq (funext fun x => Classical.byContradiction fun hx => h ⟨x,hx⟩)
    obtain ⟨x,hx⟩ := ne
    let e : ↥C ≃ ↥C := ⟨op lc x,op lc x,op_cancel lc x,op_cancel lc x⟩
    have neg : ∑ y, -(sgn (f y) * sgn (g y)) = ∑ y, sgn (f y) * sgn (g y) := by
      apply Fintype.sum_equiv e
      intro y
      change _ = sgn (f (op lc x y)) * sgn (g (op lc x y))
      rw [hf, hg]
      revert hx
      cases f x <;> cases g x <;> cases f y <;> cases g y <;> decide
    rw [sum_neg_distrib] at neg
    rw [if_neg eq]
    omega

theorem col_count (lc : Linear C) (u : I → ↥C → Bool) (hu : ∀ i, Character lc (u i))
    (p : ↥C → Bool) (hp : Character lc p) :
    (C.card : ℤ) * Fintype.card {i // u i = p} =
    ∑ x, (∑ i, sgn (u i x)) * sgn (p x) := by
  rw [Fintype.card_subtype, ← sum_boole, mul_sum]
  simp only [sum_mul]
  rw [sum_comm (s := (univ : Finset ↥C))]
  apply sum_congr rfl
  intro i _
  rw [orthogonal lc (hu i) hp]
  split <;> simp

theorem extend (lc : Linear C) (u v : I → ↥C → Bool)
    (hu : ∀ i, Character lc (u i)) (hv : ∀ i, Character lc (v i))
    (hs : ∀ x, ∑ i, sgn (u i x) = ∑ i, sgn (v i x)) :
    ∃ σ : Equiv.Perm I, ∀ i, u i = v (σ i) := by
  have hc : ∀ p : ↥C → Bool, Fintype.card {i // u i = p} = Fintype.card {i // v i = p} := by
    intro p
    by_cases hp : Character lc p
    · have h := col_count lc u hu p hp
      simp only [hs] at h
      have ne : (C.card : ℤ) ≠ 0 := by exact_mod_cast (card_pos.mpr ⟨_,lc.hasZero⟩).ne'
      exact Int.ofNat_inj.mp (mul_left_cancel₀ ne (h.trans (col_count lc v hv p hp).symm))
    · have nu : ∀ i, u i ≠ p := fun i h => hp (h ▸ hu i)
      have nv : ∀ i, v i ≠ p := fun i h => hp (h ▸ hv i)
      simp [nu,nv]
  let e := fun p => Fintype.equivOfCardEq (hc p)
  exact ⟨Equiv.ofFiberEquiv e, fun i => (Equiv.ofFiberEquiv_map e i).symm⟩

theorem row_sum (x : Word I) : ∑ i, sgn (x i) = (Fintype.card I : ℤ) - 2*wt x := by
  have eq : (Fintype.card I : ℤ) = ∑ _i : I, (1 : ℤ) := by simp
  rw [eq, wt, mul_sum, ← sum_sub_distrib]
  apply sum_congr rfl
  intro i _
  cases x i <;> decide

theorem small_code (lc : Linear C) (ld : Linear D) (small : C.card ≤ 4)
    (hist : Same C D) : Equivalent C D := by
  obtain ⟨e,he⟩ := matched hist
  let u := fun (i : I) (x : ↥C) => x.val i
  let v := fun (i : I) (x : ↥C) => (e x).val i
  have hu : ∀ i, Character lc (u i) := fun _ _ _ => rfl
  have hv : ∀ i, Character lc (v i) := by
    intro i x y
    unfold v
    rw [weight_preserves_op lc ld small e he]
    rfl
  have hs : ∀ x, ∑ i, sgn (u i x) = ∑ i, sgn (v i x) := by
    intro x
    unfold u v
    rw [row_sum, row_sum, he x]
  obtain ⟨σ,hσ⟩ := extend lc u v hu hv hs
  have transfer (x : ↥C) : x.val ∘ σ.symm = (e x).val := by
    funext j
    have hh : x.val (σ.symm j) = (e x).val (σ (σ.symm j)) := congrFun (hσ (σ.symm j)) x
    simpa using hh
  refine ⟨σ,fun x => ⟨fun hx => ?_, fun hy => ?_⟩⟩
  · exact (transfer ⟨x,hx⟩).symm ▸ (e ⟨x,hx⟩).property
  · obtain ⟨z,hz⟩ := e.surjective ⟨x ∘ σ.symm,hy⟩
    have eq : z.val ∘ σ.symm = x ∘ σ.symm := (transfer z).trans (congrArg Subtype.val hz)
    have hx : z.val = x := funext fun i => by simpa using congrFun eq (σ i)
    exact hx ▸ z.property



theorem low_rank_or_corank (lc : Linear C) (ld : Linear D) (hist : Same C D)
    (low : C.card ≤ 4 ∨ (dual C).card ≤ 4) : Equivalent C D := by
  rcases low with low | low
  · exact small_code lc ld low hist
  · have eq := dual_equivalent
      (small_code (dual_linear C) (dual_linear D) low (dual_same lc ld hist))
    rwa [double_dual lc, double_dual ld] at eq

theorem dimension_bound (lc : Linear C) (ld : Linear D) (hist : Same C D)
    (ne : ¬ Equivalent C D) (b : ℕ) (size : C.card ≤ 2^b) :
    3 ≤ b ∧ 6 ≤ Fintype.card I ∧ 9 ≤ b + Fintype.card I := by
  have large : 5 ≤ C.card := by
    by_contra h
    exact ne (low_rank_or_corank lc ld hist (Or.inl (by omega)))
  have large' : 5 ≤ (dual C).card := by
    by_contra h
    exact ne (low_rank_or_corank lc ld hist (Or.inr (by omega)))
  have base : 3 ≤ b := by
    by_contra h
    have le := Nat.pow_le_pow_right (by decide : 0 < 2) (show b ≤ 2 by omega)
    omega
  have enough : 6 ≤ Fintype.card I := by
    by_contra h
    have le := Nat.pow_le_pow_right (by decide : 0 < 2) (show Fintype.card I ≤ 5 by omega)
    have eq := dual_size lc
    have bound := Nat.mul_le_mul large large'
    have h5 : Fintype.card I = 5 := by
      by_contra h'
      have lt := Nat.pow_le_pow_right (by decide : 0 < 2) (show Fintype.card I ≤ 4 by omega)
      omega
    rw [h5] at eq
    by_cases c : C.card = 5
    · rw [c] at eq
      omega
    by_cases d : (dual C).card = 5
    · rw [d] at eq
      omega
    have high := Nat.mul_le_mul (show 6 ≤ C.card by omega) (show 6 ≤ (dual C).card by omega)
    omega
  exact ⟨base,enough,Nat.add_le_add base enough⟩



section Matrices

variable {B : Type} [Fintype B]

/-- Columns of a binary gluing matrix. All columns, including zero, are allowed. -/
def response (M : I → Word B) (a : Word B) : Word I :=
  fun i => decide (chi (M i) a ≠ 1)

noncomputable def code (M : I → Word B) : Words I := univ.image (response M)

omit [Fintype I] in
theorem response_zero (M : I → Word B) : response M zero = zero := by
  funext i
  simp [response,zero,chi,sgn]

omit [Fintype I] in
theorem response_add (M : I → Word B) (a b : Word B) :
    response M (plus a b) = plus (response M a) (response M b) := by
  have pm (x y : Word B) : chi x y = 1 ∨ chi x y = -1 := by
    have eq : plus y y = zero := by funext i; simp [plus,zero]
    have h := chi_add x y y
    rw [eq,chi_zero] at h
    have hz : (chi x y - 1) * (chi x y + 1) = 0 := by
      rw [sub_mul,one_mul,mul_add,mul_one,← h]
      omega
    rcases mul_eq_zero.mp hz with h' | h' <;> omega
  funext i
  unfold plus response
  rw [← show plus a b = (fun j => xor (a j) (b j)) from rfl,chi_add]
  rcases pm (M i) a with h | h <;> rcases pm (M i) b with g | g <;> simp [h,g]

theorem code_linear (M : I → Word B) : Linear (code M) := by
  constructor
  · exact mem_image.mpr ⟨zero,mem_univ _,response_zero M⟩
  · intro x hx y hy
    obtain ⟨a,_,rfl⟩ := mem_image.mp hx
    obtain ⟨b,_,rfl⟩ := mem_image.mp hy
    exact mem_image.mpr ⟨plus a b,mem_univ _,response_add M a b⟩

noncomputable def nulls (M : I → Word B) :=
  (univ.filter fun a => response M a = zero).card

theorem uniform_fibres (M : I → Word B) (f : ℤ → ℤ) :
    ∑ a, f (wt (response M a)) = (nulls M : ℤ) * ∑ x ∈ code M, f (wt x) := by
  have fibre (x : Word I) (hx : x ∈ code M) :
      ∑ a, (if response M a = x then f (wt x) else 0) = (nulls M : ℤ) * f (wt x) := by
    obtain ⟨b,_,rfl⟩ := mem_image.mp hx
    let e : Equiv.Perm (Word B) := ⟨plus b,plus b,plus_cancel b,plus_cancel b⟩
    have eq : ∀ a, response M (e a) = response M b ↔ response M a = zero := by
      intro a
      change response M (plus b a) = _ ↔ _
      rw [response_add]
      constructor
      · intro h
        rw [← plus_cancel (response M b) (response M a), h]
        funext i
        simp [plus,zero]
      · intro h
        rw [h]
        funext i
        simp [plus,zero]
    rw [← Equiv.sum_comp e (fun a => if response M a = response M b then f (wt (response M b)) else 0)]
    simp only [eq]
    rw [← sum_filter]
    simp [nulls]
  rw [mul_sum, ← sum_congr rfl fibre, sum_comm (s := code M)]
  apply sum_congr rfl
  intro a _
  have mem : response M a ∈ code M := mem_image.mpr ⟨a,mem_univ _,rfl⟩
  simp [mem]

theorem matrix_bound (M N : I → Word B)
    (hist : ∀ f : ℤ → ℤ, ∑ a, f (wt (response M a)) = ∑ a, f (wt (response N a)))
    (ne : ¬ Equivalent (code M) (code N)) :
    3 ≤ Fintype.card B ∧ 6 ≤ Fintype.card I ∧ 9 ≤ Fintype.card B + Fintype.card I := by
  have hn := hist (fun t => if t = 0 then 1 else 0)
  rw [uniform_fibres M (fun t => if t = 0 then 1 else 0),
      uniform_fibres N (fun t => if t = 0 then 1 else 0)] at hn
  simp [wt_zero,(code_linear M).hasZero,(code_linear N).hasZero] at hn
  have hp : 0 < nulls M := card_pos.mpr ⟨zero,mem_filter.mpr ⟨mem_univ _,response_zero M⟩⟩
  have same : Same (code M) (code N) := by
    intro f
    have hh := hist f
    rw [uniform_fibres M,uniform_fibres N, ← hn] at hh
    exact mul_left_cancel₀ (show (nulls M : ℤ) ≠ 0 by exact_mod_cast hp.ne') hh
  apply dimension_bound (code_linear M) (code_linear N) same ne
  exact card_image_le.trans (by simp [Word])

end Matrices
end Holonomy.Binary
