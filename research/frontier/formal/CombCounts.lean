import CombCycles

/-!
For positive n, the points fixed by the nth iterate correspond to
the 4ⁿ − 3ⁿ words with at least one reset, plus the endpoint zero.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb
namespace Cycles

theorem origin : T 0 = 0 := by rw [T,path_nonpos le_rfl]; simp [S]

theorem endpoint (i : ℕ) : T^[i+1] (r i) = 0 := by
  induction i with
  | zero => simp [T,path_ge_one le_rfl,S]
  | succ i ih =>
    have h : T (r (i+1)) = r i := by
      have hm : r (i+1) ∈ cell i := ⟨le_rfl,r_anti (Nat.le_succ i)⟩
      rw [T,path_cell hm,piece_left]
      simp [S]
    rw [iterate_succ_apply,h,ih]

variable {n : ℕ}

theorem avoids {x : ℝ} (hn : 0 < n) (hx : x ≠ 0) (he : T^[n] x = x) (i : ℕ) :
    x ≠ r i := by
  intro h
  subst x
  have hh : T^[n*(i+1)] (r i) = r i := by rw [iterate_mul,iterate_fixed he]
  have hl : i+1 ≤ n*(i+1) := Nat.le_mul_of_pos_left _ hn
  obtain ⟨d,hd⟩ := Nat.exists_eq_add_of_le hl
  rw [hd,Nat.add_comm,iterate_add_apply,endpoint,iterate_fixed origin] at hh
  exact hx hh.symm

theorem inside {x : ℝ} (hn : 0 < n) (hx : x ≠ 0) (he : T^[n] x = x)
    {i : ℕ} (hm : x ∈ cell i) : x ∈ localCell i :=
  ⟨lt_of_le_of_ne hm.1 (avoids hn hx he (i+1)).symm,
    lt_of_le_of_ne hm.2 (avoids hn hx he i)⟩

def positive (n : ℕ) := {x ∈ I | T^[n] x = x ∧ x ≠ 0}

theorem solution (hn : 0 < n) (w : Word n) (hw : w ∈ valid n) :
    ∃ x ∈ positive n, x ∈ localCell (index w 0) ∧ decode w (index w 0) x = x := by
  let i := index w 0
  obtain ⟨hc,hm,hi,_⟩ := inverse w i
  rw [index_same w hw i 0] at hm
  have ha : r (i+1) ∈ cell i := ⟨le_rfl,r_anti (Nat.le_succ i)⟩
  have hb : r i ∈ cell i := ⟨r_anti (Nat.le_succ i),le_rfl⟩
  obtain ⟨x,hx,he⟩ := (show IsPreconnected (cell i) from isPreconnected_Icc).intermediate_value₂
    hb ha hc.continuousOn continuous_id.continuousOn (hm hb).2 (hm ha).1
  change decode w i x = x at he
  have hp := hi x hx
  rw [he] at hp
  have h0 := ((r_pos _).trans_le hx.1).ne'
  exact ⟨x,⟨cell_sub _ hx,hp,h0⟩,inside hn h0 hp hx,he⟩

theorem unique_solution (hn : 0 < n) (w : Word n) {x y : ℝ}
    (hx : decode w (index w 0) x = x) (hy : decode w (index w 0) y = y) : x = y := by
  have hd := (inverse w (index w 0)).2.2.2 x y
  rw [hx,hy] at hd
  by_contra h
  have hlt : r n < 1 := (r_strict hn).trans_eq r_zero
  exact hd.not_gt (mul_lt_of_lt_one_left (dist_pos.mpr h) hlt)

theorem realization (hn : 0 < n) (x : ℝ) (hx : x ∈ positive n) :
    ∃ w ∈ valid n, decode w (index w 0) x = x := by
  obtain ⟨hm,hp,h0⟩ := hx
  obtain ⟨i,hi⟩ := cover (lt_of_le_of_ne hm.1 h0.symm) hm.2
  have hl := inside hn h0 hp hi
  obtain ⟨w,hw⟩ := lift (n:=n) i x hm (by rw [hp]; exact hl)
  rw [hp] at hw
  have hb := inner w i hl
  rw [hw] at hb
  have he := uniq_cell hb hl
  have hv : w ∈ valid n := by
    by_contra h
    rw [index_grows w h] at he
    omega
  exact ⟨w,hv,by rw [index_same w hv 0 i,he,hw]⟩

theorem count_valid (n : ℕ) : (valid n).ncard = 4^n - 3^n := by
  let shift := fun w : Fin n → Fin 3 => fun i => (w i).succ
  have inj : Injective shift := by
    intro w v h
    exact funext fun i => Fin.succ_injective _ (congrFun h i)
  have he : (valid n)ᶜ = shift '' univ := by
    ext w
    constructor
    · intro hw
      have h : ∀ i, w i ≠ 0 := fun i hi => hw ⟨i,hi⟩
      exact ⟨fun i => (w i).pred (h i),mem_univ _,funext fun i => Fin.succ_pred (w i) _⟩
    · rintro ⟨v,_,rfl⟩ ⟨i,hi⟩
      exact Fin.succ_ne_zero (v i) hi
  have h := ncard_add_ncard_compl (valid n)
  rw [he,ncard_image_of_injective _ inj,ncard_univ,Nat.card_eq_fintype_card,
    Nat.card_eq_fintype_card] at h
  simp only [Word,Fintype.card_fun,Fintype.card_fin] at h
  omega

theorem count_positive (hn : 0 < n) : (positive n).ncard = 4^n - 3^n := by
  choose x hx hv using solution hn
  rw [← count_valid]
  symm
  refine ncard_congr x hx ?_ ?_
  · intro w v hw hh he
    obtain ⟨hw1,hw2⟩ := hv w hw
    obtain ⟨hv1,hv2⟩ := hv v hh
    rw [he] at hw1 hw2
    have e := uniq_cell hw1 hv1
    rw [e] at hw2
    exact unique_word _ hv1 (hw2.trans hv2.symm)
  · intro y hy
    obtain ⟨w,hw,he⟩ := realization hn y hy
    exact ⟨w,hw,unique_solution hn w (hv w hw).2 he⟩

theorem scalar_count (hn : 0 < n) :
    {x ∈ I | T^[n] x = x}.ncard = 4^n - 3^n + 1 := by
  have he : {x ∈ I | T^[n] x = x} = insert 0 (positive n) := by
    ext x
    by_cases h : x = 0
    · subst x
      simp [I,iterate_fixed origin]
    · simp [positive,h]
      exact fun ha _ => ha
  have h0 : 0 ∉ positive n := fun h => h.2.2 rfl
  have hp : (positive n).Finite := by
    apply finite_of_ncard_ne_zero
    rw [count_positive hn]
    exact (Nat.sub_pos_of_lt (Nat.pow_lt_pow_left (by decide : 3 < 4) hn.ne')).ne'
  rw [he,ncard_insert_of_notMem h0 hp,count_positive hn]

end Cycles

theorem Code.periodic_count (b : Code) (hb : b 0 = false) {n : ℕ} (hn : 0 < n) :
    {p ∈ b.K | b.map^[n] p = p}.ncard = 4^n - 3^n + 1 := by
  obtain _|k := n
  · exact False.elim (Nat.lt_irrefl _ hn)
  have h := b.fixed_bijection hb k
  rw [← ncard_image_of_injOn h.injOn,h.image_eq,Cycles.scalar_count hn]

theorem Code.global_count (b : Code) (hb : b 0 = false) {n : ℕ} (hn : 0 < n) :
    {p | b.map^[n] p = p}.ncard = 4^n - 3^n + 1 := by
  have he : {p | b.map^[n] p = p} = {p ∈ b.K | b.map^[n] p = p} := by
    refine Subset.antisymm ?_ fun _ h => h.2
    intro p hp
    change b.map^[n] p = p at hp
    refine ⟨?_,hp⟩
    by_contra h
    have hd := (b.compact.isClosed.notMem_iff_infDist_pos b.nonempty).mp h
    have hx := b.exponential hb p n
    rw [hp] at hx
    have hl : (1/4:ℝ)^n < 1 := pow_lt_one₀ (by norm_num) (by norm_num) hn.ne'
    exact hx.not_gt (mul_lt_of_lt_one_left hd hl)
  rw [he,b.periodic_count hb hn]

end Comb
