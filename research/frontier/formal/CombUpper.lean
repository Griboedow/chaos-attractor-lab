import CombDynamics
import Mathlib.Dynamics.TopologicalEntropy.NetEntropy
import Mathlib.Dynamics.TopologicalEntropy.Semiconj

/-!
Despite having infinitely many laps, the scalar map has at most four
preimages per point, including all dyadic endpoints. Pulling back a finite
set of cuts gives a cover with at most C(ε)·4ⁿ orbit segments.
-/

open Set Function Metric Filter Topology Dynamics ExpGrowth
open scoped ENNReal Uniformity
noncomputable section
namespace Comb

theorem T_mem (x : ℝ) : T x ∈ I := S_onto.le ⟨_,path_mem x,rfl⟩
theorem T_stays : MapsTo T I I := fun x _ => T_mem x

theorem inverse_cases {i : ℕ} {x : ℝ} (hx : x ∈ cell (i+1)) :
    T x ∈ cell i ∧ (x = leg₁ (r (i+1)) (T x) ∨ x = leg₂ (r (i+1)) (T x) ∨
      x = leg₃ (r (i+1)) (T x)) := by
  let a := r (i+1)
  have h0 : 0 < a := r_pos _
  have h1 : a/2 ≤ x := by unfold a; rw [← r_succ]; exact hx.1
  have h2 : x ≤ a := hx.2
  have mem (s : ℝ) (hs : a ≤ s) (hs' : s ≤ 2*a) : s ∈ cell i := by
    exact ⟨hs, by unfold a at hs'; rw [r_succ] at hs'; linarith⟩
  rw [T,path_cell hx,piece]
  change S (excursion a x) ∈ cell i ∧ (x = leg₁ a _ ∨ x = leg₂ a _ ∨ x = leg₃ a _)
  rcases le_total x (2*a/3) with u|u
  · rw [up h1 u]
    simp only [S,leg₁]
    exact ⟨mem _ (by linarith) (by linarith),Or.inl (by ring)⟩
  rcases le_total x (5*a/6) with v|v
  · rw [down u v]
    simp only [S,leg₂]
    exact ⟨mem _ (by linarith) (by linarith),Or.inr (Or.inl (by ring))⟩
  · rw [right v h2]
    simp only [S,leg₃]
    exact ⟨mem _ (by linarith) (by linarith),Or.inr (Or.inr (by ring))⟩

/-- At the shared endpoint of two cells the missing inverse leg is
replaced by the turn of the adjacent tooth. -/
theorem four_preimages (y : ℝ) : ∃ E : Finset ℝ, E.card ≤ 4 ∧
    ∀ x ∈ I, T x = y → x ∈ E := by
  classical
  by_cases hy : 0 < y ∧ y ≤ 1
  · obtain ⟨i,hl,hr⟩ := exists_nat_pow_near_of_lt_one hy.1 hy.2
      (by norm_num : (0:ℝ) < 1/2) (by norm_num)
    change r (i+1) < y at hl
    change y ≤ r i at hr
    let a := r (i+1)
    let extra := if y = r i then 5*y/6 else leg₂ a y
    let L : Finset ℝ := {leg₃ a y}
    let M := insert extra L
    let B := insert (leg₁ a y) M
    refine ⟨insert (reset y) B,?_,?_⟩
    · have hL : L.card = 1 := Finset.card_singleton _
      have hM : M.card ≤ L.card+1 := Finset.card_insert_le _ _
      have hB : B.card ≤ M.card+1 := Finset.card_insert_le _ _
      exact (Finset.card_insert_le _ _).trans (by omega)
    · intro x hx he
      simp only [B,M,L,Finset.mem_insert,Finset.mem_singleton]
      have h0 : 0 < x := by
        rcases hx.1.eq_or_lt with h|h
        · rw [← h,T,path_nonpos le_rfl] at he
          have h' : (0:ℝ) = y := by simpa [S] using he
          exact False.elim (hy.1.ne h')
        · exact h
      obtain ⟨j,hj⟩ := cover h0 hx.2
      cases j with
      | zero =>
        rw [← he,T,path_top hj]
        exact Or.inl (by simp [reset,S]; ring)
      | succ j =>
        obtain ⟨hm,hd⟩ := inverse_cases hj
        rw [he] at hm hd
        have hji : j ≤ i := by
          by_contra! h
          exact hl.not_ge (hm.2.trans (r_anti h))
        rcases hji.eq_or_lt with h|h
        · subst j
          refine Or.inr ?_
          rcases hd with h|h|h
          · exact Or.inl h
          · by_cases e : y = r i
            · have e' : y = 2*a := by unfold a; rw [r_succ]; linarith
              left
              rw [h]
              change leg₂ a y = leg₁ a y
              unfold leg₂ leg₁
              linarith
            · exact Or.inr (Or.inl (by rw [show extra = leg₂ a y from if_neg e]; exact h))
          · exact Or.inr (Or.inr h)
        · have e : y = r i := le_antisymm hr ((r_anti h).trans hm.1)
          have ej : y = r (j+1) := le_antisymm (hr.trans (r_anti h)) hm.1
          have e' : y = 2*a := by unfold a; rw [r_succ]; linarith
          rw [show extra = 5*y/6 from if_pos e]
          simp only [leg₁,leg₂,leg₃] at hd ⊢
          right; right
          rcases hd with d|d|d
          · exact Or.inr (by linarith)
          · exact Or.inl (by linarith)
          · exact Or.inl (by linarith)
  · refine ⟨{0,1},(Finset.card_insert_le _ _).trans (by simp),?_⟩
    intro x hx he
    have h : y ∈ I := he ▸ T_mem x
    have hz : y = 0 := le_antisymm (not_lt.mp (fun h0 => hy ⟨h0,h.2⟩)) h.1
    rw [hz] at he
    rcases hx.1.eq_or_lt with h|h
    · simp [← h]
    obtain ⟨i,hi⟩ := cover h hx.2
    cases i with
    | zero =>
      rw [T,path_top hi] at he
      simp only [S] at he
      simp [show x = 1 by linarith]
    | succ i =>
      have hh := (inverse_cases hi).1.1
      linarith [r_pos (i+1)]

theorem cuts (C : Finset ℝ) (n : ℕ) :
    ∃ E : Finset ℝ, 0 ∈ E ∧ E.card + (C.card+1) ≤ (C.card+2)*4^n ∧
      ∀ x ∈ I, ∀ k < n, T^[k] x ∈ C → x ∈ E := by
  classical
  induction n with
  | zero =>
    exact ⟨{0},by simp,by simp; omega,fun _ _ _ hk => False.elim (Nat.not_lt_zero _ hk)⟩
  | succ n ih =>
    obtain ⟨E,_,he,h⟩ := ih
    choose b hb hpre using four_preimages
    let B := E.biUnion b
    have hB : B.card ≤ E.card*4 := by
      exact Finset.card_biUnion_le.trans
        ((Finset.sum_le_card_nsmul E (fun y => (b y).card) 4 (fun y _ => hb y)).trans_eq (by simp))
    let S := insert (0:ℝ) C
    have hs : S.card ≤ C.card+1 := Finset.card_insert_le _ _
    refine ⟨S ∪ B,by simp [S],?_,?_⟩
    · have := Finset.card_union_le S B
      rw [pow_succ,← mul_assoc]
      omega
    · intro x hx k hk hc
      cases k with
      | zero => exact Finset.mem_union.mpr (Or.inl (Finset.mem_insert_of_mem hc))
      | succ k =>
        rw [iterate_succ_apply] at hc
        have hy := h _ (T_mem x) k (by omega) hc
        exact Finset.mem_union.mpr (Or.inr (Finset.mem_biUnion.mpr
          ⟨_,hy,hpre _ x hx rfl⟩))

theorem mesh {ε : ℝ} (hε : 0 < ε) : ∃ C : Finset ℝ,
    ∀ x ∈ I, ∀ y ∈ I, ε ≤ dist x y → ∃ z ∈ C, (x < z ∧ z < y) ∨ (y < z ∧ z < x) := by
  obtain ⟨A,_,ha,h⟩ := (show IsCompact I from isCompact_Icc).finite_cover_balls (half_pos hε)
  refine ⟨ha.toFinset,?_⟩
  rintro x ⟨hx,hx'⟩ y ⟨hy,hy'⟩ hd
  obtain ⟨z,hz⟩ := mem_iUnion.mp (h
    (show (x+y)/2 ∈ I from ⟨by linarith,by linarith⟩))
  obtain ⟨hza,hzb⟩ := mem_iUnion.mp hz
  refine ⟨z,ha.mem_toFinset.mpr hza,?_⟩
  rw [mem_ball,Real.dist_eq,abs_lt] at hzb
  rw [Real.dist_eq,le_abs] at hd
  rcases hd with h|h
  · right; constructor <;> linarith [hzb.1,hzb.2]
  · left; constructor <;> linarith [hzb.1,hzb.2]

theorem covers {ε : ℝ} (hε : 0 < ε) :
    ∃ M : ℕ, ∀ n : ℕ, ∃ E : Finset ℝ, E.card ≤ M * 4^n ∧
      IsDynCoverOf T I {p | dist p.1 p.2 < ε} n E := by
  obtain ⟨C,hC⟩ := mesh hε
  refine ⟨C.card+2,fun n => ?_⟩
  obtain ⟨E,h0,he,h⟩ := cuts C n
  refine ⟨E,by omega,?_⟩
  intro x hx
  let A := E.filter (· ≤ x)
  have ha : A.Nonempty := ⟨0,Finset.mem_filter.mpr ⟨h0,hx.1⟩⟩
  let y := A.max' ha
  obtain ⟨hy,hy'⟩ := Finset.mem_filter.mp (A.max'_mem ha)
  have h1 : 0 ≤ y := Finset.le_max' A 0 (Finset.mem_filter.mpr ⟨h0,hx.1⟩)
  have h2 : y ∈ I := ⟨h1,hy'.trans hx.2⟩
  refine mem_iUnion.mpr ⟨y,mem_iUnion.mpr ⟨hy,mem_ball_dynEntourage.mpr ?_⟩⟩
  intro k hk
  change dist (T^[k] y) (T^[k] x) < ε
  by_contra! hfar
  obtain ⟨z,hz,hm⟩ := hC _ (T_stays.iterate k h2) _ (T_stays.iterate k hx) hfar
  have he : z ∈ T^[k] '' Icc y x := by
    rcases hm with h|h
    · exact intermediate_value_Icc hy' (T_cont.iterate k).continuousOn ⟨h.1.le,h.2.le⟩
    · exact intermediate_value_Icc' hy' (T_cont.iterate k).continuousOn ⟨h.1.le,h.2.le⟩
  obtain ⟨w,⟨hw,hw'⟩,rfl⟩ := he
  have hwI : w ∈ I := ⟨h1.trans hw,hw'.trans hx.2⟩
  have hwy : w ≤ y := Finset.le_max' A w (Finset.mem_filter.mpr ⟨h w hwI k hk hz,hw'⟩)
  rw [show w = y from le_antisymm hwy hw] at hm
  exact hm.elim (fun h => (lt_irrefl _) h.1) (fun h => (lt_irrefl _) h.2)

theorem upper : coverEntropy T I ≤ ENNReal.log 4 := by
  rw [coverEntropy_eq_iSup_basis Metric.uniformity_basis_dist]
  refine iSup_le fun ε => iSup_le fun hε => ?_
  obtain ⟨M,hm⟩ := covers hε
  rw [← expGrowthSup_pow]
  apply expGrowthSup_le_of_eventually_le (ENNReal.natCast_ne_top M)
  apply Eventually.of_forall
  intro n
  obtain ⟨E,he,hc⟩ := hm n
  have h := ENat.toENNReal_mono (hc.coverMincard_le_card.trans (Nat.cast_le.mpr he))
  rw [ENat.toENNReal_coe,Nat.cast_mul,Nat.cast_pow,Nat.cast_ofNat] at h
  exact h

end Comb
