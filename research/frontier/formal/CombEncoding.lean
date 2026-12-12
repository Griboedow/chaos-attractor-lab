import CombCodes
import CombGeometry

/-! Encode a prescribed string of junction orders, using one or two
tiles per junction. Every down tile immediately follows an up tile. -/

open Set Function Metric Filter Topology
noncomputable section
namespace Comb.Tree

variable (b : Code)

def slot : ℕ → ℕ
  | 0 => 0
  | n+1 => slot n + if b n then 2 else 1

open Classical in
def tiles (i : ℕ) := if i ∈ range (slot b) then false else true

def A := Code.K (tiles b)
def baseX (n : ℕ) := r (slot b n + 1)
def lower (n : ℕ) := if b n then -r (slot b n + 1 + 1) else 0
def joint (n : ℕ) : Plane := (baseX b n,0)

theorem slot_mono : StrictMono (slot b) := by
  apply strictMono_nat_of_lt_succ
  intro n
  rw [slot]
  split <;> omega

theorem at_slot (n : ℕ) : tiles b (slot b n) = false :=
  if_pos (show slot b n ∈ range (slot b) from ⟨n,rfl⟩)

theorem first_tile : tiles b 0 = false := at_slot b 0

theorem next_tile (n : ℕ) : tiles b (slot b n+1) = b n := by
  cases h : b n with
  | false =>
    have he : slot b (n+1) = slot b n+1 := by rw [slot,if_neg (by simp [h])]
    rw [← he,at_slot]
  | true =>
    unfold tiles
    apply if_neg
    rintro ⟨i,hi⟩
    have hl : n < i := (slot_mono b).lt_iff_lt.mp (by omega)
    have hh := (slot_mono b).monotone (show n+1 ≤ i from hl)
    rw [slot,if_pos h] at hh
    omega

theorem missing {i : ℕ} (h : tiles b i = true) :
    ∃ n, slot b n + 1 = i ∧ b n = true := by
  have hx : ∃ n, i < slot b n :=
    ⟨i+1,lt_of_lt_of_le (Nat.lt_succ_self i) ((slot_mono b).id_le _)⟩
  have hlo := Nat.find_spec hx
  have hh : Nat.find hx ≠ 0 := by
    intro he
    rw [he,slot] at hlo
    omega
  obtain ⟨j,hj⟩ := Nat.exists_eq_succ_of_ne_zero hh
  have hhi := Nat.find_min hx (show j < Nat.find hx by omega)
  have ne : slot b j ≠ i := fun e => by rw [← e,at_slot] at h; contradiction
  rw [hj,slot] at hlo
  split at hlo
  · rename_i he
    exact ⟨j,by omega,he⟩
  · omega

theorem slots (c : Code) (m : ℕ) (h : ∀ i < m, b i = c i) :
    ∀ n ≤ m, slot b n = slot c n := by
  intro n hn
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [slot,slot,ih (by omega),h n (by omega)]

theorem shared_tiles (c : Code) (m : ℕ) (h : ∀ i < m, b i = c i) :
    ∀ i < slot b m+1, tiles b i = tiles c i := by
  classical
  intro i hi
  have he := slots b c m h
  have hr : i ∈ range (slot b) ↔ i ∈ range (slot c) := by
    constructor
    · rintro ⟨n,rfl⟩
      exact ⟨n,(he n ((slot_mono b).le_iff_le.mp (Nat.le_of_lt_succ hi))).symm⟩
    · rintro ⟨n,rfl⟩
      rw [he m le_rfl] at hi
      exact ⟨n,he n ((slot_mono c).le_iff_le.mp (Nat.le_of_lt_succ hi))⟩
  unfold tiles
  exact if_congr hr rfl rfl

theorem common_prefix (c : Code) (m : ℕ) (h : ∀ i < m, b i = c i) :
    ∀ i < m+1, tiles b i = tiles c i := by
  intro i hi
  exact shared_tiles b c m h i (by have : m ≤ slot b m := (slot_mono b).id_le m; omega)

theorem base_teeth (n : ℕ) : baseX b n ∈ teeth := tooth_mem _
theorem base_mem (n : ℕ) : baseX b n ∈ I := ⟨(r_pos _).le,r_le _⟩
theorem base_pos (n : ℕ) : 0 < baseX b n := r_pos _
theorem base_lt (n : ℕ) : baseX b n < 1 := by linarith [(tooth_bounds' (base_teeth b n)).2]
theorem base_anti : StrictAnti (baseX b) :=
  fun _ _ h => r_strict (Nat.succ_lt_succ (slot_mono b h))
theorem joint_inj : Injective (joint b) :=
  fun _ _ h => (base_anti b).injective (congrArg Prod.fst h)

theorem low (n : ℕ) : lower b n ≤ 0 := by
  unfold lower
  split
  · exact neg_nonpos.mpr (r_pos _).le
  · exact le_rfl

theorem mem {p : Plane} : p ∈ A b ↔ (p.1 ∈ I ∧ p.2 = 0) ∨
    ∃ n : ℕ, p.1 = baseX b n ∧ p.2 ∈ Icc (lower b n) (baseX b n) := by
  rw [A,Code.image]
  constructor
  · rintro (h|⟨i,h|h⟩)
    · exact Or.inl h
    · obtain ⟨h0,hx,hy,hy'⟩ := h
      have hh : i ∈ range (slot b) := by
        by_contra ht
        rw [tiles,if_neg ht] at h0
        contradiction
      obtain ⟨n,rfl⟩ := hh
      exact Or.inr ⟨n,hx,(low b n).trans hy,hy'⟩
    · obtain ⟨h0,hx,hy,hy'⟩ := h
      obtain ⟨n,rfl,hn⟩ := missing b h0
      exact Or.inr ⟨n,hx,by rw [lower,if_pos hn]; exact hy,hy'.trans (base_pos b n).le⟩
  · rintro (h|⟨n,hx,hy,hy'⟩)
    · exact Or.inl h
    · right
      rcases le_or_gt 0 p.2 with hh|hh
      · exact ⟨slot b n,Or.inl ⟨at_slot b n,hx,hh,hy'⟩⟩
      · rw [lower] at hy
        split at hy
        · rename_i he
          exact ⟨slot b n+1,Or.inr ⟨(next_tile b n).trans he,hx,hy,hh.le⟩⟩
        · exact False.elim (hh.not_ge hy)

theorem spine {x : ℝ} (hx : x ∈ I) : (x,0) ∈ A b := (mem b).mpr (Or.inl ⟨hx,rfl⟩)
theorem joint_mem (n : ℕ) : joint b n ∈ A b := spine b (base_mem b n)

theorem x_mem {p : Plane} (hp : p ∈ A b) : p.1 ∈ I := by
  rcases (mem b).mp hp with h|⟨n,hx,_⟩
  · exact h.1
  · rw [hx]; exact base_mem _ _

theorem fiber (n : ℕ) {p : Plane} (hx : p.1 = baseX b n) :
    p ∈ A b ↔ p.2 ∈ Icc (lower b n) (baseX b n) := by
  rw [mem]
  constructor
  · rintro (h|⟨i,he,hi⟩)
    · rw [h.2]; exact ⟨low _ _,(base_pos _ _).le⟩
    · rw [(base_anti b).injective (hx.symm.trans he)]
      exact hi
  · exact fun h => Or.inr ⟨n,hx,h⟩

theorem vertical {p q : Plane} (hp : p ∈ A b) (hq : q ∈ A b) (he : p.1 = q.1) :
    {p.1} ×ˢ uIcc p.2 q.2 ⊆ A b := by
  intro z hz
  have hx : z.1 = p.1 := hz.1
  by_cases h : ∃ n, p.1 = baseX b n
  · obtain ⟨n,hn⟩ := h
    exact (fiber b n (hx.trans hn)).mpr (uIcc_subset_Icc ((fiber b n hn).mp hp)
      ((fiber b n (he.symm.trans hn)).mp hq) hz.2)
  · have h1 := ((mem b).mp hp).resolve_right (fun ⟨n,hn,_⟩ => h ⟨n,hn⟩)
    have h2 := ((mem b).mp hq).resolve_right (fun ⟨n,hn,_⟩ => h ⟨n,he.trans hn⟩)
    refine (mem b).mpr (Or.inl ⟨hx.symm ▸ h1.1,?_⟩)
    have := hz.2
    simpa [h1.2,h2.2] using this

end Comb.Tree
