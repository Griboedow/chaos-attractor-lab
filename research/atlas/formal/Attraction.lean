import Mathlib.Analysis.SpecificLimits.Basic
import Mathlib.Topology.MetricSpace.Basic
import Mathlib.Tactic.NormNum

/-!
A strict compact block gives an attracting core. For a surjective base
factor with uniformly contracting fibers, the core shadows every orbit
in the block with an explicit exponential bound.
-/

open Set Function Filter Topology

namespace Chaos

/-- All continuity assumptions are local to the trapping block. -/
structure Trap (X : Type*) [TopologicalSpace X] where
  f : X → X
  block : Set X
  nonempty : block.Nonempty
  compact : IsCompact block
  continuous : ContinuousOn f block
  inward : MapsTo f block (interior block)

namespace Trap

variable {X : Type*} [TopologicalSpace X] (T : Trap X)

def stage (n : ℕ) : Set X := T.f^[n] '' T.block

def core : Set X := ⋂ n, T.stage n

@[simp] theorem stage_zero : T.stage 0 = T.block := by
  simp [stage]

theorem stage_succ (n : ℕ) : T.stage (n + 1) = T.f '' T.stage n := by
  rw [stage, stage, image_image]
  exact congrArg (fun g : X → X => g '' T.block) (funext (iterate_succ_apply' T.f n))

theorem nested (n : ℕ) : T.stage (n + 1) ⊆ T.stage n := by
  rintro _ ⟨x, hx, rfl⟩
  exact ⟨T.f x, interior_subset (T.inward hx), rfl⟩

theorem antitone : Antitone T.stage := antitone_nat_of_succ_le T.nested

theorem stage_subset (n : ℕ) : T.stage n ⊆ T.block := by
  simpa only [stage_zero] using T.antitone (Nat.zero_le n)

theorem core_subset : T.core ⊆ T.block :=
  (iInter_subset T.stage 0).trans (T.stage_subset 0)

theorem core_inside : T.core ⊆ interior T.block := by
  have h : T.core ⊆ T.stage (0 + 1) := iInter_subset T.stage _
  rw [stage_succ, stage_zero] at h
  exact h.trans T.inward.image_subset

theorem stage_compact (n : ℕ) : IsCompact (T.stage n) := by
  induction n with
  | zero => rw [stage_zero]; exact T.compact
  | succ n ih =>
    rw [stage_succ]
    exact ih.image_of_continuousOn (T.continuous.mono (T.stage_subset n))

theorem maximal {S : Set X} (h : S ⊆ T.block) (hf : S ⊆ T.f '' S) :
    S ⊆ T.core := by
  apply subset_iInter
  intro n
  induction n with
  | zero => rw [stage_zero]; exact h
  | succ n ih => rw [stage_succ]; exact hf.trans (image_mono ih)

variable [T2Space X]

theorem core_nonempty : T.core.Nonempty :=
  IsCompact.nonempty_iInter_of_sequence_nonempty_isCompact_isClosed T.stage
    T.nested (fun n => T.nonempty.image (T.f^[n])) (T.stage_compact 0)
    (fun n => (T.stage_compact n).isClosed)

theorem core_compact : IsCompact T.core :=
  T.compact.of_isClosed_subset (isClosed_iInter fun n => (T.stage_compact n).isClosed)
    T.core_subset

/-- A fixed value reached in every finite stage has a preimage in the core.
The preimages at different stages need not agree. -/
theorem lift {Y : Type*} [TopologicalSpace Y] [T1Space Y] {p : X → Y}
    (hp : ContinuousOn p T.block) (b : Y) (hb : ∀ n, b ∈ p '' T.stage n) :
    b ∈ p '' T.core := by
  let s := fun n => T.stage n ∩ p ⁻¹' {b}
  have closed (n) : IsClosed (s n) :=
    (hp.mono (T.stage_subset n)).preimage_isClosed_of_isClosed
      (T.stage_compact n).isClosed isClosed_singleton
  have ne (n) : (s n).Nonempty := by
    obtain ⟨x, hx, he⟩ := hb n
    exact ⟨x, hx, he⟩
  obtain ⟨x, hx⟩ := IsCompact.nonempty_iInter_of_sequence_nonempty_isCompact_isClosed s
    (fun n => inter_subset_inter_left _ (T.nested n)) ne
    ((T.stage_compact 0).of_isClosed_subset (closed 0) inter_subset_left) closed
  exact ⟨x, mem_iInter.mpr fun n => (mem_iInter.mp hx n).1, (mem_iInter.mp hx 0).2⟩

theorem invariant : T.f '' T.core = T.core := by
  apply Subset.antisymm
  · rintro _ ⟨x, hx, rfl⟩
    refine mem_iInter.mpr fun n => T.nested n ?_
    rw [stage_succ]
    exact ⟨x, mem_iInter.mp hx n, rfl⟩
  · intro y hy
    apply T.lift T.continuous y
    intro n
    rw [← stage_succ]
    exact mem_iInter.mp hy (n + 1)

/-- The same entry time works for all initial points in the block. -/
theorem uniform (U : Set X) (ho : IsOpen U) (hu : T.core ⊆ U) :
    ∃ N : ℕ, ∀ n ≥ N, MapsTo (T.f^[n]) T.block U := by
  have hempty : (T.block ∩ Uᶜ) ∩ (⋂ n, T.stage n) = ∅ :=
    eq_empty_of_forall_notMem fun _ h => h.1.2 (hu h.2)
  obtain ⟨N, hN⟩ := (T.compact.inter_right ho.isClosed_compl).elim_directed_family_closed
    T.stage (fun n => (T.stage_compact n).isClosed) hempty T.antitone.directed_ge
  refine ⟨N, fun n hn x hx => ?_⟩
  have hi : T.f^[n] x ∈ T.stage N := T.antitone hn ⟨x, hx, rfl⟩
  by_contra hout
  exact (notMem_empty _) (hN ▸ show T.f^[n] x ∈ (T.block ∩ Uᶜ) ∩ T.stage N from
    ⟨⟨T.stage_subset N hi, hout⟩, hi⟩)

theorem attractor :
    T.core.Nonempty ∧ IsCompact T.core ∧ T.core ⊆ interior T.block ∧
    T.f '' T.core = T.core ∧
    ∀ U, IsOpen U → T.core ⊆ U → ∃ N : ℕ, ∀ n ≥ N, MapsTo (T.f^[n]) T.block U :=
  ⟨T.core_nonempty, T.core_compact, T.core_inside, T.invariant, T.uniform⟩

end Trap

/-- The factor need not be invertible. No separation of branches is required. -/
structure Skew (X B : Type*) [MetricSpace X] [TopologicalSpace B] extends Trap X where
  proj : X → B
  base : B → B
  proj_cont : ContinuousOn proj block
  covers : ∀ b, b ∈ proj '' block
  onto : Surjective base
  factor : ∀ x ∈ block, proj (f x) = base (proj x)
  q : ℝ
  D : ℝ
  nonneg : 0 ≤ q
  rate : q < 1
  diameter : ∀ x ∈ block, ∀ y ∈ block, proj x = proj y → dist x y ≤ D
  contract : ∀ x ∈ block, ∀ y ∈ block, proj x = proj y → dist (f x) (f y) ≤ q * dist x y

namespace Skew

variable {X B : Type*} [MetricSpace X] [TopologicalSpace B] (S : Skew X B)

theorem stays : MapsTo S.f S.block S.block := fun _ h => interior_subset (S.inward h)

theorem stays_core : MapsTo S.f S.core S.core := image_subset_iff.mp S.invariant.le

theorem iterate_factor (n : ℕ) {x : X} (hx : x ∈ S.block) :
    S.proj (S.f^[n] x) = S.base^[n] (S.proj x) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [iterate_succ_apply', iterate_succ_apply', S.factor _ (S.stays.iterate n hx), ih]

theorem fiber_bound (n : ℕ) {x y : X} (hx : x ∈ S.block) (hy : y ∈ S.block)
    (he : S.proj x = S.proj y) :
    dist (S.f^[n] x) (S.f^[n] y) ≤ S.q ^ n * dist x y := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [iterate_succ_apply', iterate_succ_apply', pow_succ', mul_assoc]
    have h : S.proj (S.f^[n] x) = S.proj (S.f^[n] y) := by
      rw [S.iterate_factor n hx, S.iterate_factor n hy, he]
    exact (S.contract _ (S.stays.iterate n hx) _ (S.stays.iterate n hy) h).trans
      (mul_le_mul_of_nonneg_left ih S.nonneg)

theorem estimate (n : ℕ) {x y : X} (hx : x ∈ S.block) (hy : y ∈ S.block)
    (he : S.proj x = S.proj y) :
    dist (S.f^[n] x) (S.f^[n] y) ≤ S.q ^ n * S.D :=
  (S.fiber_bound n hx hy he).trans
    (mul_le_mul_of_nonneg_left (S.diameter _ hx _ hy he) (pow_nonneg S.nonneg n))

theorem decay : Tendsto (fun n : ℕ => S.q ^ n * S.D) atTop (𝓝 0) := by
  simpa only [zero_mul] using
    (tendsto_pow_atTop_nhds_zero_of_lt_one S.nonneg S.rate).mul_const S.D

variable [T2Space B]

theorem covers_core (b : B) : b ∈ S.proj '' S.core := by
  apply S.toTrap.lift S.proj_cont
  intro n
  obtain ⟨c, rfl⟩ := S.onto.iterate n b
  obtain ⟨x, hx, rfl⟩ := S.covers c
  exact ⟨S.f^[n] x, ⟨x, hx, rfl⟩, S.iterate_factor n hx⟩

/-- The *same* shadowing initial point works at every time. -/
theorem exponential {x : X} (hx : x ∈ S.block) :
    ∃ y ∈ S.core, S.proj y = S.proj x ∧ ∀ n : ℕ, S.f^[n] y ∈ S.core ∧
      dist (S.f^[n] x) (S.f^[n] y) ≤ S.q ^ n * S.D := by
  obtain ⟨y, hy, he⟩ := S.covers_core (S.proj x)
  exact ⟨y, hy, he, fun n =>
    ⟨S.stays_core.iterate n hy, S.estimate n hx (S.core_subset hy) he.symm⟩⟩

/-- A periodic base point lifts uniquely. Minimize displacement on its compact
core fiber. A positive minimum would strictly decrease under one return. -/
theorem periodic_lift {p : ℕ} (hp : 0 < p) {b : B} (hb : S.base^[p] b = b) :
    ∃! x, x ∈ S.core ∧ S.proj x = b ∧ S.f^[p] x = x := by
  let s := S.core ∩ S.proj ⁻¹' {b}
  have sub : s ⊆ S.block := inter_subset_left.trans S.core_subset
  have hc : IsCompact s := S.core_compact.of_isClosed_subset
    ((S.proj_cont.mono S.core_subset).preimage_isClosed_of_isClosed
      S.core_compact.isClosed isClosed_singleton) inter_subset_left
  obtain ⟨z, hz, he⟩ := S.covers_core b
  have hm : MapsTo (S.f^[p]) s s := by
    intro x hx
    refine ⟨S.stays_core.iterate p hx.1, ?_⟩
    change S.proj (S.f^[p] x) = b
    rw [S.iterate_factor p (sub hx), show S.proj x = b from hx.2, hb]
  have cont : ContinuousOn (fun x => dist (S.f^[p] x) x) s :=
    continuous_dist.comp_continuousOn
      (((S.continuous.iterate S.stays p).mono sub).prodMk continuousOn_id)
  obtain ⟨x, hx, hmin⟩ := hc.exists_isMinOn ⟨z, hz, he⟩ cont
  have strict {u v : X} (hu : u ∈ s) (hv : v ∈ s) (hne : u ≠ v) :
      dist (S.f^[p] u) (S.f^[p] v) < dist u v :=
    (S.fiber_bound p (sub hu) (sub hv)
      ((show S.proj u = b from hu.2).trans (show S.proj v = b from hv.2).symm)).trans_lt
      (mul_lt_of_lt_one_left (dist_pos.mpr hne) (pow_lt_one₀ S.nonneg S.rate hp.ne'))
  have fix : S.f^[p] x = x := by
    by_contra hne
    exact (strict (hm hx) hx hne).not_ge (hmin (hm hx))
  refine ⟨x, ⟨hx.1, hx.2, fix⟩, ?_⟩
  rintro y ⟨hy, hyb, fy⟩
  by_contra hne
  have worse := strict (show y ∈ s from ⟨hy, hyb⟩) hx hne
  rw [fy, fix] at worse
  exact (lt_irrefl _) worse

/-- For an open target meeting the core, some whole bundle of fibers over
an open set will land inside the target at a common time. -/
theorem launch {U : Set X} (ho : IsOpen U) (hu : (S.core ∩ U).Nonempty) :
    ∃ (V : Set B) (k : ℕ), IsOpen V ∧ V.Nonempty ∧
      ∀ x ∈ S.block, S.proj x ∈ V → S.f^[k] x ∈ U := by
  obtain ⟨y, hy, hyu⟩ := hu
  obtain ⟨ε, hε, hball⟩ := Metric.mem_nhds_iff.mp (ho.mem_nhds hyu)
  obtain ⟨k, hk⟩ := (S.decay.eventually (gt_mem_nhds hε)).exists
  have surj : SurjOn S.f S.core S.core := S.invariant.ge
  obtain ⟨z, hz, he⟩ := surj.iterate k hy
  let bad := S.block ∩ S.f^[k] ⁻¹' Uᶜ
  have hb : IsCompact bad :=
    S.compact.of_isClosed_subset ((S.continuous.iterate S.stays k).preimage_isClosed_of_isClosed
      S.compact.isClosed ho.isClosed_compl) inter_subset_left
  have hc : IsClosed (S.proj '' bad) :=
    (hb.image_of_continuousOn (S.proj_cont.mono inter_subset_left)).isClosed
  refine ⟨(S.proj '' bad)ᶜ, k, hc.isOpen_compl, ⟨S.proj z, ?_⟩, ?_⟩
  · rintro ⟨x, ⟨hx, hxout⟩, hxe⟩
    apply hxout
    apply hball
    rw [Metric.mem_ball, ← he]
    exact (S.estimate k hx (S.core_subset hz) hxe).trans_lt hk
  · intro x hx hV
    by_contra h
    exact hV ⟨x, ⟨hx, h⟩, rfl⟩

/-- Density of periodic points in the base lifts to the entire core. -/
theorem dense_periodic (hbase : ∀ V : Set B, IsOpen V → V.Nonempty →
    ∃ b ∈ V, ∃ p : ℕ, 0 < p ∧ S.base^[p] b = b)
    {U : Set X} (ho : IsOpen U) (hu : (S.core ∩ U).Nonempty) :
    ∃ x ∈ S.core ∩ U, ∃ p : ℕ, 0 < p ∧ S.f^[p] x = x := by
  obtain ⟨V, k, hV, hn, h⟩ := S.launch ho hu
  obtain ⟨b, hb, p, hp, he⟩ := hbase V hV hn
  obtain ⟨x, ⟨hx, hxb, hxp⟩, _⟩ := S.periodic_lift hp he
  refine ⟨S.f^[k] x, ⟨S.stays_core.iterate k hx, h x (S.core_subset hx) (hxb.symm ▸ hb)⟩,
    p, hp, ?_⟩
  rw [← iterate_add_apply, Nat.add_comm, iterate_add_apply, hxp]

/-- Topological mixing in the base lifts to topological mixing on the core. -/
theorem mixing (hbase : ∀ V W : Set B, IsOpen V → V.Nonempty → IsOpen W → W.Nonempty →
    ∃ N : ℕ, ∀ n ≥ N, ∃ b ∈ V, S.base^[n] b ∈ W)
    {U V : Set X} (ho : IsOpen U) (hu : (S.core ∩ U).Nonempty)
    (hp : IsOpen V) (hv : (S.core ∩ V).Nonempty) :
    ∃ N : ℕ, ∀ n ≥ N, ∃ x ∈ S.core ∩ U, S.f^[n] x ∈ S.core ∩ V := by
  obtain ⟨Y, k, hY, hnY, liftY⟩ := S.launch ho hu
  obtain ⟨Z, l, hZ, hnZ, liftZ⟩ := S.launch hp hv
  obtain ⟨M, hM⟩ := hbase Y Z hY hnY hZ hnZ
  refine ⟨M + l, fun n hn => ?_⟩
  obtain ⟨b, hb, hb'⟩ := hM (n + k - l) (by omega)
  obtain ⟨x, hx, hxb⟩ := S.covers_core b
  have hbk := S.core_subset hx
  refine ⟨S.f^[k] x, ⟨S.stays_core.iterate k hx, liftY x hbk (hxb.symm ▸ hb)⟩,
    S.stays_core.iterate n (S.stays_core.iterate k hx), ?_⟩
  rw [← iterate_add_apply, show n + k = l + (n + k - l) by omega, iterate_add_apply]
  apply liftZ _ (S.stays.iterate _ hbk)
  rw [S.iterate_factor _ hbk, hxb]
  exact hb'

/-- If the base orbit visits every open set arbitrarily late, so does the full
orbit for every open target meeting the core. -/
theorem recurrent_visits {x : X} (hx : x ∈ S.block)
    (hbase : ∀ V : Set B, IsOpen V → V.Nonempty → ∀ N : ℕ, ∃ n ≥ N,
      S.base^[n] (S.proj x) ∈ V)
    {U : Set X} (ho : IsOpen U) (hu : (S.core ∩ U).Nonempty)
    (N : ℕ) : ∃ n ≥ N, S.f^[n] x ∈ U := by
  obtain ⟨V, k, hopen, hv, lift⟩ := S.launch ho hu
  obtain ⟨n, hn, h⟩ := hbase V hopen hv N
  refine ⟨k+n, by omega, ?_⟩
  rw [iterate_add_apply]
  apply lift _ (S.stays.iterate _ hx)
  rw [S.iterate_factor n hx]
  exact h

/-- An invertible base leaves at most one point of the core in each fiber. -/
theorem graph (hinj : Injective S.base) : BijOn S.proj S.core univ := by
  refine ⟨mapsTo_univ _ _, ?_, fun b _ => S.covers_core b⟩
  intro x hx y hy he
  by_contra hne
  obtain ⟨n, hn⟩ := (S.decay.eventually (gt_mem_nhds (dist_pos.mpr hne))).exists
  have surj : SurjOn S.f S.core S.core := S.invariant.ge
  obtain ⟨u, hu, rfl⟩ := surj.iterate n hx
  obtain ⟨v, hv, rfl⟩ := surj.iterate n hy
  rw [S.iterate_factor n (S.core_subset hu), S.iterate_factor n (S.core_subset hv)] at he
  exact hn.not_ge (S.estimate n (S.core_subset hu) (S.core_subset hv) (hinj.iterate n he))

end Skew
end Chaos

/- Rational and integer hypotheses used in the three model-specific arguments.
The companion checker instantiates these predicates from the published registry. -/
namespace Premises

def solenoid (d p q b a u c l m : ℕ) (r w g : ℚ) : Prop :=
  let t : ℚ := 3 / d
  2 ≤ d ∧ p = 3 ∧ q = 2 ∧ 0 < b ∧ b < 100 ∧ 0 < l ∧
  Nat.gcd d m = 1 ∧ 0 < r ∧ r < 1 ∧
  ((100 + (b : ℚ)) / (100 * d)) ^ 3 < r ^ 2 ∧
  w = 1 - r - ((a + u + c : ℕ) : ℚ) / 100 ∧ 0 < w ∧
  g = 2 * (a / 100 * (t - t ^ 3 / 6) - r) ∧ 0 < g

def graph (t a b d h c p r e : ℤ) (q w excess ripple : ℚ) : Prop :=
  3 ≤ t ∧ 0 ≤ c ∧ c ≤ 10 ∧ 0 < p ∧ a * h ≠ b * d ∧
  0 < e ∧ e < 100 ∧ q = (r : ℚ) / 100 ∧ 0 < q ∧ q < 1 ∧
  w = (1 - q) / 20 ∧ 0 < w ∧
  excess = t * q - q * q - 1 ∧ 0 < excess ∧
  ripple = (e : ℚ) / 100 * (1 - q) ∧ 0 < ripple

def lace (m k u : ℕ) (digits : List (ℕ × ℕ × ℕ)) : Prop :=
  3 ≤ m ∧ 2 ≤ k ∧ digits.length = k ∧
  (digits.all fun xyz => xyz.1 < m && xyz.2.1 < m && xyz.2.2 < m) = true ∧
  0 < u ∧ u < 1000 ∧ k * 1000 ^ 4 < (m * u) ^ 4 ∧
  2 * u * m + (m - 1) * 1000 < 2 * m * 1000

end Premises
