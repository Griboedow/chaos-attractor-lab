import ObservationTrace

/-!
One dyadic scale and one common prefix threshold for all members,
experiments, times and differential rows. Binary64 triples are a
finite type of sign, exponent and trailing significand fields.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Observation

abbrev Bits := Bool × Fin 2047 × Fin (2^52)

def significand (b : Bits) : ℤ :=
  let m := (b.2.2.val : ℤ) + if b.2.1.val = 0 then 0 else 2^52
  if b.1 then -m else m

def realValue (b : Bits) : ℝ := (significand b:ℝ) * 2^(b.2.1.val-1) / 2^1074

theorem finite_binary64 (b : Bits) : Grid (realValue b) := binary_grid _ _

namespace Family

variable {Q A : Type*} (P : Family Q)

/-- For zero initial fiber coordinates, the scale is arbitrary and
537 prefix levels already suffice. -/
theorem zero_start {s t : ℝ} (hs : s ∈ allowed) (ht : Grid t) {n : ℕ} (hn : 537 ≤ n)
    (q : Q) (c : Bool) (j : ℕ) :
    trace (P.member n q) P.H s t c 0 j = trace P.ref P.H s t c 0 j ∧
    ∀ D, row (P.member n q) P.H D s t c 0 j = row P.ref P.H D s t c 0 j := by
  apply P.identical hs _ j
  intro i hi
  have hl : i < n := by
    by_contra! h
    exact hi (late ht (by omega))
  simpa only [sample,zero_div] using P.endpoints t c i n hl q

theorem finite_experiments [Fintype A] (t : A → ℝ) (ht : ∀ a, Grid (t a))
    (x : A → Bool → ℝ) :
    ∃ s ∈ allowed, Dyadic s ∧ ∃ N ≥ 537, ∀ n ≥ N, ∀ q : Q, ∀ a : A, ∀ c : Bool, ∀ j : ℕ,
      trace (P.member n q) P.H s (t a) c (x a c) j =
        trace P.ref P.H s (t a) c (x a c) j ∧
      ∀ D, row (P.member n q) P.H D s (t a) c (x a c) j =
        row P.ref P.H D s (t a) c (x a c) j := by
  classical
  let I := {i : A × Bool × Fin 537 //
    x i.1 i.2.1 ≠ 0 ∧ phase (t i.1) (i.2.2.val+1) ≠ 0}
  let v := fun i : I => P.sample (t i.val.1) i.val.2.1 (x i.val.1 i.val.2.1) i.val.2.2.val
  have hv (i : I) : ContinuousOn (v i) allowed ∧ InjOn (v i) allowed :=
    P.regular _ _ i.property.1 i.property.2
  obtain ⟨s,hs,hd,hv'⟩ := select P.closed P.thin v (fun i => (hv i).1) (fun i => (hv i).2)
    (V:=allowed) isOpen_Ioo ⟨15/16,by norm_num,by norm_num⟩ Subset.rfl
  have good : ∀ᶠ n in atTop, ∀ i ∈ (Finset.univ : Finset I), ∀ q : Q,
      let a := phase (t i.val.1) i.val.2.2.val
      P.member n q a i.val.2.1 (v i s) = P.ref a i.val.2.1 (v i s) := by
    apply Finset.univ.eventually_all.mpr
    intro i _
    exact P.gaps _ _ _ (hv' i)
  obtain ⟨m,hm⟩ := eventually_atTop.mp good
  refine ⟨s,hs,hd,max m 537,le_max_right _ _,?_⟩
  intro n hn q a c j
  have hn' := (max_le_iff.mp hn).2
  by_cases hz : x a c = 0
  · rw [hz]
    exact P.zero_start hs (ht a) hn' q c j
  apply P.identical hs _ j
  intro k hk
  have hl : k < 537 := by
    by_contra! h
    exact hk (late (ht a) (by omega))
  let i : I := ⟨⟨a,c,k,hl⟩,hz,hk⟩
  exact hm n (max_le_iff.mp hn).1 i (Finset.mem_univ _) q

/-- All finite bit triples at once. There is no floating-point
rounding after the initial fields have been decoded. -/
theorem machine :
    ∃ s ∈ allowed, Dyadic s ∧ ∃ N ≥ 537, ∀ n ≥ N, ∀ q : Q,
      ∀ t : Bits, ∀ x : Bool → Bits, ∀ c : Bool, ∀ j : ℕ,
      trace (P.member n q) P.H s (realValue t) c (realValue (x c)) j =
        trace P.ref P.H s (realValue t) c (realValue (x c)) j ∧
      ∀ D, row (P.member n q) P.H D s (realValue t) c (realValue (x c)) j =
        row P.ref P.H D s (realValue t) c (realValue (x c)) j := by
  let t := fun a : Bits × (Bool → Bits) => realValue a.1
  let x := fun a : Bits × (Bool → Bits) => fun c => realValue (a.2 c)
  obtain ⟨s,hs,hd,N,hN,h⟩ := P.finite_experiments t (fun a => finite_binary64 a.1) x
  exact ⟨s,hs,hd,N,hN,fun n hn q a b => h n hn q (a,b)⟩

end Family
end Observation
