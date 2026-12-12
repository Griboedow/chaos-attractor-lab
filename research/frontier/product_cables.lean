import ModelEntropy

/-!
The actual skew product on two circles and a complex plane. The result uses
the atlas trap and mixing framework. The winding is integral. Injectivity
and the section theorem assume odd winding. The entropy and periodic counts
hold for all windings.
-/

open Set Function Topology Filter Metric Dynamics ExpGrowth
open scoped ENNReal Uniformity
noncomputable section
namespace Cable

abbrev B := Circle × Circle
abbrev X := B × ℂ

def diag (x : B) : B := (x.1 ^ 2, x.2 ^ 3)
def base (a : ℤ) (x : B) : B := (x.1 ^ 2, x.1 ^ a * x.2 ^ 3)
def update (a : ℤ) (x : X) : X :=
  (base a x.1, ((7:ℝ)/8) • (x.1.2 : ℂ) +
    ((1:ℝ)/10) • (((x.1.1 / x.1.2 : Circle) : ℂ) * x.2))

abbrev tube := Atlas.block (fun _ : B => (0:ℂ)) 1
def core (a : ℤ) := ⋂ n : ℕ, (update a)^[n] '' tube

def shear (a : ℤ) (x : B) : B := (x.1,x.2 / x.1 ^ a)
def undo (a : ℤ) (x : B) : B := (x.1,x.2 * x.1 ^ a)

theorem onto_shear (a : ℤ) : Surjective (shear a) := by
  intro x
  exact ⟨undo a x, by simp [undo,shear]⟩

theorem onto_undo (a : ℤ) : Surjective (undo a) := by
  intro x
  exact ⟨shear a x, by simp [undo,shear]⟩

theorem conjugate (a : ℤ) : Semiconj (undo a) (base a) diag := by
  intro x
  have eq : (x.1 ^ (2:ℕ)) ^ a = (x.1^a) ^ (2:ℕ) := by
    rw [← zpow_natCast, ← zpow_mul, mul_comm, zpow_mul, zpow_natCast]
  simp only [base,undo,diag,eq,mul_pow]
  congr 1
  rw [mul_comm (x.1^a), mul_assoc, ← pow_succ']

theorem conjugate' (a : ℤ) : Semiconj (shear a) diag (base a) := by
  intro x
  have hi : Injective (undo a) := by
    apply LeftInverse.injective (g := shear a)
    intro y
    simp [shear,undo]
  apply hi
  rw [conjugate]
  simp [shear,undo]

theorem onto (a : ℤ) : Surjective (base a) := by
  have h : Surjective diag := (Atlas.Solenoid.onto (d:=2) le_rfl).prodMap
    (Atlas.Solenoid.onto (d:=3) (by decide))
  intro t
  obtain ⟨y,rfl⟩ := onto_shear a t
  obtain ⟨x,rfl⟩ := h y
  exact ⟨_,(conjugate' a x).symm⟩

theorem diag_iter (t : B) (n : ℕ) :
    diag^[n] t = ((Atlas.Solenoid.base 2)^[n] t.1,(Atlas.Solenoid.base 3)^[n] t.2) := by
  induction n with
  | zero => rfl
  | succ n ih =>
    rw [iterate_succ_apply',iterate_succ_apply',iterate_succ_apply',ih]
    rfl

theorem returns (a : ℤ) (V : Set B) (ho : IsOpen V) (hne : V.Nonempty) :
    ∃ N : ℕ, ∀ n ≥ N, (∀ b, ∃ z ∈ V, (base a)^[n] z = b) ∧
                       (∃ z ∈ V, (base a)^[n] z = z) := by
  obtain ⟨y,hy⟩ := hne
  obtain ⟨x,rfl⟩ := onto_shear a y
  have hc : Continuous (shear a) := by unfold shear; fun_prop
  obtain ⟨r,hr,hV⟩ := Metric.mem_nhds_iff.mp
    ((ho.preimage hc).mem_nhds (x:=x) hy)
  have inside {u v : Circle} (hu : u ∈ ball x.1 r) (hv : v ∈ ball x.2 r) :
      shear a (u,v) ∈ V :=
    hV (mem_ball.mpr (by rw [Prod.dist_eq]; exact max_lt (mem_ball.mp hu) (mem_ball.mp hv)))
  obtain ⟨N,hN⟩ := (Atlas.Branch.circle_system (k:=2) le_rfl).returns (ball x.1 r)
    isOpen_ball ⟨x.1,mem_ball_self hr⟩
  obtain ⟨M,hM⟩ := (Atlas.Branch.circle_system (k:=3) (by decide)).returns (ball x.2 r)
    isOpen_ball ⟨x.2,mem_ball_self hr⟩
  refine ⟨max N M,fun n hn => ?_⟩
  obtain ⟨h1,h2⟩ := hN n ((le_max_left _ _).trans hn)
  obtain ⟨h3,h4⟩ := hM n ((le_max_right _ _).trans hn)
  constructor
  · intro b
    obtain ⟨t,rfl⟩ := onto_shear a b
    obtain ⟨u,hu,eu⟩ := h1 t.1
    obtain ⟨v,hv,ev⟩ := h3 t.2
    refine ⟨_,inside hu hv,?_⟩
    rw [← (conjugate' a).iterate_right,diag_iter]
    simp only [eu,ev]
  · obtain ⟨u,hu,eu⟩ := h2
    obtain ⟨v,hv,ev⟩ := h4
    refine ⟨_,inside hu hv,?_⟩
    rw [← (conjugate' a).iterate_right,diag_iter]
    simp only [eu,ev]

theorem dynamics (a : ℤ) : Atlas.Mixing (base a) ∧ Atlas.DensePeriods (base a) := by
  constructor
  · intro V W ho hv _ hw
    obtain ⟨N,hN⟩ := returns a V ho hv
    obtain ⟨w,hw⟩ := hw
    refine ⟨N,fun n hn => ?_⟩
    obtain ⟨z,hz,hg⟩ := (hN n hn).1 w
    exact ⟨z,hz,hg.symm ▸ hw⟩
  · intro U ho hu
    obtain ⟨N,hN⟩ := returns a U ho hu
    obtain ⟨z,hz,he⟩ := (hN (N+1) (by omega)).2
    exact ⟨z,hz,N+1,by omega,he⟩

theorem continuous_update (a : ℤ) : Continuous (update a) := by
  unfold update base
  fun_prop

theorem shrink (a : ℤ) (b : B) (z w : ℂ) :
    dist (update a (b,z)).2 (update a (b,w)).2 = (1/10:ℝ) * dist z w := by
  simp only [update,dist_add_left,dist_smul₀,Real.norm_eq_abs,abs_of_pos (by norm_num : (0:ℝ)<1/10)]
  rw [dist_eq_norm, ← mul_sub, norm_mul, Circle.norm_coe, one_mul, ← dist_eq_norm]

theorem attraction (a : ℤ) :
    Atlas.Attracts (base a) (update a) (fun _ => 0) 1 (1/10) := by
  refine Atlas.certify _ _ _ _ _ continuous_const (continuous_update a)
    zero_lt_one (by norm_num) (by norm_num) (onto a) (fun _ => rfl) ?_
    (fun b z w => (shrink a b z w).le)
  intro x
  simp only [update,mul_zero,smul_zero,add_zero,dist_zero_right,norm_smul,
    Circle.norm_coe,Real.norm_eq_abs]
  norm_num

theorem cable_result (a : ℤ) :
    Atlas.Result (base a) (update a) (fun _ => 0) 1 (1/10) := by
  letI : Nontrivial Circle :=
    ⟨⟨Atlas.Torus.phase (1/2),1,Atlas.Entropy.phase_ne (by norm_num) (by norm_num)⟩⟩
  have hc : Semiconj Prod.fst (base a) (Atlas.Solenoid.base 2) := fun _ => rfl
  have bound := coverEntropy_image_le_of_uniformContinuous hc uniformContinuous_fst univ
  rw [image_univ_of_surjective Prod.fst_surjective] at bound
  exact Atlas.Entropy.lift (Atlas.lift (attraction a) (dynamics a))
    ((Atlas.Entropy.branches (Atlas.Branch.circle_system (k:=2) le_rfl)).trans_le bound)
    (fun _ => rfl)

/-! The separated grid gives the lower entropy bound in diagonal coordinates. -/

open Atlas.Torus

theorem phase_iter (d n : ℕ) (x : ℝ) :
    (Atlas.Solenoid.base d)^[n] (phase x) = phase ((d:ℝ)^n*x) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [iterate_succ_apply',ih,Atlas.Solenoid.base,pow_succ',mul_assoc]
    simpa using (phase_mul_int (d:ℤ) ((d:ℝ)^n*x)).symm

def cgrid (d n : ℕ) (i : Fin (d^n)) : Circle :=
  phase (i.val / (2*(d:ℝ)^n))

theorem cgrid_separated (d : ℕ) (hd : 2 ≤ d) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ (n : ℕ) (i j : Fin (d^n)), i ≠ j →
      ∃ k < n, ε ≤ dist ((Atlas.Solenoid.base d)^[k] (cgrid d n i))
        ((Atlas.Solenoid.base d)^[k] (cgrid d n j)) := by
  have hd' : 1 < (d:ℝ) := by exact_mod_cast (show 1 < d by omega)
  obtain ⟨ε,hε,hgap⟩ := Atlas.Entropy.gap hd'
  refine ⟨ε,hε,fun n i j hij => ?_⟩
  have hand (i j : Fin (d^n)) (hij : j < i) :
      ∃ k < n, ε ≤ dist ((Atlas.Solenoid.base d)^[k] (cgrid d n i))
        ((Atlas.Solenoid.base d)^[k] (cgrid d n j)) := by
    have hi : (i.val:ℝ) < d^n := by exact_mod_cast i.isLt
    have hj : (j.val:ℝ)+1 ≤ i.val := by exact_mod_cast (show j.val+1 ≤ i.val from hij)
    have hpos : (0:ℝ) < 2*(d:ℝ)^n := by positivity
    let x := fun i : Fin (d^n) => (i.val:ℝ)/(2*(d:ℝ)^n)
    have ha : x i - x j < 1/2 := by
      unfold x
      rw [← sub_div,div_lt_iff₀ hpos]
      linarith [(show (0:ℝ) ≤ j.val by positivity)]
    have hb : (1:ℝ)/2 ≤ (d:ℝ)^n * (x i - x j) := by
      unfold x
      rw [← sub_div,← mul_div_assoc,le_div_iff₀ hpos]
      nlinarith [mul_le_mul_of_nonneg_left hj (by positivity : 0 ≤ (d:ℝ)^n)]
    obtain ⟨k,hk,h⟩ := Atlas.Entropy.crossing hd' n ha hb
    refine ⟨k,hk,?_⟩
    rw [cgrid,cgrid,phase_iter,phase_iter]
    exact hgap _ _ (by rw [← mul_sub]; exact h)
  rcases lt_or_gt_of_ne hij with h|h
  · obtain ⟨k,hk,hm⟩ := hand j i h
    exact ⟨k,hk,by rw [dist_comm]; exact hm⟩
  · exact hand i j h

theorem diag_lower : ENNReal.log 6 ≤ coverEntropy diag univ := by
  classical
  obtain ⟨a,ha,sa⟩ := cgrid_separated 2 le_rfl
  obtain ⟨b,hb,sb⟩ := cgrid_separated 3 (by decide)
  let ε := min a b
  have hε : 0 < ε := lt_min ha hb
  let U := {p : B × B | dist p.1 p.2 < ε/2}
  let u := fun n => (netMaxcard diag univ U n : ℝ≥0∞)
  have he : (fun n : ℕ => (6:ℝ≥0∞)^n) ≤ u := by
    intro n
    let A := Fin (2^n) × Fin (3^n)
    let f := fun t : A => (cgrid 2 n t.1, cgrid 3 n t.2)
    have hs (i j : A) (hn : i ≠ j) : ∃ k < n, ε ≤ dist (diag^[k] (f i)) (diag^[k] (f j)) := by
      by_cases h : i.1 = j.1
      · obtain ⟨k,hk,hg⟩ := sb n i.2 j.2 (fun eq => hn (Prod.ext h eq))
        refine ⟨k,hk,?_⟩
        rw [diag_iter,diag_iter,Prod.dist_eq]
        exact le_trans (min_le_right _ _) (hg.trans (le_max_right _ _))
      · obtain ⟨k,hk,hg⟩ := sa n i.1 j.1 h
        refine ⟨k,hk,?_⟩
        rw [diag_iter,diag_iter,Prod.dist_eq]
        exact le_trans (min_le_left _ _) (hg.trans (le_max_left _ _))
    let S := Finset.univ.image f
    have hi : Injective f := by
      intro i j e
      by_contra hn
      obtain ⟨k,_,hd⟩ := hs i j hn
      rw [e,dist_self] at hd
      exact hε.not_ge hd
    have hc : S.card = 6^n := by
      rw [Finset.card_image_of_injective _ hi,Finset.card_univ]
      simp only [A,Fintype.card_prod,Fintype.card_fin,← mul_pow]
      rfl
    have hn : IsDynNetIn diag univ U n S := by
      refine ⟨subset_univ _,?_⟩
      intro x hx y hy hxy
      obtain ⟨i,_,rfl⟩ := Finset.mem_image.mp hx
      obtain ⟨j,_,rfl⟩ := Finset.mem_image.mp hy
      obtain ⟨k,hk,hd⟩ := hs i j (fun e => hxy (congrArg f e))
      apply Set.disjoint_left.mpr
      intro z hz hz'
      have h1 : dist (diag^[k] (f i)) (diag^[k] z) < ε/2 := mem_ball_dynEntourage.mp hz k hk
      have h2 : dist (diag^[k] (f j)) (diag^[k] z) < ε/2 := mem_ball_dynEntourage.mp hz' k hk
      linarith [dist_triangle_right (diag^[k] (f i)) (diag^[k] (f j)) (diag^[k] z)]
    have hh := ENat.toENNReal_mono hn.card_le_netMaxcard
    rw [ENat.toENNReal_coe,hc,Nat.cast_pow,Nat.cast_ofNat] at hh
    exact hh
  have h := expGrowthSup_monotone he
  rw [expGrowthSup_pow] at h
  exact h.trans (netEntropyEntourage_le_coverEntropy diag univ
    (Metric.dist_mem_uniformity (half_pos hε)))

theorem lower (a : ℤ) : ENNReal.log 6 ≤ coverEntropy (update a) (core a) := by
  have hu : UniformContinuous (undo a) := by
    rw [← uniformContinuousOn_univ]
    exact isCompact_univ.uniformContinuousOn_of_continuous (by unfold undo; fun_prop)
  have d := coverEntropy_image_le_of_uniformContinuous (conjugate a) hu univ
  rw [image_univ_of_surjective (onto_undo a)] at d
  have hi : Semiconj Prod.fst (update a) (base a) := fun _ => rfl
  have h := coverEntropy_image_le_of_uniformContinuous hi uniformContinuous_fst (core a)
  have hproj : Prod.fst '' core a = univ := by
    obtain ⟨S,ef,_,ep,eb,_⟩ := attraction a
    unfold core tube
    rw [← ef,← ep,← eb]
    exact eq_univ_of_forall S.covers_core
  rw [hproj] at h
  exact diag_lower.trans (d.trans h)

/-! Uniform coverings of the base and contraction of the disk give the upper bound. -/

theorem phase_uniform : UniformContinuous phase := by
  apply Metric.uniformContinuous_iff.mpr
  intro ε hε
  obtain ⟨δ,hδ,hd⟩ := Metric.continuousAt_iff.mp
    (phase_cont.continuousAt (x:=0)) ε hε
  refine ⟨δ,hδ,fun x y hxy => ?_⟩
  have h := hd (x:=x-y) (by rwa [Real.dist_eq,sub_zero,← Real.dist_eq])
  rw [phase_sub,show phase 0 = 1 by simp [phase]] at h
  have hh : dist (phase x) (phase y) = dist (phase x / phase y) 1 := by
    change dist (phase x : ℂ) (phase y : ℂ) = dist ((phase x / phase y : Circle) : ℂ) ((1 : Circle) : ℂ)
    rw [dist_eq_norm,dist_eq_norm]
    simp only [Circle.coe_div, Circle.coe_one]
    rw [div_sub_one (Circle.coe_ne_zero (phase y)), norm_div, Circle.norm_coe,div_one]
  exact hh.trans_lt h

theorem circle_grid {ε : ℝ} (hε : 0 < ε) (d : ℕ) (hd : 1 ≤ d) :
    ∃ M : ℕ, ∀ n : ℕ, ∃ E : Finset Circle, E.card ≤ M*d^n ∧
      ∀ x : Circle, ∃ y ∈ E, ∀ k < n,
        dist ((Atlas.Solenoid.base d)^[k] y) ((Atlas.Solenoid.base d)^[k] x) < ε := by
  classical
  obtain ⟨δ,hδ,h⟩ := Metric.uniformContinuous_iff.mp phase_uniform ε hε
  obtain ⟨m,hm⟩ := exists_nat_gt (1/δ)
  have hm0 : 0 < (m:ℝ) := lt_trans (by positivity) hm
  have hl : 1 < (m:ℝ)*δ := (div_lt_iff₀ hδ).mp hm
  have hd' : (1:ℝ) ≤ d := by exact_mod_cast hd
  refine ⟨m+1,fun n => ?_⟩
  let L := m*d^n
  have hd0 : (0:ℝ) < d := lt_of_lt_of_le zero_lt_one hd'
  have hL : (0:ℝ) < L := by unfold L; push_cast; positivity
  let f := fun i : ℕ => phase (i/(L:ℝ))
  refine ⟨(Finset.range (L+1)).image f,Finset.card_image_le.trans ?_,?_⟩
  · rw [Finset.card_range,Nat.add_mul,one_mul]
    exact Nat.add_le_add_left (Nat.one_le_pow n d hd) _
  intro x
  obtain ⟨s,rfl⟩ := Atlas.Branch.circle_onto x
  change ∃ y ∈ _, ∀ k < n, dist _ ((Atlas.Solenoid.base d)^[k] (phase (s:ℝ))) < ε
  let i := ⌊(s:ℝ)*L⌋₊
  have h0 := unitInterval.nonneg s
  have h1 := unitInterval.le_one s
  have hi : (i:ℝ) ≤ (s:ℝ)*L := Nat.floor_le (by positivity)
  have hi' : (s:ℝ)*L < (i:ℝ)+1 := Nat.lt_floor_add_one _
  have hmem : i < L+1 := by
    have le : (i:ℝ) ≤ L := hi.trans (by nlinarith)
    exact Nat.lt_succ_of_le (by exact_mod_cast le)
  refine ⟨f i,Finset.mem_image.mpr ⟨i,Finset.mem_range.mpr hmem,rfl⟩,fun k hk => ?_⟩
  unfold f
  rw [phase_iter,phase_iter]
  apply h
  rw [dist_comm,Real.dist_eq,← mul_sub]
  have hnn : 0 ≤ (s:ℝ)-i/(L:ℝ) := sub_nonneg.mpr ((div_le_iff₀ hL).mpr hi)
  rw [abs_of_nonneg (by positivity)]
  have he : (d:ℝ)^n < δ*L := by
    unfold L
    push_cast
    rw [← mul_assoc, mul_comm δ (m:ℝ)]
    exact lt_mul_of_one_lt_left (by positivity) hl
  have hk' : (d:ℝ)^k ≤ (d:ℝ)^n := pow_le_pow_right₀ hd' hk.le
  apply (mul_le_mul_of_nonneg_right hk' hnn).trans_lt
  rw [← mul_lt_mul_iff_left₀ hL,mul_assoc,sub_mul,div_mul_cancel₀ _ hL.ne']
  exact (mul_lt_of_lt_one_right (by positivity) (show (s:ℝ)*L-i < 1 by linarith)).trans he

theorem base_grid (a : ℤ) {ε : ℝ} (hε : 0 < ε) :
    ∃ M : ℕ, ∀ n : ℕ, ∃ E : Finset B, E.card ≤ M*6^n ∧
      ∀ x : B, ∃ y ∈ E, ∀ k < n, dist ((base a)^[k] y) ((base a)^[k] x) < ε := by
  classical
  have hu : UniformContinuous (shear a) := by
    rw [← uniformContinuousOn_univ]
    exact isCompact_univ.uniformContinuousOn_of_continuous (by unfold shear; fun_prop)
  obtain ⟨δ,hδ,h⟩ := Metric.uniformContinuous_iff.mp hu ε hε
  obtain ⟨M,hM⟩ := circle_grid hδ 2 (by decide)
  obtain ⟨N,hN⟩ := circle_grid hδ 3 (by decide)
  refine ⟨M*N,fun n => ?_⟩
  obtain ⟨L,hL,h1⟩ := hM n
  obtain ⟨R,hR,h2⟩ := hN n
  refine ⟨(L ×ˢ R).image (shear a),Finset.card_image_le.trans ?_,?_⟩
  · rw [Finset.card_product]
    refine (Nat.mul_le_mul hL hR).trans_eq ?_
    rw [mul_mul_mul_comm,← mul_pow]
    rfl
  intro x
  obtain ⟨b,rfl⟩ := onto_shear a x
  obtain ⟨u,hu,eu⟩ := h1 b.1
  obtain ⟨v,hv,ev⟩ := h2 b.2
  refine ⟨_,Finset.mem_image.mpr ⟨(u,v),Finset.mem_product.mpr ⟨hu,hv⟩,rfl⟩,fun k hk => ?_⟩
  rw [← (conjugate' a).iterate_right,← (conjugate' a).iterate_right]
  apply h
  rw [diag_iter,diag_iter,Prod.dist_eq]
  exact max_lt (eu k hk) (ev k hk)

theorem compact : IsCompact tube := by
  have eq : tube = (univ : Set B) ×ˢ closedBall (0:ℂ) 1 := by
    ext x
    simp [tube,Atlas.block,mem_closedBall]
  rw [eq]
  exact isCompact_univ.prod (isCompact_closedBall _ _)

theorem tube_stays (a : ℤ) : MapsTo (update a) tube tube := by
  obtain ⟨S,ef,_,_,eb,_⟩ := attraction a
  unfold tube
  rw [← ef,← eb]
  exact S.stays

theorem core_subset {a : ℤ} {x : X} (hx : x ∈ core a) : x ∈ tube := by
  simpa using mem_iInter.mp hx 0

theorem covers (a : ℤ) {ε : ℝ} (hε : 0 < ε) :
    ∃ M : ℕ, ∀ n : ℕ, ∃ E : Finset X, E.card ≤ M*6^n ∧
      IsDynCoverOf (update a) (core a) {p | dist p.1 p.2 < ε} n E := by
  classical
  obtain ⟨δ,hδ,hd⟩ := Metric.uniformContinuousOn_iff.mp
    (compact.uniformContinuousOn_of_continuous (continuous_update a).continuousOn)
    (ε/2) (half_pos hε)
  obtain ⟨M,hM⟩ := base_grid a (lt_min hδ hε)
  obtain ⟨Y,_,hy,mesh⟩ := (isCompact_closedBall (0:ℂ) 1).finite_cover_balls hε
  refine ⟨M*hy.toFinset.card, fun n => ?_⟩
  obtain ⟨E,hE,hC⟩ := hM n
  refine ⟨E ×ˢ hy.toFinset, ?_, ?_⟩
  · rw [Finset.card_product]
    apply (Nat.mul_le_mul_right _ hE).trans_eq
    exact mul_right_comm _ _ _
  intro x hx
  have hx' := core_subset hx
  obtain ⟨b,hb,hb'⟩ := hC x.1
  obtain ⟨z,hz,hz'⟩ := mem_iUnion₂.mp (mesh (show x.2 ∈ closedBall (0:ℂ) 1 from hx'))
  let y : X := (b,z)
  refine mem_iUnion.mpr ⟨y,mem_iUnion.mpr
    ⟨Finset.mem_product.mpr ⟨hb,hy.mem_toFinset.mpr hz⟩,mem_ball_dynEntourage.mpr ?_⟩⟩
  have hs : Semiconj Prod.fst (update a) (base a) := fun _ => rfl
  have first (k : ℕ) (hk : k < n) :
      dist ((update a)^[k] y).1 ((update a)^[k] x).1 < min δ ε := by
    rw [(hs.iterate_right k) y,(hs.iterate_right k) x]
    exact hb' k hk
  have second (k : ℕ) (hk : k < n) :
      dist ((update a)^[k] y).2 ((update a)^[k] x).2 < ε := by
    induction k with
    | zero => exact (dist_comm _ _).trans_lt (mem_ball.mp hz')
    | succ k ih =>
      let s := (update a)^[k] y
      let t := (update a)^[k] x
      have ht : t ∈ tube := (tube_stays a).iterate k hx'
      have hu : (s.1,t.2) ∈ tube := ht
      have hclose : dist (s.1,t.2) t < δ := by
        rw [Prod.dist_eq]
        exact max_lt ((first k (by omega)).trans_le (min_le_left _ _)) (by simp [hδ])
      have hn := hd _ hu _ ht hclose
      rw [Prod.dist_eq] at hn
      have h2 := (max_lt_iff.mp hn).2
      rw [iterate_succ_apply',iterate_succ_apply']
      change dist (update a s).2 (update a t).2 < ε
      apply lt_of_le_of_lt (dist_triangle _ (update a (s.1,t.2)).2 _)
      have h3 : dist s.2 t.2 < ε := ih (by omega)
      have h4 : dist (update a s).2 (update a (s.1,t.2)).2 = 1/10 * dist s.2 t.2 :=
        shrink a s.1 s.2 t.2
      linarith
  intro k hk
  change dist ((update a)^[k] y) ((update a)^[k] x) < ε
  rw [Prod.dist_eq]
  exact max_lt ((first k hk).trans_le (min_le_right _ _)) (second k hk)

theorem upper (a : ℤ) : coverEntropy (update a) (core a) ≤ ENNReal.log 6 := by
  rw [coverEntropy_eq_iSup_basis Metric.uniformity_basis_dist]
  refine iSup_le fun ε => iSup_le fun hε => ?_
  obtain ⟨M,hm⟩ := covers a hε
  rw [← expGrowthSup_pow]
  apply expGrowthSup_le_of_eventually_le (ENNReal.natCast_ne_top M)
  apply Eventually.of_forall
  intro n
  obtain ⟨E,he,hc⟩ := hm n
  have h := ENat.toENNReal_mono (hc.coverMincard_le_card.trans (Nat.cast_le.mpr he))
  rw [ENat.toENNReal_coe,Nat.cast_mul,Nat.cast_pow,Nat.cast_ofNat] at h
  exact h

theorem entropy (a : ℤ) : coverEntropy (update a) (core a) = ENNReal.log 6 :=
  le_antisymm (upper a) (lower a)

/-! For odd winding, distinct branches have a gap of at least 27/40. -/

theorem sixth_root (v : Circle) (he : v^6 = 1) (hne : v ≠ 1) : 1 ≤ dist v 1 := by
  let z : ℂ := v
  have hn : ‖z‖ = 1 := Circle.norm_coe v
  have h : z^6 = 1 := by
    change (Circle.coeHom v)^6 = 1
    rw [← map_pow, he, map_one]
  have h0 : z-1 ≠ 0 := sub_ne_zero.mpr (mt Circle.coe_eq_one.mp hne)
  have hc : ‖(2:ℂ)‖ = 2 := by norm_num
  have hf : (z-1)*(z+1)*(z^2+z+1)*(z^2-z+1) = 0 := by
    rw [show (z-1)*(z+1)*(z^2+z+1)*(z^2-z+1) = z^6-1 by ring,h,sub_self]
  change 1 ≤ dist z 1
  rw [dist_eq_norm]
  rcases mul_eq_zero.mp hf with h|h
  · rcases mul_eq_zero.mp h with h|h
    · have h' := (mul_eq_zero.mp h).resolve_left h0
      rw [show z-1 = -(2:ℂ) by linear_combination h',norm_neg,hc]
      norm_num
    · have h' := norm_sub_le (z+1) (z-1)
      rw [show z+1-(z-1) = 2 by ring,hc,
        show z+1 = -(z^2) by linear_combination h,norm_neg,norm_pow,hn] at h'
      linarith
  · rw [show z-1 = z^2 by linear_combination -h,norm_pow,hn,one_pow]

theorem branch_gap {a : ℤ} (ha : Odd a) {x y : B} (he : base a x = base a y)
    (hne : x ≠ y) : 1 ≤ dist x.2 y.2 := by
  let u := x.1 / y.1
  let v := x.2 / y.2
  have hu : u^2 = 1 := by
    rw [div_pow,div_eq_one]
    exact congrArg Prod.fst he
  have hv : u^a*v^3 = 1 := by
    rw [div_zpow,div_pow,← mul_div_mul_comm,div_eq_one]
    exact congrArg Prod.snd he
  have hu' : u^a = u := by
    obtain ⟨k,hk⟩ := ha
    rw [hk,zpow_add,zpow_mul,zpow_ofNat,hu,one_zpow,one_mul,zpow_one]
  rw [hu'] at hv
  have hv' : v^6 = 1 := by
    have h := congrArg (fun z : Circle => z^2) hv
    simp only [mul_pow,hu,one_mul,one_pow,← pow_mul] at h
    exact h
  have hn : v ≠ 1 := by
    intro e
    rw [e,one_pow,mul_one] at hv
    exact hne (Prod.ext (div_eq_one.mp hv) (div_eq_one.mp e))
  have hd := sixth_root v hv' hn
  change 1 ≤ dist (v:ℂ) (1:ℂ) at hd
  change 1 ≤ dist (x.2:ℂ) (y.2:ℂ)
  rw [dist_eq_norm,Circle.coe_div,div_sub_one (Circle.coe_ne_zero y.2),
    norm_div,Circle.norm_coe,div_one,← dist_eq_norm] at hd
  exact hd

def center (x : B) : ℂ := ((7:ℝ)/8) • (x.2 : ℂ)

theorem close_center (a : ℤ) {x : X} (hx : x ∈ tube) :
    dist (update a x).2 (center x.1) ≤ 1/10 := by
  have h : dist x.2 (0 : ℂ) ≤ 1 := hx
  have h' := shrink a x.1 x.2 0
  simp only [update,mul_zero,smul_zero,add_zero] at h'
  exact h'.le.trans (mul_le_of_le_one_right (by norm_num) h)

theorem disk_gap {a : ℤ} (ha : Odd a) {x y : X} (hx : x ∈ tube) (hy : y ∈ tube)
    (he : (update a x).1 = (update a y).1) (hne : x.1 ≠ y.1) :
    27/40 ≤ dist (update a x).2 (update a y).2 := by
  have hh : 1 ≤ dist (x.1.2:ℂ) (y.1.2:ℂ) := branch_gap ha he hne
  have h := dist_triangle4 (center x.1) (update a x).2 (update a y).2 (center y.1)
  have h1 := close_center a hx
  have h2 := close_center a hy
  rw [dist_comm] at h1
  unfold center at h h1 h2
  rw [dist_smul₀,Real.norm_eq_abs,abs_of_pos (by norm_num : (0:ℝ)<7/8)] at h
  linarith

theorem embedding {a : ℤ} (ha : Odd a) : InjOn (update a) tube := by
  intro x hx y hy he
  have hb : x.1 = y.1 := by
    by_contra hn
    have h := disk_gap ha hx hy (congrArg Prod.fst he) hn
    rw [he,dist_self] at h
    norm_num at h
  refine Prod.ext hb (eq_of_dist_eq_zero ?_)
  have h := shrink a x.1 x.2 y.2
  have hy' : (x.1,y.2) = y := Prod.ext hb rfl
  rw [hy',Prod.mk.eta,he,dist_self] at h
  linarith

/-! Connectedness of nested compact images. -/

theorem continuum (t : ℕ → Set X) (nested : ∀ i, t (i+1) ⊆ t i)
    (hc : ∀ i, IsCompact (t i)) (hn : ∀ i, IsConnected (t i)) :
    IsCompact (⋂ i, t i) ∧ IsConnected (⋂ i, t i) := by
  have closed := isClosed_iInter fun i => (hc i).isClosed
  have nonempty := IsCompact.nonempty_iInter_of_sequence_nonempty_isCompact_isClosed
    t nested (fun i => (hn i).nonempty) (hc 0) (fun i => (hc i).isClosed)
  refine ⟨(hc 0).of_isClosed_subset closed (iInter_subset t _),nonempty,
    isPreconnected_closed_iff.mpr ?_⟩
  rintro A B hA hB hAB ⟨x,hx,hxA⟩ ⟨y,hy,hyB⟩
  by_contra hf
  let K := ⋂ i, t i
  have hd : Disjoint (K ∩ A) (K ∩ B) := by
    exact Set.disjoint_left.mpr fun z h h' => hf ⟨z,h.1,h.2,h'.2⟩
  obtain ⟨U,V,hU,hV,hu,hv,hd'⟩ := normal_separation (closed.inter hA) (closed.inter hB) hd
  have hs : K ⊆ U ∪ V := fun z hz =>
    (hAB hz).imp (fun h => hu ⟨hz,h⟩) (fun h => hv ⟨hz,h⟩)
  have he : (t 0 ∩ (U ∪ V)ᶜ) ∩ K = ∅ :=
    eq_empty_of_forall_notMem fun _ h => h.1.2 (hs h.2)
  have ha := antitone_nat_of_succ_le nested
  obtain ⟨n,h⟩ :=
    ((hc 0).inter_right (hU.union hV).isClosed_compl).elim_directed_family_closed
      t (fun i => (hc i).isClosed) he ha.directed_ge
  have hs' : t n ⊆ U ∪ V := by
    intro z hz
    by_contra hout
    exact (notMem_empty _) (h ▸ show z ∈ (t 0 ∩ (U ∪ V)ᶜ) ∩ t n from
      ⟨⟨ha (Nat.zero_le n) hz,hout⟩,hz⟩)
  obtain ⟨z,_,hz,hz'⟩ := (hn n).isPreconnected U V hU hV hs'
    ⟨x,mem_iInter.mp hx n,hu ⟨hx,hxA⟩⟩ ⟨y,mem_iInter.mp hy n,hv ⟨hy,hyB⟩⟩
  exact Set.disjoint_left.mp hd' hz hz'

theorem connected_disk : IsConnected (closedBall (0:ℂ) 1) := by
  refine ⟨⟨0,mem_closedBall_self zero_le_one⟩,isPreconnected_of_forall 0 ?_⟩
  intro z hz
  let f := fun t : ℝ => t • z
  refine ⟨f '' Icc 0 1,?_,⟨0,left_mem_Icc.mpr zero_le_one,zero_smul _ _⟩,
    ⟨1,right_mem_Icc.mpr zero_le_one,one_smul _ _⟩,isPreconnected_Icc.image _ ?_⟩
  · rintro _ ⟨t,⟨ha,hb⟩,rfl⟩
    rw [mem_closedBall,dist_zero_right] at hz
    rw [mem_closedBall,dist_zero_right,norm_smul,Real.norm_eq_abs,abs_of_nonneg ha]
    exact (mul_le_of_le_one_left (norm_nonneg _) hb).trans hz
  · unfold f
    fun_prop

theorem connected_tube : IsConnected tube := by
  have circ : IsConnected (univ : Set Circle) := by
    have hc : Continuous Atlas.Branch.circle := by
      exact Atlas.Torus.phase_cont.comp continuous_subtype_val
    rw [← image_univ_of_surjective Atlas.Branch.circle_onto]
    exact isConnected_univ.image _ hc.continuousOn
  have torus : IsConnected (univ : Set B) := by
    simpa using circ.prod circ
  have eq : tube = (univ : Set B) ×ˢ closedBall (0:ℂ) 1 := by
    ext x
    simp [tube,Atlas.block,mem_closedBall]
  rw [eq]
  exact torus.prod connected_disk

theorem connected (a : ℤ) : IsConnected (core a) := by
  have nested (n : ℕ) : (update a)^[n+1] '' tube ⊆ (update a)^[n] '' tube := by
    rintro _ ⟨x,hx,rfl⟩
    exact ⟨_,tube_stays a hx,rfl⟩
  exact (continuum _ nested (fun n => compact.image ((continuous_update a).iterate n))
    (fun n => connected_tube.image _ ((continuous_update a).iterate n).continuousOn)).2

/-! The d roots of unity and the connected fibers of a primitive torus character. -/

def root (d : ℕ) (i : Fin d) : Circle := phase (i.val / (d:ℝ))

theorem phase_pow (d : ℕ) (x : ℝ) : phase x ^ d = phase ((d:ℝ)*x) := by
  simpa using (phase_mul_int (d:ℤ) x).symm

theorem root_pow (d : ℕ) (i : Fin d) : root d i ^ d = 1 := by
  have hd : (0:ℝ) < d := by exact_mod_cast i.pos
  rw [root,phase_pow,mul_div_cancel₀ _ hd.ne']
  simpa using phase_int i.val

theorem root_injective (d : ℕ) : Injective (root d) := by
  have lt (i j : Fin d) (h : i < j) : root d i ≠ root d j := by
    intro he
    have hd : (0:ℝ) < d := by exact_mod_cast j.pos
    have h1 : (i.val:ℝ) < j.val := by exact_mod_cast (show i.val < j.val from h)
    have h2 : (j.val:ℝ) < d := by exact_mod_cast j.isLt
    have hh := Atlas.Entropy.phase_ne (x:=j.val/(d:ℝ)-i.val/(d:ℝ))
      (by rw [← sub_div]; exact div_pos (sub_pos.mpr h1) hd)
      (by rw [← sub_div,div_lt_iff₀ hd]; linarith [Nat.cast_nonneg (α:=ℝ) i.val])
    unfold root at he
    apply hh
    rw [phase_sub,he,div_self']
  intro i j he
  rcases lt_trichotomy i j with h|h|h
  · exact (lt _ _ h he).elim
  · exact h
  · exact (lt _ _ h he.symm).elim

theorem root_onto {d : ℕ} (hd : 0 < d) {x : Circle} (hx : x^d = 1) :
    ∃ i : Fin d, root d i = x := by
  obtain ⟨s,rfl⟩ := Atlas.Branch.circle_onto x
  change phase (s:ℝ) ^ d = 1 at hx
  change ∃ i : Fin d, root d i = phase (s:ℝ)
  rw [phase_pow] at hx
  have hd' : (0:ℝ) < d := by exact_mod_cast hd
  rcases (unitInterval.le_one s).eq_or_lt with h|h
  · refine ⟨⟨0,hd⟩,?_⟩
    rw [root,h]
    norm_num [phase]
  obtain ⟨n,hn⟩ := Circle.exp_eq_one.mp hx
  have hh : (d:ℝ)*(s:ℝ) = n := by
    rw [mul_comm (n:ℝ)] at hn
    exact mul_left_cancel₀ (by positivity : 2*Real.pi ≠ 0) hn
  have hn0 : (0:ℝ) ≤ n := hh ▸ mul_nonneg hd'.le (unitInterval.nonneg s)
  have hn1 : (n:ℝ) < d := hh ▸ mul_lt_of_lt_one_right hd' h
  have hn2 : 0 ≤ n := by exact_mod_cast hn0
  have hn3 : n < d := by exact_mod_cast hn1
  refine ⟨⟨n.toNat,by omega⟩,?_⟩
  rw [root]
  congr 1
  rw [div_eq_iff hd'.ne',mul_comm,hh]
  exact_mod_cast (Int.toNat_of_nonneg hn2)

theorem pow_onto (d : ℤ) (hd : d ≠ 0) : Surjective (fun z : Circle => z^d) := by
  intro x
  obtain ⟨t,rfl⟩ := phase_onto x
  refine ⟨phase (t/d),?_⟩
  change phase (t/d) ^ d = phase t
  rw [← phase_mul_int,mul_div_cancel₀ _ (by exact_mod_cast hd : (d:ℝ) ≠ 0)]

def power_curve (m n : ℤ) (η : Circle) (z : Circle) : B := (z^m,z^n * η)

theorem power_curve_splitting {m n : ℤ} (hc : IsCoprime m n) (η : Circle) :
    ∃ g : B → Circle, Continuous g ∧ LeftInverse g (power_curve m n η) ∧
      ∀ b : B, b.2^m / b.1^n = η^m → power_curve m n η (g b) = b := by
  obtain ⟨r,s,hrs⟩ := hc
  let g := fun x : B => x.1^r * (x.2/η)^s
  refine ⟨g,by unfold g; fun_prop,?_,?_⟩
  · intro z
    change (z^m)^r * (z^n*η/η)^s = z
    rw [mul_div_cancel_right,← zpow_mul,← zpow_mul,mul_comm m r,mul_comm n s,
      ← zpow_add,hrs,zpow_one]
  intro x hx
  have h : (x.2 / η)^m = x.1^n := by
    rw [div_zpow,← hx,div_div_cancel]
  apply Prod.ext
  · change (x.1^r * (x.2/η)^s)^m = x.1
    rw [mul_zpow,← zpow_mul (x.2/η),mul_comm s m,zpow_mul,h,
      ← zpow_mul,← zpow_mul,mul_comm n s,← zpow_add,hrs,zpow_one]
  · change (x.1^r * (x.2/η)^s)^n * η = x.2
    rw [mul_zpow,← zpow_mul x.1,mul_comm r n,zpow_mul,← h,
      ← zpow_mul,← zpow_mul,mul_comm m r,← zpow_add,hrs,zpow_one,div_mul_cancel]

theorem power_curve_eq (m n : ℤ) (η z : Circle) :
    (power_curve m n η z).2 ^ m / (power_curve m n η z).1 ^ n = η^m := by
  change (z^n * η)^m / (z^m)^n = η^m
  rw [mul_zpow,← zpow_mul,← zpow_mul,mul_comm n m,mul_comm _ (η^m),
    mul_div_cancel_right]

theorem primitive_fiber {m n : ℤ} (hc : IsCoprime m n) (hm : m ≠ 0) (ξ : Circle) :
    IsConnected {x : B | x.2^m / x.1^n = ξ} := by
  obtain ⟨η,hη⟩ := pow_onto m hm ξ
  change η^m = ξ at hη
  subst ξ
  obtain ⟨g,_,_,hg⟩ := power_curve_splitting hc η
  have eq : {x : B | x.2^m / x.1^n = η^m} = power_curve m n η '' univ := by
    ext x
    constructor
    · intro hx
      exact ⟨g x,mem_univ _,hg x hx⟩
    · rintro ⟨z,_,rfl⟩
      exact power_curve_eq _ _ _ _
  rw [eq]
  have circ : IsConnected (univ : Set Circle) := by
    rw [← image_univ_of_surjective phase_onto]
    exact isConnected_univ.image _ phase_cont.continuousOn
  exact circ.image _ (by unfold power_curve; fun_prop)

theorem prime_exponents {q : ℤ} (hq : ¬ (3:ℤ) ∣ q) (j n : ℕ) :
    IsCoprime (3^n:ℤ) (q*2^(j+n)) := by
  have hc : IsCoprime (3:ℤ) q := by
    apply Int.isCoprime_iff_gcd_eq_one.mpr
    change Nat.Coprime 3 q.natAbs
    exact Nat.prime_three.coprime_iff_not_dvd.mpr (mt Int.natCast_dvd.mpr hq)
  have hc' : IsCoprime (3:ℤ) 2 := ⟨1,-1,by norm_num⟩
  exact (hc.mul_right hc'.pow_right).pow_left

/-! After j steps, the section splits into a fixed number of tubes indexed by roots. -/

def wind (q : ℤ) (j : ℕ) := q * 3^j

def strand (q : ℤ) (j n : ℕ) (b : B) : Circle :=
  b.2 ^ (3^n:ℤ) / b.1 ^ (q*2^(j+n))

def label (q : ℤ) (j n : ℕ) (x : X) := strand q j n (undo (wind q j) x.1)

theorem strand_primitive {q : ℤ} (hq : ¬ (3:ℤ) ∣ q) (j n : ℕ) (ξ : Circle) :
    IsConnected {b : B | strand q j n b = ξ} := by
  exact primitive_fiber (prime_exponents hq j n) (by positivity) ξ

theorem label_next (q : ℤ) (j n : ℕ) (x : X) :
    label q j n (update (wind q j) x) = label q j (n+1) x := by
  let a := wind q j
  change strand q j n (undo a (base a x.1)) = strand q j (n+1) (undo a x.1)
  rw [conjugate]
  generalize undo a x.1 = b
  simp only [strand,diag]
  rw [← zpow_ofNat b.2 3,← zpow_ofNat b.1 2,← zpow_mul,← zpow_mul,
    pow_succ' (3:ℤ),← Nat.add_assoc,pow_succ' (2:ℤ),mul_left_comm (2:ℤ) q]

theorem label_shift (q : ℤ) (j n : ℕ) (x : X) :
    label q j 0 ((update (wind q j))^[n] x) = label q j n x := by
  induction n generalizing x with
  | zero => rfl
  | succ n ih => rw [iterate_succ_apply,ih,label_next]

theorem diag_pow (b : B) (j : ℕ) :
    diag^[j] b = (b.1 ^ (2^j:ℤ), b.2 ^ (3^j:ℤ)) := by
  induction j with
  | zero => simp
  | succ j ih =>
    rw [iterate_succ_apply',ih,diag]
    simp only
    rw [← zpow_ofNat _ 2,← zpow_ofNat _ 3,← zpow_mul,← zpow_mul,pow_succ,pow_succ]

theorem label_zero (q : ℤ) (j : ℕ) (x : X) :
    label q j 0 x ^ (3^j : ℕ) = ((update (wind q j))^[j] x).1.2 := by
  let a := wind q j
  have hs : Semiconj Prod.fst (update a) (base a) := fun _ => rfl
  have he : ((update a)^[j] x).1 = shear a (diag^[j] (undo a x.1)) := by
    rw [(hs.iterate_right j) x,← (conjugate a).iterate_right]
    simp [shear,undo]
  change strand q j 0 (undo a x.1) ^ (3^j:ℕ) = ((update a)^[j] x).1.2
  rw [he,diag_pow]
  generalize undo a x.1 = b
  simp only [strand,pow_zero,zpow_one,Nat.add_zero,shear]
  rw [← zpow_natCast,Nat.cast_pow,Nat.cast_ofNat,div_zpow,← zpow_mul,← zpow_mul]
  unfold a wind
  rw [mul_comm q ((2:ℤ)^j),mul_assoc]

def slab (q : ℤ) (j n : ℕ) (ξ : Circle) : Set X :=
  tube ∩ {x | label q j n x = ξ}

def layer (q : ℤ) (j : ℕ) (ξ : Circle) (n : ℕ) : Set X :=
  (update (wind q j))^[j+n] '' slab q j n ξ

def thread (q : ℤ) (j : ℕ) (ξ : Circle) : Set X :=
  ⋂ n, layer q j ξ n

def slice (a : ℤ) : Set X := core a ∩ {x | x.1.2 = 1}

theorem connected_slab {q : ℤ} (hq : ¬ (3:ℤ) ∣ q) (j n : ℕ) (ξ : Circle) :
    IsConnected (slab q j n ξ) := by
  let f := fun x : X => (shear (wind q j) x.1,x.2)
  have he : slab q j n ξ =
      f '' ({b : B | strand q j n b = ξ} ×ˢ closedBall (0:ℂ) 1) := by
    ext x
    constructor
    · intro hx
      exact ⟨(undo (wind q j) x.1,x.2),⟨hx.2,hx.1⟩,by simp [f,shear,undo]⟩
    · rintro ⟨t,⟨h,h'⟩,rfl⟩
      refine ⟨h',?_⟩
      change strand q j n (undo (wind q j) (shear (wind q j) t.1)) = ξ
      simpa only [undo,shear,div_mul_cancel,Prod.mk.eta] using
        (show strand q j n t.1 = ξ from h)
  rw [he]
  exact ((strand_primitive hq j n ξ).prod connected_disk).image _ (by unfold f shear; fun_prop)

theorem layer_nested (q : ℤ) (j : ℕ) (ξ : Circle) (n : ℕ) :
    layer q j ξ (n+1) ⊆ layer q j ξ n := by
  rintro _ ⟨x,⟨hx,h⟩,rfl⟩
  rw [← Nat.add_assoc,iterate_succ_apply]
  refine ⟨_,⟨tube_stays _ hx,?_⟩,rfl⟩
  change label q j n (update (wind q j) x) = ξ
  rw [label_next]
  exact h

theorem thread_continuum {q : ℤ} (hq : ¬ (3:ℤ) ∣ q) (j : ℕ) (ξ : Circle) :
    IsCompact (thread q j ξ) ∧ IsConnected (thread q j ξ) := by
  apply continuum _ (layer_nested q j ξ)
  · intro n
    have hc : Continuous (label q j n) := by unfold label strand undo; fun_prop
    exact (compact.inter_right (isClosed_eq hc continuous_const)).image
      ((continuous_update _).iterate _)
  · intro n
    exact (connected_slab hq j n ξ).image _ ((continuous_update _).iterate _).continuousOn

theorem thread_iff {q : ℤ} {j : ℕ} (ha : Odd (wind q j)) (ξ : Circle) (x : X) :
    x ∈ thread q j ξ ↔ x ∈ core (wind q j) ∧
      ∃ y ∈ tube, (update (wind q j))^[j] y = x ∧ label q j 0 y = ξ := by
  let a := wind q j
  constructor
  · intro hx
    constructor
    · refine mem_iInter.mpr fun n => ?_
      obtain ⟨t,⟨ht,_⟩,he⟩ := mem_iInter.mp hx n
      rw [Nat.add_comm,iterate_add_apply] at he
      exact ⟨_,(tube_stays a).iterate j ht,he⟩
    · obtain ⟨t,⟨ht,h⟩,he⟩ := mem_iInter.mp hx 0
      exact ⟨t,ht,he,h⟩
  · rintro ⟨hx,y,hy,he,h⟩
    refine mem_iInter.mpr fun n => ?_
    obtain ⟨t,ht,htx⟩ := mem_iInter.mp hx (j+n)
    have hty : (update a)^[n] t = y := by
      rw [iterate_add_apply] at htx
      exact (embedding ha).iterate (tube_stays a) j
        ((tube_stays a).iterate n ht) hy (htx.trans he.symm)
    refine ⟨t,⟨ht,?_⟩,htx⟩
    change label q j n t = ξ
    rw [← label_shift,hty]
    exact h

/-! Exact connected components of the slice and failure of forward invariance. -/

theorem components_of_partition {d : ℕ} {S : Set X} {U : Fin d → Set X}
    (hu : S = ⋃ i, U i) (hd : Pairwise fun i j => Disjoint (U i) (U j))
    (hc : ∀ i, IsCompact (U i) ∧ IsConnected (U i)) :
    ∀ i, ∀ x ∈ U i, connectedComponentIn S x = U i := by
  intro i x hx
  have sub : U i ⊆ S := hu.symm ▸ subset_iUnion U i
  have lo := (hc i).2.isPreconnected.subset_connectedComponentIn hx sub
  apply Subset.antisymm _ lo
  intro z hz
  by_contra hn
  let V := ⋃ j ∈ ({i}:Set (Fin d))ᶜ, U j
  have closed : IsClosed V := (Set.toFinite _).isClosed_biUnion (fun j _ => (hc j).1.isClosed)
  have decomp : S ⊆ U i ∪ V := by
    rw [hu]
    intro t ht
    obtain ⟨j,hj⟩ := mem_iUnion.mp ht
    by_cases h : j = i
    · exact Or.inl (h ▸ hj)
    exact Or.inr (mem_iUnion₂.mpr ⟨j,h,hj⟩)
  have hz' := (decomp (connectedComponentIn_subset S x hz)).resolve_left hn
  have hpre := isPreconnected_connectedComponentIn (F:=S) (x:=x)
  obtain ⟨y,_,hy,hy'⟩ := isPreconnected_closed_iff.mp hpre (U i) V (hc i).1.isClosed closed
    ((connectedComponentIn_subset S x).trans decomp) ⟨x,lo hx,hx⟩ ⟨z,hz,hz'⟩
  obtain ⟨j,hj,h⟩ := mem_iUnion₂.mp hy'
  exact Set.disjoint_left.mp (hd hj) h hy

def parts (q : ℤ) (j : ℕ) (i : Fin (3^j)) : Set X := thread q j (root (3^j) i)

def HasComponents (S : Set X) (d : ℕ) : Prop :=
  ∃ U : Fin d → Set X, S = ⋃ i, U i ∧
    (Pairwise fun i j => Disjoint (U i) (U j)) ∧
    (∀ i, IsCompact (U i) ∧ IsConnected (U i)) ∧
    ∀ i, ∀ x ∈ U i, connectedComponentIn S x = U i

theorem section_partition {q : ℤ} {j : ℕ} (ha : Odd (wind q j)) (hq : ¬ (3:ℤ) ∣ q) :
    slice (wind q j) = ⋃ i, parts q j i ∧
    (Pairwise fun i k => Disjoint (parts q j i) (parts q j k)) ∧
    (∀ i, IsCompact (parts q j i) ∧ IsConnected (parts q j i)) ∧
    ∀ i, ∀ x ∈ parts q j i, connectedComponentIn (slice (wind q j)) x = parts q j i := by
  let a := wind q j
  have hc : ∀ i, IsCompact (parts q j i) ∧ IsConnected (parts q j i) :=
    fun _ => thread_continuum hq j _
  have hu : slice a = ⋃ i, parts q j i := by
    ext x
    constructor
    · rintro ⟨hx,h⟩
      obtain ⟨y,hy,hyx⟩ := mem_iInter.mp hx j
      have hh : label q j 0 y ^ (3^j : ℕ) = 1 := by rw [label_zero,hyx]; exact h
      obtain ⟨i,hi⟩ := root_onto (by positivity) hh
      exact mem_iUnion.mpr ⟨i,(thread_iff ha _ x).mpr ⟨hx,y,hy,hyx,hi.symm⟩⟩
    · intro hx
      obtain ⟨i,hi⟩ := mem_iUnion.mp hx
      obtain ⟨h,y,_,hyx,hy⟩ := (thread_iff ha _ x).mp hi
      refine ⟨h,?_⟩
      change x.1.2 = 1
      rw [← hyx,← label_zero,hy,root_pow]
  have hd : Pairwise fun i k => Disjoint (parts q j i) (parts q j k) := by
    intro i k hn
    apply Set.disjoint_left.mpr
    intro x h h'
    obtain ⟨_,y,hy,hyx,hi⟩ := (thread_iff ha _ x).mp h
    obtain ⟨_,z,hz,hzx,hk⟩ := (thread_iff ha _ x).mp h'
    have hzy := (embedding ha).iterate (tube_stays a) j hy hz (hyx.trans hzx.symm)
    exact hn (root_injective _ (hi.symm.trans ((congrArg (label q j 0) hzy).trans hk)))
  exact ⟨hu,hd,hc,components_of_partition hu hd hc⟩

theorem section_components {q : ℤ} {j : ℕ} (ha : Odd (wind q j)) (hq : ¬ (3:ℤ) ∣ q) :
    HasComponents (slice (wind q j)) (3^j) :=
  ⟨parts q j,section_partition ha hq⟩

theorem noninvariant {a : ℤ} (ha : Odd a) : ¬ MapsTo (update a) (slice a) (slice a) := by
  let u := Atlas.Torus.phase (1/2)
  have he : u^2 = 1 := by
    unfold u
    rw [phase_pow]
    convert Atlas.Torus.phase_int 1 using 2
    norm_num
  have he' : u^a = u := by
    obtain ⟨k,hk⟩ := ha
    rw [hk,zpow_add,zpow_mul,zpow_ofNat,he,one_zpow,one_mul,zpow_one]
  have hh : (u,1) ∈ Prod.fst '' core a := by
    obtain ⟨S,ef,_,ep,eb,_⟩ := attraction a
    unfold core tube
    rw [← ef,← ep,← eb]
    exact S.covers_core _
  obtain ⟨x,hx,hb⟩ := hh
  intro h
  have hn := (h (show x ∈ slice a from ⟨hx,congrArg Prod.snd hb⟩)).2
  change x.1.1^a*x.1.2^3 = 1 at hn
  rw [hb] at hn
  simp only [one_pow,mul_one,he'] at hn
  exact Atlas.Entropy.phase_ne (by norm_num) (by norm_num) hn

theorem all_components {a : ℤ} (ha : Odd a) :
    ∃ (j : ℕ) (q : ℤ), a = q*3^j ∧ ¬ (3:ℤ) ∣ q ∧ HasComponents (slice a) (3^j) := by
  have hn : a ≠ 0 := by obtain ⟨k,hk⟩ := ha; omega
  obtain ⟨j,r,h3,he⟩ := Nat.exists_eq_pow_mul_and_not_dvd
    (Int.natAbs_ne_zero.mpr hn) 3 (by decide)
  have he' : (a.natAbs:ℤ) = r*(3:ℤ)^j := by exact_mod_cast he.trans (mul_comm _ _)
  have h : ¬ (3:ℤ) ∣ (r:ℤ) := by exact_mod_cast h3
  have ex : ∃ q : ℤ, a = wind q j ∧ ¬ (3:ℤ) ∣ q := by
    rcases le_total 0 a with ha|ha
    · rw [Int.natAbs_of_nonneg ha] at he'
      exact ⟨r,he',h⟩
    · rw [Int.natCast_natAbs,abs_of_nonpos ha] at he'
      exact ⟨-(r:ℤ),by rw [wind,neg_mul,← he',neg_neg],mt dvd_neg.mp h⟩
  obtain ⟨q,rfl,hq⟩ := ex
  exact ⟨j,q,rfl,hq,section_components ha hq⟩

/-! Fixed-point counts and least periods. -/

abbrev Grid (n : ℕ) := Fin (2^n-1) × Fin (3^n-1)

def period_point (a : ℤ) (n : ℕ) (i : Grid n) : B :=
  shear a (root (2^n-1) i.1,root (3^n-1) i.2)

theorem shear_injective (a : ℤ) : Injective (shear a) := by
  apply LeftInverse.injective (g := undo a)
  intro x
  simp [shear,undo]

theorem period_injective (a : ℤ) (n : ℕ) : Injective (period_point a n) := by
  intro i j h
  have he := shear_injective a h
  exact Prod.ext (root_injective _ (congrArg Prod.fst he))
    (root_injective _ (congrArg Prod.snd he))

theorem power_fix {d : ℕ} (hd : 1 < d) {x : Circle} :
    x^(d:ℤ) = x ↔ x^(d-1:ℕ) = 1 := by
  rw [zpow_natCast]
  have h : x^d = x^(d-1:ℕ)*x := by rw [← pow_succ,Nat.sub_add_cancel hd.le]
  rw [h]
  exact ⟨fun h => mul_right_cancel (h.trans (one_mul _).symm),fun h => by rw [h,one_mul]⟩

theorem period_range (a : ℤ) {n : ℕ} (hn : 0 < n) (x : B) :
    (base a)^[n] x = x ↔ ∃ i : Grid n, period_point a n i = x := by
  obtain ⟨b,rfl⟩ := onto_shear a x
  rw [← (conjugate' a).iterate_right, (shear_injective a).eq_iff,diag_pow]
  have h2 : (1:ℕ) < 2^n := one_lt_pow₀ (by decide) hn.ne'
  have h3 : (1:ℕ) < 3^n := one_lt_pow₀ (by decide) hn.ne'
  have f2 : b.1 ^ (2^n:ℤ) = b.1 ↔ b.1 ^ (2^n-1:ℕ) = 1 := by
    simpa using (power_fix (x:=b.1) h2)
  have f3 : b.2 ^ (3^n:ℤ) = b.2 ↔ b.2 ^ (3^n-1:ℕ) = 1 := by
    simpa using (power_fix (x:=b.2) h3)
  constructor
  · intro h
    obtain ⟨u,hu⟩ := root_onto (by omega) (f2.mp (congrArg Prod.fst h))
    obtain ⟨v,hv⟩ := root_onto (by omega) (f3.mp (congrArg Prod.snd h))
    exact ⟨(u,v),congrArg (shear a) (Prod.ext hu hv)⟩
  · rintro ⟨i,h⟩
    have h' := shear_injective a h
    apply Prod.ext
    · apply f2.mpr
      rw [← show root (2^n-1) i.1 = b.1 from congrArg Prod.fst h',root_pow]
    · apply f3.mpr
      rw [← show root (3^n-1) i.2 = b.2 from congrArg Prod.snd h',root_pow]

def fixed (a : ℤ) (n : ℕ) : Set X := {x | x ∈ core a ∧ (update a)^[n] x = x}

theorem fixed_count (a : ℤ) {n : ℕ} (hn : 0 < n) :
    Nat.card (fixed a n) = (2^n-1)*(3^n-1) := by
  have lifts (i : Grid n) := (cable_result a).1.2.2.2 n hn _
    ((period_range a hn _).mpr ⟨i,rfl⟩)
  let f := fun i : Grid n => Classical.choose (lifts i).exists
  have hf (i : Grid n) :
      f i ∈ core a ∧ (f i).1 = period_point a n i ∧ (update a)^[n] (f i) = f i :=
    Classical.choose_spec (lifts i).exists
  let g : Grid n → fixed a n := fun i => ⟨f i,(hf i).1,(hf i).2.2⟩
  have hi : Injective g := by
    intro i j he
    have h : f i = f j := congrArg Subtype.val he
    exact period_injective a n ((hf i).2.1.symm.trans ((congrArg Prod.fst h).trans (hf j).2.1))
  have hs : Surjective g := by
    rintro ⟨x,hx,h⟩
    have hp : Semiconj Prod.fst (update a) (base a) := fun _ => rfl
    have h' : (base a)^[n] x.1 = x.1 := by rw [← (hp.iterate_right n) x,h]
    obtain ⟨i,he⟩ := (period_range a hn _).mp h'
    exact ⟨i,Subtype.ext ((lifts i).unique (hf i) ⟨hx,he.symm,h⟩)⟩
  rw [← Nat.card_congr (Equiv.ofBijective g ⟨hi,hs⟩)]
  simp [Grid,Nat.card_eq_fintype_card]

theorem least_period (a : ℤ) {n : ℕ} (hn : 0 < n) :
    ∃ x ∈ fixed a n, ∀ k : ℕ, 0 < k → k < n → (update a)^[k] x ≠ x := by
  let d : ℕ := 2^n-1
  have hd : (1:ℕ) < 2^n := one_lt_pow₀ (by decide) hn.ne'
  have hd' : (0:ℝ) < d := by exact_mod_cast (show 0 < d by unfold d; omega)
  let u := Atlas.Torus.phase (1/(d:ℝ))
  have hu : u^d = 1 := by
    unfold u
    rw [phase_pow,mul_one_div,div_self hd'.ne']
    simpa using Atlas.Torus.phase_int 1
  have hp : (base a)^[n] (shear a (u,1)) = shear a (u,1) := by
    rw [← (conjugate' a).iterate_right,diag_pow]
    have he : u ^ (2^n:ℤ) = u := by simpa using (power_fix hd).mpr hu
    simp only [he,one_zpow]
  obtain ⟨x,⟨hx,hxy,h⟩,_⟩ := (cable_result a).1.2.2.2 n hn _ hp
  refine ⟨x,⟨hx,h⟩,?_⟩
  intro k hk hkn he
  have hs : Semiconj Prod.fst (update a) (base a) := fun _ => rfl
  have hg := (hs.iterate_right k) x
  rw [he,hxy,← (conjugate' a).iterate_right,diag_pow] at hg
  have he' : u ^ (2^k:ℤ) = u := congrArg Prod.fst (shear_injective a hg.symm)
  have hlo : (1:ℕ) < 2^k := one_lt_pow₀ (by decide) hk.ne'
  have hhi : (2:ℕ)^k < 2^n := pow_lt_pow_right₀ (by decide) hkn
  have hf : u ^ (2^k-1:ℕ) = 1 := (power_fix hlo).mp (by simpa using he')
  unfold u at hf
  rw [phase_pow,mul_one_div] at hf
  have h1 : (0:ℝ) < ((2^k-1:ℕ):ℝ) := by exact_mod_cast (show (0:ℕ) < 2^k-1 by omega)
  have h2 : ((2^k-1:ℕ):ℝ) < d := by exact_mod_cast (show 2^k-1 < d by unfold d; omega)
  exact Atlas.Entropy.phase_ne (div_pos h1 hd') ((div_lt_one hd').mpr h2) hf

/-! Identification with an inverse limit by consistent, separating, surjective coordinates. -/

abbrev Limit {Z : Type} (f : Z → Z) := {p : ℕ → Z // ∀ n : ℕ, f (p (n+1)) = p n}

theorem identify_limit {Y Z : Type} [TopologicalSpace Y] [CompactSpace Y]
    [TopologicalSpace Z] [T2Space Z] (f : Z → Z) (p : Y → ℕ → Z)
    (hc : ∀ i, Continuous fun x => p x i) (hs : ∀ i, Surjective fun x => p x i)
    (valid : ∀ x n, f (p x (n+1)) = p x n)
    (hi : ∀ x y, (∀ n, p x n = p y n) → x = y) :
    ∃ H : Y ≃ₜ Limit f, ∀ x, (H x).val = p x := by
  let H := fun x : Y => (⟨p x, valid x⟩ : Limit f)
  have cont : Continuous H := (continuous_pi (f:=p) hc).subtype_mk _
  have ontoH : Surjective H := by
    intro y
    let T := fun i : ℕ => {x : Y | p x i = y.val i}
    have closed (i : ℕ) : IsClosed (T i) := isClosed_eq (hc i) continuous_const
    have nested (i : ℕ) : T (i+1) ⊆ T i := by
      intro x hx
      change p x (i+1) = y.val (i+1) at hx
      change p x i = y.val i
      rw [← valid x i,hx,y.property]
    obtain ⟨x,hx⟩ := IsCompact.nonempty_iInter_of_sequence_nonempty_isCompact_isClosed T
      nested (fun i => hs i (y.val i)) (closed 0).isCompact closed
    exact ⟨x,Subtype.ext (funext fun n => mem_iInter.mp hx n)⟩
  have injH : Injective H := by
    intro x y he
    exact hi x y (fun n => congrArg (fun h : Limit f => h.val n) he)
  have ct : Continuous (Equiv.ofBijective H ⟨injH,ontoH⟩) := cont
  exact ⟨ct.homeoOfEquivCompactToT2,fun _ => rfl⟩

/-! Conjugacy of the actual attractor to the product of two power-map solenoids. -/

abbrev Hist := Limit diag

def advance (p : Hist) : Hist :=
  ⟨fun n => diag (p.val n),fun n => congrArg diag (p.property n)⟩

theorem compact_core (a : ℤ) : IsCompact (core a) := by
  obtain ⟨S,ef,_,_,eb,_⟩ := attraction a
  unfold core tube
  rw [← ef,← eb]
  exact S.core_compact

theorem invariant (a : ℤ) : update a '' core a = core a := by
  obtain ⟨S,ef,_,_,eb,_⟩ := attraction a
  unfold core tube
  rw [← ef,← eb]
  exact S.invariant

theorem autop {a : ℤ} (ha : Odd a) : ∃ f : core a ≃ₜ core a,
    ∀ x : core a, (f x).val = update a x.val := by
  letI : CompactSpace (core a) := isCompact_iff_compactSpace.mp (compact_core a)
  have bij : BijOn (update a) (core a) (core a) :=
    ⟨image_subset_iff.mp (invariant a).le,(embedding ha).mono (fun _ hx => core_subset hx),
      (invariant a).ge⟩
  have hc : Continuous (bij.equiv (update a)) := Continuous.restrict bij.mapsTo (continuous_update a)
  exact ⟨hc.homeoOfEquivCompactToT2,fun _ => rfl⟩

theorem history_conjugacy {a : ℤ} (ha : Odd a) :
    ∃ H : core a ≃ₜ Hist,
      (∀ x, (H x).val 0 = undo a x.val.1) ∧
      ∀ x y, y.val = update a x.val → H y = advance (H x) := by
  letI : CompactSpace (core a) := isCompact_iff_compactSpace.mp (compact_core a)
  obtain ⟨f,hf⟩ := autop ha
  have hs : Semiconj Subtype.val f (update a) := hf
  let g : core a → B := fun x => undo a x.val.1
  have gc : Continuous g := by unfold g undo; fun_prop
  have gs : Semiconj g f diag := by
    intro x
    unfold g
    rw [hf]
    exact conjugate a x.val.1
  let p := fun (x : core a) (n : ℕ) => g (f.symm^[n] x)
  have valid (x : core a) (n : ℕ) : diag (p x (n+1)) = p x n := by
    unfold p
    rw [iterate_succ_apply',← gs,f.apply_symm_apply]
  have sup (i : ℕ) : Surjective (fun x : core a => p x i) := by
    intro b
    have h : shear a b ∈ Prod.fst '' core a := by
      obtain ⟨S,ef,_,ep,eb,_⟩ := attraction a
      unfold core tube
      rw [← ef,← ep,← eb]
      exact S.covers_core _
    obtain ⟨y,hy,hb⟩ := h
    have hl : LeftInverse f.symm f := f.symm_apply_apply
    refine ⟨f^[i] ⟨y,hy⟩,?_⟩
    change g (f.symm^[i] (f^[i] ⟨y,hy⟩)) = b
    rw [(hl.iterate i) ⟨y,hy⟩]
    change undo a y.1 = b
    rw [hb]
    simp [undo,shear]
  have inj (x y : core a) (he : ∀ n, p x n = p y n) : x = y := by
    have hl : LeftInverse f f.symm := f.apply_symm_apply
    have est (n : ℕ) (u v : core a) (h : g u = g v) :
        dist (f^[n] u).val (f^[n] v).val ≤ (1/10:ℝ)^n * 2 := by
      have hi : Injective (undo a) := by
        apply LeftInverse.injective (g := shear a)
        intro b
        simp [shear,undo]
      have h' : u.val.1 = v.val.1 := hi h
      rw [(hs.iterate_right n) u,(hs.iterate_right n) v]
      have hu := core_subset u.property
      have hv := core_subset v.property
      obtain ⟨S,ef,_,ep,eb,eq,eD,_⟩ := attraction a
      unfold tube at hu hv
      rw [← eb] at hu hv
      have e := S.estimate n hu hv (by rw [ep]; exact h')
      rw [ef,eq,eD,mul_one] at e
      exact e
    have lim : Tendsto (fun n : ℕ => (1/10:ℝ)^n * 2) atTop (𝓝 0) := by
      simpa only [zero_mul] using (tendsto_pow_atTop_nhds_zero_of_lt_one
        (by norm_num : (0:ℝ) ≤ 1/10) (by norm_num)).mul_const (2:ℝ)
    apply Subtype.ext
    apply eq_of_dist_eq_zero
    apply le_antisymm _ dist_nonneg
    apply ge_of_tendsto lim
    apply Eventually.of_forall
    intro n
    have h := he n
    have e := est n _ _ h
    rw [(hl.iterate n) x,(hl.iterate n) y] at e
    exact e
  obtain ⟨H,h⟩ := identify_limit diag p
    (fun n => gc.comp (f.symm.continuous.iterate n)) sup valid inj
  refine ⟨H,fun x => by rw [h]; rfl,?_⟩
  intro x y he
  have hy : y = f x := Subtype.ext (he.trans (hf x).symm)
  subst y
  apply Subtype.ext
  funext n
  change (H (f x)).val n = diag ((H x).val n)
  rw [h,h]
  cases n with
  | zero => exact gs x
  | succ n =>
    rw [valid]
    unfold p
    rw [iterate_succ_apply,f.symm_apply_apply]

abbrev Solenoid (d : ℕ) := Limit (fun z : Circle => z^d)

def splitHistory : Hist ≃ₜ Solenoid 2 × Solenoid 3 where
  toFun p :=
    (⟨fun n => (p.val n).1,fun n => congrArg Prod.fst (p.property n)⟩,
      ⟨fun n => (p.val n).2,fun n => congrArg Prod.snd (p.property n)⟩)
  invFun x := ⟨fun n => (x.1.val n,x.2.val n),
    fun n => Prod.ext (x.1.property n) (x.2.property n)⟩
  left_inv _ := rfl
  right_inv _ := rfl
  continuous_toFun := by
    apply Continuous.prodMk
    · apply Continuous.subtype_mk
      exact continuous_pi fun i =>
        continuous_fst.comp ((continuous_apply i).comp continuous_subtype_val)
    · apply Continuous.subtype_mk
      exact continuous_pi fun i =>
        continuous_snd.comp ((continuous_apply i).comp continuous_subtype_val)
  continuous_invFun := by
    apply Continuous.subtype_mk
    apply continuous_pi
    intro i
    exact ((continuous_apply i).comp (continuous_subtype_val.comp continuous_fst)).prodMk
      ((continuous_apply i).comp (continuous_subtype_val.comp continuous_snd))

theorem product_conjugacy {a : ℤ} (ha : Odd a) :
    ∃ H : core a ≃ₜ Solenoid 2 × Solenoid 3,
      ∀ x y, y.val = update a x.val → ∀ n : ℕ,
        (H y).1.val n = (H x).1.val n ^ 2 ∧
        (H y).2.val n = (H x).2.val n ^ 3 := by
  obtain ⟨h,_,hs⟩ := history_conjugacy ha
  refine ⟨h.trans splitHistory,?_⟩
  intro x y he n
  have eq := congrArg (fun p : Hist => p.val n) (hs x y he)
  exact ⟨congrArg Prod.fst eq,congrArg Prod.snd eq⟩

/-! Each connected component of the slice is a six-adic solenoid. -/

theorem history_lookup {a : ℤ} (ha : Odd a) (H : core a ≃ₜ Hist)
    (h0 : ∀ x, (H x).val 0 = undo a x.val.1)
    (hs : ∀ x y, y.val = update a x.val → H y = advance (H x))
    (n : ℕ) (x : core a) (y : X) (hy : y ∈ tube) (he : (update a)^[n] y = x.val) :
    (H x).val n = undo a y.1 := by
  have sur : SurjOn (update a) (core a) (core a) := (invariant a).ge
  obtain ⟨z,hz,hzx⟩ := sur.iterate n x.property
  have hyz := (embedding ha).iterate (tube_stays a) n hy (core_subset hz) (he.trans hzx.symm)
  subst y
  have stays : MapsTo (update a) (core a) (core a) := image_subset_iff.mp (invariant a).le
  clear hzx hy
  induction n generalizing x with
  | zero =>
    change z = x.val at he
    rw [h0,he]
  | succ n ih =>
    let w : core a := ⟨(update a)^[n] z,stays.iterate n hz⟩
    rw [iterate_succ_apply'] at he
    rw [hs w x he.symm]
    change diag ((H w).val (n+1)) = undo a z.1
    rw [(H w).property]
    exact ih w rfl

theorem hist_back (p : Hist) (j n : ℕ) : diag^[j] (p.val (j+n)) = p.val n := by
  induction j with
  | zero => simp
  | succ j ih =>
    rw [iterate_succ_apply,Nat.succ_add,p.property]
    exact ih

def twist {j : ℕ} (i : Fin (3^j)) (n : ℕ) :=
  phase ((i.val:ℝ) / ((3:ℝ)^j * 3^n))

theorem twist_root {j : ℕ} (i : Fin (3^j)) (n : ℕ) :
    twist i n ^ (3^n:ℤ) = root (3^j) i := by
  rw [twist,← phase_mul_int,root]
  congr 1
  push_cast
  field_simp

theorem twist_shift {j : ℕ} (i : Fin (3^j)) (n : ℕ) :
    twist i (n+1) ^ (3:ℕ) = twist i n := by
  rw [twist,phase_pow,twist]
  congr 1
  norm_num [pow_succ]
  field_simp

def cable (q : ℤ) {j : ℕ} (i : Fin (3^j)) (n : ℕ) :=
  power_curve (3^n:ℤ) (q*2^(j+n)) (twist i n)

theorem cable_level (q : ℤ) {j : ℕ} (i : Fin (3^j)) (n : ℕ) (z : Circle) :
    strand q j n (cable q i n z) = root (3^j) i :=
  (power_curve_eq _ _ _ _).trans (twist_root i n)

theorem cable_split {q : ℤ} (hq : ¬ (3:ℤ) ∣ q) {j : ℕ} (i : Fin (3^j)) (n : ℕ) :
    ∃ g : B → Circle, Continuous g ∧ LeftInverse g (cable q i n) ∧
      ∀ b : B, strand q j n b = root (3^j) i → cable q i n (g b) = b := by
  obtain ⟨g,hg,h1,h2⟩ := power_curve_splitting (prime_exponents hq j n) (twist i n)
  exact ⟨g,hg,h1,fun b hb => h2 b (hb.trans (twist_root i n).symm)⟩

theorem cable_shift (q : ℤ) {j : ℕ} (i : Fin (3^j)) (n : ℕ) (z : Circle) :
    diag (cable q i (n+1) z) = cable q i n (z^6) := by
  simp only [cable,power_curve,diag,mul_pow,twist_shift]
  rw [← zpow_ofNat _ 2,← zpow_ofNat _ 3,← zpow_ofNat _ 6,← zpow_mul,← zpow_mul,
    ← zpow_mul,← zpow_mul,← Nat.add_assoc,pow_succ (3:ℤ),pow_succ (2:ℤ)]
  congr 2
  all_goals ring_nf

theorem thread_solenoid {q : ℤ} {j : ℕ} (ha : Odd (wind q j)) (hq : ¬ (3:ℤ) ∣ q)
    (i : Fin (3^j)) : Nonempty (parts q j i ≃ₜ Solenoid 6) := by
  let a := wind q j
  let ξ := root (3^j) i
  letI : CompactSpace (parts q j i) :=
    isCompact_iff_compactSpace.mp (thread_continuum hq j ξ).1
  obtain ⟨H,h0,hH⟩ := history_conjugacy ha
  let inc := fun x : parts q j i => (⟨x.val,((thread_iff ha ξ x.val).mp x.property).1⟩ : core a)
  have hc : Continuous inc := continuous_subtype_val.subtype_mk _
  choose g gc gl gr using cable_split hq i
  let b := fun (x : parts q j i) (n : ℕ) => (H (inc x)).val (j+n)
  let p := fun (x : parts q j i) (n : ℕ) => g n (b x n)
  have rep (x : parts q j i) (n : ℕ) : cable q i n (p x n) = b x n := by
    obtain ⟨y,⟨hy,h⟩,he⟩ := mem_iInter.mp x.property n
    apply gr n
    unfold b
    rw [history_lookup ha H h0 hH (j+n) (inc x) y hy he]
    exact h
  have cont (n : ℕ) : Continuous (fun x => p x n) :=
    (gc n).comp ((continuous_apply (j+n)).comp
      (continuous_subtype_val.comp (H.continuous.comp hc)))
  have valid (x : parts q j i) (n : ℕ) : p x (n+1) ^ 6 = p x n := by
    apply (gl n).injective
    rw [← cable_shift,rep,rep]
    unfold b
    rw [← Nat.add_assoc,(H (inc x)).property]
  have sur (n : ℕ) : Surjective (fun x => p x n) := by
    intro z
    let t := cable q i n z
    have hh : shear a t ∈ Prod.fst '' core a := by
      obtain ⟨S,ef,_,ep,eb,_⟩ := attraction a
      unfold core tube
      rw [← ef,← ep,← eb]
      exact S.covers_core _
    obtain ⟨y,hy,hb⟩ := hh
    have ht : undo a y.1 = t := by rw [hb]; simp [undo,shear]
    let x := (update a)^[j+n] y
    have stays : MapsTo (update a) (core a) (core a) := image_subset_iff.mp (invariant a).le
    have hx : x ∈ parts q j i := by
      apply (thread_iff ha ξ x).mpr
      refine ⟨stays.iterate (j+n) hy,_,(tube_stays a).iterate n (core_subset hy),
        (iterate_add_apply _ _ _ _).symm,?_⟩
      rw [label_shift]
      change strand q j n (undo a y.1) = ξ
      rw [ht]
      exact cable_level _ _ _ _
    refine ⟨⟨x,hx⟩,?_⟩
    change g n ((H (inc ⟨x,hx⟩)).val (j+n)) = z
    rw [history_lookup ha H h0 hH (j+n) _ y (core_subset hy) rfl,ht]
    exact gl n z
  have inj (x y : parts q j i) (e : ∀ n, p x n = p y n) : x = y := by
    have h : H (inc x) = H (inc y) := by
      apply Subtype.ext
      funext n
      rw [← hist_back (H (inc x)) j n,← hist_back (H (inc y)) j n]
      exact congrArg (diag^[j]) ((rep x n).symm.trans
        ((congrArg (cable q i n) (e n)).trans (rep y n)))
    exact Subtype.ext (congrArg (fun t : core a => t.val) (H.injective h))
  obtain ⟨F,_⟩ := identify_limit (fun z : Circle => z^6) p cont sur valid inj
  exact ⟨F⟩

theorem component_solenoid {a : ℤ} (ha : Odd a) {x : X} (hx : x ∈ slice a) :
    Nonempty (connectedComponentIn (slice a) x ≃ₜ Solenoid 6) := by
  obtain ⟨j,q,rfl,hq,_⟩ := all_components ha
  change Odd (wind q j) at ha
  have h := section_partition ha hq
  have hu : x ∈ ⋃ i, parts q j i := h.1 ▸ hx
  obtain ⟨i,hi⟩ := mem_iUnion.mp hu
  change Nonempty (connectedComponentIn (slice (wind q j)) x ≃ₜ Solenoid 6)
  rw [h.2.2.2 i x hi]
  exact thread_solenoid ha hq i

/-! All ten displayed windings. -/

theorem winding_1 : HasComponents (slice 1) 1 :=
  section_components (q:=1) (j:=0) ⟨0,by norm_num [wind]⟩ (by decide)

theorem winding_3 : HasComponents (slice 3) 3 :=
  section_components (q:=1) (j:=1) ⟨1,by norm_num [wind]⟩ (by decide)

theorem winding_5 : HasComponents (slice 5) 1 :=
  section_components (q:=5) (j:=0) ⟨2,by norm_num [wind]⟩ (by decide)

theorem winding_7 : HasComponents (slice 7) 1 :=
  section_components (q:=7) (j:=0) ⟨3,by norm_num [wind]⟩ (by decide)

theorem winding_9 : HasComponents (slice 9) 9 :=
  section_components (q:=1) (j:=2) ⟨4,by norm_num [wind]⟩ (by decide)

theorem winding_11 : HasComponents (slice 11) 1 :=
  section_components (q:=11) (j:=0) ⟨5,by norm_num [wind]⟩ (by decide)

theorem winding_15 : HasComponents (slice 15) 3 :=
  section_components (q:=5) (j:=1) ⟨7,by norm_num [wind]⟩ (by decide)

theorem winding_27 : HasComponents (slice 27) 27 :=
  section_components (q:=1) (j:=3) ⟨13,by norm_num [wind]⟩ (by decide)

theorem winding_45 : HasComponents (slice 45) 9 :=
  section_components (q:=5) (j:=2) ⟨22,by norm_num [wind]⟩ (by decide)

theorem winding_81 : HasComponents (slice 81) 81 :=
  section_components (q:=1) (j:=4) ⟨40,by norm_num [wind]⟩ (by decide)

#print axioms cable_result
#print axioms entropy
#print axioms disk_gap
#print axioms embedding
#print axioms connected
#print axioms all_components
#print axioms noninvariant
#print axioms fixed_count
#print axioms least_period
#print axioms product_conjugacy
#print axioms component_solenoid

end Cable
