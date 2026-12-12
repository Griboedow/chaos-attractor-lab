import ModelEntropy

/-!
Linked solenoid returns. The section in its tube coordinates is proved to be
attracting, mixing, to have dense periodic points, and to have positive
Mathlib cover entropy. The last theorem extends attraction and entropy to the
memory and radial coordinates given the collar bound proved in the paper.
-/
open Set Function Metric Dynamics Topology Filter
noncomputable section
namespace FrontierKnots

abbrev X := Circle × ℂ

def rate (d : ℕ) : ℝ := 1/(2*(d:ℝ))

def spatial (d : ℕ) (m t : ℤ) (x : X) : X :=
  (Atlas.Solenoid.base d x.1,
   ((13:ℝ)/20) • (((x.1^m):Circle):ℂ) +
    rate d • ((((x.1^t):Circle):ℂ) * x.2))

abbrev tube := Atlas.block (fun _ : Circle => (0:ℂ)) 1

def sectionCore (d : ℕ) (m t : ℤ) : Set X :=
  ⋂ n : ℕ, (spatial d m t)^[n] '' tube

theorem section_result {d : ℕ} (hd : 2 ≤ d) (m t : ℤ) :
    Atlas.Result (Atlas.Solenoid.base d) (spatial d m t)
      (fun _ => 0) 1 (rate d) := by
  have hd' : (2:ℝ) ≤ d := by exact_mod_cast hd
  have hr : 0 < rate d := by unfold rate; positivity
  have hs : rate d ≤ 1/4 := by
    unfold rate
    rw [div_le_iff₀ (by positivity)]
    linarith
  have ha : Atlas.Attracts (Atlas.Solenoid.base d) (spatial d m t)
      (fun _ => 0) 1 (rate d) := by
    refine Atlas.certify _ _ _ _ _ continuous_const ?_ zero_lt_one hr.le (by linarith)
      (Atlas.Solenoid.onto hd) (fun _ => rfl) ?_ ?_
    · unfold spatial Atlas.Solenoid.base
      fun_prop
    · intro x
      simp only [spatial, mul_zero, smul_zero, add_zero, dist_zero_right, norm_smul,
        Circle.norm_coe, Real.norm_eq_abs, abs_of_nonneg (by norm_num : (0:ℝ) ≤ 13/20)]
      linarith
    · intro x z y
      simp only [spatial, dist_add_left, dist_smul₀, Real.norm_eq_abs, abs_of_pos hr]
      rw [dist_eq_norm, ← mul_sub, norm_mul, Circle.norm_coe, one_mul, ← dist_eq_norm]
  letI : Nontrivial Circle :=
    ⟨⟨Atlas.Torus.phase (1/2), 1, Atlas.Entropy.phase_ne (by norm_num) (by norm_num)⟩⟩
  have system := Atlas.Branch.circle_system hd
  exact Atlas.Entropy.lift (Atlas.lift ha system.dynamics)
    (Atlas.Entropy.branches system) (fun _ => rfl)

theorem section_entropy {d : ℕ} (hd : 2 ≤ d) (m t : ℤ) :
    0 < coverEntropy (spatial d m t) (sectionCore d m t) :=
  (section_result hd m t).2

#print axioms section_result


abbrev Full (V : Type*) := X × V × ℝ
variable {V : Type*} [NormedAddCommGroup V] [NormedSpace ℝ V]

/-- At the end of pulse three, u = f(x) + λy and v = g(u) - x.
The last pulse evaluates f(g(u) - v) at its endpoint. -/
theorem pulses (f g : V → V) (x y : V) (a : ℝ) :
    let u := f x + a • y
    let v := g u - x
    (f (g u - v), v) = (f x, g (f x + a • y) - x) := by
  simp only [sub_sub_cancel]

/-- The extra real coordinate is 1/r - r with r the clock radius.
The precise radius interval below is the block |1/r - r| ≤ 1/4. -/
def augmented (d : ℕ) (m t : ℤ) (H : X → V) (f g : V → V) (a : ℝ)
    (p : Full V) : Full V :=
  (spatial d m t p.1,
   g (f (H p.1) + a • p.2.1) - H p.1,
   Real.exp (-1) * p.2.2)

abbrev trap (V : Type*) [NormedAddCommGroup V] : Set (Full V) :=
  tube ×ˢ (closedBall (0:V) 1 ×ˢ closedBall (0:ℝ) (1/4))

def Collar (H : X → V) (f g : V → V) (a : ℝ) : Prop :=
  ∀ x ∈ tube, ∀ y : V, ‖y‖ ≤ 1 →
    ‖g (f (H x) + a • y) - H x‖ ≤ 1/2 * ‖y‖

variable {d : ℕ} {m t : ℤ} {H : X → V} {f g : V → V} {a : ℝ}

theorem normal (h : Collar H f g a) (p : Full V) (hp : p ∈ trap V) :
    ‖(augmented d m t H f g a p).2‖ ≤ (1/2:ℝ) * ‖p.2‖ := by
  rw [Prod.norm_def, Prod.norm_def, mul_max_of_nonneg _ _ (by norm_num : (0:ℝ) ≤ 1/2)]
  apply max_le_max
  · exact h _ hp.1 _ (by simpa using hp.2.1)
  · change ‖Real.exp (-1) * p.2.2‖ ≤ _
    rw [norm_mul, Real.norm_eq_abs, abs_of_pos (Real.exp_pos _), Real.exp_neg]
    apply mul_le_mul_of_nonneg_right _ (norm_nonneg _)
    rw [inv_eq_one_div, div_le_div_iff₀ (Real.exp_pos _) (by norm_num)]
    linarith [Real.add_one_le_exp 1]

theorem inward (hd : 2 ≤ d) (h : Collar H f g a) :
    MapsTo (augmented d m t H f g a) (trap V) (interior (trap V)) := by
  obtain ⟨S, ef, _, _, eb, _⟩ := (section_result hd m t).1.1
  intro p hp
  have h1 : spatial d m t p.1 ∈ interior tube := by
    change spatial d m t p.1 ∈ interior (Atlas.block (fun _ : Circle => (0:ℂ)) 1)
    rw [← ef, ← eb]
    exact S.inward (by rw [eb]; exact hp.1)
  rw [trap, interior_prod_eq, interior_prod_eq]
  refine ⟨h1, ball_subset_interior_closedBall ?_, ball_subset_interior_closedBall ?_⟩
  · have hy : ‖p.2.1‖ ≤ 1 := by simpa using hp.2.1
    rw [mem_ball, dist_zero_right]
    exact (h _ hp.1 _ hy).trans_lt (by linarith)
  · have hw : ‖p.2.2‖ ≤ 1/4 := by simpa using hp.2.2
    rw [mem_ball, dist_zero_right]
    change ‖Real.exp (-1) * p.2.2‖ < 1/4
    rw [norm_mul, Real.norm_eq_abs, abs_of_pos (Real.exp_pos _)]
    apply lt_of_le_of_lt (mul_le_mul_of_nonneg_left hw (Real.exp_pos _).le)
    simp


theorem normal_iterates (hd : 2 ≤ d) (h : Collar H f g a)
    (p : Full V) (hp : p ∈ trap V) (n : ℕ) :
    (augmented d m t H f g a)^[n] p ∈ trap V ∧
    ‖((augmented d m t H f g a)^[n] p).2‖ ≤ (1/2:ℝ)^n := by
  induction n with
  | zero =>
    refine ⟨hp, ?_⟩
    rw [iterate_zero_apply, pow_zero, Prod.norm_def]
    have hw : ‖p.2.2‖ ≤ 1/4 := by simpa using hp.2.2
    exact max_le (by simpa using hp.2.1) (by linarith)
  | succ n ih =>
    rw [iterate_succ_apply', pow_succ']
    refine ⟨interior_subset (inward hd h ih.1), ?_⟩
    exact (normal h _ ih.1).trans (mul_le_mul_of_nonneg_left ih.2 (by norm_num))

variable [ProperSpace V]

def MemResult (P : Full V → Full V) (K : Set X) : Prop :=
  let A := K ×ˢ ({0} : Set (V × ℝ))
  A.Nonempty ∧ IsCompact A ∧ A ⊆ interior (trap V) ∧ P '' A = A ∧
    (⋂ n : ℕ, P^[n] '' trap V) = A ∧
    (∀ U, IsOpen U → A ⊆ U → ∃ N : ℕ, ∀ n ≥ N, MapsTo (P^[n]) (trap V) U) ∧
    0 < coverEntropy P A

theorem extended_result (hd : 2 ≤ d) (m t : ℤ)
    (cH : Continuous H) (cf : Continuous f) (cg : Continuous g) (h : Collar H f g a) :
    MemResult (augmented d m t H f g a) (sectionCore d m t) := by
  let T := augmented d m t H f g a
  let K := sectionCore d m t
  let A := K ×ˢ ({0} : Set (V × ℝ))
  obtain ⟨S, ef, _, _, eb, _⟩ := (section_result hd m t).1.1
  have sm : Semiconj Prod.fst T (spatial d m t) := fun _ => rfl
  have tube_eq : S.block = tube := eb
  have core_eq : S.core = K := by
    unfold K sectionCore Chaos.Trap.core Chaos.Trap.stage
    rw [tube_eq, ef]
  have sub : K ⊆ tube := by rw [← core_eq, ← tube_eq]; exact S.core_subset
  have kinv : spatial d m t '' K = K := by rw [← core_eq, ← ef]; exact S.invariant
  have exists_tube : (trap V).Nonempty := by
    obtain ⟨x,hx⟩ := S.nonempty
    refine ⟨(x,0,0), tube_eq ▸ hx, ?_, ?_⟩ <;> simp
  have cpt : IsCompact (trap V) := by
    rw [trap, ← tube_eq]
    exact S.compact.prod ((isCompact_closedBall _ _).prod (isCompact_closedBall _ _))
  have ct : Continuous T := by
    unfold T augmented spatial Atlas.Solenoid.base
    fun_prop
  let D : Chaos.Trap (Full V) :=
    ⟨T, trap V, exists_tube, cpt, ct.continuousOn, inward hd h⟩
  have key : D.core = A := by
    apply Subset.antisymm
    · intro p hp
      refine ⟨mem_iInter.mpr fun n => ?_, ?_⟩
      · obtain ⟨y,hy,rfl⟩ := mem_iInter.mp hp n
        exact ⟨y.1,hy.1,((sm.iterate_right n) y).symm⟩
      · have hb (n : ℕ) : ‖p.2‖ ≤ (1/2:ℝ)^n := by
          obtain ⟨y,hy,rfl⟩ := mem_iInter.mp hp n
          exact (normal_iterates (m:=m) (t:=t) hd h y hy n).2
        have ht := tendsto_pow_atTop_nhds_zero_of_lt_one
          (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num)
        exact norm_eq_zero.mp (le_antisymm (ge_of_tendsto' ht hb) (norm_nonneg _))
    · apply D.maximal
      · rintro ⟨x,z⟩ ⟨hx,hz⟩
        change z = 0 at hz
        subst z
        refine ⟨sub hx, ?_, ?_⟩ <;> simp
      · rintro ⟨x,z⟩ ⟨hx,hz⟩
        change z = 0 at hz
        subst z
        obtain ⟨y,hy,he⟩ := kinv.symm ▸ (show x ∈ K from hx)
        refine ⟨(y,0),⟨hy,rfl⟩,Prod.ext he ?_⟩
        have h0 := normal (d:=d) (m:=m) (t:=t) h (y,0)
          (show (y,(0:V × ℝ)) ∈ trap V from ⟨sub hy, by simp, by simp⟩)
        rw [norm_zero, mul_zero] at h0
        exact norm_eq_zero.mp (le_antisymm h0 (norm_nonneg _))
  change A.Nonempty ∧ IsCompact A ∧ A ⊆ interior D.block ∧ D.f '' A = A ∧
    D.core = A ∧
    (∀ U, IsOpen U → A ⊆ U → ∃ N : ℕ, ∀ n ≥ N, MapsTo D.f^[n] D.block U) ∧
    0 < coverEntropy T A
  rw [← key]
  refine ⟨D.core_nonempty, D.core_compact, D.core_inside, D.invariant, rfl, D.uniform, ?_⟩
  have proj : Prod.fst '' D.core = K := by
    rw [key]
    exact Subset.antisymm (by rintro _ ⟨x,hx,rfl⟩; exact hx.1)
      (fun x hx => ⟨(x,0), ⟨hx,rfl⟩, rfl⟩)
  have bound := coverEntropy_image_le_of_uniformContinuous sm uniformContinuous_fst D.core
  rw [proj] at bound
  exact (section_entropy hd m t).trans_le bound

#print axioms extended_result

/-! An elementary lower chord bound avoids any trigonometric oracle. -/
def geometric (z : ℂ) : ℕ → ℂ
  | 0 => 0
  | n+1 => geometric z n + z^n

lemma telescope (z : ℂ) (n : ℕ) : geometric z n * (z-1) = z^n-1 := by
  induction n with
  | zero => simp [geometric]
  | succ n ih => rw [geometric, add_mul, ih, pow_succ]; ring

lemma chord (z : ℂ) (hz : ‖z‖ = 1) (n : ℕ) : ‖1-z^n‖ ≤ (n:ℝ)*‖1-z‖ := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [pow_succ, show (1:ℂ)-z^n*z = (1-z^n) + z^n*(1-z) by ring]
    apply (norm_add_le _ _).trans
    rw [norm_mul, norm_pow, hz, one_pow, Nat.cast_succ]
    linarith

lemma cancellation (z : ℂ) (hz : ‖z‖ = 1) (n : ℕ) :
    ‖(n:ℂ) - geometric z n‖ ≤ (n:ℝ)^2/2 * ‖1-z‖ := by
  induction n with
  | zero => simp [geometric]
  | succ n ih =>
    rw [geometric, Nat.cast_succ, Nat.cast_succ,
        show (n:ℂ)+1-(geometric z n+z^n) = ((n:ℂ)-geometric z n)+(1-z^n) by ring]
    apply (norm_add_le _ _).trans
    linarith [chord z hz n, norm_nonneg (1-z)]

theorem separation {u v : Circle} (ne : u ≠ v) (hd : 2 ≤ d) (he : u^d = v^d) :
    2 ≤ (d:ℝ)*‖(u:ℂ)-(v:ℂ)‖ := by
  let z := (u:ℂ) / (v:ℂ)
  have hz : ‖z‖ = 1 := by simp [z]
  have hv : (v:ℂ) ≠ 0 := by
    exact norm_pos_iff.mp (by simp)
  have zn : z-1 ≠ 0 := sub_ne_zero.mpr (by
    intro eq
    exact ne (Subtype.ext ((div_eq_one_iff_eq hv).mp eq)))
  have ze : z^d = 1 := by
    have hp : (u:ℂ)^d = (v:ℂ)^d := by
      have lift (x : Circle) (n : ℕ) : (x:ℂ)^n = ((x^n:Circle):ℂ) := by
        induction n with
        | zero => simp
        | succ n ih => rw [pow_succ, ih, pow_succ]; rfl
      rw [lift, lift, he]
    rw [show z = (u:ℂ)/(v:ℂ) from rfl, div_pow, hp, div_self (pow_ne_zero d hv)]
  have sum : geometric z d = 0 := by
    exact (mul_eq_zero.mp ((telescope z d).trans (sub_eq_zero.mpr ze))).resolve_right zn
  have hc := cancellation z hz d
  rw [sum, sub_zero, Complex.norm_natCast] at hc
  have norm : ‖1-z‖ = ‖(u:ℂ)-(v:ℂ)‖ := by
    rw [show 1-z = ((v:ℂ)-(u:ℂ))/(v:ℂ) by
         unfold z; rw [sub_div, div_self hv], norm_div, Circle.norm_coe, div_one, norm_sub_rev]
  rw [norm] at hc
  have dp : (0:ℝ) < d := by exact_mod_cast (show 0<d by omega)
  apply le_of_mul_le_mul_left _ dp
  linarith

lemma coprime_angles {u v : Circle} {m α β : ℤ}
    (bezout : (d:ℤ)*α + m*β = 1) (he : u^d = v^d) (hm : u^m = v^m) : u=v := by
  have id (x : Circle) : x = (x^d)^α * (x^m)^β := by
    rw [← zpow_natCast, ← zpow_mul, ← zpow_mul, ← zpow_add, bezout, zpow_one]
  rw [id u, he, hm, ← id v]

theorem section_injective {α β : ℤ} (hd : 2 ≤ d) (bezout : (d:ℤ)*α + m*β = 1) :
    InjOn (spatial d m t) tube := by
  rintro ⟨x,u⟩ hu ⟨y,v⟩ hv he
  have base : x^d = y^d := congrArg Prod.fst he
  have out := congrArg Prod.snd he
  have hp : (0:ℝ)<d := by exact_mod_cast (show 0<d by omega)
  have rp : 0 < rate d := by unfold rate; positivity
  have H (x : Circle) : ((x:Circle):ℂ) ≠ 0 := norm_pos_iff.mp (by simp)
  have mx : x^m = y^m := by
    by_contra hn
    have power : (x^m)^d = (y^m)^d := by
      have reorder (w : Circle) : (w^m)^d = (w^d)^m := by
        rw [← zpow_natCast, ← zpow_mul, mul_comm, zpow_mul, zpow_natCast]
      rw [reorder, reorder y, base]
    have hgap := separation hn hd power
    let A := (((x^m):Circle):ℂ)
    let B := (((y^m):Circle):ℂ)
    let C := (((x^t):Circle):ℂ)*u
    let D := (((y^t):Circle):ℂ)*v
    have hc : ‖C‖ ≤ 1 := by
      simp only [C, norm_mul, Circle.norm_coe, one_mul]
      simpa [tube, Atlas.block] using hu
    have hd' : ‖D‖ ≤ 1 := by
      simp only [D, norm_mul, Circle.norm_coe, one_mul]
      simpa [tube, Atlas.block] using hv
    have eq : ((13:ℝ)/20) • (A-B) = rate d • (D-C) := by
      rw [smul_sub, smul_sub, sub_eq_sub_iff_add_eq_add, add_comm (rate d • D)]
      exact out
    have heq := congrArg norm eq
    simp only [norm_smul, Real.norm_eq_abs, abs_of_pos rp,
      abs_of_pos (by norm_num : (0:ℝ)<13/20)] at heq
    have bd : 13/20 * ‖A-B‖ ≤ rate d * 2 :=
      heq.le.trans (mul_le_mul_of_nonneg_left ((norm_sub_le D C).trans (by linarith)) rp.le)
    have bd' := mul_le_mul_of_nonneg_left bd hp.le
    have frac : (d:ℝ) * (rate d * 2) = 1 := by
      unfold rate
      field_simp
    rw [frac] at bd'
    change 2 ≤ (d:ℝ) * ‖A-B‖ at hgap
    linarith
  have e := coprime_angles bezout base mx
  subst y
  simp only [spatial, add_right_inj] at out
  have hh := (smul_right_injective ℂ rp.ne') out
  exact Prod.ext rfl (mul_left_cancel₀ (H _) hh)

#print axioms section_injective
end FrontierKnots
