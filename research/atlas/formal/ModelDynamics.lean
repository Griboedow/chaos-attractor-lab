import Models
import Mathlib.Topology.Instances.AddCircle.DenseSubgroup

/-! Base mixing, dense periodic points and lifting to the concrete attractors. -/
open Set Function Topology Filter Metric
noncomputable section
namespace Atlas
open Lace

variable {B : Type*} [MetricSpace B]

def Mixing (g : B → B) : Prop :=
  ∀ V W : Set B, IsOpen V → V.Nonempty → IsOpen W → W.Nonempty →
    ∃ N : ℕ, ∀ n ≥ N, ∃ b ∈ V, g^[n] b ∈ W

def DensePeriods (g : B → B) : Prop :=
  ∀ V : Set B, IsOpen V → V.Nonempty → ∃ b ∈ V, ∃ p : ℕ, 0 < p ∧ g^[p] b = b

/-- An interval may parametrize the base with identified endpoints. -/
def InverseSystem (g : B → B) (π : I → B) : Prop :=
  Continuous π ∧ Surjective π ∧
  ∀ x : I, ∃ u : I → I, Continuous u ∧ x ∈ range u ∧
    (∀ y, g (π (u y)) = π y) ∧ (∀ y z, dist (u y) (u z) ≤ (1/2:ℝ) * dist y z)

variable {g : B → B} {π : I → B}

theorem InverseSystem.branches (h : InverseSystem g π) (x : I) (n : ℕ) :
    ∃ u : I → I, Continuous u ∧ x ∈ range u ∧ (∀ y, g^[n] (π (u y)) = π y) ∧
      ∀ y z, dist (u y) (u z) ≤ (1/2:ℝ)^n := by
  induction n generalizing x with
  | zero =>
    refine ⟨id,continuous_id,⟨x,rfl⟩,fun _ => rfl,fun y z => ?_⟩
    rw [pow_zero,Subtype.dist_eq,Real.dist_eq]
    change |(y:ℝ)-z| ≤ 1
    rw [abs_le]
    constructor <;> linarith [unitInterval.nonneg y, unitInterval.le_one y,
      unitInterval.nonneg z,unitInterval.le_one z]
  | succ n ih =>
    obtain ⟨u,hu,⟨b,hb⟩,hgu,du⟩ := h.2.2 x
    obtain ⟨v,hv,⟨c,hc⟩,hgv,dv⟩ := ih b
    refine ⟨u ∘ v,hu.comp hv,⟨c,by simp [hc,hb]⟩,fun y => ?_,fun y z => ?_⟩
    · rw [comp_apply, iterate_succ_apply, hgu, hgv]
    · rw [pow_succ']
      exact (du _ _).trans (mul_le_mul_of_nonneg_left (dv y z) (by norm_num))

theorem InverseSystem.returns (h : InverseSystem g π) (V : Set B) (ho : IsOpen V)
    (hv : V.Nonempty) :
    ∃ N : ℕ, ∀ n ≥ N, (∀ b, ∃ z ∈ V, g^[n] z = b) ∧ (∃ z ∈ V, g^[n] z = z) := by
  obtain ⟨b,hb⟩ := hv
  obtain ⟨x,rfl⟩ := h.2.1 b
  obtain ⟨ε,hε,hball⟩ := Metric.mem_nhds_iff.mp ((ho.preimage h.1).mem_nhds (x:=x) hb)
  have ht := tendsto_pow_atTop_nhds_zero_of_lt_one (by norm_num : (0:ℝ) ≤ 1/2) (by norm_num)
  obtain ⟨N,hN⟩ := eventually_atTop.mp (ht.eventually (gt_mem_nhds hε))
  refine ⟨N,fun n hn => ?_⟩
  obtain ⟨u,hu,⟨b,rfl⟩,hgu,du⟩ := h.branches x n
  have inside (t) : u t ∈ π ⁻¹' V := hball (mem_ball.mpr ((du t b).trans_lt (hN n hn)))
  constructor
  · intro y
    obtain ⟨z,rfl⟩ := h.2.1 y
    exact ⟨_,inside z,hgu z⟩
  · obtain ⟨t,he⟩ := intermediate_value_univ₂ (a:=(0:I)) (b:=(1:I))
      (show Continuous (id : I → I) from continuous_id) hu bot_le le_top
    refine ⟨_,inside t,?_⟩
    rw [hgu]
    exact congrArg π he

theorem InverseSystem.dynamics (h : InverseSystem g π) : Mixing g ∧ DensePeriods g := by
  constructor
  · intro V W ho hv _ hw
    obtain ⟨N,hN⟩ := h.returns V ho hv
    obtain ⟨w,hw⟩ := hw
    refine ⟨N,fun n hn => ?_⟩
    obtain ⟨z,hz,hg⟩ := (hN n hn).1 w
    exact ⟨z,hz,hg.symm ▸ hw⟩
  · intro U ho hu
    obtain ⟨N,hN⟩ := h.returns U ho hu
    obtain ⟨z,hz,he⟩ := (hN (N+1) (by omega)).2
    exact ⟨z,hz,N+1,by omega,he⟩
end Atlas

namespace Atlas
open Lace

namespace Branch
variable {k i : ℕ}

def turn (e : Prop) [Decidable e] (s : ℝ) := if e then s else 1-s

def inverse (k i : ℕ) (e : Prop) [Decidable e] (x : I) := (i + turn e x)/k

theorem inverse_law (hk : 2 ≤ k) (i : ℕ) (e : Prop) [Decidable e] (x : I) :
    (k:ℝ)*inverse k i e x = (i:ℝ) + turn e x :=
  mul_div_cancel₀ _ (by exact_mod_cast (show k ≠ 0 by omega))

theorem inverse_mem (hk : 2 ≤ k) (hi : i < k) (e : Prop) [Decidable e] (x : I) :
    inverse k i e x ∈ unitInterval := by
  have hp : (0:ℝ)<k := by exact_mod_cast (show 0<k by omega)
  have he : (i:ℝ)+1 ≤ k := by exact_mod_cast hi
  change 0 ≤ inverse k i e x ∧ inverse k i e x ≤ 1
  unfold inverse turn
  split <;> constructor
  all_goals first | apply div_nonneg _ hp.le | apply (div_le_iff₀ hp).mpr
  all_goals linarith [unitInterval.nonneg x,unitInterval.le_one x,Nat.cast_nonneg (α:=ℝ) i]

def lift (hk : 2 ≤ k) (hi : i < k) (e : Prop) [Decidable e] (x : I) : I :=
  ⟨inverse k i e x,inverse_mem hk hi e x⟩

theorem continuous_lift (hk : 2 ≤ k) (hi : i < k) (e : Prop) [Decidable e] :
    Continuous (lift hk hi e) := by
  apply Continuous.subtype_mk
  unfold inverse turn
  split <;> fun_prop

theorem half (hk : 2 ≤ k) (hi : i < k) (e : Prop) [Decidable e] (x y : I) :
    dist (lift hk hi e x) (lift hk hi e y) ≤ (1/2:ℝ)*dist x y := by
  rw [Subtype.dist_eq,Subtype.dist_eq,Real.dist_eq,Real.dist_eq]
  have h2 : (2:ℝ) ≤ k := by exact_mod_cast hk
  have hp : (0:ℝ) < k := by linarith
  change |inverse k i e x - inverse k i e y| ≤ _
  rw [inverse,inverse,← sub_div,add_sub_add_left_eq_sub,abs_div,abs_of_pos hp]
  have hd : |turn e x - turn e y| = |(x:ℝ)-y| := by
    unfold turn
    split
    · rfl
    · rw [sub_sub_sub_cancel_left,abs_sub_comm]
  rw [hd, div_le_iff₀ hp]
  nlinarith [mul_le_mul_of_nonneg_left h2 (abs_nonneg ((x:ℝ)-y))]

theorem covers (hk : 2 ≤ k) (hi : i < k) (e : Prop) [Decidable e] (x : I)
    (hx : x ∈ cells k i) : x ∈ range (lift hk hi e) := by
  let s := (k:ℝ)*x-i
  have hs : turn e s ∈ unitInterval := by
    change 0 ≤ turn e s ∧ turn e s ≤ 1
    unfold turn s
    split <;> constructor <;> linarith [hx.1,hx.2]
  let t : I := ⟨_,hs⟩
  have he : turn e t = s := by
    change turn e (turn e s) = s
    unfold turn
    split <;> ring
  refine ⟨t,Subtype.ext ?_⟩
  change inverse k i e t = x
  rw [inverse,he,div_eq_iff (by exact_mod_cast (show k ≠ 0 by omega) : (k:ℝ) ≠ 0)]
  unfold s
  ring

theorem to_cell (hk : 2 ≤ k) (hi : i < k) (e : Prop) [Decidable e] (x : I) :
    lift hk hi e x ∈ cells k i := by
  change (i:ℝ) ≤ k * inverse k i e x ∧ (k:ℝ) * inverse k i e x ≤ i+1
  rw [inverse_law hk]
  unfold turn
  split <;> constructor <;> linarith [unitInterval.nonneg x,unitInterval.le_one x]

theorem tent_system (hk : 2 ≤ k) : InverseSystem (Lace.base k hk) id := by
  refine ⟨continuous_id,surjective_id,fun x => ?_⟩
  let i := lap k x
  have hi := lap_bound hk x
  refine ⟨lift hk hi (i%2 = 0),continuous_lift _ _ _,
    covers hk hi _ x (mem_lap hk x),?_,half _ _ _⟩
  intro t
  apply Subtype.ext
  change tent k (lift hk hi (i%2 = 0) t) = (t:ℝ)
  rw [tent_eq hk (to_cell hk hi _ t)]
  unfold branch
  simp only [lift,inverse_law hk]
  unfold turn i
  split <;> ring

def circle (x : I) := Circle.exp (2*Real.pi*(x:ℝ))

theorem circle_onto : Surjective circle := by
  intro z
  let a := Complex.arg (z:ℂ)
  have ha : -Real.pi < a := Complex.neg_pi_lt_arg _
  have hb : a ≤ Real.pi := Complex.arg_le_pi _
  have hp : 0 < 2*Real.pi := by positivity
  have choose : ∃ t : ℝ, 0 ≤ t ∧ t ≤ 2*Real.pi ∧ Circle.exp t = z := by
    by_cases h : 0 ≤ a
    · exact ⟨a,h,by linarith,Circle.exp_arg _⟩
    · exact ⟨a + 2*Real.pi,by linarith,by linarith,(Circle.exp_add_two_pi _).trans (Circle.exp_arg _)⟩
  obtain ⟨t,h0,h1,he⟩ := choose
  let x : I := ⟨t/(2*Real.pi),div_nonneg h0 hp.le,(div_le_iff₀ hp).mpr (by linarith)⟩
  refine ⟨x,?_⟩
  change Circle.exp (2*Real.pi*(t/(2*Real.pi))) = z
  rw [mul_div_cancel₀ _ hp.ne',he]

theorem circle_system (hk : 2 ≤ k) :
    InverseSystem (Solenoid.base k) circle := by
  refine ⟨by unfold circle; fun_prop,circle_onto,fun x => ?_⟩
  have hi := lap_bound hk x
  refine ⟨lift hk hi True,continuous_lift _ _ _,covers hk hi _ x (mem_lap hk x),?_,half _ _ _⟩
  intro t
  have hexp (x : ℝ) (n : ℕ) : (Circle.exp x)^n = Circle.exp ((n:ℝ)*x) := by
    induction n with
    | zero => simp
    | succ n ih => rw [pow_succ, ih, Nat.cast_succ, add_mul,one_mul,Circle.exp_add]
  unfold circle Solenoid.base
  rw [hexp,Circle.exp_eq_exp]
  refine ⟨↑(lap k x),?_⟩
  change (k:ℝ)*(2*Real.pi*inverse k (lap k x) True t) = _
  rw [mul_left_comm,inverse_law hk,turn,if_pos trivial]
  push_cast
  ring

end Branch
end Atlas

namespace Atlas.Torus

def phase (x : ℝ) := Circle.exp (2 * Real.pi * x)
theorem phase_cont : Continuous phase := by unfold phase; fun_prop
theorem phase_onto : Surjective phase := by
  intro z
  obtain ⟨x,hx⟩ := Branch.circle_onto z
  exact ⟨x,hx⟩
theorem phase_add (x y : ℝ) : phase (x+y) = phase x * phase y := by
  simp [phase,mul_add]
theorem phase_sub (x y : ℝ) : phase (x-y) = phase x / phase y := by
  simp [phase,mul_sub]
theorem phase_int (n : ℤ) : phase n = 1 := Circle.exp_two_pi_mul_int n
theorem phase_mul_int (n : ℤ) (x : ℝ) : phase (n*x) = phase x ^ n := by
  unfold phase
  rw [mul_left_comm,← zsmul_eq_mul]
  exact map_zsmul Circle.expHom n _

theorem finite_grid {N : ℤ} (hN : 0 < N) :
    (range (fun a : ℤ => phase (a/N))).Finite := by
  apply ((finite_Ico 0 N).image (fun a : ℤ => phase (a/N))).subset
  rintro _ ⟨a,rfl⟩
  refine ⟨a%N,⟨Int.emod_nonneg _ hN.ne', Int.emod_lt_of_pos _ hN⟩,?_⟩
  have he : ((a%N:ℤ):ℝ) + N*((a/N:ℤ):ℝ) = a := by exact_mod_cast Int.emod_add_mul_ediv a N
  have hr : (N:ℝ) ≠ 0 := by exact_mod_cast hN.ne'
  have eq : (a:ℝ)/N = ((a%N:ℤ):ℝ)/N + ((a/N:ℤ):ℝ) := by
    field_simp
    linarith
  dsimp only
  rw [eq,phase_add,phase_int,mul_one]

theorem periodic_of_finite {t : ℤ} {s : Set Base} (hs : s.Finite) (h : MapsTo (base t) s s)
    {x : Base} (hx : x ∈ s) : ∃ n : ℕ, 0 < n ∧ (base t)^[n] x = x := by
  let u := fun n : ℕ => (base t)^[n] x
  have su : range u ⊆ s := by
    rintro _ ⟨i,rfl⟩
    exact h.iterate i hx
  have ni : ¬Injective u := fun hi => (infinite_range_of_injective hi) (hs.subset su)
  have ex : ∃ i j : ℕ, i < j ∧ u i = u j := by
    unfold Injective at ni
    push_neg at ni
    obtain ⟨i,j,e,ne⟩ := ni
    rcases lt_or_gt_of_ne ne with hn|hn
    · exact ⟨i,j,hn,e⟩
    · exact ⟨j,i,hn,e.symm⟩
  obtain ⟨i,j,hij,he⟩ := ex
  refine ⟨j-i,by omega,(bijective t).1.iterate i ?_⟩
  rw [← iterate_add_apply,Nat.add_sub_of_le hij.le]
  exact he.symm

theorem dense_periodic (t : ℤ) : DensePeriods (base t) := by
  intro U ho hu
  let q := fun r : ℚ => phase r
  have hd : DenseRange q :=
    phase_onto.denseRange.comp (Rat.denseRange_cast (𝕜:=ℝ)) phase_cont
  obtain ⟨⟨a,b⟩,hx⟩ := (hd.prodMap hd).exists_mem_open ho hu
  let N : ℤ := a.den*b.den
  have hN : 0 < N := by unfold N; have := a.den_pos; have := b.den_pos; positivity
  let s := range (fun a : ℤ => phase (a/N))
  have hs : s.Finite := finite_grid hN
  have step : MapsTo (base t) (s ×ˢ s) (s ×ˢ s) := by
    rintro ⟨x,y⟩ ⟨⟨i,hi⟩,⟨j,hj⟩⟩
    change phase (i/N) = x at hi
    change phase (j/N) = y at hj
    subst x y
    refine ⟨⟨j,rfl⟩,⟨t*j-i,?_⟩⟩
    change phase _ = phase (j / N)^t / phase (i / N)
    push_cast
    rw [sub_div,mul_div_assoc,phase_sub,phase_mul_int]
  refine ⟨_,hx,periodic_of_finite (hs.prod hs) step ?_⟩
  change (q a,q b) ∈ (s ×ˢ s)
  have ha : (a.den:ℝ) ≠ 0 := by exact_mod_cast a.den_ne_zero
  have hb : (b.den:ℝ) ≠ 0 := by exact_mod_cast b.den_ne_zero
  refine ⟨⟨a.num*b.den,?_⟩,⟨b.num*a.den,?_⟩⟩
  all_goals
    simp only [N,q,Int.cast_mul,Int.cast_natCast,Rat.cast_def]
    congr 1
    field_simp

end Atlas.Torus

namespace Atlas.Torus

theorem eigen {t : ℤ} (ht : 3 ≤ t) :
    ∃ r : ℝ, 1 < r ∧ r * (t-r) = 1 ∧ Irrational r := by
  have ht' : (3:ℝ) ≤ t := by exact_mod_cast ht
  let f := fun x : ℝ => x*(t-x)
  have he : (1:ℝ) ∈ Icc (f t) (f 1) := by
    unfold f
    constructor <;> linarith
  obtain ⟨r,⟨hr,hr'⟩,eq⟩ := intermediate_value_Icc' (by linarith : (1:ℝ) ≤ t)
    (show ContinuousOn f _ by unfold f; fun_prop) he
  change r*(t-r) = 1 at eq
  have h1 : 1 < r := lt_of_le_of_ne hr (by intro h; rw [← h] at eq; linarith)
  have h2 : (0:ℝ) < t-r := by nlinarith
  have h3 : (t:ℝ)-r < 1 := by nlinarith
  refine ⟨r,h1,eq,?_⟩
  have no (n : ℕ) (hn : 0 < n) (a : ℤ) (ha : (n:ℝ)*r = a) : False := by
    induction n using Nat.strong_induction_on generalizing a with
    | h n ih =>
      let b : ℤ := n*t-a
      have bn : (b:ℝ) = n*((t:ℝ)-r) := by unfold b; push_cast; nlinarith
      have bn0 : 0 < b := by
        have : (0:ℝ) < b := by rw [bn]; positivity
        exact_mod_cast this
      have bn1 : b < (n:ℤ) := by
        have : (b:ℝ) < n := by
          rw [bn]; exact mul_lt_of_lt_one_right (by positivity) h3
        exact_mod_cast this
      refine ih b.toNat (by omega) (by omega) n ?_
      rw [← Int.cast_natCast,Int.toNat_of_nonneg bn0.le,bn]
      push_cast
      rw [mul_assoc, mul_comm ((t:ℝ)-r),eq,mul_one]
  rintro ⟨a,ha⟩
  apply no a.den a.den_pos a.num
  rw [← ha,Rat.cast_def,mul_div_cancel₀ _ (by exact_mod_cast a.den_ne_zero)]

def line (r s : ℝ) : Base := (phase s,phase (r*s))

theorem line_hits {r : ℝ} (hr : Irrational r) (V : Set Base) (ho : IsOpen V)
    (hv : V.Nonempty) (x : Base) : ∃ s, x * line r s ∈ V := by
  obtain ⟨⟨z,w⟩,hz⟩ := hv
  obtain ⟨a,ha⟩ := phase_onto (z/x.1)
  have hz' : x.1*phase a = z := by rw [ha,mul_div_cancel]
  let h := fun y : AddCircle (1:ℝ) => x.2 * (phase (r*a)*AddCircle.toCircle y)
  have hc : Continuous h := continuous_const.mul (continuous_const.mul AddCircle.continuous_toCircle)
  have hs : Surjective h := by
    intro u
    obtain ⟨b,hb⟩ := phase_onto (u/(x.2*phase (r*a)))
    refine ⟨b,?_⟩
    unfold h
    rw [AddCircle.toCircle_apply_mk,div_one,← mul_assoc]
    change x.2*phase (r*a)*phase b = u
    rw [hb,mul_div_cancel]
  have hd : DenseRange (fun n : ℤ => n • (r:AddCircle (1:ℝ))) :=
    AddCircle.denseRange_zsmul_coe_iff.mpr (by simpa using hr)
  have hm := hs.denseRange.comp hd hc
  obtain ⟨n,hn⟩ := hm.exists_mem_open
    (ho.preimage (show Continuous (fun t => (z,t)) by fun_prop)) ⟨w,hz⟩
  refine ⟨a+n,?_⟩
  change (x.1*phase (a+n),x.2*phase (r*(a+n))) ∈ V
  change (z,x.2*(phase (r*a)*AddCircle.toCircle (n • (r:AddCircle (1:ℝ))))) ∈ V at hn
  rw [← AddCircle.coe_zsmul,zsmul_eq_mul,AddCircle.toCircle_apply_mk,div_one] at hn
  rw [phase_add,phase_int,mul_one,hz',mul_add,phase_add,mul_comm r (n:ℝ)]
  exact hn

theorem progress {r : ℝ} {t : ℤ} (h : r * (t-r) = 1) (x : Base) (s : ℝ) :
    base t (x * line r s) = base t x * line r (r*s) := by
  apply Prod.ext
  · rfl
  change (x.2 * phase (r*s))^t / (x.1 * phase s) =
    (x.2^t/x.1)*phase (r*(r*s))
  have he : r*(r*s) = t*(r*s) - s := by nlinarith [congrArg (· * s) h]
  rw [he,phase_sub,phase_mul_int,mul_zpow]
  exact mul_div_mul_comm _ _ _ _

theorem travel {r : ℝ} {t : ℤ} (h : r * (t-r) = 1) (x : Base) (s : ℝ) (n : ℕ) :
    (base t)^[n] (x * line r s) = (base t)^[n] x * line r (r^n * s) := by
  induction n with
  | zero => simp
  | succ n ih =>
    rw [iterate_succ_apply',iterate_succ_apply',ih,progress h,pow_succ',mul_assoc]

theorem mixing {t : ℤ} (ht : 3 ≤ t) : Mixing (base t) := by
  obtain ⟨r,h1,h,hr⟩ := eigen ht
  intro U V ho hu hv hw
  obtain ⟨x,hx⟩ := hu
  let W := fun s : ℝ => {y : Base | y * line r s ∈ V}
  have hw' : ∀ s, IsOpen (W s) := fun s => hv.preimage (continuous_id.mul continuous_const)
  have cover : (univ : Set Base) ⊆ ⋃ s, W s := fun y _ => mem_iUnion.mpr (line_hits hr V hv hw y)
  obtain ⟨S,hS⟩ := isCompact_univ.elim_finite_subcover W hw' cover
  have htend : Tendsto (fun n : ℕ => (r⁻¹)^n) atTop (𝓝 0) :=
    tendsto_pow_atTop_nhds_zero_of_lt_one (inv_nonneg.mpr (by linarith))
      (inv_lt_one_of_one_lt₀ h1)
  have early : ∀ᶠ n : ℕ in atTop, ∀ s ∈ S, x * line r ((r⁻¹)^n * s) ∈ U := by
    apply S.eventually_all.mpr
    intro s _
    have c : Continuous (fun z => x * line r (z*s)) := by unfold line; have := phase_cont; fun_prop
    have mem : x * line r (0*s) ∈ U := by
      have e : line r 0 = 1 := by ext <;> simp [line,phase]
      simpa [e] using hx
    exact (c.continuousAt.tendsto.comp htend).eventually (ho.eventually_mem mem)
  obtain ⟨N,hN⟩ := eventually_atTop.mp early
  refine ⟨N,fun n hn => ?_⟩
  obtain ⟨s,hsub⟩ := mem_iUnion.mp (hS (mem_univ ((base t)^[n] x)))
  obtain ⟨hs,hV⟩ := mem_iUnion.mp hsub
  refine ⟨_,hN n hn s hs,?_⟩
  have hr0 : r ≠ 0 := by linarith
  rw [travel h,inv_pow,← mul_assoc,mul_inv_cancel₀ (pow_ne_zero n hr0),one_mul]
  exact hV

end Atlas.Torus

namespace Atlas

variable {B E : Type*} [MetricSpace B] [NormedAddCommGroup E]

/-- Every sufficiently late iterate joins any two relative open sets
of the very same maximal invariant set that attracts the tube. -/
def Conclusion (g : B → B) (F : B × E → B × E) (C : B → E) (R q : ℝ) : Prop :=
  let K := ⋂ n : ℕ, (F^[n] '' block C R)
  Attracts g F C R q ∧
  (∀ U V, IsOpen U → (K ∩ U).Nonempty → IsOpen V → (K ∩ V).Nonempty →
    ∃ N : ℕ, ∀ n ≥ N, ∃ x ∈ K ∩ U, F^[n] x ∈ K ∩ V) ∧
  (∀ U, IsOpen U → (K ∩ U).Nonempty → ∃ x ∈ K ∩ U, ∃ p : ℕ, 0 < p ∧ F^[p] x = x) ∧
  (∀ (p : ℕ), 0 < p → ∀ b, g^[p] b = b → ∃! x, x ∈ K ∧ x.1 = b ∧ F^[p] x = x)

theorem lift {g : B → B} {F : B × E → B × E} {C : B → E} {R q : ℝ}
    (attr : Attracts g F C R q) (hb : Mixing g ∧ DensePeriods g) :
    Conclusion g F C R q := by
  refine ⟨attr,?_⟩
  obtain ⟨S,ef,eg,ep,eb,_⟩ := attr
  subst F g
  rw [← eb]
  exact ⟨fun _ _ ho hu hv hw => S.mixing hb.1 ho hu hv hw,
    fun _ ho hu => S.dense_periodic hb.2 ho hu,
    fun _ hp _ he => by rw [← ep]; exact S.periodic_lift hp he⟩

theorem graph {t a b d h c p r e : ℤ} {q w excess ripple : ℚ}
    (cert : Premises.graph t a b d h c p r e q w excess ripple) (f : ℤ) :
    Conclusion (Torus.base t) (Torus.update t a b d h c p r e f)
      (Torus.center a b d h c p e f) ((e:ℝ)/100 + 1/20) q :=
  lift (Torus.attracts cert f) ⟨Torus.mixing cert.1,Torus.dense_periodic t⟩

theorem solenoid {d p q b a u c l m : ℕ} {r w g : ℚ}
    (cert : Premises.solenoid d p q b a u c l m r w g) (h k v f j : ℤ) :
    Conclusion (Solenoid.base d) (Solenoid.update d b a u c l m h k v f j) (fun _ => 0) 1 r :=
  lift (Solenoid.attracts cert h k v f j) (Branch.circle_system cert.1).dynamics

theorem lace {m k u : ℕ} {D : Lace.Digits} (cert : Premises.lace m k u D) :
    Conclusion (Lace.base k cert.2.1) (Lace.update k cert.2.1 m D) (fun _ => 0) 2 ((u:ℝ)/1000) :=
  lift (Lace.attracts cert) (Branch.tent_system cert.2.1).dynamics

end Atlas
