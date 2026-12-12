import ModelDynamics
import Mathlib.Dynamics.TopologicalEntropy.NetEntropy
import Mathlib.Dynamics.TopologicalEntropy.Semiconj

/-!
Positive topological entropy in Mathlib's cover definition. We exhibit
exponentially many separated orbit segments at one fixed resolution,
then project from the full attractor onto the base.
-/
open Set Function Metric Dynamics ExpGrowth
open scoped ENNReal Uniformity
noncomputable section
namespace Atlas.Entropy

variable {B : Type*} [MetricSpace B] {g : B → B} {m : ℕ} {ε : ℝ}

def separated (g : B → B) (ε : ℝ) (N n : ℕ) : Prop :=
  ∃ (A : Type) (_ : Fintype A), Fintype.card A = 2^n ∧
    ∃ f : A → B, ∀ i j, i ≠ j → ∃ k < N, ε ≤ dist (g^[k] (f i)) (g^[k] (f j))

theorem positive (hm : 0 < m) (hε : 0 < ε) (h : ∀ n, separated g ε (m*n) n) :
    0 < coverEntropy g univ := by
  classical
  let U := {p : B × B | dist p.1 p.2 < ε/2}
  let u := fun n => (netMaxcard g univ U n : ℝ≥0∞)
  have hn : Monotone u := fun _ _ hle => ENat.toENNReal_mono (netMaxcard_monotone_time _ _ _ hle)
  have he : (fun n : ℕ => (2:ℝ≥0∞)^n) ≤ (fun n => u (m*n)) := by
    intro n
    obtain ⟨A,ha,hc,f,hs⟩ := h n
    let s := Finset.univ.image f
    have hi : Injective f := by
      intro i j e
      by_contra hne
      obtain ⟨k,_,hd⟩ := hs i j hne
      rw [e,dist_self] at hd
      exact hε.not_ge hd
    have hc' : s.card = 2^n := (Finset.card_image_of_injective _ hi).trans
      (Finset.card_univ.trans hc)
    have hnet : IsDynNetIn g univ U (m*n) s := by
      refine ⟨subset_univ _,?_⟩
      intro x hx y hy hxy
      obtain ⟨i,_,rfl⟩ := Finset.mem_image.mp hx
      obtain ⟨j,_,rfl⟩ := Finset.mem_image.mp hy
      obtain ⟨k,hk,hd⟩ := hs i j (fun e => hxy (congrArg f e))
      apply Set.disjoint_left.mpr
      intro z hz hz'
      have h1 : dist (g^[k] (f i)) (g^[k] z) < ε/2 := mem_ball_dynEntourage.mp hz k hk
      have h2 : dist (g^[k] (f j)) (g^[k] z) < ε/2 := mem_ball_dynEntourage.mp hz' k hk
      linarith [dist_triangle_right (g^[k] (f i)) (g^[k] (f j)) (g^[k] z)]
    have hb := ENat.toENNReal_mono hnet.card_le_netMaxcard
    rw [ENat.toENNReal_coe,hc',Nat.cast_pow,Nat.cast_ofNat] at hb
    exact hb
  have hb := expGrowthSup_monotone he
  rw [expGrowthSup_pow,hn.expGrowthSup_comp_mul hm.ne'] at hb
  have hp : 0 < ENNReal.log 2 := ENNReal.zero_lt_log_iff.mpr (by norm_num)
  apply lt_of_lt_of_le _ (netEntropyEntourage_le_coverEntropy g univ
    (Metric.dist_mem_uniformity (half_pos hε)))
  change 0 < expGrowthSup u
  by_contra! hle
  exact (hp.trans_le hb).not_ge (EReal.mul_nonpos_iff.mpr (Or.inl ⟨by positivity,hle⟩))

theorem branches [Nontrivial B] {π : Lace.I → B} (h : InverseSystem g π) :
    0 < coverEntropy g univ := by
  obtain ⟨a,b,hab⟩ := exists_pair_ne B
  let ε := dist a b / 4
  have hε : 0 < ε := div_pos (dist_pos.mpr hab) (by norm_num)
  let c : Bool → B := fun i => if i then b else a
  obtain ⟨n₀,h₀⟩ := h.returns (ball a ε) isOpen_ball ⟨a,mem_ball_self hε⟩
  obtain ⟨n₁,h₁⟩ := h.returns (ball b ε) isOpen_ball ⟨b,mem_ball_self hε⟩
  let m := n₀+n₁+1
  have hm : 0 < m := by unfold m; omega
  have step (i : Bool) (x : B) : ∃ z, dist z (c i) < ε ∧ g^[m] z = x := by
    cases i
    · exact (h₀ m (by unfold m; omega)).1 x
    · exact (h₁ m (by unfold m; omega)).1 x
  have realise (n : ℕ) (w : Fin n → Bool) :
      ∃ x, ∀ i : Fin n, dist (g^[m*i.val] x) (c (w i)) < ε := by
    induction n with
    | zero => exact ⟨a,fun i => Fin.elim0 i⟩
    | succ n ih =>
      obtain ⟨x,hx⟩ := ih (fun i => w i.succ)
      obtain ⟨z,hz,he⟩ := step (w 0) x
      refine ⟨z,fun i => ?_⟩
      cases i using Fin.cases with
      | zero => simpa using hz
      | succ j =>
        rw [Fin.val_succ,Nat.mul_succ,iterate_add_apply,he]
        exact hx j
  apply positive hm hε
  intro n
  choose f hf using realise n
  refine ⟨Fin n → Bool,inferInstance,by simp,f,?_⟩
  intro i j hij
  obtain ⟨k,hk⟩ := Function.ne_iff.mp hij
  have hd : dist (c (i k)) (c (j k)) = dist a b := by
    cases ei : i k <;> cases ej : j k <;> simp [ei,ej,c,dist_comm] at *
  refine ⟨m*k.val,Nat.mul_lt_mul_of_pos_left k.isLt hm,?_⟩
  let x := g^[m*k.val] (f i)
  let y := g^[m*k.val] (f j)
  have h1 : dist x (c (i k)) < ε := hf i k
  have h2 : dist y (c (j k)) < ε := hf j k
  have hp : dist a b = 4*ε := by unfold ε; ring
  change ε ≤ dist x y
  linarith [dist_triangle_left (c (i k)) (c (j k)) x, dist_triangle x y (c (j k))]

end Atlas.Entropy

namespace Atlas.Entropy

open Torus

theorem crossing {r : ℝ} (hr : 1 < r) (n : ℕ) {a : ℝ} (ha : a < 1/2)
    (hn : 1/2 ≤ r^n * a) : ∃ k < n, r^k * a ∈ Icc ((1/2)/r) (1/2) := by
  induction n generalizing a with
  | zero => simp only [pow_zero,one_mul] at hn; exact False.elim (ha.not_ge hn)
  | succ n ih =>
    by_cases h : 1/2 ≤ r*a
    · refine ⟨0,by omega,?_⟩
      rw [pow_zero,one_mul]
      exact ⟨(div_le_iff₀ (by linarith : 0 < r)).mpr (by linarith),ha.le⟩
    rw [pow_succ,mul_assoc] at hn
    obtain ⟨k,hk,hb⟩ := ih (lt_of_not_ge h) hn
    exact ⟨k+1,by omega,by rw [pow_succ,mul_assoc]; exact hb⟩

theorem phase_ne {x : ℝ} (hx : 0 < x) (hx' : x < 1) : phase x ≠ 1 := by
  intro he
  obtain ⟨n,hn⟩ := Circle.exp_eq_one.mp he
  have eq : x = (n:ℝ) := mul_left_cancel₀ (by positivity : 2*Real.pi ≠ 0)
    (hn.trans (mul_comm _ _))
  subst x
  have h0 : 0 < n := by exact_mod_cast hx
  have h1 : n < 1 := by exact_mod_cast hx'
  omega

theorem gap {r : ℝ} (hr : 1 < r) :
    ∃ ε : ℝ, 0 < ε ∧ ∀ x y, x-y ∈ Icc ((1/2)/r) (1/2) →
      ε ≤ dist (phase x) (phase y) := by
  let s := Icc ((1/2)/r) (1/2)
  let f := fun p : ℝ × Circle => dist (phase p.1 * p.2) p.2
  have hc : Continuous f := ((phase_cont.comp continuous_fst).mul continuous_snd).dist continuous_snd
  have hr0 : 0 < r := by linarith
  have hs : s.Nonempty := ⟨1/2,(div_le_iff₀ hr0).mpr (by linarith),le_rfl⟩
  obtain ⟨⟨a,b⟩,⟨ha,_⟩,hm⟩ :=
    (isCompact_Icc.prod (isCompact_univ (X:=Circle))).exists_isMinOn
    (hs.prod univ_nonempty) hc.continuousOn
  refine ⟨f (a,b),dist_pos.mpr ?_,?_⟩
  · have h0 : 0 < a := lt_of_lt_of_le (by positivity : 0 < (1/2)/r) ha.1
    have h1 : a < 1 := lt_of_le_of_lt ha.2 (by norm_num)
    show phase a * b ≠ b
    exact fun e => phase_ne h0 h1 (mul_right_cancel (e.trans (one_mul b).symm))
  · intro x y he
    have h : f (a,b) ≤ f (x-y,phase y) := hm ⟨he,mem_univ _⟩
    simpa [f,phase_sub] using h

theorem torus {t : ℤ} (ht : 3 ≤ t) : 0 < coverEntropy (base t) univ := by
  obtain ⟨r,h1,h,_⟩ := eigen ht
  have ht' : (3:ℝ) ≤ t := by exact_mod_cast ht
  have hr : 2 ≤ r := by
    have h3 : (t:ℝ)-r < 1 := by nlinarith
    linarith
  have hr0 : 0 < r := by linarith
  obtain ⟨ε,hε,hgap⟩ := gap h1
  have grow (x : ℝ) (k : ℕ) :
      ((base t)^[k] (line r x)).1 = phase (r^k*x) := by
    have he := travel h 1 x k
    have hb : base t 1 = 1 := by ext <;> simp [base]
    rw [iterate_fixed hb k,one_mul,one_mul] at he
    rw [he]; rfl
  apply positive (show 0 < 1 by decide) hε
  intro n
  rw [one_mul]
  let a := fun i : Fin (2^n) => (i.val:ℝ)/(2*2^n)
  let f := fun i => line r (a i)
  have hand (i j : Fin (2^n)) (hij : j < i) :
      ∃ k < n, ε ≤ dist ((base t)^[k] (f i)) ((base t)^[k] (f j)) := by
    have hi : (i.val:ℝ) < 2^n := by exact_mod_cast i.isLt
    have hj : (j.val:ℝ)+1 ≤ i.val := by exact_mod_cast (show j.val+1 ≤ i.val from hij)
    have hpos : (0:ℝ) < 2*2^n := by positivity
    have ha : a i - a j < 1/2 := by
      unfold a
      rw [← sub_div,div_lt_iff₀ hpos]
      linarith [Nat.cast_nonneg (α:=ℝ) j.val]
    have hn : 1/2 ≤ r^n*(a i - a j) := by
      unfold a
      rw [← sub_div,← mul_div_assoc,le_div_iff₀ hpos]
      have hle : r^n*1 ≤ r^n*((i.val:ℝ)-j.val) :=
        mul_le_mul_of_nonneg_left (by linarith) (by positivity)
      linarith [pow_le_pow_left₀ (by norm_num : (0:ℝ) ≤ 2) hr n]
    obtain ⟨k,hk,hb⟩ := crossing h1 n ha hn
    refine ⟨k,hk,?_⟩
    rw [Prod.dist_eq]
    apply le_max_of_le_left
    unfold f
    rw [grow,grow]
    exact hgap _ _ (by rw [← mul_sub]; exact hb)
  refine ⟨Fin (2^n),inferInstance,Fintype.card_fin _,f,?_⟩
  intro i j hne
  rcases lt_or_gt_of_ne hne with hlt | hgt
  · obtain ⟨k,hk,hd⟩ := hand j i hlt
    exact ⟨k,hk,by rw [dist_comm]; exact hd⟩
  · exact hand i j hgt

end Atlas.Entropy

namespace Atlas

variable {B E : Type*} [MetricSpace B] [NormedAddCommGroup E]

def Result (g : B → B) (F : B × E → B × E) (C : B → E) (R q : ℝ) : Prop :=
  Conclusion g F C R q ∧ 0 < coverEntropy F (⋂ n : ℕ, (F^[n] '' block C R))

namespace Entropy

theorem lift {g : B → B} {F : B × E → B × E} {C : B → E} {R q : ℝ}
    (c : Conclusion g F C R q) (h : 0 < coverEntropy g univ)
    (p : Semiconj Prod.fst F g) : Result g F C R q := by
  refine ⟨c,?_⟩
  obtain ⟨S,ef,eg,ep,eb,_⟩ := c.1
  subst F
  rw [← eb]
  have onto : Prod.fst '' S.core = univ := by
    rw [← ep]
    exact eq_univ_of_forall S.covers_core
  have bound := coverEntropy_image_le_of_uniformContinuous p uniformContinuous_fst S.core
  rw [onto] at bound
  exact h.trans_le bound

theorem graph {t a b d h c p r e : ℤ} {q w excess ripple : ℚ}
    (cert : Premises.graph t a b d h c p r e q w excess ripple) (f : ℤ) :
    Result (Torus.base t) (Torus.update t a b d h c p r e f)
      (Torus.center a b d h c p e f) ((e:ℝ)/100 + 1/20) q :=
  lift (Atlas.graph cert f) (torus cert.1) (fun _ => rfl)

theorem solenoid {d p q b a u c l m : ℕ} {r w g : ℚ}
    (cert : Premises.solenoid d p q b a u c l m r w g) (h k v f j : ℤ) :
    Result (Solenoid.base d) (Solenoid.update d b a u c l m h k v f j) (fun _ => 0) 1 r := by
  letI : Nontrivial Circle := ⟨⟨Torus.phase (1/2),1,phase_ne (by norm_num) (by norm_num)⟩⟩
  exact lift (Atlas.solenoid cert h k v f j) (branches (Branch.circle_system cert.1)) (fun _ => rfl)

theorem lace {m k u : ℕ} {D : Lace.Digits} (cert : Premises.lace m k u D) :
    Result (Lace.base k cert.2.1) (Lace.update k cert.2.1 m D) (fun _ => 0) 2 ((u:ℝ)/1000) :=
  lift (Atlas.lace cert) (branches (Branch.tent_system cert.2.1)) (fun _ => rfl)

end Entropy
end Atlas
