import Attraction
import Mathlib.Analysis.SpecialFunctions.Complex.Circle
import Mathlib.Tactic.Linarith
import Mathlib.Tactic.Positivity
import Mathlib.Tactic.FieldSimp
import Mathlib.Tactic.Ring

/-!
The actual updates in model coordinates. A uniform theorem builds the
compact trap, proves the contraction estimate and identifies the entire
fiberwise basin from the update formula.
-/

open Set Function Filter Topology Metric
noncomputable section
namespace Atlas

variable {B E : Type*} [MetricSpace B] [NormedAddCommGroup E]

def block (C : B → E) (R : ℝ) : Set (B × E) := {x | dist x.2 (C x.1) ≤ R}

/-- The witnesses include the actual skew product, so all the lifting
results in Attraction.lean apply to this same map and core. -/
def Attracts (g : B → B) (F : B × E → B × E) (C : B → E) (R q : ℝ) : Prop :=
  ∃ S : Chaos.Skew (B × E) B,
    S.f = F ∧ S.base = g ∧ S.proj = Prod.fst ∧
    S.block = block C R ∧ S.q = q ∧ S.D = 2*R ∧
    S.core.Nonempty ∧ IsCompact S.core ∧ S.core ⊆ interior (block C R) ∧
    F '' S.core = S.core ∧
    (∀ U, IsOpen U → S.core ⊆ U → ∃ N : ℕ, ∀ n ≥ N, MapsTo (F^[n]) (block C R) U) ∧
    (∀ x : B × E, ∃ y ∈ S.core, y.1 = x.1 ∧ ∀ n : ℕ,
      F^[n] y ∈ S.core ∧ dist (F^[n] x) (F^[n] y) ≤ q^n * (dist x.2 (C x.1) + R)) ∧
    (∀ M : ℝ, Tendsto (fun n : ℕ => q^n * (M+R)) atTop (𝓝 0)) ∧
    (Injective g → BijOn Prod.fst S.core univ)

theorem certify [Nonempty B] [CompactSpace B] [ProperSpace E]
    (g : B → B) (F : B × E → B × E) (C : B → E) (R q : ℝ)
    (hC : Continuous C) (hF : Continuous F)
    (hR : 0 < R) (hq : 0 ≤ q) (hq1 : q < 1)
    (onto : Surjective g) (factor : ∀ x, (F x).1 = g x.1)
    (wall : ∀ b, dist (F (b,C b)).2 (C (g b)) + q * R < R)
    (shrink : ∀ b z w, dist (F (b,z)).2 (F (b,w)).2 ≤ q * dist z w) :
    Attracts g F C R q := by
  have covers (b : B) : (b,C b) ∈ block C R := by
    change dist (C b) (C b) ≤ R
    simpa using hR.le
  have hc : IsCompact (block C R) := by
    let shift : B × E → B × E := fun x => (x.1,x.2 + C x.1)
    have hs : Continuous shift := continuous_fst.prodMk
      (continuous_snd.add (hC.comp continuous_fst))
    have he : block C R = shift '' (univ ×ˢ closedBall (0 : E) R) := by
      ext ⟨b,z⟩
      constructor
      · intro hz
        refine ⟨(b,z - C b),⟨mem_univ _, ?_⟩, ?_⟩
        · change dist (z - C b) 0 ≤ R
          rw [dist_zero_right, ← dist_eq_norm]
          exact hz
        · simp [shift]
      · rintro ⟨⟨a,w⟩,⟨_,hw⟩,he⟩
        have h1 : a = b := congrArg Prod.fst he
        have h2 : w + C a = z := congrArg Prod.snd he
        subst z b
        change dist (w + C a) (C a) ≤ R
        rw [dist_eq_norm,add_sub_cancel_right]
        simpa [mem_closedBall] using hw
    rw [he]
    exact (isCompact_univ.prod (isCompact_closedBall _ _)).image hs
  have inward : MapsTo F (block C R) (interior (block C R)) := by
    have ho : IsOpen {x : B × E | dist x.2 (C x.1) < R} :=
      isOpen_lt (continuous_snd.dist (hC.comp continuous_fst)) continuous_const
    rintro ⟨b,z⟩ hz
    apply interior_maximal (show {x : B × E | dist x.2 (C x.1) < R} ⊆ block C R from
      fun x h => le_of_lt (show dist x.2 (C x.1) < R from h)) ho
    change dist (F (b,z)).2 (C (F (b,z)).1) < R
    rw [factor]
    calc
      _ ≤ dist (F (b,z)).2 (F (b,C b)).2 + dist (F (b,C b)).2 (C (g b)) := dist_triangle _ _ _
      _ ≤ q * R + dist (F (b,C b)).2 (C (g b)) := add_le_add ((shrink b z (C b)).trans (mul_le_mul_of_nonneg_left hz hq)) le_rfl
      _ < R := by rw [add_comm]; exact wall b
  have contract {x y : B × E} (he : x.1 = y.1) :
      dist (F x) (F y) ≤ q * dist x y := by
    rcases x with ⟨b,z⟩
    rcases y with ⟨a,w⟩
    change b = a at he
    subst a
    rw [dist_prod_same_left, Prod.dist_eq, factor, factor]
    simpa [max_eq_right dist_nonneg] using shrink b z w
  let S : Chaos.Skew (B × E) B := {
    f := F
    block := block C R
    nonempty := ⟨_, covers (Classical.arbitrary B)⟩
    compact := hc
    continuous := hF.continuousOn
    inward := inward
    proj := Prod.fst
    base := g
    proj_cont := continuous_fst.continuousOn
    covers := fun b => ⟨_,covers b,rfl⟩
    onto := onto
    factor := fun x _ => factor x
    q := q
    D := 2*R
    nonneg := hq
    rate := hq1
    diameter := by
      rintro ⟨b,z⟩ hz ⟨a,w⟩ hw (e : b = a)
      subst a
      rw [dist_prod_same_left,two_mul]
      exact (dist_triangle_right z w (C b)).trans (add_le_add hz hw)
    contract := fun _ _ _ _ h => contract h }
  refine ⟨S, rfl,rfl,rfl,rfl,rfl,rfl,S.core_nonempty,S.core_compact,S.core_inside,
    S.invariant,S.uniform,?_,?_,S.graph⟩
  · intro x
    obtain ⟨y,hy,he⟩ := S.covers_core x.1
    change y.1 = x.1 at he
    have fd : dist x y ≤ dist x.2 (C x.1) + R := by
      rw [Prod.dist_eq,he,dist_self,max_eq_right dist_nonneg]
      apply (dist_triangle_right _ _ _).trans
      apply add_le_add le_rfl
      rw [← he]
      exact S.core_subset hy
    refine ⟨y,hy,he,fun n => ⟨S.stays_core.iterate n hy,?_⟩⟩
    have bound : ∀ k : ℕ, (F^[k] x).1 = (F^[k] y).1 ∧
        dist (F^[k] x) (F^[k] y) ≤ q^k * (dist x.2 (C x.1) + R) := by
      intro k
      induction k with
      | zero => simpa using And.intro he.symm fd
      | succ k ih =>
        rw [iterate_succ_apply',iterate_succ_apply',factor,factor,ih.1,pow_succ',mul_assoc]
        exact ⟨rfl,(contract ih.1).trans (mul_le_mul_of_nonneg_left ih.2 hq)⟩
    exact (bound n).2
  · intro M
    simpa only [zero_mul] using
      (tendsto_pow_atTop_nhds_zero_of_lt_one hq hq1).mul_const (M+R)

namespace Torus

abbrev Base := Circle × Circle

def base (t : ℤ) (x : Base) : Base := (x.2, x.2 ^ t / x.1)

theorem bijective (t : ℤ) : Bijective (base t) := by
  let inv : Base → Base := fun x => (x.1 ^ t / x.2, x.1)
  have hl : LeftInverse inv (base t) := fun x => by simp [base,inv]
  have hr : RightInverse inv (base t) := fun x => by simp [base,inv]
  exact ⟨hl.injective,hr.surjective⟩

def center (a b d h c p e f : ℤ) (x : Base) : ℝ :=
  let z := x.1^a * x.2^b
  let w := x.1^d * x.2^h * Circle.exp (f * Real.pi / 6)
  (1 - (e:ℝ)/100) * (2 * ((1+(z:ℂ).re)/2)^p.toNat *
      ((10+c*(w:ℂ).re)/(10+(c:ℝ))) - 1)

def update (t a b d h c p r e f : ℤ) (x : Base × ℝ) : Base × ℝ :=
  let y := base t x.1
  let C := center a b d h c p e f
  let q := (r:ℝ)/100
  (y,C y + q * (x.2 - C x.1) + ((e:ℝ)/100)*(1-q)*(y.1:ℂ).im)

/-- Includes the centered shift, degree and both angular frequencies. -/
theorem attracts {t a b d h c p r e : ℤ} {q w excess ripple : ℚ}
    (cert : Premises.graph t a b d h c p r e q w excess ripple) (f : ℤ) :
    Attracts (base t) (update t a b d h c p r e f)
      (center a b d h c p e f) ((e:ℝ)/100 + 1/20) q := by
  obtain ⟨_,_,_,_,_,he,_,eq,hq,hq',_⟩ := cert
  have he' : (0:ℝ) < e := by exact_mod_cast he
  have hqr : (q:ℝ) = (r:ℝ)/100 := by rw [eq]; push_cast; rfl
  have hq0 : (0:ℝ) ≤ q := by exact_mod_cast hq.le
  have hq1 : (q:ℝ) < 1 := by exact_mod_cast hq'
  have hc : Continuous (center a b d h c p e f) := by unfold center; fun_prop
  have hb : Continuous (base t) := by unfold base; fun_prop
  refine certify _ _ _ _ _ hc ?_ (by positivity) hq0 hq1 (bijective t).2 (fun _ => rfl) ?_ ?_
  · unfold update
    fun_prop
  · intro x
    have him : |(((base t x).1:ℂ).im)| ≤ 1 :=
      (Complex.abs_im_le_norm _).trans_eq (Circle.norm_coe _)
    have hpos : 0 ≤ (e:ℝ)/100*(1-(q:ℝ)) :=
      mul_nonneg (by positivity) (sub_nonneg.mpr hq1.le)
    simp only [update,sub_self,mul_zero,add_zero,← hqr, Real.dist_eq,
      add_sub_cancel_left,abs_mul,abs_of_pos (show (0:ℝ) < e / 100 by positivity),abs_of_pos (sub_pos.mpr hq1)]
    have hbound := mul_le_mul_of_nonneg_left him hpos
    linarith
  · intro x z y
    simp only [update,dist_add_right,dist_add_left,← hqr,← smul_eq_mul,dist_smul₀,
      dist_sub_right,Real.norm_eq_abs,abs_of_nonneg hq0]
    exact le_rfl

end Torus

namespace Solenoid

def base (d : ℕ) (x : Circle) : Circle := x ^ d

theorem onto {d : ℕ} (hd : 2 ≤ d) : Surjective (base d) := by
  have hexp (x : ℝ) (k : ℕ) : (Circle.exp x)^k = Circle.exp ((k:ℝ)*x) := by
    induction k with
    | zero => simp
    | succ k ih => rw [pow_succ, ih, Nat.cast_succ, add_mul,one_mul,Circle.exp_add]
  intro y
  refine ⟨Circle.exp (Complex.arg (y:ℂ)/d),?_⟩
  have hp : (d:ℝ) ≠ 0 := by exact_mod_cast (show d ≠ 0 by omega)
  rw [base, hexp, mul_div_cancel₀ _ hp, Circle.exp_arg]

def radius (d b : ℕ) (x : Circle) : ℝ :=
  Real.sqrt (((1 + ((b:ℝ)/100)*(x:ℂ).re)/d)^3)

def amplitude (a u l : ℕ) (h : ℤ) (y : Circle) : ℝ :=
  ((a:ℝ) + u * ((1+((y^h:Circle):ℂ).re)/2)^l)/100

def offset (d a u c l m : ℕ) (h k v f : ℤ) (x : Circle) : ℂ :=
  let y := base d x
  let rot := x^m * Circle.exp ((v * ((y^h:Circle):ℂ).im + f)/10)
  amplitude a u l h y • (rot:ℂ) + ((c:ℝ)/100) • ((y^k:Circle):ℂ)

def update (d b a u c l m : ℕ) (h k v f j : ℤ) (x : Circle × ℂ) : Circle × ℂ :=
  (base d x.1, offset d a u c l m h k v f x.1 +
    radius d b x.1 • (((x.1^j:Circle):ℂ) * x.2))

theorem offset_bound (d a u c l m : ℕ) (h k v f : ℤ) (x : Circle) :
    ‖offset d a u c l m h k v f x‖ ≤ ((a:ℝ)+u+c)/100 := by
  let y := base d x
  let z := ((y^h:Circle):ℂ)
  have hr : |z.re| ≤ 1 := (Complex.abs_re_le_norm _).trans_eq (Circle.norm_coe _)
  have hp : 0 ≤ (1+z.re)/2 := by linarith [(abs_le.mp hr).1]
  have hu : (1+z.re)/2 ≤ 1 := by linarith [(abs_le.mp hr).2]
  have ha : 0 ≤ amplitude a u l h y := by unfold amplitude; dsimp [z] at hp; positivity
  have ha' : amplitude a u l h y ≤ ((a:ℝ)+u)/100 := by
    change ((a:ℝ)+u*((1+z.re)/2)^l)/100 ≤ _
    have bound := mul_le_mul_of_nonneg_left (pow_le_one₀ (n:=l) hp hu)
      (Nat.cast_nonneg (α:=ℝ) u)
    linarith
  unfold offset
  refine (norm_add_le _ _).trans ?_
  simp only [norm_smul,Circle.norm_coe, Real.norm_eq_abs,
    abs_of_nonneg (show 0 ≤ (c:ℝ)/100 by positivity), mul_one]
  change |amplitude a u l h y| + c/100 ≤ _
  rw [abs_of_nonneg ha]
  linarith

theorem radius_bound {d b : ℕ} {r : ℚ} (hd : 2 ≤ d) (hr : 0 < r)
    (test : ((100 + (b:ℚ)) / (100*d))^3 < r^2) (x : Circle) :
    radius d b x ≤ (r:ℝ) := by
  have hd' : (0:ℝ) < d := by exact_mod_cast (show 0 < d by omega)
  have hr' : (0:ℝ) ≤ r := by exact_mod_cast hr.le
  have test' : ((100 + (b:ℝ)) / (100*d))^3 < (r:ℝ)^2 := by simpa using (Rat.cast_lt (K:=ℝ)).mpr test
  have hx : (x:ℂ).re ≤ 1 :=
    (le_abs_self _).trans ((Complex.abs_re_le_norm _).trans_eq (Circle.norm_coe _))
  have g : (1 + ((b:ℝ)/100)*(x:ℂ).re)/d ≤ (100 + (b:ℝ))/(100*d) := by
    rw [← div_div]
    exact div_le_div_of_nonneg_right (by nlinarith [mul_le_mul_of_nonneg_left hx (Nat.cast_nonneg (α:=ℝ) b)]) hd'.le
  apply Real.sqrt_le_iff.mpr
  refine ⟨hr',le_trans ?_ test'.le⟩
  exact (Odd.strictMono_pow (by decide : Odd 3)).monotone g

theorem attracts {d p q b a u c l m : ℕ} {r w g : ℚ}
    (cert : Premises.solenoid d p q b a u c l m r w g) (h k v f j : ℤ) :
    Attracts (base d) (update d b a u c l m h k v f j) (fun _ => 0) 1 r := by
  obtain ⟨hd,_,_,_,_,_,_,hr,hr1,test,hw,hw',_⟩ := cert
  have hr0' : (0:ℝ) ≤ r := by exact_mod_cast hr.le
  have hr1' : (r:ℝ) < 1 := by exact_mod_cast hr1
  refine certify _ _ _ _ _ continuous_const ?_ zero_lt_one hr0' hr1'
    (onto hd) (fun _ => rfl) ?_ ?_
  · unfold update offset amplitude radius base
    fun_prop
  · intro x
    have wall : ((a:ℝ)+u+c)/100 + (r:ℝ) < 1 := by
      have wr : ((a:ℚ)+u+c)/100+r < 1 := by
        push_cast at hw
        linarith
      simpa using (Rat.cast_lt (K:=ℝ)).mpr wr
    simp only [update,mul_zero,smul_zero,add_zero,dist_zero_right,mul_one]
    exact (add_le_add (offset_bound _ _ _ _ _ _ _ _ _ _ x) le_rfl).trans_lt wall
  · intro x z y
    simp only [update,dist_add_left,dist_smul₀,Real.norm_eq_abs,
      abs_of_nonneg (show 0 ≤ radius d b x from Real.sqrt_nonneg _)]
    rw [dist_eq_norm,← mul_sub,norm_mul,Circle.norm_coe,one_mul,← dist_eq_norm]
    exact mul_le_mul_of_nonneg_right (radius_bound hd hr test x) dist_nonneg

end Solenoid

namespace Lace

abbrev I := ↥unitInterval
abbrev V := ℝ × ℝ × ℝ
abbrev Digits := List (ℕ × ℕ × ℕ)

def cells (k i : ℕ) : Set I :=
  {t | (i:ℝ) ≤ k*(t:ℝ) ∧ (k:ℝ)*t ≤ i+1}

def lap (k : ℕ) (t : I) := min ⌊(k:ℝ)*t⌋₊ (k-1)

def branch (k i : ℕ) (t : I) : ℝ :=
  if i%2 = 0 then k*(t:ℝ)-i else 1-(k*(t:ℝ)-i)

def tent (k : ℕ) (t : I) : ℝ := branch k (lap k t) t

variable {k i j : ℕ} {t : I}

theorem lap_bound (hk : 2 ≤ k) (t : I) : lap k t < k := by
  unfold lap
  omega

theorem mem_lap (hk : 2 ≤ k) (t : I) : t ∈ cells k (lap k t) := by
  have ht : 0 ≤ (t:ℝ) := t.2.1
  have ht' : (t:ℝ) ≤ 1 := t.2.2
  have h0 : 0 ≤ (k:ℝ)*t := by positivity
  have h1 : (k:ℝ)*t ≤ k := by nlinarith
  change (lap k t:ℝ) ≤ k*(t:ℝ) ∧ (k:ℝ)*t ≤ (lap k t:ℝ)+1
  unfold lap
  constructor
  · exact (Nat.cast_le.mpr (min_le_left _ _)).trans (Nat.floor_le h0)
  rw [Nat.cast_min,← min_add_add_right]
  refine le_min (Nat.lt_floor_add_one _).le ?_
  rw [Nat.cast_sub (by omega : 1 ≤ k),Nat.cast_one,sub_add_cancel]
  exact h1

theorem adjacent (hi : t ∈ cells k i) (hj : t ∈ cells k j) (h : i < j) :
    j = i+1 ∧ (k:ℝ)*t = j := by
  have lo : (i:ℝ)+1 ≤ j := by exact_mod_cast h
  have hi' : (j:ℝ) ≤ i+1 := hj.1.trans hi.2
  exact ⟨by exact_mod_cast le_antisymm hi' lo, le_antisymm (hi.2.trans lo) hj.1⟩

theorem branch_eq (hi : t ∈ cells k i) (hj : t ∈ cells k j) (h : i < j) :
    branch k i t = branch k j t ∧ (branch k i t = 0 ∨ branch k i t = 1) := by
  obtain ⟨rfl,he⟩ := adjacent hi hj h
  push_cast at he
  unfold branch
  have h0 : i%2 = 0 ∨ i%2 = 1 := by omega
  rcases h0 with e|e
  · rw [if_pos e,if_neg (by omega : (i+1)%2 ≠ 0)]
    push_cast
    exact ⟨by linarith,Or.inr (by linarith)⟩
  · rw [if_neg (by omega : i%2 ≠ 0),if_pos (by omega : (i+1)%2 = 0)]
    push_cast
    exact ⟨by linarith,Or.inl (by linarith)⟩

theorem tent_eq (hk : 2 ≤ k) (hi : t ∈ cells k i) : tent k t = branch k i t := by
  rcases lt_trichotomy (lap k t) i with h|h|h
  · exact (branch_eq (mem_lap hk t) hi h).1
  · simp [tent,h]
  · exact (branch_eq hi (mem_lap hk t) h).1.symm

theorem edge (hk : 2 ≤ k) (hi : t ∈ cells k i) (hne : lap k t ≠ i) :
    tent k t = 0 ∨ tent k t = 1 := by
  rcases lt_or_gt_of_ne hne with h|h
  · exact (branch_eq (mem_lap hk t) hi h).2
  · rw [tent_eq hk hi]
    exact (branch_eq hi (mem_lap hk t) h).2

theorem piecewise_cont {E : Type*} [TopologicalSpace E] {u : I → E}
    (hk : 2 ≤ k) (h : ∀ i < k, ContinuousOn u (cells k i)) : Continuous u := by
  have closed (i : ℕ) : IsClosed (cells k i) :=
    (isClosed_le continuous_const (continuous_const.mul continuous_subtype_val)).inter
      (isClosed_le (continuous_const.mul continuous_subtype_val) continuous_const)
  have byParts (s : Finset ℕ) (hs : ∀ i ∈ s, i < k) :
      ContinuousOn u (⋃ i ∈ s, cells k i) := by
    induction s using Finset.induction_on with
    | empty => simp
    | @insert i s _ ih =>
      rw [Finset.set_biUnion_insert]
      exact (h i (hs _ (Finset.mem_insert_self _ _))).union_of_isClosed
        (ih fun j hj => hs _ (Finset.mem_insert_of_mem hj))
        (closed _) (isClosed_biUnion_finset (fun _ _ => closed _))
  apply continuousOn_univ.mp
  apply (byParts (Finset.range k) (fun _ hj => Finset.mem_range.mp hj)).mono
  intro t _
  exact mem_iUnion.mpr ⟨lap k t,mem_iUnion.mpr ⟨Finset.mem_range.mpr (lap_bound hk t),mem_lap hk t⟩⟩

theorem tent_cont (hk : 2 ≤ k) : Continuous (tent k) := by
  apply piecewise_cont hk
  intro i _
  have hb : Continuous (branch k i) := by unfold branch; split <;> fun_prop
  exact hb.continuousOn.congr fun _ hi => tent_eq hk hi

theorem tent_mem (hk : 2 ≤ k) (t : I) : tent k t ∈ unitInterval := by
  obtain ⟨h0,h1⟩ := mem_lap hk t
  change 0 ≤ tent k t ∧ tent k t ≤ 1
  unfold tent branch
  split <;> constructor <;> linarith

def base (k : ℕ) (hk : 2 ≤ k) (t : I) : I := ⟨tent k t,tent_mem hk t⟩

theorem onto (hk : 2 ≤ k) : Surjective (base k hk) := by
  intro t
  have hk' : (2:ℝ) ≤ k := by exact_mod_cast hk
  have hk0 : (0:ℝ) < k := by linarith
  have ht : 0 ≤ (t:ℝ) := t.2.1
  have ht' : (t:ℝ) ≤ 1 := t.2.2
  let s : I := ⟨(t:ℝ)/k, div_nonneg ht hk0.le, (div_le_iff₀ hk0).mpr (by linarith)⟩
  have he : (k:ℝ)*s = t := mul_div_cancel₀ _ hk0.ne'
  have hs : s ∈ cells k 0 := by
    change (↑(0:ℕ):ℝ) ≤ k*(s:ℝ) ∧ (k:ℝ)*s ≤ ↑(0:ℕ)+1
    simpa [he] using And.intro ht ht'
  refine ⟨s,Subtype.ext ?_⟩
  change tent k s = (t:ℝ)
  rw [tent_eq hk hs]
  simp [branch,he]

end Lace

namespace Lace

variable {k i : ℕ} {t : I}

/-- Fourth power of h(T(t))/h(t), with the endpoint values specified. -/
def ratio (k : ℕ) (t : I) : ℝ :=
  if (t:ℝ)=0 ∨ (t:ℝ)=1 then k
  else (tent k t * (1-tent k t))/((t:ℝ)*(1-t))

theorem lap_product (hk : 2 ≤ k) (hi : t ∈ cells k i) :
    tent k t * (1-tent k t) =
      ((k:ℝ)*t-i) * (1-((k:ℝ)*t-i)) := by
  rw [tent_eq hk hi]
  unfold branch
  split <;> ring

theorem ratio_cont (hk : 2 ≤ k) : Continuous (ratio k) := by
  apply piecewise_cont hk
  intro i hi
  have h0 (h : i ≠ 0) (t) (ht : t ∈ cells k i) : (t:ℝ) ≠ 0 := by
    have ip : (0:ℝ) < i := by exact_mod_cast Nat.pos_of_ne_zero h
    intro he
    have hd := ht.1
    rw [he,mul_zero] at hd
    exact ip.not_ge hd
  have h1 (h : i+1 ≠ k) (t) (ht : t ∈ cells k i) : (t:ℝ) ≠ 1 := by
    have ii : (i:ℝ)+1 < k := by exact_mod_cast (show i+1 < k by omega)
    intro he
    have hd := ht.2
    rw [he,mul_one] at hd
    exact ii.not_ge hd
  by_cases first : i=0
  · have nz := h1 (by omega)
    have c : ContinuousOn (fun t : I => (k:ℝ)*(1-k*(t:ℝ))/(1-(t:ℝ))) (cells k i) :=
      ContinuousOn.div (by fun_prop) (by fun_prop) (fun t ht => sub_ne_zero.mpr (nz t ht).symm)
    apply c.congr
    intro t ht
    dsimp [ratio]
    split
    · rename_i he
      simp [he.resolve_right (nz t ht)]
    · rename_i he
      rw [lap_product hk ht,first,Nat.cast_zero,sub_zero]
      have ht0 : (t:ℝ) ≠ 0 := fun h => he (Or.inl h)
      have ht1 := sub_ne_zero.mpr (nz t ht).symm
      field_simp
  by_cases last : i+1=k
  · have nz := h0 first
    have c : ContinuousOn (fun t : I => (k:ℝ)*(1-k*(1-(t:ℝ)))/(t:ℝ)) (cells k i) :=
      ContinuousOn.div (by fun_prop) (by fun_prop) nz
    apply c.congr
    intro t ht
    dsimp [ratio]
    split
    · rename_i he
      simp [he.resolve_left (nz t ht)]
    · rename_i he
      have hh : (i:ℝ)+1=k := by exact_mod_cast last
      have eq : (k:ℝ)*t-i = 1-k*(1-(t:ℝ)) := by linarith
      rw [lap_product hk ht,eq,sub_sub_cancel]
      have ht0 := nz t ht
      have ht1 := sub_ne_zero.mpr (show (1:ℝ) ≠ t from fun h => he (Or.inr h.symm))
      field_simp
  · have c : ContinuousOn
        (fun t : I => (tent k t * (1-tent k t))/((t:ℝ)*(1-t))) (cells k i) :=
      ContinuousOn.div ((tent_cont hk).mul (continuous_const.sub (tent_cont hk))).continuousOn
        (by fun_prop) (fun t ht => mul_ne_zero (h0 first t ht) (sub_ne_zero.mpr (h1 last t ht).symm))
    exact c.congr fun t ht => if_neg (not_or.mpr ⟨h0 first t ht,h1 last t ht⟩)

theorem ratio_bound (hk : 2 ≤ k) (t : I) : ratio k t ≤ k := by
  unfold ratio
  split
  · exact le_rfl
  · rename_i h
    have h0 : (0:ℝ) < t := lt_of_le_of_ne t.2.1 (fun e => h (Or.inl e.symm))
    have h1 : (t:ℝ) < 1 := lt_of_le_of_ne t.2.2 (fun e => h (Or.inr e))
    apply (div_le_iff₀ (mul_pos h0 (sub_pos.mpr h1))).mpr
    let i := lap k t
    let s := (k:ℝ)*t-i
    have hi : (i:ℝ)+1 ≤ k := by exact_mod_cast lap_bound hk t
    have hk' : (0:ℝ) < k := by exact_mod_cast (show 0<k by omega)
    rw [lap_product hk (mem_lap hk t)]
    apply le_of_mul_le_mul_left _ hk'
    apply sub_nonneg.mp
    have id : (k:ℝ)*(k*((t:ℝ)*(1-t))) - k*(s*(1-s)) =
        i*(1-s)^2 + (k-(i:ℝ)-1)*s^2 + i*(k-(i:ℝ)-1) := by unfold s; ring
    change 0 ≤ (k:ℝ)*(k*((t:ℝ)*(1-t))) - k*(s*(1-s))
    rw [id]
    have hrem : 0 ≤ (k:ℝ) - i - 1 := by linarith
    positivity

def root (x : ℝ) := Real.sqrt (Real.sqrt x)
def height (x : ℝ) := root (4*x*(1-x))

theorem root_le {x y : ℝ} (hy : 0 ≤ y) (h : x ≤ y^4) : root x ≤ y := by
  refine Real.sqrt_le_iff.mpr ⟨hy,Real.sqrt_le_iff.mpr ⟨sq_nonneg _,?_⟩⟩
  convert h using 1
  ring

theorem ratio_eq (hk : 2 ≤ k) (ht0 : (t:ℝ) ≠ 0) (ht1 : (t:ℝ) ≠ 1) :
    root (ratio k t) = height (tent k t) / height t := by
  have hn := mul_nonneg (tent_mem hk t).1 (sub_nonneg.mpr (tent_mem hk t).2)
  have he : ratio k t = (4*tent k t*(1-tent k t))/(4*(t:ℝ)*(1-t)) := by
    rw [ratio,if_neg (not_or.mpr ⟨ht0,ht1⟩),mul_assoc 4,mul_assoc 4,mul_div_mul_left _ _ (by norm_num)]
  rw [he]
  have hpos : 0 ≤ 4*tent k t*(1-tent k t) := by rw [mul_assoc]; exact mul_nonneg (by norm_num) hn
  unfold height root
  rw [Real.sqrt_div hpos,Real.sqrt_div (Real.sqrt_nonneg _)]

end Lace

namespace Lace

variable {k m u : ℕ} {D : Digits}

def digit (D : Digits) (i : ℕ) : V :=
  let d := D[i]?.getD (0,0,0)
  ((d.1:ℝ), (d.2.1:ℝ), (d.2.2:ℝ))

def shift (k m : ℕ) (D : Digits) (t : I) : V :=
  (height (tent k t)/m) • digit D (lap k t)

def update (k : ℕ) (hk : 2 ≤ k) (m : ℕ) (D : Digits) (x : I × V) : I × V :=
  (base k hk x.1, shift k m D x.1 + (root (ratio k x.1)/m) • x.2)

theorem shift_cont (hk : 2 ≤ k) (m : ℕ) (D : Digits) : Continuous (shift k m D) := by
  apply piecewise_cont hk
  intro i _
  have hc : Continuous (fun t => (height (tent k t)/m) • digit D i) := by
    have := tent_cont hk
    unfold height root
    fun_prop
  apply hc.continuousOn.congr
  intro t ht
  by_cases e : lap k t = i
  · simp [shift,e]
  rcases edge hk ht e with h|h <;> simp [shift,h,height,root]

theorem digit_bound (cert : Premises.lace m k u D) {i : ℕ} (hi : i < k) :
    ‖digit D i‖ ≤ (m:ℝ)-1 := by
  obtain ⟨_,_,hl,ha,_⟩ := cert
  have h : i < D.length := hl.symm ▸ hi
  have hb := List.all_eq_true.mp ha _ (List.getElem_mem h)
  simp only [Bool.and_eq_true, decide_eq_true_eq] at hb
  have bound (z : ℕ) (hz : z < m) : ‖(z:ℝ)‖ ≤ (m:ℝ)-1 := by
    rw [Real.norm_eq_abs,abs_of_nonneg (Nat.cast_nonneg _), le_sub_iff_add_le]
    exact_mod_cast hz
  simp only [digit,List.getElem?_eq_getElem h,Option.getD_some,Prod.norm_def,max_le_iff]
  exact ⟨bound _ hb.1.1,bound _ hb.1.2,bound _ hb.2⟩

theorem shift_bound (cert : Premises.lace m k u D) (t : I) :
    ‖shift k m D t‖ ≤ ((m:ℝ)-1)/m := by
  have hk := cert.2.1
  have hm : (1:ℝ) ≤ m := by exact_mod_cast (show 1 ≤ m by have := cert.1; omega)
  have he : height (tent k t) ≤ 1 :=
    root_le zero_le_one (by nlinarith [sq_nonneg (2*tent k t - 1)])
  have he0 : 0 ≤ height (tent k t)/m := div_nonneg (Real.sqrt_nonneg _) (Nat.cast_nonneg _)
  rw [shift, norm_smul,Real.norm_eq_abs,abs_of_nonneg he0]
  have h := mul_le_mul (div_le_div_of_nonneg_right he (Nat.cast_nonneg (α:=ℝ) m))
    (digit_bound cert (lap_bound hk t)) (norm_nonneg _) (by positivity)
  rwa [one_div,inv_mul_eq_div] at h

theorem root_bound (cert : Premises.lace m k u D) (t : I) :
    root (ratio k t)/m ≤ (u:ℝ)/1000 := by
  have hm : (0:ℝ) < m := by exact_mod_cast (show 0 < m by have := cert.1; omega)
  have hc := cert.2.2.2.2.2.2.1
  have hs : (k:ℝ)*1000^4 < ((m:ℝ)*u)^4 := by exact_mod_cast hc
  apply (div_le_iff₀ hm).mpr
  apply root_le (by positivity)
  apply (ratio_bound cert.2.1 t).trans
  rw [div_mul_eq_mul_div,div_pow,le_div_iff₀ (by norm_num : (0:ℝ)<1000^4),mul_comm (u:ℝ)]
  exact hs.le

theorem attracts {m k u : ℕ} {D : Digits} (cert : Premises.lace m k u D) :
    Attracts (base k cert.2.1) (update k cert.2.1 m D) (fun _ => 0) 2 ((u:ℝ)/1000) := by
  have hk := cert.2.1
  have hm : (0:ℝ) < m := by exact_mod_cast (show 0 < m by have := cert.1; omega)
  have hu : (u:ℝ) < 1000 := by exact_mod_cast cert.2.2.2.2.2.1
  refine certify _ _ _ _ _ continuous_const ?_ (by norm_num) (by positivity)
    (by linarith) (onto hk) (fun _ => rfl) ?_ ?_
  · have hb : Continuous (base k hk) := (tent_cont hk).subtype_mk _
    have hs := shift_cont hk m D
    have hr := ratio_cont hk
    unfold update root
    fun_prop
  · intro t
    have raw := cert.2.2.2.2.2.2.2
    have hw : 2*(u:ℝ)*m + ((m:ℝ)-1)*1000 < 2*(m:ℝ)*1000 := by
      have h := (Nat.cast_lt (α:=ℝ)).mpr raw
      push_cast [Nat.cast_sub (show 1 ≤ m by have := cert.1; omega)] at h
      exact h
    simp only [update, smul_zero,add_zero,dist_zero_right]
    refine (add_le_add (shift_bound cert t) le_rfl).trans_lt ?_
    field_simp
    linarith
  · intro t z y
    have hp : 0 ≤ root (ratio k t)/m := div_nonneg (Real.sqrt_nonneg _) (Nat.cast_nonneg _)
    simp only [update, dist_add_left, dist_smul₀, Real.norm_eq_abs, abs_of_nonneg hp]
    exact mul_le_mul_of_nonneg_right (root_bound cert t) dist_nonneg

end Lace

end Atlas
