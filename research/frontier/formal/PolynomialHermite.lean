import PolynomialSimultaneous

/-! Exact Hermite interpolation for arbitrary separated centers. -/
open Function Filter Topology Finset
noncomputable section
namespace PolynomialWindow.Hermite
variable {I : Type*} [Fintype I] [DecidableEq I] (c : I → ℝ)

def V (s : Finset I) (y : ℝ) := ∏ j ∈ s, (y-c j)^2
def coef (i : I) (s : Finset I) := ∑ j ∈ s, (c i-c j)⁻¹
def D (i : I) := V c (univ.erase i) (c i)
def weight (i : I) (y : ℝ) := V c (univ.erase i) y / D c i
def basis (i : I) (y : ℝ) := (1-2*coef c i (univ.erase i)*(y-c i))*weight c i y

omit [Fintype I] [DecidableEq I] in
theorem vc (s : Finset I) : Continuous (V c s) := by
  unfold V
  apply continuous_finset_prod
  intro i _
  fun_prop

variable (sep : ∀ i j, i ≠ j → 1 ≤ |c i-c j|)
include sep

omit [Fintype I] [DecidableEq I] in
theorem ne (i j : I) (h : i ≠ j) : c i-c j ≠ 0 := by
  intro he
  have hh := sep i j h
  rw [he,abs_zero] at hh
  linarith

theorem nz (i : I) : D c i ≠ 0 := by
  apply prod_ne_zero_iff.mpr
  intro j hj
  exact pow_ne_zero _ (ne c sep i j (ne_of_mem_erase hj).symm)

omit [Fintype I] in
theorem expand (i : I) (s : Finset I) (hi : i ∉ s) :
    ∃ R : ℝ → ℝ, Continuous R ∧ ∀ y, V c s y =
      V c s (c i)*(1+2*coef c i s*(y-c i)) + (y-c i)^2*R y := by
  induction s using Finset.induction_on with
  | empty => exact ⟨fun _ => 0,continuous_const,by simp [V,coef]⟩
  | @insert j s hj ih =>
    obtain ⟨hij,his⟩ := not_or.mp (mt mem_insert.mpr hi)
    obtain ⟨R,hR,he⟩ := ih his
    have hu := ne c sep i j hij
    refine ⟨fun y => R y*(y-c j)^2 + V c s (c i)*
      (1+2*coef c i s*(y-c i)+4*(c i-c j)*coef c i s),by fun_prop,?_⟩
    intro y
    have hv (x) : V c (insert j s) x = (x-c j)^2*V c s x := prod_insert hj
    have hc : coef c i (insert j s) = (c i-c j)⁻¹ + coef c i s := sum_insert hj
    rw [hv,hv,hc,he y]
    field_simp
    ring

theorem factor (i j : I) :
    ∃ R : ℝ → ℝ, Continuous R ∧ ∀ y, basis c j y =
      (if j = i then 1 else 0) + (y-c i)^2*R y := by
  have hd := nz c sep j
  by_cases h : j = i
  · subst j
    obtain ⟨R,hR,he⟩ := expand c sep i (univ.erase i) (notMem_erase i _)
    let a := coef c i (univ.erase i)
    refine ⟨fun y => (1-2*a*(y-c i))*R y/D c i - 4*a^2,by fun_prop,?_⟩
    intro y
    simp only [basis,weight,if_true]
    rw [he y]
    change (1-2*a*(y-c i))*((D c i*(1+2*a*(y-c i))+(y-c i)^2*R y)/D c i) = _
    field_simp
    ring
  let s := univ.erase j
  have hm : i ∈ s := mem_erase.mpr ⟨Ne.symm h,mem_univ _⟩
  refine ⟨fun y => (1-2*coef c j s*(y-c j))*V c (s.erase i) y/D c j,?_,?_⟩
  · have hc := vc c (s.erase i)
    fun_prop
  intro y
  have he : V c s y = (y-c i)^2*V c (s.erase i) y :=
    (mul_prod_erase s (fun a => (y-c a)^2) hm).symm
  simp only [basis,weight,if_neg h]
  change (1-2*coef c j s*(y-c j))*(V c s y/D c j) = _
  rw [he]
  ring

def value (t : Param I) (i : I) := c i - t.1/D c i*t.2 i
def H (t : Param I) (y : ℝ) := ∑ i, value c t i * basis c i y

theorem interpolation (i : I) :
    ∃ R : Param I → ℝ → ℝ, Continuous (uncurry R) ∧ ∀ t y, H c t y =
      value c t i + (y-c i)^2*R t y := by
  choose R hc he using factor c sep i
  refine ⟨fun t y => ∑ j, value c t j*R j y,?_,?_⟩
  · apply continuous_finset_sum
    intro j _
    have hr := hc j
    unfold value
    fun_prop
  intro t y
  unfold H
  simp only [he,mul_add,sum_add_distrib,mul_ite,mul_one,mul_zero,
    sum_ite_eq',mem_univ,if_true,mul_sum]
  congr 1
  apply sum_congr rfl
  intro j _
  ring

def family : Family I where
  center := c
  sep := sep
  D := D c
  nonzero := nz c sep
  A := V c univ
  H := H c
  weight := weight c
  rem := fun i => (interpolation c sep i).choose
  cw := fun i => (vc c _).div_const _
  cr := fun i => (interpolation c sep i).choose_spec.1
  norm := fun i => div_self (nz c sep i)
  leading := by
    intro i y
    have he : V c univ y = (y-c i)^2*V c (univ.erase i) y :=
      (mul_prod_erase univ (fun j => (y-c j)^2) (mem_univ i)).symm
    rw [he]
    unfold weight
    have hd := nz c sep i
    field_simp
  hermite := fun i => (interpolation c sep i).choose_spec.2

theorem universal (k : I → ℕ) (hk : ∀ i, 0 < k i) :
    ∃ d : I → ℝ, (∀ i, d i ∈ Set.Ioo 0 2) ∧
      ∀ᶠ t in 𝓝 ((0,d) : Param I), t.1 ≠ 0 → (family c sep).Success k t :=
  (family c sep).simultaneous k hk

end PolynomialWindow.Hermite
