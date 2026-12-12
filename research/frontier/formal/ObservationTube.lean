import ObservationCoincidence
import Mathlib.Analysis.SpecialFunctions.Trigonometric.Basic

/-!
The actual sine-squared height and the autonomous phase/fiber update.
At each input the rule returns both the prefix value and the derivative
record. The matrix entries below are the explicit chain-rule formula.
-/

open Set Function Metric Filter Topology Real
noncomputable section
namespace Observation

def height (t : ℝ) := sin (π*t)^2
def slope (t : ℝ) := 2*π*sin (π*t)*cos (π*t)

theorem height_positive (t : ℝ) (j : ℕ) (h : phase t j ≠ 0) : 0 < height (phase t j) := by
  rw [formula] at h ⊢
  have hp := lt_of_le_of_ne (Int.fract_nonneg _) h.symm
  have hl := mul_lt_mul_of_pos_left (Int.fract_lt_one (4^j*t)) pi_pos
  rw [mul_one] at hl
  exact sq_pos_of_pos (sin_pos_of_pos_of_lt_pi (mul_pos pi_pos hp) hl)

abbrev State := ℝ × (Bool → ℝ)

def start (t : Bits) (x : Bool → Bits) : State :=
  (Int.fract (realValue t),fun c => realValue (x c))

def update (F : Rule) (s : ℝ) (p : State) : State :=
  (T p.1,fun c => if T p.1 = 0 then 0 else
    s * height (T p.1) * (F p.1 c (p.2 c / (s * height p.1))).1)

/-- The two nonconstant entries in each fiber row of the formal
Jacobian. The phase derivative is 4 and mixed fiber entries vanish. -/
def entries (F : Rule) (s : ℝ) (p : State) (c : Bool) : ℝ × ℝ :=
  if T p.1 = 0 then (0,0) else
  let v := F p.1 c (p.2 c/(s*height p.1))
  (4*s*slope (T p.1)*v.1-height (T p.1)*v.2*p.2 c*slope p.1/(height p.1)^2,
   height (T p.1)*v.2/height p.1)

theorem iterates (F : Rule) (s : ℝ) (t : Bits) (x : Bool → Bits) (j : ℕ) :
    (update F s)^[j] (start t x) =
      (phase (realValue t) j,fun c => trace F height s (realValue t) c (realValue (x c)) j) := by
  induction j with
  | zero => rfl
  | succ j ih =>
    rw [iterate_succ_apply',ih]
    apply Prod.ext (advance _ _).symm
    funext c
    dsimp only [update]
    rw [trace,advance]

theorem observation (F : Rule) (s : ℝ) (t : Bits) (x : Bool → Bits) (j : ℕ) (c : Bool) :
    entries F s ((update F s)^[j] (start t x)) c =
      row F height slope s (realValue t) c (realValue (x c)) j := by
  rw [iterates,row,advance]
  rfl

/-- Finite-level information required of the Cantor prefix functions.
The first coordinate of each rule is its value and the second is its
derivative. Endpoints propagate by one level per prefix operation. -/
structure Levels (Q : Type*) where
  ref : Rule
  member : ℕ → Q → Rule
  continuous : ∀ t c, Continuous (fun x => (ref t c x).1)
  increasing : ∀ t c, StrictMono (fun x => (ref t c x).1)
  intervals : ℕ → Set ℝ
  nested : Antitone intervals
  closed : ∀ j, IsClosed (intervals j)
  thin : interior (⋂ j, intervals j) = ∅
  away : ∀ j q t c x, x ∉ intervals j → member (j+1) q t c x = ref t c x
  ends : ℕ → Set ℝ
  initial : 0 ∈ ends 0
  next : ∀ j t c, MapsTo (fun x => (ref t c x).1) (ends j) (ends (j+1))
  boundary : ∀ j n, j < n → ∀ q t c x, x ∈ ends j → member n q t c x = ref t c x

namespace Levels

variable {Q : Type*} (P : Levels Q)

theorem endpoint (t : ℝ) (c : Bool) (j : ℕ) : path P.ref t c j 0 ∈ P.ends j := by
  induction j with
  | zero => exact P.initial
  | succ j ih => exact P.next j _ _ ih

def family : Family Q where
  ref := P.ref
  member := P.member
  H := height
  positive := height_positive
  continuous := P.continuous
  increasing := P.increasing
  C := ⋂ j, P.intervals j
  closed := isClosed_iInter P.closed
  thin := P.thin
  gaps := by
    intro t c x hx
    rw [mem_iInter,not_forall] at hx
    obtain ⟨j,hj⟩ := hx
    refine eventually_atTop.mpr ⟨j+1,?_⟩
    rintro (_|n) hn q
    · omega
    · exact P.away n q t c x (fun h => hj (P.nested (by omega) h))
  endpoints := fun t c j n h q => P.boundary j n h q _ _ _ (P.endpoint t c j)

theorem all_starts :
    ∃ s ∈ allowed, Dyadic s ∧ ∃ N ≥ 537, ∀ n ≥ N, ∀ q : Q,
      ∀ t : Bits, ∀ x : Bool → Bits, ∀ j : ℕ,
      let a := (update (P.member n q) s)^[j] (start t x)
      let b := (update P.ref s)^[j] (start t x)
      a = b ∧ entries (P.member n q) s a = entries P.ref s b := by
  obtain ⟨s,hs,hd,N,hN,h⟩ := P.family.machine
  refine ⟨s,hs,hd,N,hN,fun n hn q t x j => ?_⟩
  dsimp only
  constructor
  · rw [iterates,iterates]
    exact Prod.ext rfl (funext fun c => (h n hn q t x c j).1)
  · funext c
    rw [observation,observation]
    exact (h n hn q t x c j).2 slope

end Levels
end Observation
