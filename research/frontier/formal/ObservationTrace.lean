import ObservationAvoid

/-!
For each coordinate, record the value and the derivative of the
selected prefix function. Agreement of these records gives agreement
of the real orbit and the entries in the chain rule on open sectors.
At a seam the derivative row is set to zero.
-/

open Set Function Metric Filter Topology
noncomputable section
namespace Observation

abbrev Rule := ℝ → Bool → ℝ → ℝ × ℝ

def path (F : Rule) (t : ℝ) (c : Bool) : ℕ → ℝ → ℝ
  | 0 => id
  | j+1 => fun x => (F (phase t j) c (path F t c j x)).1

def trace (F : Rule) (H : ℝ → ℝ) (s t : ℝ) (c : Bool) (x : ℝ) : ℕ → ℝ
  | 0 => x
  | j+1 =>
      if phase t (j+1) = 0 then 0 else
        s * H (phase t (j+1)) *
          (F (phase t j) c (trace F H s t c x j / (s * H (phase t j)))).1

def row (F : Rule) (H D : ℝ → ℝ) (s t : ℝ) (c : Bool) (x : ℝ) (j : ℕ) : ℝ × ℝ :=
  if phase t (j+1) = 0 then (0,0) else
  let a := phase t j
  let b := phase t (j+1)
  let w := trace F H s t c x j
  let v := F a c (w/(s*H a))
  (4*s*D b*v.1-H b*v.2*w*D a/(H a)^2,H b*v.2/H a)

structure Family (Q : Type*) where
  ref : Rule
  member : ℕ → Q → Rule
  H : ℝ → ℝ
  positive : ∀ t j, phase t j ≠ 0 → 0 < H (phase t j)
  continuous : ∀ t c, Continuous (fun x => (ref t c x).1)
  increasing : ∀ t c, StrictMono (fun x => (ref t c x).1)
  C : Set ℝ
  closed : IsClosed C
  thin : interior C = ∅
  gaps : ∀ t c x, x ∉ C → ∀ᶠ n in atTop, ∀ q, member n q t c x = ref t c x
  endpoints : ∀ t c j n, j < n → ∀ q,
    member n q (phase t j) c (path ref t c j 0) = ref (phase t j) c (path ref t c j 0)

namespace Family

variable {Q : Type*} (P : Family Q)

theorem path_regular (t : ℝ) (c : Bool) (j : ℕ) :
    Continuous (path P.ref t c j) ∧ StrictMono (path P.ref t c j) := by
  induction j with
  | zero => exact ⟨continuous_id,strictMono_id⟩
  | succ j ih =>
    exact ⟨(P.continuous _ _).comp ih.1,(P.increasing _ _).comp ih.2⟩

theorem normalized {s : ℝ} (hs : s ∈ allowed) (t : ℝ) (c : Bool) (x : ℝ)
    {j : ℕ} (hj : phase t j ≠ 0) :
    trace P.ref P.H s t c x j / (s*P.H (phase t j)) =
      path P.ref t c j (x / (s*P.H (phase t 0))) := by
  have hp : 0 < s := lt_trans (by norm_num) hs.1
  induction j with
  | zero => rfl
  | succ j ih =>
    have h : phase t j ≠ 0 := fun h => hj (stays h (Nat.le_succ _))
    rw [trace,if_neg hj,ih h,path]
    exact mul_div_cancel_left₀ _ (mul_pos hp (P.positive _ _ hj)).ne'

def sample (t : ℝ) (c : Bool) (x : ℝ) (j : ℕ) (s : ℝ) :=
  path P.ref t c j (x/(s*P.H (phase t 0)))

theorem regular (t : ℝ) (c : Bool) {x : ℝ} (hx : x ≠ 0) {j : ℕ}
    (hj : phase t (j+1) ≠ 0) :
    ContinuousOn (P.sample t c x j) allowed ∧ InjOn (P.sample t c x j) allowed := by
  have hh := P.positive t 0 (fun h => hj (stays h (Nat.zero_le _)))
  have hp {s : ℝ} (hs : s ∈ allowed) : 0 < s := lt_trans (by norm_num) hs.1
  have hc : ContinuousOn (fun s => x/(s*P.H (phase t 0))) allowed :=
    continuousOn_const.div (continuousOn_id.mul continuousOn_const)
      fun s hs => (mul_pos (hp hs) hh).ne'
  obtain ⟨h1,h2⟩ := P.path_regular t c j
  refine ⟨h1.comp_continuousOn hc,?_⟩
  intro s hs u hu e
  have eq := h2.injective e
  have es := (mul_pos (hp hs) hh).ne'
  have eu := (mul_pos (hp hu) hh).ne'
  have he := (div_eq_div_iff es eu).mp eq
  exact (mul_right_cancel₀ hh.ne' (mul_left_cancel₀ hx he)).symm

def Agrees (s t : ℝ) (c : Bool) (x : ℝ) (n : ℕ) (q : Q) :=
  ∀ j, phase t (j+1) ≠ 0 →
    P.member n q (phase t j) c (P.sample t c x j s) =
      P.ref (phase t j) c (P.sample t c x j s)

theorem identical {s t : ℝ} (hs : s ∈ allowed) {c : Bool} {x : ℝ} {n : ℕ} {q : Q}
    (ha : P.Agrees s t c x n q) (j : ℕ) :
    trace (P.member n q) P.H s t c x j = trace P.ref P.H s t c x j ∧
    ∀ D, row (P.member n q) P.H D s t c x j = row P.ref P.H D s t c x j := by
  have norm {m} (h : phase t (m+1) ≠ 0) :
      trace P.ref P.H s t c x m / (s*P.H (phase t m)) = P.sample t c x m s :=
    P.normalized hs t c x (fun e => h (stays e (Nat.le_succ _)))
  have eq (m : ℕ) :
      trace (P.member n q) P.H s t c x m = trace P.ref P.H s t c x m := by
    induction m with
    | zero => rfl
    | succ m ih =>
      rw [trace,trace]
      by_cases h : phase t (m+1) = 0
      · rw [if_pos h,if_pos h]
      · rw [if_neg h,if_neg h,ih,norm h,ha m h]
  refine ⟨eq j,fun D => ?_⟩
  unfold row
  by_cases h : phase t (j+1) = 0
  · rw [if_pos h,if_pos h]
  · rw [if_neg h,if_neg h]
    dsimp only
    rw [eq j,norm h,ha j h]

end Family
end Observation
