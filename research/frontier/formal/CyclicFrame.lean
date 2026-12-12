import CyclicTaylor

/-!
Taylor algebra for cascade.py. The center, linear term and pure
quadratic term are subtracted before the residual is bounded. The
moving frame removes a multiple of the same direction from both
transverse coordinates.
-/

open Real
noncomputable section
namespace Cyclic.Frame

/-- U,V describe the displacement divided by h after applying the
center's rotation to the first two coordinates. -/
theorem step (r a B h : ℝ) (p u : Coord) :
    let q := Twist.update r a B p
    let α := a+B*p.2.2
    let U := r*(cos α*u.1-sin α*u.2.1)
    let V := r*(sin α*u.1+cos α*u.2.1)
    let L := B*u.2.2
    let x := (p.1+h*u.1,p.2.1+h*u.2.1,p.2.2+h*u.2.2)
    Twist.update r a B x =
      (q.1+h*r*u.2.2,(q.2.1+h*U)*cos (h*L)-(q.2.2+h*V)*sin (h*L),
       (q.2.2+h*V)*cos (h*L)+(q.2.1+h*U)*sin (h*L)) := by
  dsimp only [Twist.update]
  rw [show a+B*(p.2.2+h*u.2.2) = a+B*p.2.2+h*(B*u.2.2) by ring,
    cos_add (a+B*p.2.2) (h*(B*u.2.2)),sin_add (a+B*p.2.2) (h*(B*u.2.2))]
  ext <;> dsimp only <;> ring

def residual (B h Y Z U V U₀ V₀ u b S T : ℝ) : ℝ × ℝ :=
  let L := B*u
  let cc := -B*B*(u-b)*(u+b)/2
  let dv := V*(u-b)+(V-V₀)*b
  let du := U*(u-b)+(U-U₀)*b
  (Y*cc-B*dv-U*h*L^2/2+(Y+U*h)*T-(Z+V*h)*S,
   Z*cc+B*du-V*h*L^2/2+(Z+V*h)*T+(Y+U*h)*S)

/-- u,b are the full and pure longitudinal displacements divided by
h. No restriction on the angle or the size of B is needed. -/
theorem nonlinear (B Y Z U V U₀ V₀ u b : ℝ) {h : ℝ} (hh : 0 < h) :
    let L := B*u
    let L₀ := B*b
    ∃ S T : ℝ, |S| ≤ h * |L|^3 / 6 ∧ |T| ≤ h^2 * |L|^4 / 24 ∧
      let E := residual B h Y Z U V U₀ V₀ u b S T
      (Y+h*U)*cos (h*L)-(Z+h*V)*sin (h*L) =
        Y+h*(U-Z*L)+h^2*(-Y*L₀^2/2-L₀*V₀+E.1) ∧
      (Z+h*V)*cos (h*L)+(Y+h*U)*sin (h*L) =
        Z+h*(V+Y*L)+h^2*(-Z*L₀^2/2+L₀*U₀+E.2) := by
  obtain ⟨S,T,hs,ht,es,et⟩ := Taylor.rotation hh (B*u)
  refine ⟨S,T,hs,ht,?_⟩
  dsimp only [residual]
  rw [es,et]
  constructor <;> ring

/-- When J d = λ (nx,ny,1), the three coordinates can be kept
in this frame after adding J (a,b,0) + (0,ey,ez). The first two
entries in the first row of J vanish for the twist. -/
theorem moving (j21 j22 j31 j32 lam nx ny a b z ey ez : ℝ) :
    let inc := j31*a+j32*b+ez
    let a' := -nx*inc
    let b' := (j21-ny*j31)*a+(j22-ny*j32)*b+ey-ny*ez
    let z' := lam*z+inc
    z'*nx+a' = lam*z*nx ∧
    z'*ny+b' = lam*z*ny+j21*a+j22*b+ey ∧
    z' = lam*z+j31*a+j32*b+ez := by
  dsimp only
  constructor
  · ring
  · constructor <;> ring

/-- The factor h in the longitudinal chart and the factor h² in the
transverse chart lead to different powers in the output tests. -/
theorem readout (r₁ r₃ v₁ v₃ q₁ q₃ c₁ c₃ w d u z a : ℝ) {h : ℝ} (hh : 0 < h) :
    let x := r₁+h*v₁*w+h^2*(q₁*w^2+c₁+z*d+a)
    let y := r₃+h*v₃*w+h^2*(q₃*w^2+c₃+z)
    y/h-w*(w-191/100) = r₃/h+(v₃+191/100)*w+(h*q₃-1)*w^2+h*(z+c₃) ∧
    (x-u*y)/h^2 = (r₁-u*r₃)/h^2+(v₁-u*v₃)*w/h+(q₁-u*q₃)*w^2+
      (d-u)*z+a+(c₁-u*c₃) := by
  dsimp only
  constructor <;> field_simp <;> ring

end Cyclic.Frame
