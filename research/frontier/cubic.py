"""Symbolic consistency checks for docs/frontier-cubic.md.

No perturbation size is inferred from sample trajectories. SymPy checks the
Hamiltonian identities, covering, dissipation and auxiliary exact inequalities.
"""
from math import gcd

import sympy as sp

x, y, z, S, e, L, omega = sp.symbols("x y z S e L omega", real=True)
a, b = sp.symbols("a b", real=True)
R = sp.Rational
U = x**2 + y**2
u, v = x*(x**2-3*y**2)/U, y*(3*x**2-y**2)/U
forms = {
    "annular": (R(8, 5), z**3 + 3*z**2 - R(11, 5)*z + R(3, 4),
                R(1, 10**6) - (z-1)**2, -(z-1)*(z-2)*(z-3)/5),
    "absorbing": (R(2), -z**3 + 10*z**2 - 7*z + 3,
                  sp.Integer(1), (z+3)*(z-1)*(z-2)),
}


def zero(x):
    assert sp.cancel(x) == 0, sp.factor(x)


def angular_check():
    zero(u**2 + v**2 - U)
    zero(u*U - x*(x**2-3*y**2))
    velocity = sp.Matrix([a*x-b*y/3, a*y+b*x/3])
    lifted = sp.Matrix([u, v]).jacobian([x, y])*velocity
    zero(lifted[0] - (a*u-b*v))
    zero(lifted[1] - (a*v+b*u))
    # Radial forcing has modulus at most |w|^3 on both levels.
    zero((x*(x**2-3*y**2))**2 + (y*(3*x**2-y**2))**2 - U**3)


def model(name):
    a, A, F, D = forms[name]
    P = A.diff(z) - S
    Q = 2*a*A-2*(a-1)*z*S
    B = P-e*F/(2*a)
    zero(a*A-(a-1)*z*A.diff(z)-D)
    # Use log radius q, so differentiation in q is 2S d/dS.
    zero(2*(-a*(A-z*S)-z*S)+Q)
    zero((A-z*S).diff(z)-P)
    zero(2*S*B.diff(S)-2*a*B + Q.diff(z)-e*F)
    zero(-Q*B + P*(Q+e*L*b) - e*(Q*F/(2*a)+L*P*b))
    assert 3-2*a != 0
    for Z in ([1, 2, 3] if name == "annular" else [1, 2]):
        value = A.diff(z).subs(z, Z)
        assert value > 0 and D.subs(z, Z) == 0
        assert Q.subs({S: value, z: Z}) == 0
        linear = sp.Matrix([2*S*P, Q]).jacobian([S, z]).subs({S: value, z: Z})
        assert linear.trace() == 0
        assert (1 if Z != 2 else -1)*linear.det() > 0
    for j in (1, 3):
        C = x*U if j == 1 else x*(x**2-3*y**2)
        dx = x*B.subs(S, U)-omega*y/j
        dy = y*B.subs(S, U)+omega*x/j
        dz = Q.subs(S, U)+e*L*C
        assert all(sp.Poly(f, x, y, z).total_degree() == 3 for f in (dx, dy, dz))
        zero(2*x*dx+2*y*dy-2*U*B.subs(S, U))
        zero(x*dy-y*dx-omega*U/j)
        if name == "absorbing":
            derivative = 2*(x*dx+y*dy+z*dz)
            zero(derivative - (-2*S**2-10*S*z**2-8*z**4+40*S*z+80*z**3
                               -(14+e/2)*S-56*z**2+24*z).subs(S, U)-2*e*L*z*C)
    if name == "annular":
        assert (A-z**3).subs(z, R(11, 30)) > R(1, 3)
        assert A.subs(z, 3) < 49
        assert (9+1/(2*a-1))/(2*a) < 4
        assert R(1, 4*100**2) > 4*F.subs(z, 1)
        assert F.subs(z, 1) > 0 > F.subs(z, 3)
        zero(B.diff(z) - (6*z+6+e*(z-1)/a))
    else:
        assert sp.Poly(A, z).count_roots(-sp.oo, sp.oo) == 1
        assert A.subs(z, 6) > 0
        zero(sp.discriminant(S**2-21*z*S+21*A, S)-21*(z-2)**2*(4*z-3))
        c = R(10, 3)
        zero(A + A.subs(z, 2*c-z) - 2*A.subs(z, c))
        assert A.diff(z).subs(z, c) == R(79, 3) < 30
        assert 8*A.subs(z, c) - 4*c*30 > R(2, 20)*30*6
        assert 128**4 > 120*128**3+24*128
    print(name, "cubic, weighted divergence, critical points and bounds verified")


def response():
    angles = [sp.pi*k/12 for k in (3, 1, 9, 17)]
    cosines = [sp.cos(t) for t in angles]
    assert all(sp.cos(3*t) == sp.cos(angles[0]) for t in angles[1:])
    distances = [abs(c-d) for i, c in enumerate(cosines) for d in cosines[:i]]
    assert sp.simplify(min(distances)-(sp.sqrt(6)-sp.sqrt(2))/4) == 0
    a, A, F, _ = forms["annular"]
    B = A.diff(z)-S-e*F/(2*a)
    Q = 2*a*A-2*(a-1)*z*S
    t, sig = sp.symbols("theta sigma", real=True)
    force = Q+e*L*S**R(3, 2)*sp.cos(t)

    def generator(f, j):
        noise = (4*S*f.diff(S, 2) + 4*f.diff(S) + f.diff(z, 2)
                 + j*j*f.diff(t, 2)/S)
        return 2*S*B*f.diff(S)+force*f.diff(z)+omega*f.diff(t)+sig**2*noise/2

    g = S
    for _ in range(2):
        zero(generator(g, 1)-generator(g, 3))
        g = generator(g, 1)
    diff = generator(g, 3)-generator(g, 1)
    zero(diff+8*sig**2*e*L*S**R(3, 2)*B.diff(z)*sp.cos(t))
    print("Kick angles, minimum separation and noise response through order three verified")


def windings():
    for m in range(1, 121):
        # Trace the permutation on the three angular lifts.
        visited = set()
        cycles = []
        for i in range(3):
            if i in visited:
                continue
            j, length = i, 0
            while j not in visited:
                visited.add(j)
                j = (j+m) % 3
                length += 1
            cycles.append(length)
        assert len(cycles) == gcd(m, 3)
        assert all(x*m % 3 == 0 for x in cycles)
        if m % 3 == 0:
            assert cycles == [1, 1, 1]
    print("Cyclic lift checked for windings 1 through 120")


if __name__ == "__main__":
    angular_check()
    response()
    for name in forms:
        model(name)
    windings()
