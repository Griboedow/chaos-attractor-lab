"""Finite and symbolic checks for the weak-noise obstruction.

Run with Python and SymPy. The affine flow is a local algebra test, not
an attracting example. No simulation or numerical rank decision is used.
"""
from collections import Counter
from itertools import combinations, product

import sympy as sp


def horizontal():
    x, y = sp.symbols("x y", real=True, nonzero=True)
    r2 = x**2 + y**2
    h = x / sp.sqrt(r2)
    dx, dy = sp.diff(h, x), sp.diff(h, y)
    assert sp.simplify(dx - y**2 / r2**sp.Rational(3, 2)) == 0
    assert sp.simplify(dy + x*y / r2**sp.Rational(3, 2)) == 0
    assert sp.simplify(dx**2 + dy**2 - (1-h**2)/r2) == 0
    assert sp.simplify(h**2*(1-h**2)/dy**2 - r2) == 0
    assert sp.simplify(-dy/h - y/r2) == 0
    print("Azimuth gradient, radial inversion and sign identities verified")


def anchor():
    # Deterministic flow (x+t, y+t*z, z) from (2,1,1).
    def transport(t):
        return sp.eye(3) + t*sp.Matrix([[0, 0, 0], [0, 0, 1], [0, 0, 0]])

    def numerator(t):
        x, y = 2+t, 1+t
        return sp.Matrix([[y*y, -x*y, 0]])

    def r2(t):
        return (2+t)**2 + (1+t)**2

    def times_row(t):
        return numerator(t)*transport(t)

    times = (1, 2, 3)
    # Multiply each angular row by r(t)^3 to work over Q[t].
    matrix = sp.Matrix.vstack(*(times_row(t) for t in times))
    assert matrix.det() != 0
    t, u = sp.symbols("t u", positive=True)
    pred = (times_row(t)*matrix.inv()).applyfunc(sp.factor)
    assert (times_row(t)-pred*matrix).applyfunc(sp.expand).is_zero_matrix

    # Residual L(t) = integral K(t,u) dB_u, split at anchor times.
    # The unscaled kernel has angular denominator r(t)^3.
    def kernel(start):
        v = numerator(t)*transport(t-u)
        for j, tau in enumerate(times):
            if tau > start:
                v -= pred[j]*numerator(tau)*transport(tau-u)
        return v.applyfunc(sp.expand)

    assert kernel(0).is_zero_matrix  # All noise before the first anchor cancels.
    assert not kernel(1).is_zero_matrix
    # Increments from u<t have O(step^2) integrated squared kernel
    # because the kernels on these intervals are smooth in t>3.
    # Only the fresh interval contributes to the diagonal increment rate.
    v = kernel(3)
    v2 = sp.expand((v*v.T)[0])
    step = sp.Symbol("step", positive=True)
    fresh = sp.integrate(v2.subs(t, t+step), (u, t, t+step))
    rate = sp.expand(fresh).coeff(step, 1)/r2(t)**3
    assert sp.simplify(rate - (1+t)**2/r2(t)**2) == 0
    for end in (4, 5, 6):
        assert sp.integrate(v2.subs(t, end), (u, 3, end)) > 0
    print("Affine flow, scaled anchor determinant", matrix.det(),
          "residual increment rate", sp.factor(rate))


def parity():
    # The two measures agree on all projections through order j.
    tests = 0
    for j in range(9):
        n = j+1
        words = list(product((0, 1), repeat=n))
        sides = [[w for w in words if sum(w) % 2 == i] for i in range(2)]
        assert len(sides[0]) == len(sides[1]) == 2**j
        for size in range(n+1):
            for indices in combinations(range(n), size):
                counts = [Counter(tuple(w[a] for a in indices) for w in side)
                          for side in sides]
                assert (counts[0] == counts[1]) == (size <= j)
                tests += 1
    print(tests, "parity projections checked through 9-bit strings")


if __name__ == "__main__":
    horizontal()
    anchor()
    parity()
