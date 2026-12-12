"""Exact finite checks for the angle sensor and isotropic state noise.

See docs/frontier-noise.md and docs/frontier-noise-rigidity.md. The proof of
identifiability and the stochastic convergence estimates are analytic.
"""
from fractions import Fraction
from itertools import product
from math import factorial

from plykin import BRANCHES, ID, LETTERS, compose, dot, dual


class Polynomial(dict):
    """Sparse polynomials over the rationals in three variables."""

    def __init__(self, value=0):
        terms = value if isinstance(value, dict) else {(0, 0, 0): value}
        super().__init__((p, c) for p, c in terms.items() if c)

    def __add__(self, other):
        out = self.copy()
        for p, c in Polynomial(other).items():
            out[p] = out.get(p, 0) + c
        return Polynomial(out)

    __radd__ = __add__

    def __neg__(self):
        return self * -1

    def __sub__(self, other):
        return self + (-other)

    def __rsub__(self, other):
        return -self + other

    def __mul__(self, other):
        out = {}
        other = Polynomial(other)
        for (i, j, k), c in self.items():
            for (a, b, d), e in other.items():
                p = (i+a, j+b, k+d)
                out[p] = out.get(p, 0) + c*e
        return Polynomial(out)

    __rmul__ = __mul__

    def __pow__(self, n):
        out = Polynomial(1)
        for _ in range(n):
            out = out * self
        return out

    def diff(self, j):
        out = {}
        for p, c in self.items():
            if p[j]:
                q = list(p)
                q[j] -= 1
                out[tuple(q)] = p[j]*c
        return Polynomial(out)

    def substitute(self, x, y, z):
        return sum((c*x**i * y**j * z**k for (i, j, k), c in self.items()), Polynomial())

    def value(self, x, y, z):
        return sum(c*x**i * y**j * z**k for (i, j, k), c in self.items())


X, Y, Z = (Polynomial({tuple(int(i == j) for i in range(3)): 1}) for j in range(3))
HALF = Fraction(1, 2)
ZERO = Polynomial()
FIELD = (1 + Y**2 + X*Z, X**8 * Z + X**3 + 2, X*Y + Z + 1)


def along(b, f):
    return sum(b[i] * f.diff(i) for i in range(3))


def generator(f):
    return along(FIELD, f) + HALF * sum(f.diff(i).diff(i) for i in range(3))


def curl(b):
    return b[1].diff(0) - b[0].diff(1)


def bracket(f, g):
    return generator(f*g) - f * generator(g)


def operator_checks():
    def a(f):
        return bracket(X, f)

    def b(f):
        return bracket(HALF * Y**2, f)

    field_curl = curl(FIELD)
    entries = [Y * field_curl]
    for _ in range(6):
        entries.append(entries[-1].diff(0))
    assert all(entries)
    for probe in (Polynomial(1), X**2 * Y * Z + X * Z**2 - Y):
        assert a(probe) == probe.diff(0) + FIELD[0]*probe
        assert b(probe) == Y*probe.diff(1) + (Y*FIELD[1] + HALF)*probe
        assert a(b(probe)) - b(a(probe)) == entries[0] * probe
        for d, e in zip(entries, entries[1:]):
            assert a(d*probe) - d*a(probe) == e*probe
        for d, e in product(entries, repeat=2):
            metric = sum(d.diff(i)*e.diff(i) for i in range(3))
            assert bracket(d, e*probe) - e*bracket(d, probe) == metric*probe
            assert metric.substitute(X, ZERO, Z) == (
                d.diff(1)*e.diff(1)).substitute(X, ZERO, Z)
    # h=x/r has gradient (y²,-xy,0)/r³. Check the squared numerator.
    assert (Y**2)**2 + (X*Y)**2 == Y**2 * (X**2+Y**2)
    print("Curl, six derivatives and 49 gradient products verified on two probes.")


def similarity_checks():
    for scale, sign_y, sign_z in product((2, 3), (-1, 1), (-1, 1)):
        factors = (scale, sign_y*scale, sign_z*scale)
        at = (factors[0]*X, factors[1]*Y, factors[2]*Z+4)
        transformed = tuple(Fraction(1, f)*g.substitute(*at) for f, g in zip(factors, FIELD))
        a, b = curl(FIELD), curl(transformed)
        for j in range(7):
            assert b == sign_y*scale**j*a.substitute(*at)
            a, b = a.diff(0), b.diff(0)
    print("Seven curl entries checked under eight similarities.")


def radial_rank_checks():
    # Coordinates are centered at the ordinary point (1,2,3).
    b = tuple(f.substitute(X+1, Y+2, Z+3) for f in FIELD)
    linear = X + 3*Y + 2*Z
    first = along(b, linear).value(0, 0, 0)
    second = 2*1 - 1*3
    assert first*second != 0
    for derivative in (False, True):
        # The material point and its tangent map are unchanged to first order
        # by these test perturbations, which vanish through the required order.
        for j in range(7):
            degree = j + 2 + int(derivative)
            f = linear**degree
            v = ((X+1)*f, (Y+2)*f, ZERO)
            change = tuple(along(b, component) - along(v, old)
                           for component, old in zip(v, b))
            variation = curl(change)
            target = factorial(degree)*first*second
            if derivative:
                variation = variation.diff(2)
                target *= 2
            # At the chosen point r does not vary in the z direction.
            # Divide each row by the nonzero factor r^i.
            for i in range(j+1):
                assert variation.value(0, 0, 0) == (target if i == j else 0)
                variation = variation.diff(0)
    print("Both seven-row triangular parameter tests have nonzero diagonals.")


def fano_checks():
    group = {ID}
    while more := {compose(p, g) for p in group for g in BRANCHES} - group:
        group.update(more)
    assert len(group) == 168
    for parity in (0, 1):
        edges = {(p, line) for p, line in product(LETTERS, repeat=2)
                 if dot(p, line) == parity}
        p, line = min(edges)
        assert {(g[p], dual(g)[line]) for g in group} == edges
        for i, j in product(LETTERS, repeat=2):
            if i == j:
                continue
            assert sum((i, l) in edges and (j, l) in edges
                       for l in LETTERS) == 1 + parity
        print(f"Parity {parity}: {len(edges)} edges, {1+parity} common line neighbors.")


if __name__ == "__main__":
    if not __debug__:
        raise RuntimeError("Run without -O to enable exact checks.")
    fano_checks()
    operator_checks()
    similarity_checks()
    radial_rank_checks()
