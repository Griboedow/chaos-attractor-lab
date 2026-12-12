"""Exact identities for the single-actuator inverse. No path simulation."""
from fractions import Fraction as Q
from itertools import product
import sympy as s


def angles():
    for x, y, a in product(range(-6, 7), range(-5, 6), range(-4, 5)):
        if not x*a:
            continue
        r = [Q((y+j*a)**2, x*x) for j in range(3)]
        square = 2*a*a / (r[2]-2*r[1]+r[0])
        assert square == x*x
        assert (square*(r[1]-r[0])-a*a)/(2*a) == y


def moments():
    x, y, u = s.symbols('x y u')
    for l in range(1, 7):
        power = -s.Rational(l, 2)
        expr = x**l*(1+2*y*u+(x*x+y*y)*u*u)**power
        poly = s.series(expr, u, 0, 9).removeO().expand()
        for j in range(9):
            terms = s.Poly(poly.coeff(u, j), x, y).as_dict()
            assert terms[l, j] == (-1)**j*s.binomial(l+j-1, j)
            assert all(i >= l and (i-l) % 2 == 0 and i+k == j+l
                       for i, k in terms)


def commutator():
    x, y, z, D = s.symbols('x y z D')
    q = x, y, z
    f = s.Function('f')(*q)
    b = [s.Function('b'+str(i))(*q) for i in range(3)]

    def L(g, drift):
        return sum(D*g.diff(u, 2)+drift*v*g.diff(u) for u, v in zip(q, b))

    for v, u in zip(b, q):
        assert s.expand(L(u*f, 1)-L(u*f, 0)-u*(L(f, 1)-L(f, 0))-v*f) == 0
    m, c = s.symbols('m c', real=True)
    A = s.Matrix([[1, 1], [s.exp(s.I*c*m), s.exp(-s.I*c*m)]])
    assert s.simplify(s.expand_complex(A.det()) + 2*s.I*s.sin(c*m)) == 0


def phase():
    # In a finite cyclic dual use exponents modulo n. An additive phase
    # must be a character. This exhausts *all* candidate lists through n=6.
    for n in range(2, 7):
        found = []
        for m in product(range(n), repeat=n):
            if all((m[(i+j) % n]-m[i]-m[j]) % n == 0
                   for i, j in product(range(n), repeat=2)):
                found.append(m)
        assert found == [tuple((d*k) % n for k in range(n)) for d in range(n)]


if __name__ == '__main__':
    angles()
    moments()
    commutator()
    phase()
    print("Three-angle inverse, triangular moments, differential commutator, determinant and cyclic phases passed.")
