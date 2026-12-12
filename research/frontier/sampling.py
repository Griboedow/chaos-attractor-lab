"""Checks for two delays, a sparse clock and a compact rotating pair."""
from fractions import Fraction as Q
import sympy as s


def delays():
    # Coordinates in Q(sqrt(2)). Bound (a+b sqrt(2))^2 using 2 sqrt(2) < 3.
    words = {(0, 0)}
    for j in range(1, 100):
        words = {(a+1, b) for a, b in words} | {(a, b+1) for a, b in words}
        assert len(words) == j+1
        for a, b in words:
            assert a+b == j and a*a+2*b*b+3*a*b <= 2*j*j
        assert Q(len(words), 2*j*j) >= Q(1, 2*j)


def rotating():
    r, x, y, sig, w, lam = s.symbols('r x y sigma w lambda', positive=True)
    b = [-lam*(r-1)*x/r-w*y, -lam*(r-1)*y/r+w*x]
    def generator(f):
        expr = sum(v*f.diff(u)+sig**2*f.diff(u, 2)/2
                   for u, v in zip((x, y), b))
        return s.simplify(expr.subs(r, s.sqrt(x*x+y*y)))
    radius = s.sqrt(x*x+y*y)
    assert s.simplify(generator(s.sqrt(x*x+y*y))+lam*(radius-1)-sig**2/(2*radius)) == 0
    assert s.simplify(generator(s.atan(y/x))-w) == 0
    m = s.Symbol('m', integer=True)
    assert s.cos(2*s.pi*m) == 1
    assert s.cos(2*s.pi*(m+s.Rational(1, 2))) == -1
    assert s.exp(-lam*s.log(4)/lam) == Q(1, 4)
    assert Q(1, 2)+2*Q(1, 8)+Q(1, 8) == Q(7, 8)
    assert Q(1, 4)*Q(1, 2)+2*Q(1, 8)+Q(1, 8) == Q(1, 2)


def sparse():
    # An offset of 1/(4 sqrt(j)) at ticks j^2 gives a harmonic sum.
    for j in range(1, 101):
        assert (j+1)**2-j**2 > 1
        assert 2*Q(1, 16*j) == Q(1, 8*j)


if __name__ == '__main__':
    delays()
    rotating()
    sparse()
    print("Gap sums, polar generator, alias phases, block bounds and offsets passed.")
