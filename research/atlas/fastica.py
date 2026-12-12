"""Exact rational checks for the 720-row FastICA comparison.

No packages, simulation or floating-point arithmetic are needed. See
docs/atlas-fastica.md for the argument turning these tests into a proof.
"""
from fractions import Fraction as Q


LO, HI = Q("0.147"), Q(1, 4)
LEFT, RIGHT = Q("0.1566"), Q("0.23")
LAPS = ((Q(-400), Q("-1.214")), (Q("-.7227"), Q("-.4")), (Q("-.2"), Q("-.06333")))


def check(test, name):
    if not test:
        raise ValueError(f"Unverified: {name}")


def B(u):
    return 2 * (-1 + 9*u + 9*u**2 + 9*u**3)


def G(u):
    return 6 + 18*u + 54*u**2 - 126*u**3


def H(u):
    return 54*u**6 + 108*u**5 + 378*u**4 + 156*u**3 + 45*u**2 - 6*u - 1


def diagonal():
    l, r = LEFT, RIGHT
    check(0 < LO < Q(3, 20) < Q("0.205") < HI and 6*HI**2 < 1 and 0 < l < r,
          "parameter domain")
    check(6 > 126*r**3 and 0 < B(l) < B(r) < 6, "positive normalization")
    check(l*B(l) < LO**2 * G(l) and r*B(r) > HI**2 * G(r), "scaled root bracket")
    check(3*r < 1 and 4*(1-3*l)**2 < 1 + 6*l*l, "small low-moment coordinate")
    # G' is a concave quadratic. B - uB' <= -2.
    check(HI**2 * (18 + Q(108**2, 4*378)) < 2, "symmetric expansion")
    # det(N+B I) G/B = -24 H at the fixed point. Verify the
    # degree-six polynomial identity at seven distinct rationals.
    for u in map(Q, range(7)):
        m = 6 + 36*u + 18*u**2
        check((B(u)+m)*G(u) + 3*u*B(u)*m - 6*u*m**2 == -24*H(u),
              "antisymmetric identity")
    check(90*l > 6 and H(l) > 0, "antisymmetric expansion")
    print("Fixed point bracket", l, r, "and strict expansion verified")


def axial(z):
    return 1 + 18*z + 36*z**2 + 18*z**3, 6 + 36*z + 54*z**2 - 18*z**3


def sinks():
    lo, l, r = Q(".18"), Q(".101"), Q(".17")
    check(LO < lo < HI and 0 < l < r < 1, "sink parameter domain")
    a, c = axial(l)
    b, d = axial(r)
    check(c > 0 and d > 0 and l*a < lo**2*c and r*b > HI**2*d, "axis root")
    check(a > 3 + 18*l*l and 6*HI**2 < 1, "transverse stability")
    check(1 - 36*r*r - 36*r**3 + 36*lo**2 > 0, "slope multiplier above -1")
    check(1 + 36*l - HI**2*(36 + 108*r) > 0, "slope multiplier below 1")
    print("Four sinks coexist with positive entropy from", lo, "through", HI)


def lap(z):
    """Enclose the image in scaled projective slope z = epsilon C/A."""
    a, c = axial(z)
    check(a < 0 < c, "endpoint signs")
    return HI**2 * c/a, LO**2 * c/a


def coverage():
    (l1, r1), (l2, r2), (l3, r3) = LAPS
    # a'(z) = 18(1+z)(1+3z).
    check(l1 < r1 < -1 < l2 < r2 < Q(-1, 3) < l3 < r3 < 0,
          "monotonicity of a on separated laps")
    for left, right in LAPS:
        x, y = lap(left), lap(right)
        check(min(x[1], y[1]) < l1 and max(x[0], y[0]) > r3, "strict three-way cover")
        print("Full cover from", left, right)
    check(6*LO > Q(2, 5), "failure of the old invariant tube")


if __name__ == "__main__":
    diagonal()
    coverage()
    sinks()
