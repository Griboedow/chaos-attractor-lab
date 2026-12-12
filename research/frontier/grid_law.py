"""Exact finite checks for the angular moments and sampling identities.

A pair R,S at order h denotes (R + S*acos(-c)/sqrt(1-c*c))/(1-c*c)^h.
Polynomial recurrences compute the same radial moments along different paths.
No check here establishes the operator estimates in the proof.
"""
from functools import cache
from sympy import Matrix, Poly, symbols

c = symbols('c')
C = Poly(c, c)
U = Poly(1 - c*c, c)


def deriv(pair, h):
    r, s = pair
    return (U*r.diff() + 2*h*C*r + s, U*s.diff() + (2*h+1)*C*s)


def raise_two(pair, h, exponent):
    return tuple((exponent+1)*U*t + C*d
                 for t, d in zip(pair, deriv(pair, h)))


@cache
def moment(p, q):
    """Moment of a^p b^q in the Gaussian quadrant at unit diagonal."""
    assert min(p, q) >= 0 and (p+q) % 2 == 0
    h = (p+q)//2
    if h == 0:
        return Poly(0, c), Poly(1, c)
    candidates = []
    if p >= 2:
        candidates.append(raise_two(moment(p-2, q), h-1, p-2))
    if q >= 2:
        candidates.append(raise_two(moment(p, q-2), h-1, q-2))
    if p and q:
        candidates.append(deriv(moment(p-1, q-1), h-1))
    first = candidates[0]
    assert all(v == first for v in candidates)
    assert all(t.degree() <= 2*h for t in first)
    return first


def main():
    for h in range(13):
        for p in range(2*h+1):
            q = 2*h - p
            assert moment(p, q) == moment(q, p)
    print('169 Gaussian quadrant moments through total degree 24')
    # Confluent geometric sequences are independent for distinct nonzero bases.
    for bases in [(1, 2, 4), (-2, 1, 3), (2, 2, 4)]:
        matrix = Matrix([[n**j * z**n for z in bases for j in range(3)]
                         for n in range(1, 10)])
        assert matrix.rank() == 3*len(set(bases))
    # Laurent-polynomial verification of the high-frequency coalescence step.
    for k in range(20):
        for m in (1, 3, 10, 100):
            powers = [r*m + s*(m+k) for r in (-1, 1) for s in (-1, 1)]
            for e in (2*m+k, -2*m-k):
                powers.remove(e)
            assert sorted(powers) == [-k, k]
    print('3 sampled exponential families and 80 cosine identities')


if __name__ == '__main__':
    main()
