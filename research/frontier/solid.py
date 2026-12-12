"""Exact discrete checks for the two three-dimensional solid attractors."""
from fractions import Fraction
from itertools import product
from math import comb, isqrt

from plykin import BRANCHES, ID, LETTERS, compose, dot, dual, orbits


def matrix_check():
    a, b = 2, -14
    matrix = (1-4*a*b, 2*a, -2*b, 1)
    assert matrix == (113, 4, 28, 1)
    x, y, z, t = matrix
    assert x*t-y*z == 1
    assert tuple(q % 2 for q in matrix) == (1, 0, 0, 1)
    center = (x+t)//2
    assert 2*center == x+t == 114 and center**2-1 == 3248
    assert isqrt(3248)**2 != 3248
    print('Matrix', matrix, 'larger eigenvalue 57 + sqrt(3248)')


def incidence_check():
    group = {ID}
    while more := {compose(p, g) for p in group for g in BRANCHES} - group:
        group.update(more)
    assert len(group) == 168
    for point in LETTERS:
        h = [g for g in group if g[point] == point]
        assert len(h) == 24
        parts = set(orbits(LETTERS, [dual(g) for g in h]))
        incident = frozenset(line for line in LETTERS if not dot(point, line))
        assert len(incident) == 3 and parts == {incident, LETTERS-incident}
    print('Every point stabilizer splits the lines into 3 incident and 4 nonincident')


def phases():
    samples = range(7)
    phases = [Fraction(i, 13) for i in samples]
    error = Fraction(1, 104)

    def distance(x):
        return min(x % 1, (-x) % 1)

    for i, j in product(samples, repeat=2):
        if i != j:
            # Distinct readings cannot both be critical for cosine.
            delta = phases[i]-phases[j]
            assert min(distance(delta), distance(delta+Fraction(1, 2))) > 2*error
    for j in range(-6, 7):
        if j:
            # For overlapping windows the same-sign congruence is impossible.
            assert distance(Fraction(j, 13)) > 2*error
    # Opposite-sign congruences cannot hold at consecutive samples.
    assert distance(2*phases[1]) > 4*error
    # Degrees for interpolation of fourteen values and six gradients.
    assert 2*len(samples)-1 == 13 and 1+2*(6-1) <= 13
    assert len(samples) > 2*3 and len(samples)-1 > 2*3-1
    print('Phase margins verified, polynomial family dimension', comb(13+3, 3))


def pulse_windows():
    drift = Fraction(1, 1000)
    epsilon = Fraction(1, 10000)
    assert 8*epsilon < drift  # phase error <= 2*pi*epsilon, pi < 4
    for q, a in [(5, Fraction(1, 20)), (4, Fraction(1, 8))]:
        step = Fraction(1, q)
        left = a-step/10
        right = a+2*step+step/10
        assert 0 < left-drift < right+drift < 1
        assert right-left+2*drift < 3*step
        if q == 5:
            assert 0 < left-epsilon < right+epsilon < Fraction(1, 2)
        else:
            # With three occupied positions, the fourth is strictly inside
            # a monotone half-turn even allowing the second phase's drift.
            low, high = left-drift+3*step, right+drift+step
            assert (low, high) == (Fraction(849, 1000), Fraction(901, 1000))
            assert Fraction(1, 2) < low-drift < high+drift < 1
        for start in range(q):
            ticks = [(start+j) % q for j in range(q+1)]
            assert set(zip(ticks, ticks[1:])) == {(i, (i+1) % q) for i in range(q)}
    print('Pulse windows and all directed sampling edges verified for q = 5, 4')


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    matrix_check()
    incidence_check()
    phases()
    pulse_windows()
