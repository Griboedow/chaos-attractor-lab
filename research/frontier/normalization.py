"""Finite checks for the two-state counterexample and the periodic block rule.

These verify specific orbit choices, the puncture relations and finite
permutations. The smooth construction and classification are analytic proofs.
"""
from fractions import Fraction
from itertools import permutations, product
from math import lcm


M = ((113, 4), (28, 1))
ID = ((1, 0), (0, 1))
PERIODS = (3, 5, 7, 11, 13, 17, 19, 23)


def multiply(a, b):
    return tuple(tuple(sum(x*y for x, y in zip(row, col))
                       for col in zip(*b)) for row in a)


def advance(v, modulus):
    return tuple(sum(x*y for x, y in zip(row, v)) % modulus for row in M)


def cycles(perm):
    """Actual cycles of a finite permutation, with no preferred origin."""
    unseen = set(range(len(perm)))
    assert set(perm) == unseen
    while unseen:
        x = min(unseen)
        path = []
        while x in unseen:
            path.append(x)
            unseen.remove(x)
            x = perm[x]
        assert x == path[0]
        yield tuple(path)


def lift_lengths(perm, block_maps):
    """Compare direct time-T permutation with returns at the block periods."""
    size = len(block_maps[0])
    full = tuple(perm[i]*size + b for i, row in enumerate(block_maps) for b in row)
    observed = sorted(map(len, cycles(full)))
    predicted = []
    orders = []
    for c in cycles(perm):
        g = tuple(range(size))
        for i in c:
            g = tuple(block_maps[i][x] for x in g)
        lengths = [len(cycle) for cycle in cycles(g)]
        predicted.extend(len(c)*x for x in lengths)
        orders.append(len(c)*lcm(*lengths))
    assert observed == sorted(predicted)
    assert lcm(*observed) == lcm(*orders)


def witness(p):
    """An explicit rational torus orbit with no antipodal identification."""
    assert p % 2 and p > 2 and all(p % k for k in range(2, p))
    a = ID
    for _ in range(p):
        a = multiply(M, a)
    (x, y), (z, w) = a
    assert x*w-y*z == 1
    modulus = x+w-2
    assert modulus > M[0][0]+M[1][1]-2

    # A column of the adjugate of M**p-I, divided by |det(M**p-I)|.
    for start in ((w-1, -z), (-y, x-1)):
        start = tuple(c % modulus for c in start)
        if advance(start, modulus) != start:
            break
    else:
        raise AssertionError("both generators fixed")
    state = start
    orbit = set()
    for _ in range(p):
        orbit.add(state)
        state = advance(state, modulus)
    assert state == start and len(orbit) == p
    negatives = {tuple((-x) % modulus for x in v) for v in orbit}
    assert not orbit.intersection(negatives)
    # First return is M**p, with no negation in the quotient. Positive
    # eigenvalues follow from determinant one and trace greater than two.
    return modulus


def rank(rows):
    """Rational row reduction of the peripheral relations."""
    echelon = {}
    for row in rows:
        v = list(map(Fraction, row))
        for j in sorted(echelon):
            if v[j]:
                v = [x-v[j]*y for x, y in zip(v, echelon[j])]
        if any(v):
            pivot = next(j for j, x in enumerate(v) if x)
            echelon[pivot] = [x/v[pivot] for x in v]
    return len(echelon)


def puncture_rank(perm):
    n = len(perm)
    rows = [[1]*n]
    for i, j in enumerate(perm):
        r = [0]*n
        r[i] += 1
        r[j] -= 1
        rows.append(r)
    return 1+n-rank(rows)  # suspension contributes one independent class


def main():
    count = 0
    for blocks, degree in ((3, 2), (3, 3), (2, 4), (4, 2)):
        for perm in permutations(range(blocks)):
            for maps in product(permutations(range(degree)), repeat=blocks):
                lift_lengths(perm, maps)
                count += 1
    print(count, "periodic block permutations checked")

    assert all(advance(v, 2) == v for v in product(range(2), repeat=2))
    perm = list(range(4))
    assert puncture_rank(perm) == 4
    for n, p in enumerate(PERIODS, 1):
        modulus = witness(p)
        k = len(perm)
        perm.extend(k+(i+1) % p for i in range(p))
        b1 = puncture_rank(perm)
        assert b1 == 4+n == len(list(cycles(perm)))
        print("added period", p, "modulus", modulus, "rank", b1)


if __name__ == "__main__":
    main()
