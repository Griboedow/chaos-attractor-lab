"""Finite checks for the two sheet minima in docs/frontier-loop-cost.md."""
from collections import Counter
from itertools import permutations, product
from math import comb, prod


def minimum(k, p=2):
    return p * prod(1 + p**i for i in range(1, k))


def transitive_minimum(k, p):
    return p**(k * (k + 3) // 2 - 1)


def subgroup_lattice(group, identity, multiply):
    """Breadth first by number of generators. Finiteness supplies inverses."""
    root = frozenset([identity])
    basis = {root: ()}
    queue = [root]
    for h in queue:
        for x in group - h:
            gens = basis[h] + (x,)
            points = [identity]
            seen = set(points)
            for y in points:
                for g in gens:
                    z = multiply(y, g)
                    if z not in seen:
                        seen.add(z)
                        points.append(z)
            child = frozenset(seen)
            if child not in basis:
                basis[child] = gens
                queue.append(child)
    return {h: len(b) for h, b in basis.items()}


def mobius(lattice):
    coefficients = {}
    for h in sorted(lattice, key=len, reverse=True):
        coefficients[h] = -sum(v for k, v in coefficients.items() if h < k) if coefficients else 1
    return coefficients


def quotient_checks(name, group, identity, multiply):
    """All normal subgroups, including trivial and improper kernels."""
    lattice = subgroup_lattice(group, identity, multiply)
    mu = mobius(lattice)
    norm = sum(map(abs, mu.values()))
    assert norm >= minimum(lattice[group])
    count = 0
    for n in lattice:
        if any({multiply(x, y) for y in n} != {multiply(y, x) for y in n}
               for x in group):
            continue
        count += 1
        # Work with subgroups above n as a model for the quotient lattice.
        quotient = [h for h in lattice if n <= h]
        qmu = mobius(quotient)
        c = Counter()
        for h, v in mu.items():
            preimage = frozenset(multiply(a, b) for a in n for b in h)
            assert preimage in qmu
            m = len(n) // len(n & h)
            c[preimage, m] += v
        indices = {m for _, m in c}
        for j in quotient:
            for m in indices:
                assert c[j, m] == qmu[j] * c[group, m]
        qnorm = sum(map(abs, qmu.values()))
        assert norm >= qnorm * sum(abs(c[group, m]) for m in indices)
        qrank = min(lattice[h] for h in lattice if len(h) * len(n) == len(group) * len(h & n))
        if qrank + 1 == lattice[group]:
            assert sum(c[group, m] * (len(n) // m)**qrank for m in indices) == 0
            assert norm >= qnorm * (1 + 2**qrank)
    print(f'{name} has {len(lattice)} subgroups, {count} quotients, M = {norm}')


def unrestricted(k, p):
    """Check all marks, including exact multiplicities of coset actions."""
    if p == 2:
        group = frozenset(range(2**k))
        lattice = subgroup_lattice(group, 0, int.__xor__)
    else:
        group = frozenset(product(range(p), repeat=k))

        def add(a, b):
            return tuple((x+y) % p for x, y in zip(a, b))

        lattice = subgroup_lattice(group, (0,)*k, add)
    mu = mobius(lattice)
    sizes = [Counter(), Counter()]
    for h, rank in lattice.items():
        j = k - rank
        assert len(h) == p**rank
        assert mu[h] == (-1)**j * p**comb(j, 2)
        copies = p**(1 + comb(j, 2) - j)
        sizes[j % 2][h] = copies * len(group) // len(h)
    assert sizes[0].total() == sizes[1].total() == minimum(k, p)
    for h in lattice:
        fixed = [sum(v for j, v in counts.items() if h <= j) for counts in sizes]
        assert fixed[0] - fixed[1] == (p if h == group else 0)
    print(f'k={k} p={p} unrestricted, {len(lattice)} subspaces, {minimum(k, p)} sheets')


def linear_witness(k, p):
    """Check a trace-one map per hyperplane and the dimension of their span."""
    vectors = list(product(range(p), repeat=k))
    zero = vectors[0]
    rows = []
    for lam in vectors[1:]:
        i = next(i for i, t in enumerate(lam) if t)
        if lam[i] != 1:
            continue
        matrix = tuple(lam if j == i else zero for j in range(k))
        assert sum(row[j] for j, row in enumerate(matrix)) % p == 1
        assert all(not row[m] for j, row in enumerate(matrix) for m in range(j))
        for v in vectors:
            if sum(a*b for a, b in zip(lam, v)) % p == 0:
                assert all(sum(a*b for a, b in zip(row, v)) % p == 0 for row in matrix)
        rows.append([x for row in matrix for x in row])
    assert len(rows) == (p**k - 1) // (p - 1)
    # The witnesses span the upper triangular matrices. The trace orthogonal
    # complement is then exactly the strictly upper triangular matrices.
    rank = 0
    for i in range(k*k):
        j = next((j for j in range(rank, len(rows)) if rows[j][i]), None)
        if j is None:
            continue
        rows[j], rows[rank] = rows[rank], rows[j]
        inv = pow(rows[rank][i], -1, p)
        for j in range(rank + 1, len(rows)):
            factor = inv * rows[j][i] % p
            rows[j] = [(x - factor*y) % p for x, y in zip(rows[j], rows[rank])]
        rank += 1
    assert rank == k * (k+1) // 2
    assert len(vectors) * p**(rank-1) == transitive_minimum(k, p)
    print(f'k={k} p={p} transitive, {len(rows)} hyperplanes, {transitive_minimum(k, p)} sheets')


def main():
    if not __debug__:
        raise SystemExit('Run without -O')
    for n, b in [(3, 0), (3, 2), (4, 0)]:
        def multiply(x, y):
            return tuple(x[0][i] for i in y[0]), x[1] ^ y[1]
        group = frozenset(product(permutations(range(n)), range(2**b)))
        quotient_checks(f'S{n} x C2^{b}', group, (tuple(range(n)), 0), multiply)
    for k in range(2, 6):
        unrestricted(k, 2)
        if k <= 3:
            unrestricted(k, 3)
        for p in (2, 3):
            linear_witness(k, p)


if __name__ == '__main__':
    main()
