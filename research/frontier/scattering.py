"""Finite cusp channels and homology ranks for the two scattering reports."""
from collections import Counter
from fractions import Fraction
from itertools import combinations, product

from four_links import BRAID, ID, LETTERS, POINTS, compose, cycles, dot, dual
from plykin import BRANCHES, orbits


def cusp_generators():
    """Track peripheral conjugators directly in GL(3,2) along the Artin action."""
    current, conjugator = list(POINTS), [ID]*3
    r = [0, 1, 2]
    for digit in BRAID:
        i = int(digit)-1
        j = i+1
        a, b = current[i:j+1]
        assert compose(a, a) == ID
        current[i], current[j] = compose(a, compose(b, a)), a
        conjugator[i], conjugator[j] = compose(a, conjugator[j]), conjugator[i]
        r[i], r[j] = r[j], r[i]
    assert tuple(current) == POINTS and r == [2, 0, 1]
    u = compose(conjugator[0], compose(conjugator[2], conjugator[1]))
    assert compose(u, u) == POINTS[0]
    assert u == (0, 2, 6, 4, 3, 1, 5, 7)
    a, b, c = POINTS
    return u, compose(c, compose(b, a))


def blocks(permutation):
    return sorted(map(frozenset, cycles(permutation)), key=len)


def overlaps(parts, g):
    return tuple(Fraction(len(o.intersection(g[i] for i in o)), len(o)) for o in parts)


def triple_ranks(branches):
    """Lift both multitwists. Compute ranks via minors of a two-row matrix."""
    a, b, c, d = branches
    labels = [(j, cycle) for j, p in enumerate(branches) for cycle in orbits(LETTERS, (p,))]
    assert len(labels) == 16
    vertices = [(side, component) for side, pair in enumerate(((a, b), (c, d)))
                for component in orbits(LETTERS, pair)]
    edges = []
    for orbit in orbits(LETTERS, (compose(a, b),)):
        u, v = [node for node in vertices if orbit <= node[1]]
        assert 2 % len(orbit) == 0
        edges.append((u, v, 2 // len(orbit)))
    assert len(edges) == len(vertices) - 1 == 5

    cuts = []
    for edge in edges:
        component = {edge[0]}
        while more := {v for e in edges if e != edge
                       for u, v in (e[:2], e[:2][::-1]) if u in component} - component:
            component.update(more)
        assert edge[1] not in component
        punctures = {i for i, (j, z) in enumerate(labels)
                     if any(j // 2 == side and z <= part for side, part in component)}
        cuts.append((edge[2], punctures))
    assert list(orbits(LETTERS, (compose(b, c),))) == [frozenset(LETTERS)]
    cuts.append((-2, {i for i, (j, _) in enumerate(labels) if j in (1, 2)}))

    indices = range(16)
    m = [[sum(e for e, part in cuts if i in part and j in part)
          for j in indices] for i in indices]
    counts = Counter()
    for triple in combinations(indices, 3):
        i, j, k = triple
        outside = [z for z in indices if z not in triple]
        t = outside[0]
        x, y = [[m[u][z] - m[i][z] - m[u][t] + m[i][t] for z in outside[1:]]
                for u in (j, k)]
        if any(x[a] * y[b] != x[b] * y[a] for a, b in combinations(range(len(x)), 2)):
            counts[6] += 1
        else:
            counts[5 if any(x + y) else 4] += 1
    return counts


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    group = {ID}
    while more := {compose(g, h) for g in group for h in POINTS} - group:
        group.update(more)
    assert len(group) == 168
    for g in group:
        inverse_transpose = dual(g)
        assert all(dot(inverse_transpose[l], g[p]) == dot(l, p)
                   for l, p in product(LETTERS, repeat=2))

    u, d = cusp_generators()
    points, lines = blocks(u), blocks(dual(u))
    sizes = [1, 2, 4]
    assert [len(o) for o in points] == [len(o) for o in lines] == sizes
    assert blocks(d) == blocks(dual(d)) == [frozenset(LETTERS)]
    incidence = [[sum(not dot(l, p) for l in line for p in point)
                  for point in points] for line in lines]
    assert incidence == [[1, 2, 0], [2, 0, 4], [0, 4, 8]]

    # U = (D^{-1/2} R D^{-1/2} - 3P)/sqrt(2) + P
    # where P projects onto sqrt(d)/sqrt(7). Work before adjoining radicals.
    for i, j in product(range(3), repeat=2):
        assert sum(incidence[i]) == 3*sizes[i]
        assert sum(row[j] for row in incidence) == 3*sizes[j]
        gram = sum(Fraction(row[i]*row[j], size) for row, size in zip(incidence, sizes))
        assert gram == 2*sizes[i]*(i == j) + sizes[i]*sizes[j]

    b = POINTS[1]
    assert overlaps(points, b) == (0, Fraction(1, 2), 1)
    assert overlaps(lines, dual(b)) == (1, 0, Fraction(1, 2))
    order = sorted(group)
    signatures = set()
    for parts, action in [(points, order), (lines, list(map(dual, order)))]:
        rows = [overlaps(parts, g) for g in action]
        for n, signature in zip(sizes, zip(*rows)):
            assert sum(signature) / len(order) == Fraction(n, 7)
            signatures.add(signature)
    assert len(signatures) == 6
    print("Cusp incidence blocks", incidence)
    print("Six different marked overlaps over the order-four cusp")
    print("One shared unsplit channel over the order-seven cusp")

    for g in BRANCHES:
        assert g in group
        x, y = blocks(g), blocks(dual(g))
        p = set(zip(*(overlaps(x, h) for h in order)))
        q = set(zip(*(overlaps(y, dual(h)) for h in order)))
        assert p.isdisjoint(q)
    print("No common reflection signature in the sixteen-cusp pair")
    for branches, expected in [(BRANCHES, 65), (tuple(map(dual, BRANCHES)), 62)]:
        ranks = triple_ranks(branches)
        assert ranks == {5: expected, 6: 560 - expected}
        print("Ranks of sums over cusp triples", sorted(ranks.items()))


if __name__ == "__main__":
    main()
