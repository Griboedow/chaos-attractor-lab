"""Integer checks for the seven-sheeted point and line suspensions.

The topological identification of the cup product, the smooth modification
and hyperbolicity are proved in docs/frontier-plykin.md.
"""
from collections import Counter
from itertools import product
from math import lcm

ID = tuple(range(8))
LETTERS = frozenset(range(1, 8))
BRANCHES = (
    (0, 1, 2, 3, 6, 7, 4, 5),
    (0, 1, 2, 3, 7, 6, 5, 4),
    (0, 4, 3, 7, 1, 5, 2, 6),
    (0, 4, 6, 2, 5, 1, 3, 7),
)


def compose(a, b):
    return tuple(a[i] for i in b)


def dot(a, b):
    return (a & b).bit_count() & 1


def dual(a):
    # Find the unique covector satisfying (a^-t l)(a v) = l(v) on a basis.
    out = []
    for line in ID:
        image, = [j for j in ID if all(dot(j, a[v]) == dot(line, v) for v in (1, 2, 4))]
        out.append(image)
    return tuple(out)


def orbits(letters, generators):
    remain = set(letters)
    while remain:
        orbit = {min(remain)}
        while more := {g[i] for g in generators for i in orbit} - orbit:
            orbit.update(more)
        remain -= orbit
        yield frozenset(orbit)


def cycles(p):
    return list(orbits(LETTERS, (p,)))


def order(p):
    return lcm(*map(len, cycles(p)))


def group_check():
    a, b, c, d = BRANCHES
    for p in BRANCHES:
        assert sorted(p) == list(ID)
        assert all(p[i ^ j] == p[i] ^ p[j] for i in ID for j in ID)
    assert compose(compose(a, b), compose(c, d)) == ID
    assert [order(g) for g in BRANCHES] == [2, 2, 4, 3]
    assert [order(compose(a, b)), order(compose(b, c))] == [2, 7]

    group = {ID}
    while more := {compose(p, g) for p in group for g in BRANCHES} - group:
        group.update(more)
    assert len(group) == 168
    for p in group:
        q = dual(p)
        assert q in group
        assert sorted(map(len, cycles(p))) == sorted(map(len, cycles(q)))
        assert all(dot(q[i], p[j]) == dot(i, j) for i in ID for j in ID)
    fixed = {p: {i for i in LETTERS if p[i] == i} for p in group}
    paired = {p: fixed[dual(p)] for p in group}
    tests = Counter((len(fixed[p] & fixed[q]), len(paired[p] & paired[q]))
                    for p, q in product(group, repeat=2))
    assert len(fixed[a] & fixed[b]) == 3 and len(paired[a] & paired[b]) == 1
    assert sum(n for (i, j), n in tests.items() if i != j) == 4452
    print("Joint fixed labels (points, lines), frequency", sorted(tests.items()))


def partition(branches):
    """Cut along every lift of AB, then glue back all even twists."""
    a, b, c, d = branches
    boundaries = sum(len(cycles(p)) for p in branches)
    assert boundaries == 16 and 7*(2-4) == 2-boundaries
    assert list(orbits(LETTERS, branches)) == [LETTERS]
    assert all(14 % (2*len(s)) == 0 for s in cycles(compose(b, c)))
    left = list(orbits(LETTERS, (a, b)))
    right = list(orbits(LETTERS, (c, d)))
    weights = [sum(z <= orbit for p in side for z in cycles(p))
               for side, parts in (((a, b), left), ((c, d), right)) for orbit in parts]
    assert sum(weights) == boundaries
    edges = []
    for z in cycles(compose(a, b)):
        i, = [i for i, x in enumerate(left) if z <= x]
        j, = [j for j, x in enumerate(right, len(left)) if z <= x]
        assert 2 % len(z) == 0
        edges.append((i, j, 2//len(z)))
    assert len(edges) == len(weights)-1
    # Merge vertices explicitly using the even-power edges only.
    groups = [{i} for i in range(len(weights))]
    for i, j, exponent in edges:
        if exponent % 2 == 0:
            s, = [s for s in groups if i in s]
            t, = [t for t in groups if j in t]
            assert s != t
            s.update(t)
            groups.remove(t)
    degrees = []
    for part in groups:
        degree = sum((i in part) != (j in part) for i, j, _ in edges)
        degrees.append((degree, sum(weights[i] for i in part)))
    assert sorted(d for d, w in degrees) == [1, 1, 2]
    sizes = tuple(sorted(w for d, w in degrees if d == 1))
    center, = [w for d, w in degrees if d == 2]
    assert center > 0
    return sizes, center


def rank(columns):
    pivots = {}
    for value in columns:
        while value:
            i = value.bit_length()-1
            if i not in pivots:
                pivots[i] = value
                break
            value ^= pivots[i]
    return len(pivots)


def cup_check(sizes, center):
    # Choose the outer puncture in the center. Pairwise linking parity is
    # one exactly within each outer clique. Basis order is t, x1, ..., x15.
    masks = []
    for n in (*sizes, *([1]*(center-1))):
        masks.extend([((1 << n)-1) << len(masks)]*n)
    assert len(masks) == 15
    counts = Counter()
    for alpha, coeffs in product(range(2), range(1 << 15)):
        columns = [coeffs]
        for j, mask in enumerate(masks):
            c = coeffs & mask
            columns.append(c ^ ((alpha ^ (c.bit_count() & 1)) << j))
        counts[rank(columns)] += 1
    assert counts[0] == 1 and sum(counts.values()) == 1 << 16
    assert counts[1] == sum((1 << (n-1))-1 for n in (*sizes, center))
    return counts


def main():
    if not __debug__:
        raise SystemExit("Run without -O")
    group_check()
    for branches, expected in ((BRANCHES, ((5, 7), 4, 85)),
                               (tuple(map(dual, BRANCHES)), ((3, 3), 10, 517))):
        sizes, center = partition(branches)
        ranks = cup_check(sizes, center)
        print("Outer components", sizes, "center", center, "rank histogram", sorted(ranks.items()))
        assert (sizes, center, ranks[1]) == expected


if __name__ == "__main__":
    main()
