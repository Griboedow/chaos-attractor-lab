"""Exact four-component link and double-cover checks. Standard library only.

Permutations are one-based with a fixed dummy zero, and gh acts by h first.
A group word in the presentation is traversed from left to right with the
inverse permutation on its labels. See docs/frontier-four-links.md.
"""
from collections import Counter
from itertools import product
from math import gcd

ID = tuple(range(8))
LETTERS = ID[1:]
BRAID = "1222222121112211"
POINTS = (
    (0, 6, 5, 3, 4, 2, 1, 7),
    (0, 2, 1, 3, 7, 5, 6, 4),
    (0, 7, 2, 5, 4, 3, 6, 1),
)


def compose(a, b):
    return tuple(a[i] for i in b)


def inverse(g):
    return tuple(g.index(i) for i in range(len(g)))


def dot(a, b):
    return (a & b).bit_count() % 2


def dual(g):
    def image(a):
        b, = [b for b in ID if all(dot(a, i) == dot(b, g[i]) for i in (1, 2, 4))]
        return b
    return tuple(image(a) for a in ID)


def cycles(g):
    unseen = set(LETTERS)
    parts = []
    while unseen:
        orbit, i = [], min(unseen)
        while i in unseen:
            unseen.remove(i)
            orbit.append(i)
            i = g[i]
        parts.append(tuple(orbit))
    return parts


def cycle_type(g):
    return sorted(map(len, cycles(g)))


def group_check():
    group = {ID}
    while more := {compose(g, h) for g in group for h in POINTS} - group:
        group.update(more)
    assert len(group) == 168
    for g in group:
        assert sorted(g) == list(ID)
        assert all(g[i ^ j] == (g[i] ^ g[j]) for i, j in product(ID, repeat=2))
        assert cycle_type(g) == cycle_type(dual(g))
    # Check that a point stabilizer does not stabilize any line.
    point = [g for g in group if g[1] == 1]
    assert len(point) == 24
    assert {i for i in LETTERS if all(dual(g)[i] == i for g in point)} == set()


def inv(word):
    return [-a for a in reversed(word)]


def reduced(word):
    result = []
    for a in word:
        if result and result[-1] == -a:
            result.pop()
        else:
            result.append(a)
    return result


def substitution(braid):
    words = [[1], [2], [3]]
    matrix = ((1, 0), (0, 1))
    for letter in braid:
        assert letter in "12"
        i = int(letter) - 1
        a, b = words[i:i + 2]
        words[i:i + 2] = [reduced(a + b + inv(a)), a]
        matrix = tuple((x, x+y) if i == 0 else (x-y, y) for x, y in matrix)
    assert reduced(sum(words, [])) == [1, 2, 3]
    return words, matrix


def evaluate(word, images):
    out = ID
    for letter in word:
        p = images[abs(letter)-1]
        out = compose(out, p if letter > 0 else inverse(p))
    return out


def ends(words, images):
    """Transport conjugates of meridians and verify the end orbits."""
    assert tuple(evaluate(w, images) for w in words) == images
    d = evaluate([-3, -2, -1], images)
    assert [cycle_type(g) for g in (*images, d)] == [[1, 1, 1, 2, 2]]*3 + [[7]]
    # Read a conjugator from each freely reduced word.
    h, r = [], []
    for w in words:
        half = len(w)//2
        head = w[:half]
        assert w[half+1:] == inv(head)
        assert w[half] > 0
        r.append(w[half]-1)
        h.append(evaluate(head, images))
    assert r == [2, 0, 1]
    u = compose(h[0], compose(h[r[0]], h[r[r[0]]]))
    # Removing a final meridian power can change the longitudinal
    # representative. The generated peripheral group is unchanged.
    assert compose(u, u) == images[0]
    assert cycle_type(u) == [1, 2, 4]
    # The lift of a return sends the a-th meridian orbit to its
    # transported orbit, with the three puncture labels permuted.
    perms = {}
    for i, g in enumerate(images):
        for orbit in cycles(g):
            dest = tuple(sorted(inverse(h[i])[q] for q in orbit))
            assert dest in [tuple(sorted(z)) for z in cycles(images[r[i]])]
            perms[i, tuple(sorted(orbit))] = (r[i], dest)
    assert set(perms) == set(perms.values())
    sizes = []
    while perms:
        curr = min(perms)
        size = 0
        while curr in perms:
            curr = perms.pop(curr)
            size += 1
        sizes.append(size)
    assert sorted(sizes) == [3, 6, 6]
    print("Peripheral generator", u[1:], "inner end orbit sizes", sorted(sizes))


def rank(rows, p=None):
    """Rank over Q by integer row operations, or over the prime field."""
    a = [r[:] for r in rows]
    n = 0
    for j in range(len(a[0])):
        k = next((i for i in range(n, len(a)) if (a[i][j] % p if p else a[i][j])), None)
        if k is None:
            continue
        a[k], a[n] = a[n], a[k]
        lead = a[n][j]
        for i in range(n+1, len(a)):
            value = a[i][j]
            if not value:
                continue
            row = [lead*y - value*x for x, y in zip(a[n], a[i])]
            if p:
                a[i] = [x % p for x in row]
            else:
                scale = gcd(*row) or 1
                a[i] = [x//scale for x in row]
        n += 1
    return n


def lifted_path(word, start, images):
    """Signed edges in the closed lift at a specified starting vertex."""
    d = len(images[0]) - 1
    v, path = start, []
    for letter in word:
        j = abs(letter)-1
        assert 0 <= j < len(images)
        if letter > 0:
            path.append(j*d + v)
            v = inverse(images[j])[v]
        else:
            v = images[j][v]
            path.append(-(j*d + v))
    assert v == start
    return path


def lift_relators(relators, images):
    """Return all lifted signed edge paths and the endpoints of positive edges."""
    d = len(images[0]) - 1
    identity = list(range(d+1))
    assert all(g[0] == 0 and sorted(g) == identity for g in images)
    hops = [inverse(g) for g in images]
    edges = [(v, perm[v]) for perm in hops for v in range(1, d+1)]
    paths = [lifted_path(r, i, images) for r in relators for i in range(1, d+1)]
    return edges, paths


def character_basis(d, edges, paths):
    """Gauge-fix on a spanning tree and solve mod 2, using bit vectors."""
    roots = list(range(d+1))
    equations = []
    for i, (a, b) in enumerate(edges):
        u, v = roots[a], roots[b]
        if u != v:
            equations.append(1 << i)
            roots = [u if x == v else x for x in roots]
    assert len(equations) == d-1
    for path in paths:
        z = 0
        for e in path:
            z ^= 1 << (abs(e)-1)
        equations.append(z)
    pivots = {}
    for z in equations:
        while z:
            bit = z & -z
            if bit not in pivots:
                pivots[bit] = z
                break
            z ^= pivots[bit]
    free = [i for i in range(len(edges)) if 1 << i not in pivots]
    basis = []
    for i in free:
        z = 1 << i
        for bit, row in sorted(pivots.items(), reverse=True):
            if (z & row).bit_count() % 2:
                z |= bit
        assert all((z & row).bit_count() % 2 == 0 for row in equations)
        basis.append(z)
    return free, basis


def boundary(paths, size, character=0, *, direct=False):
    """Face rows in the sign local system, or in the full double cover."""
    rows = []
    for path in paths:
        layer = 0
        row = [0] * (2*size if direct else size)
        for e in path:
            j = abs(e)-1
            flip = (character >> j) & 1
            if e < 0:
                layer ^= flip
            v = 1 if e > 0 else -1
            if direct:
                row[layer*size+j] += v
            else:
                row[j] += -v if layer else v
            if e > 0:
                layer ^= flip
        assert layer == 0
        rows.append(row)
        if direct:
            rows.append(row[size:] + row[:size])
    return rows


def peripheral_homology(words, images, relators):
    """Check all four peripheral maps in meridian coordinates."""
    h1, h2, h3 = [w[:len(w)//2] for w in words]
    beta = inv(h2)+[4]+inv(h3)+[4]+inv(h1)+[4]
    labels = {len(a): min(a) for a in cycles(evaluate(beta, images))}
    loops = [([4], 1), ([1, 2, 3]*7, 1),
             ([1, 1], labels[4]), (beta*2+[1], labels[4]),
             ([1], labels[2]), (beta*2, labels[2]),
             ([1], labels[1]), (beta, labels[1])]
    paths = [lifted_path(w, i, images) for w, i in loops]
    rows = boundary(lift_relators(relators, images)[1], 28)
    peripheral = boundary(paths, 28)
    meridians = peripheral[::2]
    assert rank(rows) == 18 and rank(rows+meridians) == 22
    matrix = [[0, 6, 6, 3], [6, -15, -12, -9], [6, -12, -25, -3], [3, -9, -3, -5]]
    for coeffs, row in zip(matrix, peripheral[1::2]):
        residual = [x-sum(a*v for a, v in zip(coeffs, values))
                    for x, values in zip(row, zip(*meridians))]
        assert rank(rows+[residual]) == 18
    print("Cusp lifts", labels, "peripheral matrix", matrix)


def double_profile(relators, images, fields=(None, 5)):
    """A fixed spanning-tree gauge, then all nonzero double characters."""
    d = len(images[0])-1
    edges, paths = lift_relators(relators, images)
    size = len(edges)
    free, basis = character_basis(d, edges, paths)
    trivial = boundary(paths, size)
    betti = {p: size-d+1-rank(trivial, p) for p in fields}
    results = []
    for mask in range(1, 1 << len(basis)):
        z = 0
        for i, vector in enumerate(basis):
            if (mask >> i) & 1:
                z ^= vector
        signed = boundary(paths, size, z)
        full = boundary(paths, size, z, direct=True)
        pair = []
        for p in fields:
            n = 2*(size-d)+1-rank(full, p)
            assert n == betti[p]+size-d-rank(signed, p)
            pair.append(n)
        results.append((mask, *pair))
    return tuple(free), tuple(results)


def main():
    if not __debug__:
        raise SystemExit("Run without -O to keep the checks enabled.")
    group_check()
    for p in (3, 5):
        assert pow(p, 8, 17) == 16
    words, matrix = substitution(BRAID)
    assert matrix == ((13, 19), (15, 22))
    print("Braid", BRAID, "matrix", matrix, "word lengths", [len(w) for w in words])
    relators = [[4, i, -4] + inv(w) for i, w in enumerate(words, 1)]
    for name, images in [("Points", POINTS), ("Lines", tuple(map(dual, POINTS)))]:
        print(name)
        ends(words, images)
        peripheral_homology(words, (*images, ID), relators)
        free, results = double_profile(relators, (*images, ID), (None, 3, 5))
        q, mod3, mod5 = [[row[k] for row in results] for k in (1, 2, 3)]
        print("Free edges", tuple(i+1 for i in free), "Q", q, "F3", mod3, "F5", mod5)
        assert len(free) == 4 and Counter(q) == {4: 9, 6: 6}
        assert Counter(mod5) == ({4: 6, 5: 3, 6: 6} if name == "Points" else {4: 9, 6: 6})

        assert Counter(mod3) == ({4: 6, 5: 2, 6: 4, 7: 2, 8: 1} if name == "Points"
                                 else {4: 5, 5: 3, 6: 5, 7: 1, 8: 1})
        hom = 3**4 + sum(3**(v-3) for v in mod3)
        onto = hom - 3**4 - 15*3
        assert onto % 6 == 0
        triples = (3**4-1)//2 + onto//6
        print("Homomorphisms to S3", hom, "surjective", onto, "triple covers", triples)
        assert (hom, onto, triples) == ((630, 504, 124) if name == "Points" else (582, 456, 116))


if __name__ == "__main__":
    main()
