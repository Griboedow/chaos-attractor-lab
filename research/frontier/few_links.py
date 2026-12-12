"""Arithmetic of the three-component Dehn fillings. Run from the repo root."""
from collections import defaultdict
from itertools import permutations
from math import isqrt

from four_links import (
    BRAID, ID, POINTS, character_basis, double_profile, dual, group_check, inv,
    lift_relators, substitution,
)


def fano_orbits():
    """Enumerate all abelian images of a torus by all commuting generator pairs."""
    group = [(0, a, b, a ^ b, c, a ^ c, b ^ c, a ^ b ^ c)
             for a, b, c in permutations(range(1, 8), 3) if a ^ b != c]
    assert len(set(group)) == 168
    sizes = set()
    for g in group:
        for h in group:
            if any(g[h[v]] != h[g[v]] for v in range(1, 8)):
                continue
            remaining = set(range(1, 8))
            orbits = []
            while remaining:
                orbit = [remaining.pop()]
                for v in orbit:
                    for w in (g[v], h[v]):
                        if w in remaining:
                            remaining.remove(w)
                            orbit.append(w)
                orbits.append(len(orbit))
            sizes.add(tuple(sorted(orbits)))
    assert min(len(s) for s in sizes if len(s) > 1) == 3
    print("Fano torus orbits", sorted(sizes))


def restriction_table(relators, images):
    """Match the ranks in both chain models to the two outer boundary cycles."""
    fields = (5, 1091)
    free, rows = double_profile(relators, images, fields)
    edges, paths = lift_relators(relators, images)
    columns, basis = character_basis(7, edges, paths)
    assert tuple(columns) == free and len(basis) == 4 and len(rows) == 15
    boundary_edges, loops = lift_relators([[4], [1, 2, 3]*7], images)
    assert boundary_edges == edges
    table = defaultdict(list)
    for mask, *dimensions in rows:
        z = 0
        for j, vector in enumerate(basis):
            if (mask >> j) & 1:
                z ^= vector
        values = [sum((z >> (abs(i)-1)) & 1 for i in loop) % 2 for loop in loops]
        assert len(set(values[:7])) == len(set(values[7:])) == 1
        table[values[0], values[7]].append(dimensions)
    assert {k: len(v) for k, v in table.items()} == {
        (0, 0): 3, (0, 1): 4, (1, 0): 4, (1, 1): 4
    }
    assert table[0, 0] == [[6, 6]]*3
    return [sorted(row[j] for row in table[j, 1]) for j in range(2)]


def main():
    if not __debug__:
        raise SystemExit("Run without -O to keep the checks enabled.")
    group_check()
    fano_orbits()
    words, matrix = substitution(BRAID)
    assert matrix == ((13, 19), (15, 22)) and len(BRAID) == 16
    sums = {a + n//a for n in (-33, 37) for a in range(-37, 38)
            if a and n % a == 0}
    assert all((s - len(BRAID)) % 42 for s in sums)
    relators = [[4, i, -4] + inv(w) for i, w in enumerate(words, 1)]
    for name, generators, expected in (
        ("Points", POINTS, [[4, 4, 5, 5], [4, 4, 4, 4]]),
        ("Lines", tuple(map(dual, POINTS)), [[4, 4, 4, 4], [4, 4, 4, 5]]),
    ):
        images = (*generators, ID)
        results = restriction_table(relators, images)
        assert results == expected
        for q, p in enumerate((5, 1091)):
            assert all(p % i for i in range(2, isqrt(p)+1))
            # Directly add a filling relator for one example in either parity.
            free, rows = double_profile(
                relators + [[4] + [1, 2, 3]*(7*q)], images, (p,))
            assert len(free) == 3 and len(rows) == 7
            count = sum(b == 3 for _, b in rows)
            assert count == results[q].count(4)
            print(name, "q mod 2 =", q, "p =", p, "before", results[q],
                  "after, number of b1 = 3:", count)


if __name__ == "__main__":
    main()
