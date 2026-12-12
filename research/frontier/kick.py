"""Exact response and label checks for the one-pulse theorem."""
from fractions import Fraction as Q
from itertools import product

from plykin import BRANCHES, ID, LETTERS, compose, dot, dual


def check_actions():
    group = {ID}
    while new := {compose(a, b) for a, b in product(group, BRANCHES)} - group:
        group.update(new)
    assert len(group) == 168
    reps = [(g, dual(g)) for g in group]
    for side in range(2):
        pairs = {(g[side][1], g[side][2]) for g in reps}
        assert pairs == {(a, b) for a, b in product(LETTERS, repeat=2) if a != b}
    for l in (1, 2):
        edges = {(g[1], h[l]) for g, h in reps}
        assert edges == {(i, j) for i, j in product(LETTERS, repeat=2) if dot(i, j) == dot(1, l)}
        seen = {1}
        # Negative indices stand for line vertices in the bipartite graph.
        while extra := ({-j for i, j in edges if i in seen}
                        | {i for i, j in edges if -j in seen}) - seen:
            seen.update(extra)
        assert len(seen) == 14
        print(f"Cross orbit with {len(edges)} edges spans all 14 vertices")


def check_inverse():
    u, v = Q(1, 5), Q(-2, 7)
    for constant in (False, True):
        for power, sign in product((4, 20, 120), (-1, 1)):
            eps = Q(sign, 2**power)
            output, instant = set(), set()
            for i in range(14):
                y = Q(2) if constant else Q(14+i, 7)
                z = Q(2*i-13, 4)
                tau = eps/y
                first, second = u+tau*y, v+tau*z
                output.add((tau, first, second))
                instant.add(tau)
                assert (first-u, (first-u)/tau, (second-v)/tau) == (eps, y, z)
            assert len(output) == 14
            assert len(instant) == (1 if constant else 14)
    print("14 recovered labels, both signs, equal or varying radii, through 2^-120")


if __name__ == "__main__":
    check_actions()
    check_inverse()
