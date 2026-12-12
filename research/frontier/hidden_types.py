"""Enumerate the two exact inverse problems in frontier-finite.md."""
from collections import Counter
from itertools import product

from five import apply, trace, triangular, vectors
from plykin import BRANCHES, ID, LETTERS, compose, dual


def span(gens, old=frozenset({ID})):
    group = set(old)
    frontier = list(old)
    while frontier:
        g = frontier.pop()
        for a in gens:
            h = compose(g, a)
            if h not in group:
                group.add(h)
                frontier.append(h)
    return frozenset(group)


def fano():
    group = span(BRANCHES)
    assert len(group) == 168
    gens = {frozenset({ID}): ()}
    pending = list(gens)
    while pending:
        h = pending.pop()
        missing = set(group-h)
        while missing:
            a = next(iter(missing))
            missing.difference_update(compose(a, b) for b in h)
            entries = gens[h]+(a,)
            new = span(entries, h)
            if new not in gens:
                pending.append(new)
                gens[new] = entries

    def order(a):
        s, j = a, 1
        while s != ID:
            j += 1
            s = compose(s, a)
        return j

    orders = {a: order(a) for a in group}
    target = {h for h in gens if {orders[a] for a in h} == {1, 2, 3, 4}}
    predicted = {frozenset(g for g in group if s(g)[i] == i)
                 for s in (lambda g: g, dual) for i in LETTERS}
    assert len(gens) == 179 and len(predicted) == 14 and target == predicted
    assert all(len(h) == 24 for h in target)
    print("GL(3,2): 179 subgroups, 14 stabilizers in two classes")


def triangular_test(p, k):
    V = vectors(p, k)
    wanted = {C for C in triangular(p, k) if not trace(C, p)}
    admitted = {v: {apply(C, v, p) for C in wanted} for v in V}
    possible = {T for T in product(V, repeat=k)
                if all(apply(T, v, p) in admitted[v] for v in V)}
    assert possible == set(triangular(p, k))
    counts = Counter(trace(T, p) for T in possible)
    assert len(counts) == p and set(counts.values()) == {len(wanted)}
    print(f"p={p}, k={k}: {len(possible)} matrices in {len(counts)} trace classes")


if __name__ == "__main__":
    fano()
    for params in [(2, 2), (3, 2), (2, 3), (5, 2)]:
        triangular_test(*params)
