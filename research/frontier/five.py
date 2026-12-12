"""Exact finite checks for the prime-field actions in frontier-five.md."""
from collections import Counter
from itertools import product


def vectors(p, k):
    return tuple(product(range(p), repeat=k))


def triangular(p, k):
    pos = [(i, j) for i in range(k) for j in range(i, k)]
    for coeff in product(range(p), repeat=len(pos)):
        entries = dict(zip(pos, coeff))
        yield tuple(tuple(entries.get((i, j), 0) for j in range(k)) for i in range(k))


def apply(C, v, p):
    return tuple(sum(a*b for a, b in zip(row, v)) % p for row in C)


def trace(C, p):
    return sum(row[i] for i, row in enumerate(C)) % p


def check(p, k):
    V, U = vectors(p, k), tuple(triangular(p, k))
    zero, O = V[0], U[0]
    K = [c for c in U if not trace(c, p)]
    E = [tuple(int(i == j) for j in range(k)) for i in range(k)]
    dot = {(C, v): apply(C, v, p) for C in U for v in V}

    def add(x, y):
        return tuple((a+b) % p for a, b in zip(x, y))

    def plus(C, B):
        return tuple(add(x, y) for x, y in zip(C, B))

    def mul(g, h):
        v, w, B = g
        a, b, A = h
        return add(v, a), add(add(w, b), dot[B, a]), plus(B, A)

    def act(g, x):
        v, w, B = g
        C, u = x
        M = plus(C, B)
        return M, tuple((a+b-c) % p for a, b, c in zip(u, w, dot[M, v]))

    def T(t):
        return ((t,) + zero[1:],) + O[1:]

    # The generators span both vector coordinates and the trace-zero shear space.
    gens = [(v, zero, O) for v in E] + [(zero, w, O) for w in E]
    gens += [(zero, zero, B) for B in K if B != O]
    G = list(product(V, V, K))
    D = p**(k*(k+3)//2-1)
    for t in range(p):
        seen = {act(g, (T(t), zero)) for g in G}
        assert len(seen) == D and all(trace(C, p) == t for C, _ in seen)
        for C in U:
            orbit = {act((v, dot[T(t), v], O), (C, zero)) for v in V}
            assert len(orbit) == len({tuple((a-b) % p for a, b in zip(dot[T(t), v], dot[C, v])) for v in V})
            if trace(C, p) != t:
                assert len(orbit) >= p
                if C == T(trace(C, p)):
                    assert len(orbit) == p

    # Acting on the origin for all g,h with h in the spanning set.
    # Also check every matrix parameter against all generator pairs.
    for g, h in product(G, gens):
        x = T(1), E[0]
        assert act(mul(g, h), x) == act(g, act(h, x))
    for g, h, C in product(gens, gens, U):
        x = C, E[-1]
        assert act(mul(g, h), x) == act(g, act(h, x))

    for row in V[1:]:
        j = next(i for i, a in enumerate(row) if a)
        L = tuple(tuple(a*pow(row[j], -1, p) % p for a in row) if i == j else zero
                  for i in range(k))
        assert L in U and trace(L, p) == 1
        for v in V:
            if sum(a*b for a, b in zip(row, v)) % p:
                continue
            assert dot[L, v] == zero
            for C in U:
                g = v, E[0], K[-1]
                M, u = act(g, (C, E[-1]))
                assert act(g, (plus(C, L), E[-1])) == (plus(M, L), u)

    # Every full graph of k independent shifts is specified by its k columns.
    # B != 0 on the span is handled separately by the proof using subgroup marks.
    split = Counter()
    for cols in product(V, repeat=k):
        marks = Counter(trace(C, p) for C in U if all(dot[C, e] == col
                        for e, col in zip(E, cols)))
        assert sum(marks.values()) <= 1
        split.update(marks)
    assert split == Counter({t: len(K) for t in range(p)})
    profiles = set()
    for s in range(p):
        counts = []
        for t in range(p):
            first = E[0], zero, O
            for _ in range(t):
                first = mul(first, (zero, E[0], O))
            shifts = [first] + [(v, zero, O) for v in E[1:]]
            n = sum(all(act(g, (C, u)) == (C, u) for g in shifts)
                    for C in U if trace(C, p) == s for u in V)
            assert n == (p**k if s == t else 0)
            counts.append(n)
        profiles.add(tuple(counts))
    assert len(profiles) == p
    print(f"p={p}, k={k}: |G|={len(G)}, {D} sheets, {p} distinct joint profiles")


if __name__ == "__main__":
    for params in [(2, 2), (3, 2), (2, 3)]:
        check(*params)
