"""Check the actuator algebra. No numerical dynamics is needed."""
from collections import Counter
from itertools import combinations, product

from five import apply, trace, triangular, vectors


def check(p, k):
    V = vectors(p, k)
    U = list(triangular(p, k))
    zero = V[0]
    E = [tuple(int(i == j) for j in range(k)) for i in range(k)]
    table = Counter()
    hidden = Counter()
    for C, u in product(U, V):
        t = trace(C, p)
        local = [apply(C, v, p) for v in E]
        colors = (sum(u) % p,) + tuple((u[i]-local[i][i]) % p for i in range(k))
        assert (colors[0]-sum(colors[1:])) % p == t
        table[t, colors] += 1
        hidden[t, C[-1][-1], u[-1]] += 1
    assert len(hidden) == p**3 and len(set(hidden.values())) == 1
    assert len(table) == p**(k+1) and len(set(table.values())) == 1
    for omit in range(k+1):
        part = Counter()
        for (t, colors), n in table.items():
            part[t, colors[:omit]+colors[omit+1:]] += n
        assert len(part) == p**(k+1) and len(set(part.values())) == 1

    # v_j may repeat. Checking every subset with k distinct vectors suffices
    # because any shorter list extends to one of these sets.
    tested = 0
    for values in combinations(V, k):
        a = values[0]
        def killed(row):
            return all(sum(x*(y-z) for x, y, z in zip(row, v, a)) % p == 0 for v in values)
        row = next(r for r in V if r != zero and killed(r))
        idx = next(i for i, x in enumerate(row) if x)
        for diff in range(1, p):
            L = tuple(tuple(diff*x*pow(row[idx], -1, p) % p for x in row)
                      if i == idx else zero for i in range(k))
            assert L in U and trace(L, p) == diff
            assert all(apply(L, v, p) == apply(L, a, p) for v in values)
            tested += 1
    print(f"p={p}, k={k}: {tested} transport tests, {len(table)} full responses")


if __name__ == "__main__":
    for params in [(2, 2), (3, 2), (2, 3), (2, 4), (5, 2)]:
        check(*params)
