"""Exact finite checks for the marked covers. Rows are bit masks, bit 0 first."""
from collections import Counter
from fractions import Fraction
from itertools import product


def matrices(k):
    return product(*(range(0, 1 << k, 1 << i) for i in range(k)))


def trace(c):
    return sum((row >> i) & 1 for i, row in enumerate(c)) % 2


def add(c, b):
    return tuple(i ^ j for i, j in zip(c, b, strict=True))


def dot(i, j):
    return (i & j).bit_count() % 2


def apply(c, v):
    return sum(dot(row, v) << i for i, row in enumerate(c))


def move(g, sheet):
    v, w, b = g
    c, u = sheet
    e = add(b, c)
    return e, u ^ w ^ apply(e, v)


def multiply(g, h):
    v, w, b = g
    t, s, a = h
    return v ^ t, w ^ s ^ apply(b, t), add(b, a)


def change(k, lam):
    i = (lam & -lam).bit_length() - 1
    return tuple(lam if j == i else 0 for j in range(k))


def exhaustive():
    k = 2
    v = range(1 << k)
    even = [c for c in matrices(k) if not trace(c)]
    group = list(product(v, v, even))
    sheets = [list(product((c for c in matrices(k) if trace(c) == t), v))
              for t in (0, 1)]
    z = (0,) * k
    for g in group:
        a, w, b = g
        lam = next(i for i in v if i and not dot(i, a))
        d = change(k, lam)
        for t, om in enumerate(sheets):
            assert {move(g, s) for s in om} == set(om)
            assert {(add(c, d), u) for c, u in om} == set(sheets[1-t])
            for s in om:
                e, j = move(g, s)
                assert move(g, (add(s[0], d), s[1])) == (add(e, d), j)
                for h in group:
                    assert move(multiply(g, h), s) == move(g, move(h, s))
        # Verify the affine action on y, including the two-coordinate selector.
        y = [(i, r) for i in range(k) for r in range(0, 1 << k, 1 << i)]
        def on_bits(bits):
            return {(i, r): bits[i, r ^ b[i]] ^ dot(a, r) ^ ((w >> i) & 1)
                    for i, r in y}
        def selector(bits):
            return bits[k-1, 0] ^ bits[k-1, 1 << (k-1)]
        for bits in product(range(2), repeat=len(y)):
            start = dict(zip(y, bits))
            assert selector(on_bits(start)) == selector(start) ^ (a >> (k-1))
        if b == z and a | w:
            assert any(on_bits(dict.fromkeys(y, 0)).values())
    for om in sheets:
        assert {move(g, om[0]) for g in group} == set(om)
    # A joint test over all ordered pairs, allowing dependent and noncommuting probes.
    def shared(gs, om):
        return sum(all(move(g, s) == s for g in gs) for s in om)
    hist = Counter(tuple(shared(gs, om) for om in sheets)
                   for gs in product(group, repeat=2))
    assert hist[4, 0] == hist[0, 4] == 24
    assert all(a == b or a+b == 4 for a, b in hist)
    assert sum(hist.values()) == 4096
    print('k=2, all ordered probe pairs', sorted(hist.items()))


def check(k):
    v = range(1 << k)
    a = 1 << (k-1)
    t = change(k, a)
    assert trace(t) == 1
    for lam in range(1, 1 << k):
        d = change(k, lam)
        assert trace(d) == 1 and all(r % (1 << i) == 0 for i, r in enumerate(d))
        assert all(apply(d, x) == 0 for x in v if not dot(x, lam))
    orbits = [Counter(), Counter()]
    observed = [Counter(), Counter()]
    loss = Counter()
    for c in matrices(k):
        p = trace(c)
        image = Counter(apply(c, x) for x in v)
        orbits[p][image[0]] += image[0]
        if p:
            loss[len(image)] += 1
        for x in v:
            observed[p][x, apply(c, x)] += 1
    assert observed[0] == observed[1]
    assert min(loss) == 2
    assert orbits[0][len(v)] == len(v) and not orbits[1][len(v)]
    size = 1 << (k*(k+3)//2-1)
    for counts in orbits:
        assert sum(count * len(v)//h for h, count in counts.items()) == size
    # The ranks of the rational fixed lattices agree while the norm quotients differ.
    assert sum(orbits[0].values()) == sum(orbits[1].values())
    assert all(apply(t, x) == (x & a) for x in v)
    print(f'k={k}, {size} sheets, stabilizer order -> orbit count',
          [dict(sorted(c.items())) for c in orbits])


def marker_checks():
    # Exact overlapping-word collision probabilities, no independence assumption.
    for length in range(1, 6):
        for lag in range(1, length+1):
            words = product(range(3), repeat=length+lag)
            assert sum(w[:length] == w[lag:] for w in words) == 3**lag
    for n in range(1, 500):
        length = 1
        while 3**length < (n+1)**3:
            length += 1
        assert Fraction(2, n+1) + Fraction(n*(n+1), 2*3**length) < Fraction(5, 2*(n+1))


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    exhaustive()
    for k in range(2, 6):
        check(k)
    marker_checks()
