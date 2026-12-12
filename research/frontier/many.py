"""Exact peripheral incidence profiles for frontier-many.md, without expanding copies."""
from collections import Counter

from five import apply, trace, triangular, vectors


def markers(p, k):
    r = 2*k+k*(k+1)//2-1
    D = p**(r-k)
    b = p*(1+D*(r-1))
    B = D*(r+1+b+2*p+1)
    sizes = [(B+1)*3**t for t in range(p)]
    starts = sorted(m*R for R in sizes for m in (1, 2))
    assert all(a+B < c for a, c in zip(starts, starts[1:]))
    E = [tuple(int(i == j) for j in range(k)) for i in range(k)]
    shapes = list(triangular(p, k))
    for s in range(p):
        multiplicities = Counter()
        for C in shapes:
            if trace(C, p) != s:
                continue
            for u in vectors(p, k):
                i = C, u
                for t, R in enumerate(sizes):
                    # Only the blue coefficients can change for a given tag.
                    blue = Counter({i: k})
                    for j, v in enumerate(E):
                        cv = apply(C, v, p)
                        dest = tuple((a-c+t*int(j == h == 0)) % p
                                     for h, (a, c) in enumerate(zip(u, cv)))
                        blue[C, dest] -= 1
                    if any(blue.values()):
                        multiplicities[R] += 2
                    else:
                        multiplicities[2*R] += 1
        assert sum(a*n for a, n in multiplicities.items()) == 2*D*sum(sizes)
        profile = [multiplicities[2*R] for R in sizes]
        assert profile == [p**k if t == s else 0 for t in range(p)]
        print(f"p={p}, k={k}, type {s}: {D} sheets, intervals of width {B}, {profile}")


if __name__ == "__main__":
    for params in [(2, 2), (3, 2), (2, 3), (5, 2)]:
        markers(*params)
