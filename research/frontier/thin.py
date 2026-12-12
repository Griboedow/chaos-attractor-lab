"""Finite-field checks for docs/frontier-thin.md.

The packet example is a small standalone test of the disjoint-support
invariant. It need not occur as one of the larger geometric examples.
"""
from collections import Counter
from itertools import product

from five import apply, trace, triangular, vectors


def rank(columns, p):
    """Sparse modular column elimination, using the least occupied row."""
    pivots = {}
    for raw in columns:
        col = {i: x % p for i, x in raw.items() if x % p}
        while col:
            i = min(col)
            if i not in pivots:
                inv = pow(col[i], -1, p)
                pivots[i] = {j: inv*x % p for j, x in col.items()}
                break
            factor = col[i]
            for j, x in pivots[i].items():
                val = (col.get(j, 0) - factor*x) % p
                if val:
                    col[j] = val
                else:
                    col.pop(j, None)
    return len(pivots)


def norm_columns(p, k, s, t):
    V = vectors(p, k)
    sheets = [(C, u) for C in triangular(p, k) if trace(C, p) == s for u in V]
    index = {x: j for j, x in enumerate(sheets)}
    assert len(index) == p**(k*(k+3)//2-1)
    for C, u in sheets:
        col = Counter()
        for v in V:
            cv = apply(C, v, p)
            w = (t*v[0],) + (0,)*(k-1)
            y = tuple((a+b-c) % p for a, b, c in zip(u, w, cv))
            col[index[C, y]] += 1
        yield col


def profile(p, k):
    profiles = []
    for s in range(p):
        row = []
        for t in range(p):
            dim = rank(norm_columns(p, k, s, t), p)
            multiplicity = sum(sum(x) % p == (t-s) % p
                               for x in product(range(1, p), repeat=k))
            correction = p-1 if s == t else -1
            assert p*multiplicity == (p-1)**k + correction*(-1)**k
            assert dim == p**(k*(k-1)//2)*multiplicity
            row.append(dim)
        profiles.append(tuple(row))
    assert len(set(profiles)) == p
    print(f"p={p}, k={k}: ranks {profiles}")


def partitions(n, count):
    """All partitions into exactly count nonempty subsets, encoded by bitmasks."""
    def extend(i, masks):
        if i == n:
            if len(masks) == count:
                yield masks
            return
        if n-i < count-len(masks):
            return
        for j in range(len(masks)):
            yield from extend(i+1, masks[:j]+(masks[j] | (1 << i),)+masks[j+1:])
        if len(masks) < count:
            yield from extend(i+1, masks+(1 << i,))
    yield from extend(0, ())


def packet_check():
    # One anchor and four pairs of tori. Each pair has an unknown linking
    # parity. The two longitude vectors project to the same anchor meridian.
    # B=1, D=2, R=B+D+1=4. Fill unused tori into any part of a partition.
    all_partitions = list(partitions(9, 4))
    assert len(all_partitions) == 7770
    for internal in product(range(2), repeat=4):
        planes = [(1, (1 << 9) - 2)]
        for j, bit in enumerate(internal):
            u, v = 2 << (2*j), 4 << (2*j)
            planes.extend([(u, 1 ^ bit*v), (v, 1 ^ bit*u)])
        spans = [{0}]
        for mask in range(1, 1 << len(planes)):
            i = mask.bit_length()-1
            space = spans[mask ^ (1 << i)].copy()
            for generator in planes[i]:
                space |= {x ^ generator for x in space}
            spans.append(space)
        common = set()
        for m1, m2, m3, m4 in all_partitions:
            common |= spans[m1] & spans[m2] & spans[m3] & spans[m4]
        assert common == {0, 1}
    print("All 16 internal link patterns over all 7,770 partitions keep precisely the anchor line.")


if __name__ == "__main__":
    for parameters in [(2, 2), (2, 3), (3, 2), (5, 2)]:
        profile(*parameters)
    packet_check()
