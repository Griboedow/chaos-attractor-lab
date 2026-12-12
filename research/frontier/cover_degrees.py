"""Verify the small optimal covering matrices over the integers, without rounding."""
from collections import Counter
from math import prod

from marked import matrices, trace, dot


def duals(k):
    """Count transitive permutation summands by their character spaces."""
    counts = [Counter(), Counter()]
    for rows in matrices(k):
        span = {0}
        for row in rows:
            span |= {a ^ row for a in span}
        counts[trace(rows)][tuple(sorted(span))] += (1 << k)//len(span)
    return counts


def det(matrix):
    """Bareiss elimination with checked exact division."""
    a = [row[:] for row in matrix]
    n = len(a)
    sign = previous = 1
    for i in range(n-1):
        lead = next((r for r in range(i,n) if a[r][i]), None)
        if lead is None:
            return 0
        if lead != i:
            a[i], a[lead] = a[lead], a[i]
            sign *= -1
        for r in range(i+1,n):
            for j in range(i+1,n):
                num = a[i][i]*a[r][j] - a[r][i]*a[i][j]
                a[r][j], rem = divmod(num, previous)
                assert rem == 0
        previous = a[i][i]
    return sign*a[-1][-1]


def tile_decomposition(k, a, b, lower):
    """Split the reduced relation around U = span of the first two bits."""
    plane = {0, 1, 2, 3}
    lhs, rhs = Counter(), Counter()
    exponent = 0
    for e in a.keys() | b.keys():
        r = len(e).bit_length()-1
        mult = 1 << (k-r+r*(r-1)//2)
        assert a[e]-b[e] == (-1)**r * mult
        if set(e) & plane != {0}:
            continue
        def extend(f):
            return tuple(sorted({x ^ y for x in e for y in f}))
        left, right = (lhs, rhs) if r%2==0 else (rhs, lhs)
        left[e] += mult
        left[extend(plane)] += mult//2
        for line in (1,2,3):
            right[extend([0,line])] += mult//2
        exponent += 3*len(e)*(mult//2)
    assert lhs == a-b and rhs == b-a
    assert exponent == lower


def binary_rank(matrix):
    rows = {0}
    for row in matrix:
        v = sum((x%2)<<i for i,x in enumerate(row))
        rows |= {x ^ v for x in rows}
    return len(rows).bit_length()-1


def block(modified):
    links = [(0,0), (1,1), (2,0), (2,1), (2,2)]
    if modified:
        links.extend([(0,1), (1,2)])
    return [(0,), (0,), (0,1,2,3)], [(0,1),(0,2),(0,3)], links


def labels(space, k):
    return [tuple(dot(x,v) for x in space) for v in range(1 << k)]


def verify_block(modified):
    k = 2
    src,dst,links = block(modified)
    # A matrix entry is 1 exactly when the two functionals agree on the smaller space.
    def axes(spaces):
        return [(i,dict(zip(u,t))) for i,u in enumerate(spaces)
                for t in sorted(set(labels(u,k)))]
    cols,rows = axes(src),axes(dst)
    for i,j in links:
        assert set(src[i]) < set(dst[j]) or set(src[i]) > set(dst[j])
        assert max(len(src[i]),len(dst[j])) == 2*min(len(src[i]),len(dst[j]))
    assert len(rows)==len(cols)
    matrix=[[int((i,j) in links and all(a[x]==b[x] for x in a.keys() & b.keys()))
             for i,a in cols] for j,b in rows]
    for v in range(1 << k):
        def act(axes):
            return [axes.index((i, {x:t^dot(x,v) for x,t in label.items()}))
                    for i,label in axes]
        rr,cc = act(rows),act(cols)
        assert all(matrix[r][c]==matrix[i][j] for i,r in enumerate(rr) for j,c in enumerate(cc))
    assert abs(det(matrix)) == 8
    assert binary_rank(matrix) == (3 if modified else 4)


if __name__ == '__main__':
    if not __debug__:
        raise SystemExit('Run without -O')
    verify_block(False)
    verify_block(True)
    for k in range(2,6):
        a,b = duals(k)
        lower = 2**(k-1)*prod(1+(1 << i) for i in range(1,k))
        signed = sum((a[u]-b[u])*len(u) for u in a if len(u).bit_length()%2)
        assert signed == 2*lower
        tile_decomposition(k,a,b,lower)
        print(f'k={k}, {lower//3} six-axis blocks, minimum degree 2^{lower}')
