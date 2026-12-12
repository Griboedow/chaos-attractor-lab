"""Exact holonomy signatures, primitive multiplicities and a small binary search."""
from collections import Counter
from itertools import combinations_with_replacement, product
from math import comb
from functools import reduce
from operator import xor

A = (1,1,1,2,5,6)
B = (1,1,2,2,5,5)


def transport(code, a):
    return tuple((v & a).bit_count() % 2 for v in code)


def signature(code):
    return tuple(sorted(sum(transport(code, a)) for a in range(8)))


def joint_signature(code):
    return tuple(sorted((a.bit_count(),sum(transport(code,a))) for a in range(8)))


def joint_ranks(code):
    return tuple(sorted(Counter(code).values()))


def search():
    # Restrict to three generators and nonzero characters spanning the dual.
    for m in range(3,7):
        found = {}
        for code in combinations_with_replacement(range(1,8),m):
            sig = joint_signature(code)
            if any(r==0 and bits>0 for bits,r in sig):
                continue
            other = found.setdefault(sig,code)
            if joint_ranks(code)!=joint_ranks(other):
                return m,other,code
    raise ValueError('No pair found')


def fixed(code, n, degree):
    q = degree**n
    result = Counter()
    for a in range(8):
        r = sum(transport(code,a))
        result[r] += ((q-1)//2)**3 * (q-1)**(len(code)-r)*(q+1)**r
    return result


def primitive(code, cutoff, degree):
    result = {}
    for n in range(1,cutoff+1):
        exact = fixed(code,n,degree)
        for k,earlier in result.items():
            if n%k==0:
                for r,count in earlier.items():
                    exact[r if (n//k)%2 else 0] -= k*count
        if not all(c>=0 and c%n==0 for c in exact.values()):
            raise ValueError((n,'invalid primitive orbit count'))
        result[n] = {r:c//n for r,c in exact.items()}
    return result


def packed(choice):
    """Build the linear-dimension construction and reconstruct its rooted path."""
    f = [4 << (3*j) for j in range(len(choice))]
    columns = [v << (3*j) for j,code in enumerate(choice) for v in code]
    for j,key in enumerate(f):
        columns.extend([key]*(4 if j else 8))
        if j:
            columns.extend([key^f[j-1]]*6)
    assert len(columns)==16*len(choice)-2
    ranks = Counter(columns)
    vertices = {v for v in ranks if ranks[v] in (4,8)}
    path = [v for v in vertices if ranks[v]==8]
    assert len(path)==1
    while vertices-set(path):
        child, = [v for v in vertices-set(path) if ranks[path[-1]^v]==6]
        path.append(child)
    return tuple(A if any(ranks[h]==3 and ranks[h^v]==1 for h in ranks) else B for v in path)


def main():
    if not __debug__:
        raise RuntimeError("Run without -O so that all exact checks execute.")
    m,left,right = search()
    print('First distinct joint ranks at length',m,left,right)
    assert (m,left,right)==(6,A,B) and signature(A)==signature(B)==(0,2,2,2,4,4,4,6)
    assert joint_signature(A)==joint_signature(B)
    assert [a for a in range(8) if sum(transport(A,a))!=sum(transport(B,a))]==[5,6]
    for a in range(8):
        mate = {5:6,6:5}.get(a,a)
        assert (a&4)==(mate&4) and a.bit_count()==mate.bit_count()
        assert sum(transport(A,a))==sum(transport(B,mate))
    assert transport(A,1)[2]==1 and transport(B,1)[2]==0
    assert joint_ranks(A)==(1,1,1,3) and joint_ranks(B)==(2,2,2)
    for code in (A,B):
        invariant = Counter(sum(bits) for bits in product((0,1), repeat=6)
                            if reduce(xor,(v*b for v,b in zip(code,bits)))==0)
        assert invariant == {0:1,2:3,4:3,6:1}
        assert len(set(transport(code,a) for a in range(8)))==8
        assert all(any(transport(code,a)[i] for a in range(8)) for i in range(6))
    for degree in range(3,32,2):
        assert primitive(A,64,degree)==primitive(B,64,degree)
        for n in range(1,65):
            q = degree**n
            data = fixed(A,n,degree)
            assert sum(data.values()) == ((q-1)*(q*q+1))**3
            assert data == {2*j:comb(3,j)*((q-1)//2)**3*(q-1)**(6-2*j)*(q+1)**(2*j)
                            for j in range(4)}
    # Distinct multiplicities in all assignments with up to 8 blocks.
    for b in range(1,9):
        ranks = set()
        for choice in product((A,B),repeat=b):
            assert packed(choice)==choice
            all_dims = tuple(sorted(x*(2*b+1+j) for j,c in enumerate(choice) for x in joint_ranks(c)))
            ranks.add(all_dims)
        assert len(ranks)==2**b
    print('Fixed point spectrum for degree 3:',dict(fixed(A,1,3)))
    print('All checks passed for 15 odd degrees, 64 iterates and 510 block choices.')


if __name__ == '__main__':
    main()
