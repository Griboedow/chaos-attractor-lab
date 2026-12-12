"""Find and independently certify simultaneous cyclic attractors in a planar polynomial automorphism.

Use an integer parameter. One choice of m fixes the entire family, including
the angles. Only the integer changes when the requested cycle counts change.
Search with mpmath and LLL is optional and is never part of the proof.
"""
import argparse
from flint import arb, ctx, fmpz_mat
import mpmath as mp


def require(condition, label):
    if not condition:
        raise ValueError(f'Certificate failed at {label}')


def target(k):
    with mp.workprec(7*k+128):
        return scalar_target(k)


def scalar_target(k):
    if k == 1:
        return mp.mpf('1.94'), mp.mpf('1.955')

    def inverse(d, x):
        for j in range(k-2):
            x = mp.sqrt(x+d)
        return x

    def choose(h):
        if k == 2:
            return (1+mp.sqrt(1+4*h))/2
        return mp.findroot(lambda d: d*d-d-inverse(d,h), (mp.mpf('1.7'),2))

    def gap(h):
        d = choose(h)
        return (h*h-d)**2-d-inverse(d,-h)

    # Approach the full two-branch return from its trapping side.
    hi = mp.mpf('.85') if k == 2 else mp.mpf(2)**(4-2*k)
    while gap(hi) > 0:
        hi *= 2
    while gap(hi/2) < 0:
        hi /= 2
    lo = hi/2
    for _ in range(40):
        mid = (lo+hi)/2
        if gap(mid) < 0:
            hi = mid
        else:
            lo = mid
    h = lo*mp.mpf('.995')
    return choose(h), h*mp.mpf('1.0001')


def nearest(q):
    return int((2*q.numerator+q.denominator)//(2*q.denominator))


def search(counts, extra=0):
    # Round to a nearby lattice vector in an LLL-reduced basis. Success
    # requires only verification at the resulting positive integer.
    m = len(counts)
    exponents = [24+5*k+extra for k in counts]
    base = 1 << (sum(exponents)+16*m+8*max(counts))
    with mp.workprec(3*base.bit_length()+3*(1 << (m-1))):
        values = [target(k) for k in counts]
        digits = 36+3*max(counts)
        radii = [int(mp.nint(h*2**digits)) for _,h in values]
        unit = 1 << sum(exponents)
        scales = [unit << e for e in exponents]
        w = [mp.atan(2**(1 << i))/mp.pi for i in range(m)]
        phases = [(mp.acos(d-1)/(2*mp.pi)-base*t) % 1 for t,(d,_) in zip(w,values)]
        data = [[1]+[int(mp.nint(n*t)) for n,t in zip(scales,w)]]
        for j in range(m):
            data.append([0]+[v if i==j else 0 for i,v in enumerate(scales)])
        reduced = fmpz_mat(data).lll()
        goal = fmpz_mat([[0]+[int(mp.nint(n*t)) for n,t in zip(scales,phases)]])
        coeff = goal * reduced.inv()
        n = base+sum(nearest(coeff[0,i])*int(reduced[i,0]) for i in range(m+1))
        return n,digits,radii


def square(x):
    return (x.abs_lower()**2).union(x.abs_upper()**2)


def verify(counts, n, digits, radii, verbose=True):
    """Check only the supplied integers, without evaluating any search target."""
    m = len(counts)
    require(m and min(counts)>=1 and len(radii)==m and min(radii)>0,'input')
    require(n>max(16*m,2),'scale')
    ctx.prec = n.bit_length()+12*max(counts)+160
    M = m+2
    # Uniform bound on the scalar error for |X|<=4 and |x|<=M.
    error = arb(512*m + 64*(m+2)**(2*m+6))/n
    require(error < arb(1)/1000,'transverse perturbation')
    noise = arb(0,error)
    for i,(k,num) in enumerate(zip(counts,radii)):
        angle = 2*arb(1 << (1 << i)).atan()
        d = 1+(n*angle).cos()
        H = arb(num)/2**digits
        a,b = H/30,H*7/10
        require(0 < a and a < b and b < H and H < 2,(i,'strips'))

        def advance(x):
            require(abs(x)<4,(i,'range',x))
            return square(x)-d+noise

        whole = arb(0,H)
        outside = whole
        for j in range(1,k+1):
            outside = advance(outside)
            if j<k:
                require(abs(outside)>H,(i,'early return',j))
        require(abs(outside)<H,(i,'trap',outside,H))
        def endpoint(x):
            for _ in range(2*k):
                x = advance(x)
            return x
        inner,outer = endpoint(a),endpoint(b)
        require((inner < -b and outer > b) or (inner > b and outer < -b),
                (i,'cover',inner,outer,b))
        if verbose:
            print(f'center {i}, period {k}, d ~ {float(d):.13g}, '
                  f'radius ~ {float(H):.8g}, ratios {float(inner/H):.5f}, {float(outer/H):.5f}')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('counts',nargs='*',type=int)
    args = parser.parse_args()
    counts = args.counts or [1,2,3,7,23]
    if min(counts)<1:
        parser.error('counts must be positive')
    for extra in (0,16,48):
        result = search(counts,extra)
        try:
            verify(counts,*result,verbose=False)
            break
        except ValueError:
            if extra==48:
                raise
    print('integer parameter, binary depth, halfwidth numerators',result)
    verify(counts,*result)
    print('Certified simultaneous component counts',counts)


if __name__ == '__main__':
    main()
