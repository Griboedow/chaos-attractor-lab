"""Exact finite checks and a deterministic sampler for the pinched Cantor tubes."""
from fractions import Fraction as Q
import numpy as np


def levels(q, N, depth):
    if not (0 <= q <= 1 and N >= 1 and depth >= 1):
        raise ValueError('q in [0,1] and positive integer N and depth required')
    length = Q(1)
    for j in range(1, depth+1):
        p = Q(1,(j+1)**2)
        if j>N:
            p = (1-q)*p+q*Q(1,(N+1)*(j+1))
        gap = length*p
        length = (length-gap)/2
        yield p,gap,length


def sample(case, n=320000, N=2, seed=20261212):
    """Sample phase and two infinite bit addresses to 48 bits per coordinate.

    Use the same bits at q=0 and q=1 so the changes can be compared pointwise.
    """
    q = {1:Q(0),2:Q(1)}[case]
    rng = np.random.default_rng(seed)
    theta = rng.random(n)*2*np.pi
    bits = rng.integers(0,1 << 48,(n,2),dtype=np.uint64)
    xy = np.zeros((n,2))
    for j,(_,gap,length) in enumerate(levels(q,N,48)):
        xy += ((bits >> j)&1)*float(length+gap)
    w = (xy[:,0]+1j*xy[:,1]-(.5+.5j))*np.sin(theta/2)
    tube = np.exp(7j*theta)*w+1.3*np.exp(5j*theta)
    curve = (4+tube.real)*np.exp(1j*theta)
    return np.column_stack((curve.real,curve.imag,tube.imag))


def check():
    def require(ok,label):
        if not ok:
            raise ArithmeticError(label)
    require(Q(5,4)*(1-Q(1,5))==1,'gap integral')
    for N in (1,2,8,24):
        common = list(levels(Q(0),N,N))
        for q in (Q(0),Q(1,100),Q(1,4),Q(2,3),Q(1)):
            data = list(levels(q,N,128))
            require(data[:N]==common,'matched scales')
            total = Q(1)
            for j,(p,gap,length) in enumerate(data,1):
                total -= (1 << (j-1))*gap
                require(total==(1<<j)*length,'total length')
                if q==0:
                    require(total==Q(j+2,2*j+2),'telescoping')
                if j==len(data):
                    continue
                p2,g2,l2 = data[j]
                rho = g2/gap
                require(Q(1,6)<=rho<Q(1,2) and rho==(1-p)*p2/(2*p),'gap ratio')
                require(Q(1,2)-(Q(1,2)-rho)*Q(5,4)>=Q(1,12),'derivative')
                require(2*l2+g2==length,'prefix interval')
            if q==0:
                require(total**2/2>Q(1,8),'volume convergence from above')
            if q==1:
                require(total < Q(1,2),'depletion by depth 128')
    for case in (1,2):
        x = sample(case,5000)
        require(np.all(np.hypot(*x[:,:2].T)>1.9),'embedding radius')
        print('Tube',case,'height range',x[:,2].min(),x[:,2].max())
    print('20 rational schedules, 128 levels each, common prefixes and gap bounds verified')


if __name__=='__main__':
    check()
