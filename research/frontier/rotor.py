"""Rigorous constant checks for the high-twist theorem and optional orbit samples."""
from math import cos,sin
import numpy as np
from flint import arb as A, ctx


def sample(B, n=400000, phase=0.0, discard=2000):
    """Illustrative double-precision orbit. Never used to verify a claim."""
    x,y,z = .1,.2,.3
    states = np.empty((n,3))
    for j in range(discard+n):
        t = phase+B*z
        u,v = .75+.25*x,.25*y
        s,c = sin(t),cos(t)
        x,y,z = .25*z,c*u-s*v,s*u+c*v
        if j>=discard:
            states[j-discard] = x,y,z
    return states


def main():
    ctx.prec = 200
    def check(ok,what):
        if not ok:
            raise ValueError(what)
    B = A(32)
    lift = A(21)/4
    lip = A(89)/40
    gap = A(12)-lip*lift
    check(gap==A(51)/160 or gap>A('0.31874'),'gap')
    check(A.pi()*3/2+A('0.4')<lift,'invariance')
    check(A(4)/11<A('0.4'),'incoming angle')
    radius = A(7).sqrt()/4
    def ratio(Y):
        return ((1+Y)/radius+(1+4*Y)/11)/B
    check(ratio(lip*B.sqrt()/(2*gap.sqrt()))<A('0.71'),'contraction')
    check(ratio(lip/(2*A('0.38').sqrt()))<1,'symbols')
    check(A(1)/2-A(17)/144>A('0.38'),'symbol domain')
    check((1/(3*A('0.38').sqrt())).atan()+A('0.4')<1,'symbol correction')
    check((20+lift)*9/40/(2*radius)<A('4.3'),'radial deviation')
    check(((20+lift)/4)**2+A('4.3')**2<64,'upper Hausdorff bound')
    d = 2/(3*B)
    check(d/(radius-d)<A('0.033') and A(8)/3+A('0.433')<A.pi(),'lift')
    for b in (32,64,128,256,512,1024,4096):
        alphabet = int(((A(b)/3-1)*2/A.pi()).floor().unique_fmpz())
        check(alphabet>=6,'uniform alphabet')
        print(b,'at least',alphabet,'symbols, upper box dimension ≤',
              (3-A(64).log()/A(4+32*b).log()).str(9))


if __name__=='__main__':
    main()
