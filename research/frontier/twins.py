"""Rational parameters for two coexisting attracting sets of any component counts.

Run: python research/frontier/twins.py 7 53
Requires python-flint. No numerical dynamics is used in this verifier.
"""
import argparse
from flint import arb, ctx


def require(result, claim):
    if not result:
        raise ArithmeticError(claim)


def bounds():
    """Check all radius and Taylor estimates at the worst endpoint."""
    b, p = arb(39), arb.pi()
    d, w = arb(194)/100, arb(1955)/1000
    a, e = arb(93)/100, arb(14)/100
    require(12*p+p/2-e>b and p/4+e<a, 'rectangle')
    require(e.cos()>arb('0.98') and e.sin()>arb('0.139'), 'signs')
    require(2*d/b<arb('0.1') and 16/(3*b**2)<arb('0.0036'), 'one-step')
    v = arb(1)/10
    q = arb(49)/100
    h = (a+v.asin())/b
    dh = 1/(b*(1-v**2).sqrt())
    delta = 1/(q*b**3)
    require(a+v.asin()<arb('1.031') and h<arb('0.027') and dh<arb('0.026'), 'inverse')
    require((p/2+a)/b<arb('0.065') and delta<arb('0.000035'), 'critical scale')
    require((p/2+a)/b+d*delta<e.sin(), 'second sign')
    require(16*(1/(24*b)+arb(1)/8)/(q**3*b**3)<arb('0.0004'), 'quartic')
    require(v/(1-v**2)/(1-dh)<arb('0.105'), 'logarithmic derivative')
    require(2*((arb('0.21')*delta).exp()-1)<arb('0.00002'), 'distortion')
    require((w/(q*b**2)).cos()>arb('0.99'), 'first image')
    require(p/2-v.asin()>arb('1.469') and p/2-e>arb('1.43'), 'spacing')
    require(1+arb('0.032')+2/(q*b**2)<arb('1.43'), 'separation')
    require(d+arb('0.005')<w and w*w-d+arb('0.005')<w, 'trapping')
    def twice(x):
        return (x*x-d)**2-d
    require(twice(arb('0.08'))>arb('1.79') and twice(arb('1.4'))<-arb('1.93'),
            'covering')
    require((1+2*w)*arb('0.005')<arb('0.39'), 'error after two returns')
    u = arb('0.03')
    require((1+arb('0.065'))/b<u and dh*u+(1+h)/b<u, 'critical orbit dependence')
    require(dh*(1/b+v*u/(1-v**2)+arb('0.001'))<arb('0.001'), 'D dependence')
    require(3/b+e.tan()<arb('0.23'), 'Q dependence')
    require(1/(1-arb('0.07')**2).sqrt()*(u+d*delta*(arb('0.002')+arb('0.23')))<arb('0.04'),
            'two-parameter contraction')
    require(2*d/b**2<arb('0.04'), 'one-step dependence')


def design(positive, negative, n=6):
    """Output exact r,a,B with r=1/H and angles in radians with denominator 2H."""
    if min(positive,negative)<1 or n<6:
        raise ValueError('Both counts must be positive, n must be at least six')
    k = (positive,negative)
    H = 10**5*(7*n+6)**(2*max(k)+1)
    ctx.prec = max(192,H.bit_length()+96)
    eps = arb(1)/H
    d = arb(194)/100
    origin = [arb.pi()*(2*n)+(arb.pi()/2 if count==1 else arb.pi()) for count in k]

    def transform(t):
        B = (t[0]+t[1])/2
        a = (t[0]-t[1])/2
        result = []
        for i,count in enumerate(k):
            if count==1:
                result.append(origin[i]+2*d/B)
            else:
                phase = (1-2*i)*a
                v, D = (arb.pi()/2-phase)/B, arb(1)
                for _ in range(count-2):
                    D = D/(B*(1-v*v).sqrt())
                    v = (v.asin()-phase)/B
                Q = -(B**3)*t[i].cos()/2
                result.append(origin[i]-(v-d*D*D/Q).asin())
        return result

    # Iterate only to find candidates. The residual is checked anew on exact rationals.
    t = origin
    for _ in range(ctx.prec):
        u = transform(t)
        if all(abs(x-y)<eps/2 for x,y in zip(t,u)):
            break
        t = [x.mid() for x in u]
    m = [int((x.mid()*H).mid().floor().unique_fmpz()) for x in t]
    t = [arb(z)/H for z in m]
    require(all(abs(x-o)<arb('0.14') for x,o in zip(t,origin)), 'in rectangle')
    require(all(abs(x-y)<2*eps for x,y in zip(t,transform(t))), 'rational residual')
    return {'counts':k, 'n':n, 'H':H, '2H*a':m[0]-m[1], '2H*B':m[0]+m[1]}


if __name__=='__main__':
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('counts',type=int,nargs='*')
    parser.add_argument('--n',type=int,default=6)
    args = parser.parse_args()
    if args.counts and len(args.counts)!=2:
        parser.error('specify exactly two counts')
    ctx.prec = 192
    bounds()
    for pair in ([args.counts] if args.counts else [(1,1),(1,8),(3,2),(7,53),(64,61)]):
        print(design(*pair,args.n))
