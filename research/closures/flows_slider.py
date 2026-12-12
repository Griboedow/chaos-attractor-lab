"""Backward trajectories of the only singular switch in slider Case 2222.

Python 3.12 and python-flint 0.9.0. No simulated trajectory is an input.
"""
from pathlib import Path
import json
from flint import arb as A, ctx

ROOT = Path(__file__).resolve().parents[2]


def require(ok, msg):
    if not ok:
        raise ArithmeticError(msg)


def check():
    ctx.prec = 100
    run = json.loads((ROOT / "results/lce-slider/analytic-2222/spectrum.json").read_text(),
                     parse_float=str)
    k, b, I, d = (A(x).union(A(float(x))) for x in run["parameters"])
    require(run["index"]==2222 and A(run["start"][0])>0, 'wrong section')
    q = I/(1+I)
    alpha = b/2
    w = (k-alpha**2).sqrt()
    require(0<d<q and k*d>A('.18') and k*(1+I)*(q-d)>A('.18'), 'restoring term')
    require(0<I<A('.01') and k+b*(1+I)<831 and b+1+I<15, 'coefficients')

    # Backwards from u=v=0 and phi=d.  Positive branch up to .04.
    require(A('.04')*w<A.pi(), 'initial kernel')
    require(q+(d-q)*((1+I)*A('.04')).exp()<0, 'initial bright exit')

    # Reverse dark branch.  u<0 initially follows from the kernel.
    a = -k*d/(1-b+k)
    B = -d-a
    C = -(a+alpha*B)/w
    def dark(t):
        s, c = (w*t).sin_cos()
        osc = B*c+C*s
        e = (alpha*t).exp()
        return (d+a*t.exp()+e*osc,
                a*t.exp()+e*(alpha*osc+w*(C*c-B*s)))
    t0, t1, t2 = map(A, ('.10','.46642530','.46642534'))
    require(t0*w<A.pi(), 'dark kernel')
    pending = [(t0,t1,0)]
    count = 0
    while pending:
        lo, hi, depth = pending.pop()
        x, v = dark(lo.union(hi))
        if x<0 or (v>0 and dark(hi)[0]<0):
            count += 1
            continue
        require(depth<30, ('unresolved cell',lo,hi))
        h = (lo+hi)/2
        pending.extend(((lo,h,depth+1),(h,hi,depth+1)))
    require(dark(t1)[0]<0<dark(t2)[0], 'dark sign change')
    u = t1.union(t2)
    derivative = dark(u)[1]
    require(A('.00410')<derivative<A('.00411'), 'backwards crossing velocity')
    phi = d*u.exp()
    require(A('.000353')<phi<A('.000354'), 'crossing thermal state')

    # After the transverse switch the homogeneous velocity term stays dominant.
    s = A('.051')
    require(w*s<A.pi() and k*(phi-d)*(w*s/2).tan()/w < derivative, 'second bright sign')
    require(q+(phi-q)*((1+I)*s).exp()<0, 'second bright exit')
    print(f'Case 2222: {count} dark cells. Exactly one extra switch in the physical strip.')
    print('Both backward branches leave it before time 0.518.')


if __name__ == '__main__':
    check()
