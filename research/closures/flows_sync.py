"""Interval certificate of a reverse trapping block, synchronematic Case 43.

Python 3.12 and python-flint 0.9.0. All numbers used as mathematical
bounds below are Arb balls with integer, decimal or rational endpoints.
Floating point priorities affect only the subdivision order.
"""
import json
from pathlib import Path
from flint import arb as A, ctx

ROOT = Path(__file__).resolve().parents[2]
PI = None


def require(cond, msg):
    if not cond:
        raise ArithmeticError(msg)


def interval(a, b):
    return A(a).union(A(b))


def measured(x):
    return interval(x, float(x))


def cell(lo, hi, i, n):
    return (lo + (hi-lo)*i/n).union(lo + (hi-lo)*(i+1)/n)


def kernel(x):
    s, c = x.sin_cos()
    S, C = (3*x).sin_cos()
    return ((2921*c + 2070*s - 781*C + 312*S)/1000,
            (-5351*c + 223*s + 3009*C - 1359*S)/1000)


def profile(d, t, a):
    x = 2*d
    def poly(u, v, w):
        return u+x*(v+w*x), 2*(v+2*w*x)
    h, hd = poly(0, -64, -46)
    b, bd = poly(187, 10, -132)
    c, cd = poly(-239, -66, 123)
    e, ed = poly(161, -340, -49)
    f, fd = poly(25, 71, -58)
    s, z = t.sin_cos()
    S, Z = (3*t).sin_cos()
    v, u = a.sin_cos()
    g = b*S+c*s+e*z+f*Z
    gd = bd*S+cd*s+ed*z+fd*Z
    gt = 3*b*Z+c*z-e*s-3*f*S
    return (h+u*g)/1000, (hd+u*gd)/1000, u*gt/1000, -v*g/1000


def check():
    global PI
    ctx.prec = 100
    PI = A.pi()
    src = json.loads((ROOT / "results/synchronematic/n4-cpu-extended/spectrum.json").read_text(),
                     parse_float=str)
    p = [(measured(x), measured(y)) for x, y in src["positions"]]
    def pair(i, j):
        x, y = (q-r for q, r in zip(p[j-1], p[i-1]))
        r = (x*x+y*y).sqrt()
        return 1/(r*r*r), A.atan2(y, x)
    w12, m12 = pair(1,2)
    w14, m14 = pair(1,4)
    w24, M = pair(2,4)
    w13, _ = pair(1,3)
    w23, m23 = pair(2,3)
    w43, m43 = pair(4,3)
    # Strictly outside all sign copies, by orientation 2.
    require(abs((measured(src['start'][5])-M).sin()) > A('.5'), 'start')
    D, R, U = A('.57'), A('.075'), A('.47')
    T, C = A('4.31'), A('6.72')
    for i in range(32768):
        x = cell(A(0), PI, i, 32768)
        ti, ci = kernel(x)
        require(abs(ti)<T and abs(ci)<C, ('kernel', i))
        g = (7421*x.cos()-2073*(3*x).cos())/1000
        require(abs(g)<A('6.75'), ('divergence', i))
    require(w24*(kernel(D)[0]-kernel(-D)[0])*U.cos()*R.cos() >
            (w12+w14+w23+w43)*T, 'phase face')
    for i in range(256):
        x = cell(-D,D,i,256)
        require(-kernel(x)[1] > 2, ('orientation kernel', i))
        require((7421*x.cos()-2073*(3*x).cos())/1000 > A('5.3'),
                ('expansion', i))
    for w in (-R, R):
        require(2*w24*R.sin()*U.cos() >
                C*(w14*abs((M+w-m14).sin())+w43*abs((M+w-m43).sin())),
                'orientation 4')
    require(2*(w24*A('5.3')*R.cos()*U.cos() -
               A('6.75')*(w12+w14+w23+w43+w13)) > 1, 'divergence')

    aw = interval(-R,R)
    cw, bw = aw.cos(), (M+aw-m14).cos()
    def safe(d,t,a):
        h, hd, ht, ha = profile(d,t,a)
        if not (abs(h)<A('.48')):
            return False
        # Both signed faces share the same width.
        u0 = 2*(A('.15')*h.exp()).atan()
        if not (0 < u0 and u0 < U):
            return False
        ca, sa = a.cos(), a.sin()
        b = a+m12-m14
        cb, sb = b.cos(), b.sin()
        Tm, Cm = kernel(-d)
        Tp, _ = kernel(d)
        T12, C12 = kernel(-t)
        T21, C21 = kernel(t)
        T14, C14 = kernel(-t-d)
        T41, _ = kernel(t+d)
        loss = T*(w23*abs(hd-ht)+w43*abs(hd)+w13*abs(ht))+C*w13*abs(ha)
        cu = u0.cos()
        for u in (-u0, u0):
            au = (M+u-m12).cos()
            su = u.sin()
            # Exact interactions of particles 1, 2 and 4.
            dv = (w24*(Tp-Tm)*cu*cw+w12*T21*au*ca+w14*T41*bw*cb)
            tv = (w24*Tm*cu*cw+w12*(T12-T21)*au*ca-w14*T14*bw*cb)
            av = w12*C12*au*sa-w14*C14*bw*sb
            uv = -w24*Cm*cw+w12*C21*ca*((M+u-m12).sin()/su)
            # Absolute bound on the entire contribution from particle 3.
            extra = C*w23*abs((M+u-m23).sin()/su)
            if not (uv-hd*dv-ht*tv-ha*av-loss-extra>A('.1')):
                return False
        return True

    stack = [((0,1),(0,1),(0,1))]
    cuts = 0
    while stack:
        box = stack.pop()
        (i,n),(j,m),(k,l) = box
        # Physical half-turn of oscillator 1 lets us restrict a to a half-circle.
        if safe(cell(-D,D,i,n),cell(-PI,PI,j,m),cell(-PI/2,PI/2,k,l)):
            cuts += 1
            continue
        axis = max(range(3), key=lambda p: (1.2/n, 5/m, 1.0/l)[p])
        x, q = box[axis]
        require(q<2048, ('unresolved barrier cell', box))
        for child in (2*x,2*x+1):
            stack.append(box[:axis]+((child,2*q),)+box[axis+1:])
    print(f'Case 43: {cuts} barrier cells. Both orientation 2 normals exceed 1/10.')
    print('All remaining faces point out. Divergence exceeds 1. The archived start is outside.')


if __name__ == '__main__':
    check()
