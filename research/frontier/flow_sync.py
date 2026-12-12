"""Direct trapping and validated entry for synchronematic geometry 43.

The shared interval primitives are the same as in the reverse-time
certificate. Every test here is for the forward locked pair.
"""
from pathlib import Path
import json
import sys
from flint import arb as A, arb_series as S, ctx

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "research/closures"))
from flows_sync import cell, interval, measured, require


def constants(row):
    return [A(x).union(A(float(x))) for x in row]


def coefficients():
    printed = constants(['2.921','2.070','-.781','.312','-5.351','.223','3.009','-1.359'])
    alternate = constants(['2.92076','2.06954','-.78064','.312294','-5.35098','.222','3.00884','1.359334'])
    return printed,alternate


def profile(d, t, a):
    x = 2*d
    def poly(u, v, w):
        return u+x*(v+w*x), 2*(v+2*w*x)
    h, hd = poly(-57, 39, -63)
    b, bd = poly(135, -106, -115)
    c, cd = poly(-353, -86, 166)
    e, ed = poly(118, -247, -66)
    f, fd = poly(-13, 170, -33)
    s, z = t.sin_cos()
    S, Z = (3*t).sin_cos()
    v, u = a.sin_cos()
    g = b*S+c*s+e*z+f*Z
    gd = bd*S+cd*s+ed*z+fd*Z
    gt = 3*b*Z+c*z-e*s-3*f*S
    return (h+u*g)/1000, (hd+u*gd)/1000, u*gt/1000, -v*g/1000


def field(x, pairs, P):
    out=[S([]) for _ in range(8)]
    for i,j,w,mu in pairs:
        si,ci=(x[4+i]-mu).sin_cos()
        sj,cj=(x[4+j]-mu).sin_cos()
        s,c=(x[j]-x[i]).sin_cos()
        ss,cc=(3*(x[j]-x[i])).sin_cos()
        tc=c*P[0]+cc*P[2]
        ts=s*P[1]+ss*P[3]
        cc0=c*P[4]+cc*P[6]
        cs=s*P[5]+ss*P[7]
        out[i]+=(tc+ts)*ci*cj*w
        out[j]+=(tc-ts)*ci*cj*w
        out[4+i]+=(cc0+cs)*si*cj*w
        out[4+j]+=(cc0-cs)*sj*ci*w
    return out

def coeff(x,order,pairs,P):
    z=[S([u]) for u in x]
    for k in range(order):
        val=field(z,pairs,P)
        for u,v in zip(z,val):u[k+1]=v[k]/(k+1)
    return z

def step(x,h,n,pairs,P):
    ordinary=coeff(x,n-1,pairs,P)
    bound=coeff([u+A(0,11*h) for u in x],n,pairs,P)
    result=[]
    for y,z in zip(ordinary,bound):
        u=z[n]
        for j in range(n-1,-1,-1):u=u*h+y[j]
        result.append(u)
    return result

def check():
    ctx.cap = 12
    ctx.prec = 100
    PI = A.pi()
    runs = [json.loads((ROOT / "results/synchronematic" / name / "spectrum.json").read_text(),
                       parse_float=str) for name in ('n4-cpu-extended','n4-repository-cpu')]
    printed,alternate = coefficients()
    P = [x.union(y) for x,y in zip(printed,alternate)]
    lo,hi = P[7].lower(),P[7].upper()

    def kernel(x):
        s,c = x.sin_cos()
        S,C = (3*x).sin_cos()
        v = P[4]*c+P[5]*s+P[6]*C
        return P[0]*c+P[1]*s+P[2]*C+P[3]*S, (v+lo*S,v+hi*S)

    def g(x):
        return (P[1]-P[4])*x.cos()+(3*P[3]-P[6])*(3*x).cos()

    def pair(i, j):
        # The two archived geometries have different origins.
        def difference(src, k):
            return measured(src['positions'][j-1][k])-measured(src['positions'][i-1][k])
        x,y = (difference(runs[0], k).union(difference(runs[1], k)) for k in (0,1))
        r = (x*x+y*y).sqrt()
        return 1/(r*r*r), A.atan2(y, x)
    w12, m12 = pair(1,2)
    w14, m14 = pair(1,4)
    w24, M = pair(2,4)
    w13, _ = pair(1,3)
    w23, m23 = pair(2,3)
    w43, m43 = pair(4,3)
    D, R, U = A('.57'), A('.075'), A('.47')
    T, C = A('4.32'), A('7.04')
    for i in range(32768):
        x = cell(A(0), PI, i, 32768)
        ti, ci = kernel(x)
        require(abs(ti)<T and all(abs(v)<C for v in ci), ('kernel', i))
        require(abs(g(x))<A('6.75'), ('divergence', i))
    require(w24*(kernel(D)[0]-kernel(-D)[0])*U.cos()*R.cos() >
            (w12+w14+w23+w43)*T, 'phase face')
    # A monotone phase difference and global velocity bound for the entry proof.
    require(w24*A('1.13')*R.cos()*U.cos() -
            T*(w14+w43+w13+w23+w43)>A('.25'), 'relative phase')
    for i in range(256):
        x = cell(-D,D,i,256)
        require(kernel(x)[0]>A('1.13'), 'phase kernel')
        require(all(-v > A('1.92') for v in kernel(x)[1]), ('orientation kernel', i))
        require(g(x) > A('5.3'),
                ('expansion', i))
    for w in (-R, R):
        require(A('1.92')*w24*R.sin()*U.cos() >
                C*(w14*abs((M+w-m14).sin())+w43*abs((M+w-m43).sin())),
                'orientation 4')
    require(2*(w24*A('5.3')*R.cos()*U.cos() -
               A('6.75')*(w12+w14+w23+w43+w13)) > 1, 'divergence')

    aw = interval(-R,R)
    cw, bw = aw.cos(), (M+aw-m14).cos()
    def safe(d,t,a):
        h, hd, ht, ha = profile(d,t,a)
        if not (A('-.675')<h<A('.46')):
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
            # Derivatives in the negative of the forward field. The orientation
            # of particle 2 is now centered on M+pi, reversing the signed 1,4
            # terms from those in the reverse-time certificate.
            dv = (w24*(Tp-Tm)*cu*cw+w12*T21*au*ca-w14*T41*bw*cb)
            tv = (w24*Tm*cu*cw+w12*(T12-T21)*au*ca+w14*T14*bw*cb)
            # Absolute bound on the entire contribution from particle 3.
            extra = C*w23*abs((M+u-m23).sin()/su)
            residual = hd*dv+ht*tv+loss+extra
            for cm,c12,c14,c21 in zip(Cm,C12,C14,C21):
                av = w12*c12*au*sa+w14*c14*bw*sb
                uv = -w24*cm*cw+w12*c21*ca*((M+u-m12).sin()/su)
                if not (uv-ha*av-residual>A('.01')):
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
        require(q<8192, ('unresolved barrier cell', box))
        for child in (2*x,2*x+1):
            stack.append(box[:axis]+((child,2*q),)+box[axis+1:])
    print(f'Case 43: {cuts} barrier cells. Both orientation 2 normals exceed 1/100.')
    print('All faces point in. Divergence < -1 and phase 4 minus phase 3 grows faster than 1/4.')
    pairs = [(i,j,*pair(i+1,j+1)) for i in range(4) for j in range(i+1,4)]
    for i in range(4):
        require(C*sum(w for a,b,w,_ in pairs if i in (a,b)) < 11, 'speed bound')

    # Use unreduced phases since adding a common phase velocity does not
    # affect any difference. Outward Taylor remainder on full step boxes.
    require(2*(A('.15')*A('-.675').exp()).atan()>A('.15'), 'block minimum')
    for num,(src,coeffs,steps) in enumerate(zip(runs,(printed,alternate),(50,100))):
        x = list(map(measured,src['start']))
        for _ in range(steps):
            x = step(x,A('.01'),10,pairs,coeffs)
        d,u,z = x[1]-x[3]-2*PI,x[5]-M-PI,x[7]-M-PI
        if num:
            # Apply the half-turn symmetry of particle 4 to the archived start.
            d,z = d+3*PI,z+PI
        require(abs(d)<A('.15') and abs(u)<A('.11') and abs(z)<A('.052'), 'entry')
        print('At time', steps/100, 'd =',d,'u =',u,'z =',z)


if __name__ == '__main__':
    check()
