"""Certify membership for the 64 extra starts at each Gaussian data set."""
from flint import arb, arb_mat, ctx
from pathlib import Path
import json

# Approximate centers and eigenframes. Their decimal roundoff is immaterial.
SINKS = [
    (0,1,[-0.13180228366405022,0.5743199076331155,0.2435915434786683],
     [[0.588184,-0.639610,0.378411],[-0.271910,-0.647104,-0.823898],[-0.761646,-0.414916,0.421898]]),
    (3,-1,[0.17886966475956,-0.6583676834646567,0.23141261452173287],
     [[-0.732844,0.513624,-0.142], [0.663989,0.854656,-0.094596],[-0.148519,0.07585,0.985336]])]


def check_ensemble(case, data, gauss, require, column, values):
    root = Path(__file__).resolve().parents[2]
    all_starts = json.loads((root/'results/fastica/basin-01/starts.json').read_text())
    offset = 128 if case==204 else 256
    starts = all_starts[offset:offset+64]
    require(len(starts)==64, 'ensemble size')

    def perm(j):
        return [k for k in range(4) if j!=k]+[j]

    def rows(j):
        return [[arb(a[k]) for k in perm(j)] for a in data]

    def chart(v,j):
        require(abs(v[j])>0, 'pivot')
        return column([v[i]/v[j] for i in perm(j)[:3]])

    def point(q):
        return column([t.mid() for t in values(q)])

    def certify(s):
        j, sign, center, basis = SINKS[s]
        X, C, A = rows(j), column(center), arb_mat(basis)
        B = A.inv()
        radius = arb(2)**(-21 if s==0 else -15)
        Y = C+A*column([arb(0,radius)]*3)
        f, _ = gauss(X, [*values(C),arb(1)], False)
        _, h = gauss(X, [*values(Y),arb(1)], False)
        _, D = gauss(X, [*values(Y),arb(1)], True)
        J = B*D*A
        off = B*(f-C)
        require(sign*h>0, 'sink lift')
        for k in range(3):
            require(abs(off[k,0])+radius*sum(abs(J[k,i]) for i in range(3))<radius,
                    ('contraction',s,k,off[k,0],J))
        if j==3:
            require(abs(Y[0,0])<arb(1)/2, 'two-cycle location')
        else:
            require(Y[1,0]>arb(1)/2, 'fixed point location')
        return j,X,C,A,B,radius

    def capture(v, trap):
        j,X,C,A,B,radius = trap
        y = chart(v,j)
        c = point(y)
        delta = B*(y-c)
        for t in range(7001):
            if all(abs(w)<radius for w in values(B*(c-C)+delta)):
                return t
            require(all(0 in t for t in values(delta)), "centered error")
            q = c+A*delta
            f, _ = gauss(X,[*values(c),arb(1)],False)
            if j==0:
                _, sgn = gauss(X,[*values(q),arb(1)],False)
                require(sgn>0, 'no sheet change before capture')
            _, D = gauss(X,[*values(q),arb(1)],True)
            c = point(f)
            delta = B*(f-c)+(B*D*A)*delta
        raise ValueError('unsuccessful capture')

    old=ctx.prec
    ctx.prec=1024
    try:
        # Keep a homogeneous representative by dividing by a positive pivot.
        pivot=2 if case==204 else 0
        order=perm(pivot)
        X=rows(pivot)
        traps=[certify(k) for k in range(2)] if case==351 else []
        counts=[0,0,0,0]
        saved=[]
        for i,start in enumerate(starts):
            x=[arb(t) for t in start]
            for _ in range(100):
                f,h=gauss(X,[x[k] for k in order],False)
                for k,r in zip(order,[*values(f),arb(1)]):
                    x[k]=r*(1 if h>0 else -1)
            if case==351 and abs(x[3])>3*abs(x[0]):
                capture(x,traps[1])
                counts[2]+=1
            elif case==351 and abs(x[2])>abs(x[0])/2:
                capture(x,traps[0])
                counts[int(x[0]<0)]+=1
            else:
                saved.append(chart(x,pivot))
                counts[3]+=1
        require(counts == ([0,0,0,64] if case == 204 else [11,6,37,10]), 'basin counts')
        print(case,'positive fixed / negative fixed / two-cycle / to grid',counts,flush=True)
        return saved
    finally:
        ctx.prec=old
