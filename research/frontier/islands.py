"""Check curved or affine blocks, their exact component counts and strip chains."""
import json
from pathlib import Path
from flint import arb as A, arb_mat as M, ctx

DATA = Path(__file__).resolve().parents[2]/'records'


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def vector(x,y,z):
    return M([[x],[y],[z]])


def fields(P):
    return (P[0,0],P[1,0],P[2,0])


def verify(row):
    ctx.prec = 256
    code,k = row['case'],row['components']
    if row.get('series')=='fixed':
        r = A(1)/4
        a = -r.asin()
        b = A(code-500000)/50000
    else:
        require(0<=code<2**26,'grid address')
        r = A(96+(code>>18))/384
        a = (code>>12&63)*A.pi()/32
        b = A(1+(code&4095))/32
    center = vector(*row['center'])
    frame = [M(L) for L in row['frames']]
    require(len(frame)==k,'frame count')
    frame.append(frame[0])
    inv = [v.inv() for v in frame]
    lo,hi,u,v = map(A,row['extent'])
    require(lo<hi and u>0 and v>0,'nonempty')
    poly = row.get('polynomials',[[0,0]])

    def curve(z):
        f = g = df = dg = A(0)
        for x,y in reversed(poly):
            df,dg = df*z+f,dg*z+g
            f,g = f*z+x,g*z+y
        return f,g,df,dg

    W = lo.union(hi)
    y0,z0,_,_ = curve(W)
    T = center+frame[0]*vector(W,y0+A(0,u),z0+A(0,v))

    def bound(left,right,X,Y):
        # Centered mean-value formula in a local basis at each phase.
        m = (left+right)/2
        w = left.union(right)
        x,y = X.mid(),Y.mid()
        U = vector(w-m,X-x,Y-y)
        f,g,_,_ = curve(m)
        _,_,df,dg = curve(w)
        P = center+frame[0]*vector(m,f+x,g+y)
        D = M([[1,0,0],[df,1,0],[dg,0,1]])
        for t in range(k):
            whole = P+frame[t]*(D*U)
            if t and not any(abs(z)>0 for z in fields(whole-T)):
                return None
            x,y,z = fields(P)
            s,c = (a+b*z).sin_cos()
            l,m1 = 1-r+r*x,r*y
            P = vector(r*z,c*l-s*m1,s*l+c*m1)
            x,y,z = fields(whole)
            s,c = (a+b*z).sin_cos()
            l,m1 = 1-r+r*x,r*y
            J = M([[0,0,r],[r*c,-r*s,-b*(s*l+c*m1)],[r*s,r*c,b*(c*l-s*m1)]])
            D = (inv[t+1]*J*frame[t])*D
        x,y,z = fields(inv[0]*(P-center))
        f,g,_,_ = curve(x)
        _,_,df,dg = curve(x+(D*U)[0,0])
        G = M([[1,0,0],[-df,1,0],[-dg,0,1]])
        return fields(vector(x,y-f,z-g)+(G*D)*U)

    def verify_cell(l,h,X,Y,depth=0):
        val = bound(l,h,X,Y)
        if val:
            w,s,t = val
            if w>lo and w<hi and abs(s)<u and abs(t)<v:
                return 1
        require(depth<23,(code,'return',l,h,val))
        if depth>=9 and (depth%2 or depth%4==0) and poly!=[[0,0]]:
            def halves(I):
                m = I.mid()
                return I.lower().union(m),m.union(I.upper())
            if depth%2:
                return sum(verify_cell(l,h,q,Y,depth+1) for q in halves(X))
            return sum(verify_cell(l,h,X,q,depth+1) for q in halves(Y))
        m = (l+h)/2
        return verify_cell(l,m,X,Y,depth+1)+verify_cell(m,h,X,Y,depth+1)

    cells = verify_cell(lo,hi,A(0,u),A(0,v))
    paths = row['chains']
    depth = len(paths[0])-1
    require(len(paths)>=2 and depth>0,'branches')
    common = paths[0][-1]
    require(all(p[0][1]<q[0][0] for p,q in zip(paths,paths[1:])),'gap')
    for path in paths:
        require(len(path)==depth+1 and path[-1]==common,'terminal interval')
        require(common[0]<path[0][0] and path[0][1]<common[1],'initial inclusion')
        require(all(lo<A(x)<A(y)<hi for x,y in path),'subintervals')
        for (x,y),(l,h) in zip(path,path[1:]):
            # Only the longitudinal images of these two faces are needed.
            left,right = [bound(A(p),A(p),A(0,u),A(0,v))[0] for p in (x,y)]
            require((left<l and right>h) or (left>h and right<l),
                    (code,'cover',left,right,l,h))
    # Certify the start independently of the numerical scout. Use precise
    # decimal fractions, then compare the eight dyadic input choices in one case.
    prec,n = row['entry']
    ctx.prec = prec
    if row.get('series')=='fixed':
        r = A(1)/4
        a = -r.asin()
        b = A(code-500000)/50000
    else:
        r = A(96+(code>>18))/384
        a = (code>>12&63)*A.pi()/32
        b = A(1+(code&4095))/32
    def advance(P):
        x,y,z = fields(P)
        s,c = (a+b*z).sin_cos()
        l,m = 1-r+r*x,r*y
        return vector(r*z,c*l-s*m,s*l+c*m)
    def orbit(P,length):
        for _ in range(length):
            P = advance(P)
        return P
    def entry(P):
        w,s,t = fields(inv[0]*(P-center))
        f,g,_,_ = curve(w)
        return lo<w<hi and abs(s-f)<u and abs(t-g)<v

    if code==37302686:
        # F^8 contracts the box. Limits from the center and its image coincide.
        sink = vector(*[A(j)/10**17 for j in
                       (-16832111422465187,-6187898292921071,-27157692379103493)])
        radius = A(1)/10**10
        box = sink+vector(*([A(0,radius)]*3))
        D = M([[1,0,0],[0,1,0],[0,0,1]])
        for _ in range(8):
            x,y,z = fields(box)
            s,c = (a+b*z).sin_cos()
            box = advance(box)
            D = M([[0,0,r],[r*c,-r*s,-b*box[2,0]],[r*s,r*c,b*box[1,0]]])*D
        require(all(sum(abs(D[i,j]) for j in range(3))<A(3)/10 for i in range(3)),
                'sink contraction')
        require(all(abs(y)<radius/100 for y in fields(orbit(sink,8)-sink)),'sink center')
        require(all(abs(y)<radius for y in fields(advance(sink)-sink)),'sink image')
        # F(sink) is in the box. Its F^8 iterates converge to the unique fixed point.
        destinations = [-140,-131,520,153,-95,247,-166,385]
        for bits,q in enumerate(destinations):
            inputs = [A(j/10) if bits&(1<<(j-1)) else A(j)/10 for j in (1,2,3)]
            end = orbit(vector(*inputs),abs(q))
            accepted = entry(end) if q>0 else all(abs(y)<radius for y in fields(end-sink))
            require(accepted,(code,bits))
        require(n==-140,'decimal start')
    else:
        require(n>0 and entry(orbit(vector(A(1)/10,A(2)/10,A(3)/10),n)),(code,'entry',n))
    print(code, k,'components',cells,'cells',len(paths),'choices in',k*depth,flush=True)
    return k


if __name__=='__main__':
    rows = json.loads((DATA/'frontier-islands.json').read_text(encoding='ascii'))
    require(len({row['case'] for row in rows})==len(rows),'unique codes')
    for row in rows:
        verify(row)
