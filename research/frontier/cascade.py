"""Verify exact interval parameters for a sequence of positive-entropy traps.

Only python-flint and the standard library are required. No orbit sampling.
"""
from pathlib import Path
import argparse
from fractions import Fraction
import json

from flint import arb as A, arb_mat as M, ctx

DATA = Path(__file__).resolve().parents[2]/'records/frontier-cascade.json'


def require(result, label):
    if not result:
        raise ArithmeticError(label)


def vector(x, y, z):
    return M([[x], [y], [z]])


def xyz(v):
    return (v[0,0], v[1,0], v[2,0])


def prepare(entry):
    k = entry[0]
    ctx.prec = 10*k+220
    H = 1 << (7*k+80)
    B,x,y,z,u,v = [A(int(value,16))/H for value in entry[1:]]
    B += A(0,1)/H
    r = A(1)/4
    point = seed = vector(x,y,z)
    V = initial = vector(u,v,1)
    Q = M(3,1)
    C = M([[1,0],[0,1],[0,0]])
    direction = vector(0,0,1)
    stages = []
    for _ in range(k):
        x,y,z = xyz(point)
        s,c = (B*z-r.asin()).sin_cos()
        l,m = 1-r+r*x,r*y
        Y,Z = c*l-s*m,s*l+c*m
        J = M([[0,0,r],[r*c,-r*s,-B*Z],[r*s,r*c,B*Y]])
        d = J*direction
        lam = d[2,0]
        require(abs(lam)>0, (k,'moving frame pivot'))
        nxt = d/lam
        stages.append((point,V,Q,C,direction,J,lam,nxt,c,s,Y,Z))
        p,q,t = xyz(V)
        ang = B*t
        quad = vector(0, -Y*ang*ang/2-ang*r*(s*p+c*q),
                      -Z*ang*ang/2+ang*r*(c*p-s*q))
        point,V,Q,C,direction = vector(r*z,Y,Z), J*V, J*Q+quad, J*C, nxt
    require(Q[2,0]>0,(k,'curvature'))
    scale = (1/Q[2,0]).mid()
    require(scale>0,(k,'positive scale'))
    return B,scale,(stages,point-seed,V,Q,C,direction,initial)


def enclosure(pack,B,h,w,t1,t2):
    stages,res,V,Q,C,direction,initial = pack
    r = A(1)/4
    z = a = b = A(0)
    w2 = w*w
    for j,(center,v,q,mat,d,J,lam,nxt,c,s,Y,Z) in enumerate(stages):
        dx,dy,_ = xyz(d)
        bx,by,bz = (v[i,0]*w for i in range(3))
        X1,X2,X3 = (q[i,0]*w2+mat[i,0]*t1+mat[i,1]*t2 for i in range(3))
        ex,ey,ez = h*(X1+z*dx+a),h*(X2+z*dy+b),h*(X3+z)
        ux,uy,uz = bx+ex,by+ey,bz+ez
        if j==0:
            baseline = center[2,0]+h*A(-949).union(A(2850))/1000
        else:
            require(abs(center[2,0]+h*uz-baseline)>0,(len(stages),j,'separation'))
        L = B*uz
        S = h*L*L*L*A(0,1)/6
        T = h*h*L*L*L*L*A(0,1)/24
        U,V1 = r*(c*ux-s*uy),r*(s*ux+c*uy)
        # Quadratic residual after subtracting the pure w^2 term.
        cc = -B*B*ez*(uz+bz)/2
        dv = V1*ez+r*(s*ex+c*ey)*bz
        du = U*ez+r*(c*ex-s*ey)*bz
        ey2 = Y*cc-B*dv-U*h*L*L/2+(Y+U*h)*T-(Z+V1*h)*S
        ez2 = Z*cc+B*du-V1*h*L*L/2+(Z+V1*h)*T+(Y+U*h)*S
        nx,ny,_ = xyz(nxt)
        inc = J[2,0]*a+J[2,1]*b+ez2
        a,b,z = (-nx*inc, (J[1,0]-ny*J[2,0])*a+(J[1,1]-ny*J[2,1])*b+ey2-ny*ez2,
                 lam*z+inc)
    err = (res[2,0]/h+(V[2,0]+A(191)/100)*w+(h*Q[2,0]-1)*w2+
           h*(z+C[2,0]*t1+C[2,1]*t2))
    def out(i,t):
        u = initial[i,0]
        return ((res[i,0]-u*res[2,0])/(h*h)+(V[i,0]-u*V[2,0])*w/h+
                (Q[i,0]-u*Q[2,0])*w2+(direction[i,0]-u)*z+t+
                (C[i,0]-u*C[2,0])*t1+(C[i,1]-u*C[2,1])*t2)
    return err,out(0,a),out(1,b)


def verify(entry):
    k = entry[0]
    B,h,pack = prepare(entry)
    spans = [(-949,2850),(-75,375),(-8750,650)]
    def cell(l,r):
        return A(l).union(A(r))/1000
    def check(l,u,X,Y,depth=0):
        w = l.union(u)
        err,x,y = enclosure(pack,B,h,w,X,Y)
        if (err>-A(32)/1000 and err<A(125)/1000 and
                x>-A(75)/1000 and x<A(375)/1000 and
                y>-A(8750)/1000 and y<A(650)/1000):
            return 1
        if depth>=15:
            raise ArithmeticError((k,w,err,x,y))
        m = (l+u)/2
        return check(l,m,X,Y,depth+1)+check(m,u,X,Y,depth+1)
    l,u = [A(t)/1000 for t in spans[0]]
    total = check(l,u,cell(*spans[1]),cell(*spans[2]))
    print(k,'sections',total,'B',B.str(19),'scale',h.str(4),flush=True)
    return B


def scalars(rows):
    # Check every extremum and crossing with exact rational arithmetic.
    q = Fraction
    d = q(955,1000)
    L,R = q(-949,1000),q(2850,1000)
    a,b = q(-32,1000),q(125,1000)
    require(L<-d*d+a and max(L*(L-2*d),R*(R-2*d))+b<R,'strict return')
    D = d*d+d
    l,u = q(35,1000),q(108,100)
    require(L<d-u<d-l<d+l<d+u<R,'two strips')
    require(l*l-D+b<0 and (l*l-D+b)**2-D+a>u,'inner ends')
    require(u*u-D+b<0 and (u*u-D+a)**2-D+b<-u,'outer ends')
    low = None
    for row in rows:
        k,m = row[0],int(row[1],16)
        x,y = (q(m+j,1<<(7*k+80)) for j in [-1,1])
        require(low is None or x>low,'separate parameter windows')
        low = y
        if k>=35:
            ref = q(4.164316659596123)
            require(ref-q(1,2**51)<x<y<ref+q(1,2**51) and (y<ref or x>ref),
                    'single rounding bin away from its center')


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('counts',nargs='*',type=int)
    args = parser.parse_args()
    rows = json.loads(DATA.read_text(encoding='ascii'))
    require([entry[0] for entry in rows]==list(range(5,193)),'catalog coverage')
    scalars(rows)
    last = None
    for entry in rows:
        k = entry[0]
        if args.counts and k not in args.counts:
            continue
        B = verify(entry)
        require(last is None or B>last, (k,'ordered windows'))
        last = B
    require(last is not None,'no matching count')


if __name__=='__main__':
    main()
