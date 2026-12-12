"""A covering graph for the first upward return of slider Case 2222."""
from pathlib import Path
import json
from flint import arb as A, ctx

ROOT = Path(__file__).resolve().parents[2]
ctx.prec = 100
run = json.loads((ROOT / "results/lce-slider/analytic-2222/spectrum.json").read_text(),
                 parse_float=str)
k, damp, I, d = (A(x).union(A(float(x))) for x in run["parameters"])
alpha = damp/2
w = (k-alpha**2).sqrt()
RECTS = [
    ('2.83', '3.54', '-1', '4'),
    ('2.38', '2.70', '0', '4'),
    ('3.97', '4.18', '-3', '1'),
    ('.85', '.99', '-1.5', '2.8'),
    ('2.78', '3.37', '10', '14')]
RECTS = [list(map(A,row)) for row in RECTS]
TARGETS = [[0,1],[2],[3],[4],[0]]


class Split(Exception):
    pass


def need(ok, msg):
    if not ok:
        raise Split(msg)


class Flight:
    def __init__(self,lamp):
        self.r = r = 1+I*lamp
        self.q = (I*lamp/r-d)*10**6
        self.g = -k/(r*r-damp*r+k)
        self.s = 2*lamp-1

    def coeff(self,t):
        # Fixed-time derivative in input (V,Y). Rows (c,j), (v,m), (0,h).
        si,co = (w*t).sin_cos()
        h,e = (-self.r*t).exp(),(-alpha*t).exp()
        a,c = e*(co+alpha*si/w),e*si/w
        u,v = -k*c,e*(co-alpha*si/w)
        j = self.g*(h-a+self.r*c)
        m = self.g*(-self.r*h-u+self.r*v)
        return c,j,v,m,h

    def state(self,t,V,Y):
        si,co = (w*t).sin_cos()
        h,e = (-self.r*t).exp(),(-alpha*t).exp()
        a,c = e*(co+alpha*si/w),e*si/w
        u,v = -k*c,e*(co-alpha*si/w)
        B = self.g*(Y-self.q)
        return (B*h-self.q+(self.q-B)*a+(V+self.r*B)*c,
                -self.r*B*h+(self.q-B)*u+(V+self.r*B)*v,
                self.q+h*(Y-self.q))

    def solve(self,V,Y,dV,dY):
        # Bisection only proposes a center. Arb checks existence and first contact.
        s=self.s
        lo,hi = ((0,.03) if s>0 else (.11, .26 if Y<90 else .56))
        for _ in range(34):
            mid=(lo+hi)/2
            if s*self.state(A(mid),V,Y)[0]>0:lo=mid
            else:hi=mid
        t=A(mid)
        U,W,Z=self.state(t,V,Y)
        need(abs(U)<A('1e-6') and s*W<0,'center')
        c,j,*_=self.coeff(t)
        err=U+c*dV+j*dY
        rad=abs(err/W).upper()*A('1.4')+A('1e-10')
        T=t+A(0,rad)
        UT,WT,ZT=self.state(T,V+dV,Y+dY)
        need(T>0 and s*WT<0 and abs(err)<abs(WT)*rad,'crossing')
        if s>0:
            need(T<A('.03') and T*w<A.pi() and V+dV>0 and Y+dY<self.q,'lamp')
        else:
            need(A('.11')<T<A('.57') and V+dV<0 and self.state(A('.11'),V,Y+dY)[2]>0 and A('.11')*w<A.pi(),'kernel')
            # Check negativity up to the common increasing interval.
            todo=[(A('.11'),t-rad,0)]
            while todo:
                a,b,n=todo.pop()
                h=a.union(b)
                u,v,_=self.state(h,V+dV,Y+dY)
                if u<0: continue
                q=(a+b)/2
                c0,j0,*_=self.coeff(q)
                uq=self.state(q,V,Y)[0]+c0*dV+j0*dY
                if uq+v*(h-q)<0:continue
                if v>0:
                    c0,j0,*_=self.coeff(b)
                    if self.state(b,V,Y)[0]+c0*dV+j0*dY<0:continue
                need(n<16,'dark preflight')
                todo.extend([(a,q,n+1),(q,b,n+1)])
        c,j,v,m,h=self.coeff(T)
        va=-k*ZT/WT-damp
        ya=self.r*(self.q-ZT)/WT
        # Correct the center to the actual event by the mean value theorem.
        # Acceleration in the time correction includes U, unlike at the crossing.
        shift=-U/WT
        W += (-k*(UT+ZT)-damp*WT)*shift
        Z += self.r*(self.q-ZT)*shift
        return W,Z,(v-va*c,m-va*j,-ya*c,h-ya*j)


bright,dark = Flight(1),Flight(0)


def solve(x,y):
    # x=V/100-Y/50
    u,w=x.mid(),y.mid()
    dx,dy=x-u,y-w
    V,Y=100*u+2*w,w
    v,z,(a,b,c,e)=bright.solve(V,Y,100*dx+2*dy,dy)
    m,n=100*a*dx+(2*a+b)*dy,100*c*dx+(2*c+e)*dy
    vp,zp,(i,j,l,r)=dark.solve(v,z,m,n)
    # Chain the two event derivatives before applying to the input cell.
    U=i*a+j*c
    G=l*a+r*c
    VO=vp+100*U*dx+(2*U+i*b+j*e)*dy
    ZO=zp+100*G*dx+(2*G+l*b+r*e)*dy
    return (VO-2*ZO)/100,ZO


def verify(index):
    l,r,b,t=RECTS[index]
    # check whole height and edge positions
    for side in [0,-1,1]:
        todo=[(l if side<=0 else r,r if side>=0 else l,b,t,0)]
        count=0
        while todo:
            x,y,z,w,n=todo.pop()
            try:
                X,Y=solve(x.union(y),z.union(w))
                for target in TARGETS[index]:
                    a,d,g,h=RECTS[target]
                    if side<0: need(X>d,'left')
                    if side>0: need(X<a,'right')
                    if not side:need(g<Y<h,'height')
                count+=1
                continue
            except Split:
                if n>22:
                    raise
            if y-x>(w-z)*A('.04'):
                c=(x+y)/2
                todo.extend(((x,c,z,w,n+1),(c,y,z,w,n+1)))
            else:
                c=(z+w)/2
                todo.extend(((x,y,z,c,n+1),(x,y,c,w,n+1)))
        yield count

if __name__=='__main__':
    if run["index"]!=2222 or not (k>0 and damp>0 and I>0 and d>0):
        raise ArithmeticError('case or parameter mismatch')
    for i,row in enumerate(RECTS):
        left,right,low,high=row
        if not (left<right and low<high and -10**6*d<low<high<bright.q):
            raise ArithmeticError('bad section rectangle')
        for a,b,c,e in RECTS[:i]:
            if not (left>b or right<a or low>e or high<c):
                raise ArithmeticError('overlapping rectangles')
        print(chr(65+i), 'covers', ', '.join(chr(65+j) for j in TARGETS[i]),
              '| area, left, right cells:',*verify(i))
