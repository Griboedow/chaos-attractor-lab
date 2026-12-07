"""Refine Ikeda cycle bifurcations and stable child cycles (mpmath)."""
import csv
from itertools import combinations
import sys
import mpmath as mp
mp.mp.dps = 60
m = mp.mpf
b, theta, c = map(m, ("0.96","2.7","27"))
# n, r, x, y, u, target return multiplier
bifs = [
    (18,".0961715122984283","-1.426098254865601","1.324819758455147","9.014817555429065",-1),
    (36,".0954565222779778",".197309358858460","4.081278426126739","18.176210966853173",-1),
    (72,".0953604117870480",".214128236094459","4.081641561371532","18.150654996523660",-1),
    (144,".0953464336188307","-.419932950450019","3.901331228140256","18.178221899540823",-1),
    (18,".10069645156","-1.656153453831209",".998540600080492","9.513962255991387",1),
]
stable = [
    (18,".1","-1.581259446733461","1.1150504903756044","9.343190910945271"),
    (36,".09616",".261073026587252","4.084153245883245","18.088031455379646"),
    (72,".0954",".210260652342599","4.081587469496281","18.156611756707093"),
    (144,".095355","-.419561338427612","3.901598083981637","18.179178308753820"),
    (288,".095346","3.591542070437577","-.960927439119502","7.910650946206725"),
]
fold_pair = [
    (18,".10069582","-1.654140447519540","1.001802506349711","9.509238649350825"),
    (18,".10069582","-1.658151875955462",".995295431540195","9.518659172536541"),
]
six_seed=tuple(map(m,("3.848072325507933","2.110718822139731","13.030880924991923")))

def orbit(p,r,n,jac=False,trace=False):
    a=mp.eye(3) if jac else None
    phases=[]
    for _ in range(n):
        if trace:
            phases.append(p)
        x,y,u=p
        U=r*u+(1-r)*(x*x+y*y)
        phi=theta-c/(1+U)
        C,S=mp.cos(phi),mp.sin(phi)
        X,Y=1+b*(x*C-y*S),b*(x*S+y*C)
        if jac:
            g=2*(1-r)*x,2*(1-r)*y,r
            v=c/(1+U)**2
            B=mp.matrix([[b*C,-b*S,0],[b*S,b*C,0],[0,0,0]])
            for j in range(3):
                B[0,j]-=Y*v*g[j]
                B[1,j]+=(X-1)*v*g[j]
                B[2,j]=g[j]
            a=B*a
        p=X,Y,U
    return p,a,phases

def delta(p,q):
    return tuple(x-y for x,y in zip(p,q))

def root(p,r,n):
    return tuple(mp.findroot(lambda *q: delta(orbit(q,r,n)[0],q),p,tol=m("1e-105")))

def eig(A):
    return mp.eig(A,left=False,right=False)

def fmt(x):
    return mp.nstr(x,42)

def check(label,p,r,n):
    q,A,ph=orbit(p,r,n,jac=True,trace=True)
    gap=min(max(map(abs,delta(x,y))) for x,y in combinations(ph,2))
    print(label,n,fmt(r),"closure",fmt(max(map(abs,delta(p,q)))),
          "gap",fmt(gap),"rho",fmt(max(map(abs,eig(A)))),file=sys.stderr)
    return ph

writer=csv.writer(sys.stdout,lineterminator="\n")
writer.writerow(("kind","period","r","phase","x","y","u","multiplier","slope_or_curvature"))
for n,rs,*tail in bifs:
    *seed,target=tail
    r=m(rs)
    p=tuple(map(m,seed))
    def system(x,y,u,r):
        q,A,_=orbit((x,y,u),r,n,jac=True)
        return (*delta(q,(x,y,u)),mp.det(A-target*mp.eye(3)))
    *p,r=mp.findroot(system,(*p,r),tol=m("1e-105"))
    p=tuple(p)
    if target==-1:
        h=m("1e-10")
        vals=[]
        for rr in (r-h,r+h):
            pp=root(p,rr,n)
            vals.append(min(eig(orbit(pp,rr,n,jac=True)[1]),key=lambda v:abs(v+1)).real)
        quantity=(vals[1]-vals[0])/(2*h)
    else:
        def fixed_x(x):
            yy,uu,rr=mp.findroot(lambda y,u,r: delta(orbit((x,y,u),r,n)[0],(x,y,u)),
                                 (*p[1:],r),tol=m("1e-105"))
            return yy,uu,rr
        for j in range(-20,21):
            x=p[0]+j*m(".00018")
            y,u,rr=fixed_x(x)
            writer.writerow(("fold_branch",n,fmt(rr),j,fmt(x),fmt(y),fmt(u),"",""))
        h=m("1e-6")
        quantity=(fixed_x(p[0]-h)[2]-2*r+fixed_x(p[0]+h)[2])/(h*h)
    res=system(*p,r)
    print("bif",n,fmt(r),"return",fmt(max(map(abs,res[:3]))),"det",fmt(abs(res[3])),
          "spectrum",*[fmt(v) for v in eig(orbit(p,r,n,jac=True)[1])],file=sys.stderr)
    writer.writerow(("flip" if target==-1 else "fold",n,fmt(r),0,*map(fmt,p),target,fmt(quantity)))
for n,rs,*seed in stable+fold_pair:
    r=m(rs)
    p=root(tuple(map(m,seed)),r,n)
    for i,q in enumerate(check("sample",p,r,n)):
        writer.writerow(("sample",n,fmt(r),i,*map(fmt,q),"",""))
    if (n,rs,*seed) in stable:
        p6=root(six_seed,r,6)
        check("six",p6,r,6)
