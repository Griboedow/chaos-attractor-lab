"""Refine both cycle roots and measure their return-map spectra with mpmath."""
import csv
import itertools
import sys
import mpmath as mp
mp.mp.dps = 75
m = mp.mpf
r, b, theta, c = map(m, ("0.1", "0.96", "2.7", "27"))

def step(s):
    x,y,u = s
    v = r*u + (1-r)*(x*x+y*y)
    a = theta - c/(1+v)
    z = 1 + b*mp.mpc(x,y)*mp.exp(mp.j*a)
    return z.real,z.imag,v

def advance(s,n):
    for _ in range(n):
        s = step(s)
    return s

seeds = {
    6: ("3.848072325507933", "2.110718822139731", "13.030880924991923"),
    18: ("-1.581259446733461", "1.1150504903756044", "9.343190910945271"),
}
norm = lambda a,b: max(abs(x-y) for x,y in zip(a,b))
writer = csv.writer(sys.stdout, lineterminator="\n")
writer.writerow(("period","phase","x","y","u"))
cycles = {}
for period, seed in seeds.items():
    def residual(*q):
        return tuple(v-w for v,w in zip(advance(q,period),q))
    q=mp.findroot(residual,tuple(map(m,seed)),tol=m("1e-68"))
    points=[advance(tuple(q),j) for j in range(period)]
    derivative=mp.eye(3)
    for p in points:
        derivative=mp.matrix([[mp.diff(lambda val: step(p[:j]+(val,)+p[j+1:])[i],p[j]) for j in range(3)] for i in range(3)])*derivative
    eig=mp.eig(derivative,left=False,right=False)
    print(period, "closure",mp.nstr(norm(advance(q,period),q),5),"gap",mp.nstr(min(norm(a,b) for a,b in itertools.combinations(points,2)),10),"spectrum",*[mp.nstr(x,15) for x in eig], "rho",mp.nstr(max(map(abs,eig)),15),file=sys.stderr)
    cycles[period]=points
    for i,p in enumerate(points):
        writer.writerow([period,i,*(mp.nstr(v,60) for v in p)])
print("cross-gap",mp.nstr(min(norm(a,b) for a in cycles[6] for b in cycles[18]),15),file=sys.stderr)
