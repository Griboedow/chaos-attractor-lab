"""Refine the candidate six-cycle and estimate its multipliers (not intervals)."""
import mpmath as m
m.mp.dps=70
b,r,t,c=map(m.mpf,['.96','.105','2.7','27'])
def F(x,y,u):
    U=r*u+(1-r)*(x*x+y*y)
    p=t-c/(1+U)
    co,si=m.cos(p),m.sin(p)
    return 1+b*(x*co-y*si),b*(x*si+y*co),U
def F6(*z):
    for _ in range(6):
        z=F(*z)
    return z
def G(*z):
    return [a-h for a,h in zip(F6(*z),z)]
z=m.findroot(G,tuple(map(m.mpf,['3.8500963331','2.090732595','12.9221683283'])))
points=[tuple(z)]
for i in range(5): points.append(F(*points[-1]))
p=lambda a: m.nstr(a,16)
print('six positions:');print('\n'.join(','.join(map(p,point)) for point in points))
print('closure:',p(m.norm(G(*z),m.inf)))
print('min pair separation:',p(min(m.norm(m.matrix(x)-m.matrix(y),m.inf) for i,x in enumerate(points) for y in points[:i])))
J=m.matrix(m.calculus.optimization.jacobian(m.mp,F6,z))
ev=m.eig(J,left=False,right=False)
print('multipliers:',*[p(e) for e in ev])
print('max rate per iterate:',p(m.log(max(map(abs,ev)))/6))
print('determinant vs identity:',p(m.det(J)-(b*b*r)**6))
