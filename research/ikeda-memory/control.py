"""Planar no-memory control and fixed point Jacobians for the Braided ring."""
import math
import numpy as np
B,THETA,C=.96,2.7,27.
STARTS=((0,0,0),(.4,-.2,.3),(1.4,.7,2.1),(-.6,-1.,1.8),(1.1,-.1,.9),(-.2,.1,.1))

def step(p,r):
    x,y,u=p
    U=r*u+(1-r)*(x*x+y*y)
    phi=THETA-C/(1+U)
    co,si=math.cos(phi), math.sin(phi)
    return 1+B*(x*co-y*si), B*(x*si+y*co), U

def jac(p,r):
    x,y,u=p
    X,Y,U=step(p,r)
    phi=THETA-C/(1+U)
    co,si=math.cos(phi), math.sin(phi)
    a=C/(1+U)**2
    dr=np.array([2*(1-r)*x,2*(1-r)*y,r])
    return np.array([[B*co,-B*si,0],[B*si,B*co,0],[0,0,0]])+np.outer([-Y*a,(X-1)*a,1],dr)

def main():
    converged=[]
    for p in STARTS:
        for i in range(20000):p=step(p,0)
        converged.append(p)
    p=converged[0]
    print('fixed_point_from_origin',p)
    print('max_distance_of_6_endpoints',max(np.linalg.norm(np.subtract(q,p)) for q in converged))
    for r in (0,.68):
        print('r=',r,'step_residual=',np.linalg.norm(np.subtract(step(p,r),p)),
              'multipliers=',np.linalg.eigvals(jac(p,r)))

if __name__=='__main__':main()
