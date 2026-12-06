"""Numerical Neimark-Sacker diagnostics for the period-six return map."""
import itertools as it
import sys
import mpmath as m

m.mp.dps = int(sys.argv[1]) if len(sys.argv)>1 else 60
b,t,c=map(m.mpf,['.96','2.7','27'])
def F6(z,r):
    x,y,u=z
    for _ in range(6):
        u=r*u+(1-r)*(x*x+y*y)
        s=t-c/(1+u)
        co,si=m.cos(s),m.sin(s)
        x,y=1+b*(x*co-y*si),b*(x*si+y*co)
    return m.matrix([x,y,u])

def A6(z,r):
    x,y,u=z; A=m.eye(3)
    for _ in range(6):
        U=r*u+(1-r)*(x*x+y*y)
        s=t-c/(1+U)
        co,si=m.cos(s),m.sin(s)
        X,Y=1+b*(x*co-y*si),b*(x*si+y*co)
        a=c/(1+U)**2; ux,uy=2*(1-r)*x,2*(1-r)*y
        J=m.matrix([[b*co-Y*a*ux,-b*si-Y*a*uy,-Y*a*r],
                    [b*si+(X-1)*a*ux,b*co+(X-1)*a*uy,(X-1)*a*r],
                    [ux,uy,r]])
        A=J*A
        x,y,u=X,Y,U
    return A

def crossing(x,y,u,r):
    z=m.matrix([x,y,u])
    A=A6(z,r)
    T=sum(A[i,i] for i in range(3)); A2=A*A
    Q=(T*T-sum(A2[i,i] for i in range(3)))/2
    D=(b*b*r)**6
    return list(F6(z,r)-z)+[Q-1-D*(T-D)]

seed=tuple(map(m.mpf,['3.61826366184078','-.34734210809009','7.22719298114844','.11772478389']))
sol=m.findroot(crossing,seed)
z=sol[:3,0];r=sol[3]
A=A6(z,r)

def branch(r):
    return m.findroot(lambda *v:F6(v,r)-m.matrix(v),list(z))

def pair_radius(r):
    e=m.eig(A6(branch(r),r),left=False,right=False)
    return max(map(abs,e))

e,R=m.eig(A)
j=max(range(3),key=lambda j:m.im(e[j]));lam=e[j]
q0=R[:,j];q=q0/m.norm(q0)
p=(R**-1)[j,:]*m.norm(q0) # complex-linear left eigenvector; p*q = 1
qbar=q.apply(m.conj)
def tensors(order):
    result={}
    for ids in it.combinations_with_replacement(range(3),order):
        n=tuple(ids.count(k) for k in range(3))
        v=[m.diff(lambda x,y,u:F6([x,y,u],r)[i],tuple(z),n) for i in range(3)]
        for idx in set(it.permutations(ids)):result[idx]=m.matrix(v)
    return result

def contract(J,*args):
    v=m.zeros(3,1)
    for indices,w in J.items(): v+=w*m.fprod(a[i] for a,i in zip(args,indices))
    return v

B=tensors(2);C=tensors(3)
h20=m.lu_solve(lam**2*m.eye(3)-A,contract(B,q,q))
h11=m.lu_solve(m.eye(3)-A,contract(B,q,qbar))
g=(p*(contract(C,q,q,qbar)/2+contract(B,q,h11)+contract(B,qbar,h20)/2))[0]
d=m.re(m.conj(lam)*g)
for label,val in [
    ('r_cross',r),('cross_equation_residual',m.norm(crossing(*sol),m.inf)),
    ('lambda',lam),('real_multiplier',min(e,key=abs)),('low_order_resonance_separation',min(abs(lam**k-1) for k in range(1,5))),
    ('eigenvector_residual',m.norm(A*q-lam*q)),('left_normalization_error',abs((p*q)[0]-1)),
    ('d_radius_dr',(pair_radius(r+m.mpf('1e-14'))-pair_radius(r-m.mpf('1e-14')))/m.mpf('2e-14')),('radial_cubic_coefficient',d),
    ('modulus_at_r_0.120',pair_radius(m.mpf('.120')))]:
    print(label,m.nstr(val,24))
