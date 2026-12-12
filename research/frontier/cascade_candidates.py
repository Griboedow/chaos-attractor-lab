"""Optional search for cascade certificates. Does not verify anything.

Requires NumPy, SciPy and python-flint. Solve periodic orbit and tangent
equations by multiple shooting. Starting at the rank-one limit r=0, move in
ten steps to r=1/4. The tangent multiplier −1.91 targets a two-branch return.
The second Newton stage eliminates six variables per step using high precision.
Run cascade.py separately to validate the proposed box and parameter interval.
"""
import json
import argparse
from flint import arb as A,arb_mat as M,ctx
from math import asin, sin, cos, sqrt, pi
import numpy as np
from scipy import sparse
import scipy.sparse.linalg as la
def step(y,r,B,mp=False,a=None):
 x,u,z,v,w,t=y
 if mp:
  if a is None:a=-r.asin()
  s,c=(B*z+a).sin_cos()
 else:
  if a is None:a=-asin(r)
  c,s=cos(B*z+a),sin(B*z+a)
 X=1-r+r*x;Y=r*u
 p,q=c*X-s*Y,s*X+c*Y
 vp=r*(c*v-s*w)-B*t*q
 vq=r*(s*v+c*w)+B*t*p
 f=[r*z,p,q,r*t,vp,vq]
 J=[[0,0,r,0,0,0,0],
   [r*c,-r*s,-B*q,0,0,0,-z*q],
   [r*s,r*c,B*p,0,0,0,z*p],
   [0,0,0,0,0,r,0],
   [-B*t*r*s,-B*t*r*c,-B*vq,r*c,-r*s,-B*q,-z*vq-t*q],
   [B*t*r*c,-B*t*r*s,B*vp,r*s,r*c,B*p,z*vp+t*p]]
 if mp:return M([[v]for v in f]),M(J)
 return np.array(f),np.array(J)
def refine(Y,B,r,tau=-1.96,limit=20):
 k=len(Y);I=np.arange(6*k)
 coeff=np.ones(6*k);coeff[-3:]=tau
 sh=sparse.csr_matrix((coeff,(I,(I+6)%(6*k))),shape=(k*6,k*6))
 for t in range(limit):
  d=[step(y,r,B)for y in Y]
  delta=[q[0]for q in d]-np.roll(Y,-1,axis=0)
  delta[-1,3:]-=(tau-1)*Y[0,3:]
  res=np.r_[delta.ravel(),Y[0,5]-1]
  if max(abs(res))<1e-13:return Y,B,t
  if not np.all(abs(res)<1e3):break
  J=np.array([q[1]for q in d])
  M=sparse.bsr_matrix((J[:,:,:6],np.arange(k),np.arange(k+1)),shape=(k*6,k*6)).tocsr()-sh
  M=sparse.vstack([sparse.hstack([M,J[:,:,6].reshape(-1,1)]),np.array([np.arange(k*6+1)==5],float)]).tocsr()
  u=la.spsolve(M,res)
  Y=Y-u[:-1].reshape(-1,6);B=B-u[-1]
 raise ArithmeticError('Newton failed')
def start(k,tau=-1.96,end=.25):
 Y=np.zeros((k,6))
 Y[0]=[0,sqrt(.75),.5,0,-.58,1]
 Y[1]=[0,0,1,0,-pi,0]
 Y[2,1]=-1
 Y[3:,1]=1
 b=pi
 for r in np.linspace(0,end,11):
  Y,b,t=refine(Y,b,r,tau)
 return Y,b
def row(M,i,j):return [M[l,0] for l in range(i,j)]
def getmp(k,tau=-196,rindex=96,prec=900):
 ctx.prec=prec
 Y,b=start(k,tau/100,rindex/384)
 r=A(rindex)/384;tau=A(tau)/100
 B=A(float(b))
 W=[M([[t]for t in y.tolist()]) for y in Y]
 I=M([[int(i==j) for j in range(7)] for i in range(7)])
 e=M([[0,0,0,0,0,0,1]])
 for _ in range(12):
  D=I;E=M(7,1)
  data=[]
  for j in range(k):
   f,J=step(row(W[j],0,6),r,B,True)
   target=W[(j+1)%k]
   if j==k-1:target=M([[t if l<3 else t*tau] for l,t in enumerate(row(target,0,6))])
   offs=f-target
   G=M(J.tolist()+e.tolist())
   R=M(offs.tolist()+[[0]])
   data.append((G,R))
   D=G*D;E=G*E+R
  q=M([[D[i,j]-(1 if i<3 else tau)*int(i==j)for j in range(7)]for i in range(6)]+[[0,0,0,0,0,1,0]])
  rhs=M([[-E[i,0]]for i in range(6)]+[[1-W[0][5,0]]])
  x=q.solve(rhs)
  err=abs(x[6,0]).upper()
  B=(B+x[6,0]).mid()
  for j in range(k):
   G,R=data[j]
   W[j]=M([[(W[j][i,0]+x[i,0]).mid()]for i in range(6)])
   x=G*x+R
  if err<A(2)**(-(prec//2)):return W,B
  if not B.is_finite():raise ArithmeticError('precision too low')
 raise ArithmeticError('diverged')

def make_record(k):
 W,B=getmp(k,tau=-191,prec=340+10*k)
 prec=7*k+80
 H=1<<prec
 return [k,*[format(int((t.mid()*H).mid().floor().unique_fmpz()),'x')for t in [B,*row(W[0],0,5)]]]

if __name__ == '__main__':
 parser=argparse.ArgumentParser(description=__doc__)
 parser.add_argument("counts", type=int,nargs="+")
 a=parser.parse_args()
 print(json.dumps([make_record(k) for k in a.counts]))
