from experiment import *
from math import gcd
from functools import reduce
from itertools import product
from concurrent.futures import ThreadPoolExecutor

def kernel(vals):
 a,b,c,d=vals
 with np.errstate(divide='ignore'):
  return np.log(np.array([[a,b],[c,0],[0,d]],float))
def scan(vals):
 r,p=run(kernel(vals),n=22000,warm=8000)
 return vals,r
def main():
 vals=[v for v in product(range(1,7),repeat=4) if reduce(gcd,v)==1]
 with ThreadPoolExecutor(4) as ex: results=list(ex.map(scan, vals))
 flags=[v for v,r in results if np.isfinite(r[:3]).all() and r[1]>.002]
 print('flags',len(flags),'of',len(vals),flush=True)
 confirmed=[]
 for v in sorted(flags,key=lambda t:(sum(t),max(t),t)):
  rr=np.array([run(kernel(v),seed=s,n=250000,ext=1)[0][:4] for s in STARTS])
  if np.isfinite(rr).all() and np.min(rr[:,1])>.002:
   confirmed.append(v)
   print(v,rr[:,:2].min(0),rr[:,:2].max(0),rr[:,3].max(),flush=True)
 np.save('integer-candidates.npy',confirmed)
if __name__=='__main__': main()
