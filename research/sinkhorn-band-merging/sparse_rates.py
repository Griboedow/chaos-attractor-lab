from experiment import *
from phase_compare import stat, Ks
from scipy.spatial import cKDTree
from concurrent.futures import ThreadPoolExecutor
def track(rates):
 out=[]
 for seed in STARTS[[0,2]]:
  r,p=run(Ks,rates,seed=seed,n=150000,stride=1)
  out.append([*r[:3],*(stat(p) if np.isfinite(r[:3]).all() else [np.nan,np.nan])])
 return out
if __name__=='__main__':
 rates=[(w,1.9) for w in np.linspace(2.012,2.035,47)]
 with ThreadPoolExecutor(4) as ex: arr=np.array(list(ex.map(track,rates)))
 np.savetxt('sparse-rates.csv',np.c_[np.array(rates),arr.reshape(-1,10)],delimiter=',',header='wx,wy,l1A,l2A,l3A,gap1A,gap2A,l1B,l2B,l3B,gap1B,gap2B',comments='')
 for rates,val in zip(rates,arr):
  if np.all(val[:,1]>.002):print('sparse rates',rates,val[:,1],val[:,4])
 for name,k in [('original',K0),('rounded',np.round(K0,1)),('integer',Ks)]:
  r,p=run(k,n=240000,stride=1)
  for lag in (1,2):
   ds=np.concatenate([cKDTree(p[(j+lag)%4::4]).query(p[j::4],workers=2)[0] for j in range(4)])
   print(name,lag,'dist min, 1%, median',np.quantile(ds,[0,.01,.5]),flush=True)
