from experiment import *
from phase_compare import stat,Ks,phase_centers
def main():
 P=[]
 for wx in (2.019,2.020):
  for ext in (0,1):
   for j,s in enumerate(STARTS):
    r,p=run(Ks,(wx,1.9),seed=s,n=1_000_000,stride=1,ext=ext)
    print(wx,ext,j,r[:4],stat(p),stat(p[:500000]),stat(p[500000:]),flush=True)
    if j==0 and ext==0: P.append(p[-240000:].copy())
 mu=P[1].mean(0); _,basis=np.linalg.eigh(np.cov(P[1].T)); basis=basis[:,::-1]
 P=[(p-mu)@basis for p in P]; allp=np.concatenate(P)
 fig,axs=plt.subplots(2,2,figsize=(8.4,6.7),layout='constrained')
 plt.rcParams.update({'font.size':12,'font.family':'DejaVu Sans'})
 for row,p in enumerate(P):
  colr=['#d95f02','#1b9e77'] if row==0 else ['#d95f02','#1b9e77','#7570b3','#2364aa']
  phase0=int(np.argmin(np.linalg.norm(phase_centers(p)-phase_centers(P[1])[0],axis=1)))
  for col,b in enumerate((1,2)):
   a=axs[row,col]
   for j,c in enumerate(colr):
    q=p[(phase0+j)%len(colr)::len(colr)]
    a.scatter(q[:,0],q[:,b],c=c,s=.65,lw=0,alpha=.16,rasterized=True)
   a.set(xlim=(allp[:,0].min()-.05,allp[:,0].max()+.05),ylim=(allp[:,b].min()-.05,allp[:,b].max()+.05),aspect='equal',ylabel=f'PC{b+1}')
   if col==0: a.set_title(('Row rate 2.019: two phases','Row rate 2.020: four phases')[row])
   if row==1: a.set_xlabel('PC1')
 fig.suptitle('One matrix, two row relaxation rates')
 fig.savefig('sinkhorn-four-to-two.png',dpi=180)
if __name__=='__main__':main()
