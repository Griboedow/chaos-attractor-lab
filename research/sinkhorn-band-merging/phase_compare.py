from experiment import *
from concurrent.futures import ThreadPoolExecutor
with np.errstate(divide='ignore'):
    Ks=np.log(np.array([[2,4],[3,0],[0,3]],float))
labels=('Original Case 987','log K до 0.1','Sparse integer kernel')
def phase_centers(p):
    return np.array([p[i::4].mean(0) for i in range(4)])
def stat(p):
    c=phase_centers(p)
    return [np.linalg.norm(c-np.roll(c,-l,axis=0),axis=1).mean() for l in (1,2)]
def track(t):
    k=K0+t*(np.round(K0,1)-K0)
    out=[]
    for seed in STARTS[[0,2]]:
        r,p=run(k,seed=seed,n=240000,stride=1)
        out.append([*r[:3],*stat(p),*stat(p[:len(p)//2]),*stat(p[len(p)//2:])])
    return out
def main():
    for label,k in zip(labels,(K0,np.round(K0,1),Ks)):
        for ext in (0,1):
            for i,seed in enumerate(STARTS):
                r,p=run(k,seed=seed,n=1_000_000,stride=1,ext=ext)
                print(label,ext,i,r[:4],stat(p),stat(p[:500000]),stat(p[500000:]),flush=True)
                if ext==0 and i==0:
                    panels.append(p[-240000:].copy())
    mu=panels[0].mean(0)
    _,basis=np.linalg.eigh(np.cov(panels[0].T)); basis=basis[:,::-1]
    panels[:]=[(p-mu)@basis for p in panels]
    axes=[(0,1),(0,2)]
    palette=['#d95f02','#1b9e77','#7570b3','#2364aa']
    plt.rcParams.update({'font.size':13,'font.family':'DejaVu Sans'})
    fig,ax=plt.subplots(3,2,figsize=(8.8,10.6),layout='constrained')
    for row,p in enumerate(panels):
        # Align the cyclic origin visually with the first reference band.
        j0=np.argmin(np.linalg.norm(phase_centers(p)-phase_centers(panels[0])[0],axis=1))
        if row==1:
            # At period two, use one color for each alternating phase.
            order=[j0,(j0+1)%4]
            colors=['#d95f02','#1b9e77']
        else:
            order=(j0+np.arange(4))%4
            colors=palette
        for col,(a,b) in enumerate(axes):
            q=ax[row,col]
            for j,(phase,color) in enumerate(zip(order,colors)):
                # Plot all classes: 4 colors for n mod 4, 2 colors for n mod 2.
                arr=p[phase%len(order)::len(order)]
                q.scatter(arr[:,a],arr[:,b],s=.5,c=color,alpha=.16,linewidths=0,rasterized=True)
            L=np.concatenate(panels)
            q.set(xlim=(L[:,a].min()-.05,L[:,a].max()+.05),ylim=(L[:,b].min()-.05,L[:,b].max()+.05),aspect='equal')
            q.set_title(labels[row] if col==0 else '')
            q.set_ylabel(f'PC{b+1}')
            if row==2:q.set_xlabel('PC1')
    fig.suptitle('Case 987: four cyclic phases and two\nColor denotes time phase; projections and axes are shared')
    fig.savefig('case987-phases.png',dpi=180)
    plt.close(fig)
    ts=np.unique(np.r_[np.linspace(0,1,51),np.linspace(0,.35,36)])
    with ThreadPoolExecutor(4) as ex: arr=np.array(list(ex.map(track,ts)))
    head=['t']+[f'{s}_{n}' for s in ('A','B') for n in ('lambda1','lambda2','lambda3','centroid_gap_lag1','centroid_gap_lag2','first_half_gap1','first_half_gap2','last_half_gap1','last_half_gap2')]
    np.savetxt('phase-transition.csv',np.c_[ts,arr.reshape(-1,18)],delimiter=',',header=','.join(head),comments='')
    for t,b in zip(ts,arr):
        if t<.4 or abs(t-1)<1e-12: print('t',round(t,4),b[:,1],b[:,3:5],flush=True)
    fig,ax=plt.subplots(2,1,figsize=(7.1,5.7),sharex=True,layout='constrained')
    for j,style in enumerate(['-','--']):
        ax[0].plot(ts,arr[:,j,4],style,label=f'Start {j+1}')
        ax[1].plot(ts,arr[:,j,1],style)
    ax[0].set_ylabel('Phase centroid gap at lag 2');ax[0].legend()
    ax[1].axhline(0,color='.55',lw=.8);ax[1].set(xlabel='Interpolation from original log K (0) to rounded (1)',ylabel='λ₂ per step')
    fig.suptitle('Phase mixing as the kernel changes')
    fig.savefig('case987-transition.png',dpi=180)
panels=[]
if __name__=='__main__': main()
