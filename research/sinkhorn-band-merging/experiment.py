"""Case 987 replay; Python 3 + NumPy & Matplotlib; g++ -O3 -shared -fPIC kernel.cpp -o kernel.so."""
import ctypes as C
from pathlib import Path
import numpy as np
from matplotlib import pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
ROOT=Path(__file__).resolve().parent
K0=np.array([[-1.8443759468735423,-1.2319344974789257],[-1.62906560702368,-11.01032108032506],[-14.52684209044253,-1.0384058501592393]])
CENT=(2.02,1.9)
START=np.array([.5855617366517104,.07574917600584613,-.14865100525559172])
STARTS=np.array([START,START+[.01,-.01,.01],[1,1,1],[-1,-1,-1]])
D=np.ctypeslib.ndpointer(dtype=np.float64,flags='C_CONTIGUOUS')
fun=C.CDLL(str(ROOT/'kernel.so')).run
fun.argtypes=[D,C.c_double,C.c_double,D,C.c_int,C.c_int,C.c_int,D,D,C.c_int]
fun.restype=None
def run(k, rates=CENT, seed=START, n=200000, stride=0, warm=20000, ext=0):
    p=np.empty(((n+stride-1)//stride if stride else 0,3))
    r=np.empty(5)
    fun(k,*rates,np.array(seed),warm,n,stride,p,r,ext)
    if np.isfinite(r[:3]).all():
        assert abs(r[:3].sum()-np.log(abs((1-rates[0])**2*(1-rates[1]))))<1e-8
    return r,p

def calc():
    versions=[K0,np.round(K0,2),np.round(K0,1)]
    points=[]
    for label,k in zip(['original','0.01','0.1'], versions):
        for ext in (0,1):
            for i,s in enumerate(STARTS):
                r,p=run(k,seed=s,n=(250_000 if ext==0 and i==0 else 1_000_000),stride=1 if ext==0 and i==0 else 0,ext=ext)
                if p.size: points.append(p)
                print(label,ext,i,*r[:4],flush=True)

    # Common translation and rigid rotation, estimated once from original points.
    mu=points[0].mean(0)
    _,basis=np.linalg.eigh(np.cov(points[0].T)); basis=basis[:,::-1]
    projs=np.array([(p-mu)@basis for p in points])
    edges=[np.linspace(l-.000001,h+.000001,65) for l,h in zip(projs.min((0,1)),projs.max((0,1)))]
    for axes in [(0,1),(0,2),(1,2),(0,1,2)]:
        hs=[np.histogramdd(p[:,axes],bins=[edges[a] for a in axes])[0]/len(p) for p in projs]
        print('overlap',axes, [np.minimum(hs[0],h).sum() for h in hs],flush=True)
    # At every grid point, use two independent initial states (no continuation).
    X=np.linspace(2.012,2.028,17); Y=np.linspace(1.888,1.912,17)
    grid=np.array([[[run(versions[-1],(x,y),s,n=60000,stride=6,warm=10000)[0][:3]
                       for s in STARTS[[0,2]]] for x in X] for y in Y])
    np.savez(ROOT/'case987-results.npz',projs=projs,X=X,Y=Y,grid=grid,basis=basis,mu=mu)
    print('grid both',sum(np.all(grid[:,:, :,1]>.002,axis=2).ravel()),'out of',grid.shape[0]*grid.shape[1],flush=True)
    for wx,wy in [(2.019,1.899),(2.021,1.899),(2.019,1.901),(2.021,1.901),
                  (2.018,1.897),(2.022,1.897),(2.018,1.903),(2.022,1.903),
                  (2.02,1.905),(2.025,1.9)]:
        r,p=run(versions[-1],(wx,wy),START,n=500000,stride=1,ext=1)
        if np.isfinite(r[:3]).all():
            ed=[np.linspace(l-.000001,h+.000001,47) for l,h in zip(projs[-1].min(0),projs[-1].max(0))]
            hc=np.histogramdd(projs[-1],bins=ed)[0]/len(projs[-1])
            ht=np.histogramdd((p-mu)@basis,bins=ed)[0]/len(p)
            print('neighbor',wx,wy,*r[:3],np.minimum(hc,ht).sum(),flush=True)
        else:
            print('neighbor',wx,wy,*r,flush=True)

def plot():
    data=np.load(ROOT/'case987-results.npz')
    projs,X,Y,grid=(data[key] for key in ('projs','X','Y','grid'))
    plt.rcParams.update({'font.size':13,'axes.titlesize':15,'font.family':'DejaVu Sans'})
    fig,ax=plt.subplots(2,3,figsize=(11,6.6),layout='constrained')
    names=['Original Case 987','log K до 0.01','log K до 0.1']
    allxy=projs.reshape(-1,3)
    for row,b in enumerate((1,2)):
        ext=[(allxy[:,d].min(),allxy[:,d].max()) for d in (0,b)]
        for col,p in enumerate(projs):
            h,e,f=np.histogram2d(p[:,0],p[:,b],bins=260,range=ext)
            img=np.ma.masked_where(h.T==0,np.log1p(h.T))
            a=ax[row,col]
            a.imshow(img,extent=[*ext[0],*ext[1]],origin='lower',cmap='viridis_r',vmin=0,vmax=4.5,interpolation='nearest',aspect='equal')
            a.set(xlabel='PC1');
            if col==0: a.set_ylabel(f'PC{b+1}')
            if row==0: a.set_title(names[col])
    fig.suptitle('Case 987: rounding the log kernel')
    fig.savefig(ROOT/'case987-form.png',dpi=180)
    plt.close(fig)
    fig,ax=plt.subplots(figsize=(7.1,5.1),layout='constrained')
    ok=np.isfinite(grid[:,:,:,1]).all(2)
    mask=np.where(ok,(grid[:,:,:,1]>.002).sum(2),-1)
    cm=ListedColormap(['#d0d0d0','#f4e3b2','#8ac4bc','#11666b'])
    norm=BoundaryNorm([-1.5,-.5,.5,1.5,2.5],len(cm.colors))
    im=ax.pcolormesh(X,Y,mask,shading='nearest',cmap=cm,norm=norm)
    ax.scatter([2.02],[1.9],marker='+',s=110,c='white',linewidth=2, label='Case 987')
    ax.ticklabel_format(useOffset=False)
    ax.set(xlabel='Row relaxation',ylabel='Column relaxation',title='Neighborhood of the rounded Case 987')
    ax.legend(loc='lower left')
    cb=fig.colorbar(im,ax=ax,ticks=[-1,0,1,2]); cb.ax.set_yticklabels(['cutoff','0','1','2'])
    cb.set_label('Starts with λ₂ > 0.002 (of two)')
    fig.savefig(ROOT/'case987-grid.png',dpi=180)
if __name__=='__main__':
    import sys
    if '--plot-only' not in sys.argv: calc()
    plot()
