"""Render point samples of the intensity-memory Ikeda map. No lines between iterates."""
import argparse, math
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap
import numpy as np
from PIL import Image

CASES = {
    'Scroll': (.87, .45, 1.2, 16.),
    'Loop and fan': (.77, .67, 2.8, 27.),
    'Braided ring': (.96, .68, 2.7, 27.),
}
BG = '#101726'
FG, MUTED = '#f1f5ff', '#adc5df'
CMAP = LinearSegmentedColormap.from_list('arc', ['#7697ff', '#3ce5d5', '#f7d88e', '#fb799b'])

def sample(b,r,theta,c,n=220000):
    x=y=u=0.
    out=np.empty((n,3))
    for k in range(n+20000):
        u=r*u+(1-r)*(x*x+y*y)
        phi=theta-c/(1+u)
        co,si=math.cos(phi),math.sin(phi)
        x,y=1+b*(x*co-y*si),b*(x*si+y*co)
        if k>=20000:
            out[k-20000]=x,y,u
    return out

def view(z, *, alternative=False):
    cen=z-z.mean(axis=0)
    v=np.linalg.svd(cen,full_matrices=False)[2]
    d=cen@v.T
    # Finite-data PCA centers/rotates but does not rescale coordinates.
    theta,phi=map(math.radians,(-122 if not alternative else -43,27 if not alternative else 19))
    h=np.array([-math.sin(theta),math.cos(theta),0])
    k=np.array([-math.cos(theta)*math.sin(phi),-math.sin(theta)*math.sin(phi),math.cos(phi)])
    pt=d@np.stack((h,k)).T
    return pt

def panel(ax,z,alt=False,alpha=.12,size=.44):
    a=view(z,alternative=alt)
    m=ax.scatter(a[:,0],a[:,1],c=z[:,2],s=size,alpha=alpha,cmap=CMAP,linewidths=0,rasterized=True)
    lo,hi=a.min(axis=0),a.max(axis=0);p=(hi-lo)*.055
    ax.set_xlim(lo[0]-p[0],hi[0]+p[0]);ax.set_ylim(lo[1]-p[1],hi[1]+p[1])
    ax.set_aspect('equal');ax.set_axis_off();return m

def save(fig,path):
    tmp=path.with_suffix('.png')
    fig.savefig(tmp,dpi=130,facecolor=BG)
    Image.open(tmp).convert('RGB').save(path,quality=88,method=6)
    tmp.unlink()
    plt.close(fig)

def main(dest):
    dest.mkdir(parents=True,exist_ok=True)
    states={name:sample(*params) for name,params in CASES.items()}
    f=plt.figure(figsize=(10.7,6.4),facecolor=BG)
    f.text(.048,.912,'THE MEMORY SCROLL',color=FG,fontsize=23,weight='bold')
    f.text(.050,.863,'Ikeda map with one intensity memory state',color=MUTED,fontsize=12)
    panel(f.add_axes([.055,.16,.68,.67],facecolor=BG),states['Scroll'],alpha=.17,size=.48)
    ax=f.add_axes([.752,.28,.21,.42],facecolor=BG)
    panel(ax,states['Scroll'],True,alpha=.10,size=.35)
    f.text(.765,.730,'SECOND VIEW',color=MUTED,fontsize=9,weight='bold')
    f.text(.050,.085,'220,000 consecutive iterates   /   b = 0.87, r = 0.45, θ = 1.2, c = 16',color=FG,fontsize=9)
    f.text(.050,.046,'COLOR: STORED INTENSITY   •   POINTS, NOT INTERPOLATED CURVES',color=MUTED,fontsize=8)
    save(f,dest/'ikeda-memory-scroll.webp')
    f=plt.figure(figsize=(12,5.1),facecolor=BG)
    f.text(.036,.89,'THREE SHAPES FROM ONE MAP',color=FG,fontsize=20,weight='bold')
    for i,(name,z) in enumerate(states.items()):
        x=.026+i*.325
        ax=f.add_axes([x,.20,.31,.60],facecolor=BG)
        panel(ax,z,alpha=.11,size=.38)
        f.text(x+.016,.163,name,color=FG,weight='bold',fontsize=12)
        f.text(x+.016,.113,'b, r, θ, c = '+', '.join('%g'%a for a in CASES[name]),color=MUTED,fontsize=8)
    save(f,dest/'ikeda-memory-triptych.webp')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--output',type=Path,default=Path('.'));main(p.parse_args().output)
