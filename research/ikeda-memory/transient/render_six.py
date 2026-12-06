"""Render one origin run: the same orthographic camera for both samples."""
import argparse
from pathlib import Path
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.colors import LinearSegmentedColormap, Normalize
from matplotlib.ticker import MultipleLocator
import numpy as np
from PIL import Image

def main(inp,out):
    cloud=np.loadtxt(inp,delimiter=',',skiprows=1)
    early,late=cloud[:-6,1:],cloud[-6:,1:]
    bg='#0b1020';fg='#eef2fd';muted='#a3b6d2';accent='#f9b85d'
    a=np.deg2rad(28.)
    basis=np.array([[1.,0.,0.],[0.,np.cos(a),np.sin(a)]])
    before,after=early@basis.T,late@basis.T
    both=np.vstack((before,after))
    lo,hi=both.min(axis=0),both.max(axis=0)
    pad=(hi-lo)*.085
    f=plt.figure(figsize=(11.2,5.75),facecolor=bg)
    f.text(.055,.907,'THE CLOUD THAT BECAME SIX DOTS',color=fg,fontsize=23,weight='bold')
    f.text(.055,.853,'One Ikeda orbit  /  same parameters, same camera',color=muted,fontsize=12)
    cmap=LinearSegmentedColormap.from_list('arc',['#607bff','#39ded1','#ffd17a','#ff8271'])
    norm=Normalize(early[:,2].min(),early[:,2].max())
    for i,coords in enumerate([before,after]):
        x=.07+i*.465
        f.text(x,.756,['STEPS 20,001–120,000','FINAL SIX STEPS'][i],color=fg,fontsize=12,weight='bold')
        f.text(x,.712,['100,000 points','2,000,000 steps run in total'][i],color=muted,fontsize=9)
        ax=f.add_axes([x,.196,.39,.49],facecolor='#11192a')
        ax.set_xlim(lo[0]-pad[0],hi[0]+pad[0]);ax.set_ylim(lo[1]-pad[1],hi[1]+pad[1])
        ax.set_aspect('equal',adjustable='box')
        ax.xaxis.set_major_locator(MultipleLocator(2));ax.yaxis.set_major_locator(MultipleLocator(2))
        ax.grid(color='#314058',alpha=.38,lw=.6)
        ax.tick_params(colors=muted,length=0,labelsize=7)
        for sp in ax.spines.values(): sp.set_color('#314058')
        if i==0: ax.scatter(*coords.T,c=early[:,2],s=.82,alpha=.17,cmap=cmap,norm=norm,lw=0)
        else:
            ax.scatter(*coords.T,c=late[:,2],s=90,cmap=cmap,norm=norm,edgecolors=fg,linewidths=.85,zorder=3)
            for k,(px,py) in enumerate(coords):
                ax.annotate(str(k+1),(px,py),xytext=(7,-1 if k!=3 else -8),textcoords='offset points',color=fg,fontsize=8)
    f.text(.07,.105,'At about step 1,384,691 this run settles into the six-step loop.',color=accent,fontsize=11)
    f.text(.07,.066,'Color: stored intensity    /    Markers on the right numbered in orbit order',color=muted,fontsize=8)
    tmp=out.with_suffix('.png');f.savefig(tmp,dpi=130,facecolor=bg)
    Image.open(tmp).convert('RGB').save(out,quality=89,method=6);tmp.unlink()

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('points',type=Path);p.add_argument('output',type=Path); a=p.parse_args();main(a.points,a.output)
