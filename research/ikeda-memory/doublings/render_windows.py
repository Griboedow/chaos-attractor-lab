"""Plot locally seeded stable windows and the continued fold."""
import csv
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.ticker import FormatStrFormatter

def read(path):
    with open(path,newline="") as src:
        return list(csv.DictReader(src))

roots=read(sys.argv[1])
samples=read(sys.argv[2])
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,
                    "axes.spines.top":False,"axes.spines.right":False})
fig, axes=plt.subplots(2,2,figsize=(10.7,6.6),layout="constrained")
colors={18:"#a94a09",36:"#bc6010",72:"#a71c40",144:"#783e8d",288:"#174872"}
limits=[((.10069,.09534),(.145,.36),"A   The route from 18 to 288"),
        ((.09550,.095344),(.174,.228),"B   Zoom into the lower windows"),
        ((.095350,.09534585),(.1847,.1871),"C   The last measured doubling")]
for ax,(xs,ys,title) in zip(axes.flat,limits):
    for n,color in colors.items():
        points=[(float(p["r"]),float(p["x"])) for p in samples if int(p["period"])==n]
        ax.scatter(*zip(*points),s=4,linewidths=0,color=color,label=str(n),rasterized=True)
    for p in roots:
        if p["kind"]=="flip" and xs[1]<float(p["r"])<xs[0]:
            ax.axvline(float(p["r"]),color="#64748b",lw=.8,ls=":")
    ax.set(xlim=xs,ylim=ys,xlabel="Memory parameter r (decreasing →)",ylabel="Phase coordinate x")
    ax.xaxis.set_major_formatter(FormatStrFormatter("%.5f" if ax is axes[0,0] else "%.6f"))
    if ax is axes[0,1]:
        ax.set_xticks([.09550,.09546,.09542,.09538,.09535])
    if ax is axes[1,0]:
        ax.set_xticks([.095350,.095349,.095348,.095347,.095346])
    ax.set_title(title,loc="left",fontweight="bold")
    ax.grid(alpha=.18)
axes[0,0].legend(title="Period",frameon=False,ncol=5,fontsize=8,title_fontsize=8,loc="upper left")
ax=axes[1,1]
p=next(p for p in roots if p["kind"]=="fold")
for label,color,test,ls in (("Attracting",colors[18],lambda j:j>=0,"-"),
                            ("Unstable",colors[288],lambda j:j<=0,"--")):
    curve=[(float(q["r"]),float(q["x"])) for q in roots
           if q["kind"]=="fold_branch" and test(int(q["phase"]))]
    ax.plot(*zip(*curve),color=color,ls=ls,lw=2,label=label)
ax.scatter(float(p["r"]),float(p["x"]),s=30,c="#141825",zorder=4)
ax.set(xlabel="Memory parameter r",ylabel="Phase coordinate x")
ax.xaxis.set_major_formatter(FormatStrFormatter("%.7f"))
ax.set_title("D   The other endpoint: a fold",loc="left",fontweight="bold")
ax.legend(loc="center left",frameon=False,fontsize=9)
ax.grid(alpha=.2)
fig.savefig(sys.argv[3],dpi=150)
