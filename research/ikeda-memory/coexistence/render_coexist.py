"""Render the two cycle portraits and matched numerical outcome grids."""
import csv
import sys
import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.colors import ListedColormap, BoundaryNorm
from matplotlib.lines import Line2D
import numpy as np

def load(path):
    with open(path, newline="") as src:
        return list(csv.DictReader(src))

phases = load(sys.argv[1])
rows = load(sys.argv[2])
m = len(rows)
grid = {b:np.array([[int(v) for v in r[f"bits{b}"]] for r in rows]) for b in (53,64)}
assert all(g.shape == (m,m) for g in grid.values())
blue, amber, gray = "#1859a0", "#cf750e", "#cbd5e1"
plt.rcParams.update({"font.family":"DejaVu Sans","font.size":11,
                     "axes.spines.top":False,"axes.spines.right":False})
fig, axes = plt.subplots(1,3,figsize=(12,4),layout="constrained",
                        gridspec_kw={"width_ratios":[1.25,1,1]})
ax=axes[0]
for p,color,marker,size in ((18,amber,"o",24),(6,blue,"D",46)):
    data=np.array([[float(r[k]) for k in ("x","y")] for r in phases if int(r["period"])==p])
    ax.scatter(*data.T,c=color,marker=marker,s=size,linewidths=.55,edgecolors="white",zorder=4)
ax.set(xlabel="x",ylabel="y",aspect="equal")
ax.grid(alpha=.22)
ax.set_title("Two destinations",loc="left",fontweight="bold")
ax.legend(handles=[Line2D([],[],marker=marker,color=color,ls="",label=label)
                   for marker,color,label in (("D",blue,"6-cycle"),("o",amber,"18-cycle"))],
          loc="lower left",frameon=False,fontsize=9)
for ax,(b,g) in zip(axes[1:],grid.items()):
    ax.imshow(g,extent=(-1-1/(m-1),1+1/(m-1),-1-1/(m-1),1+1/(m-1)),origin="lower",interpolation="nearest",
              cmap=ListedColormap([gray,blue,amber]),norm=BoundaryNorm([-.5,.5,1.5,2.5],3))
    ax.set_title(f"Same starts · {b}-bit",loc="left",fontweight="bold")
    ax.set(xlabel="Initial x × 1,000",ylabel="Initial y × 1,000",
           xticks=[-1,0,1],yticks=[-1,0,1])
fig.savefig(sys.argv[3],dpi=150,pil_kwargs={"quality":83})
