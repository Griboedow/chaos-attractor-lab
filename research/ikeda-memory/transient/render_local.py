"""Log-distance trace for the probes near the six-cycle bifurcation."""
import csv
from collections import defaultdict
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from PIL import Image
import sys
groups=defaultdict(list)
with open(sys.argv[1]) as f:
    for row in csv.DictReader(f):
        groups[row['r'],row['x_offset']].append((int(row['return_number']),float(row['distance'])))
bg='#0b1020';fg='#edf4ff';muted='#a3b6d2';teal='#4ee4cf';orange='#ffb567';purple='#c8adff'
fig,axs=plt.subplots(1,2,figsize=(10.8,5.1),facecolor=bg)
fig.subplots_adjust(left=.095,right=.96,bottom=.18,top=.72,wspace=.16)
fig.text(.093,.903,'HOW THE SIX-CYCLE LOSES ITS GRIP',color=fg,fontsize=21,weight='bold')
fig.text(.095,.838,'Distance to the same phase, sampled every six iterations',color=muted,fontsize=11)
for ax in axs:
    ax.set_facecolor('#11192a');ax.set_xscale('log');ax.set_yscale('log')
    ax.set_xlim(1,450_000);ax.set_ylim(5e-9,1.)
    ax.grid(which='major',alpha=.38,color='#314058')
    ax.axhline(.5,ls=':',lw=.8,color=orange,alpha=.7)
    ax.set_xlabel('Six-step returns',color=muted)
    ax.tick_params(colors=muted)
    for sp in ax.spines.values():sp.set_color('#314058')
axs[0].set_ylabel('Distance to the cycle phase',color=muted)
axs[1].set_yticklabels([])
spec=[(0,teal,'+0.03215 in x'),(0,orange,'+0.03929 in x'),(1,teal,'+0.00453 at r = 0.11772'),(1,orange,'+0.00553 at r = 0.11772'),(1,purple,'+0.00100 at r = 0.11774')]
for (i,col,lab),(key,vals) in zip(spec,groups.items()):
    x,y=zip(*vals)
    axs[i].plot(x,y,lw=1.35,color=col,label=lab)
    axs[i].scatter(x[-1],y[-1],s=22,color=col,zorder=3)
for ax,label in zip(axs,['Below the crossing  /  r = 0.11740','Very close to the crossing']):
    ax.set_title(label,color=fg,fontsize=11,pad=10)
    legend=ax.legend(facecolor=bg,edgecolor='#314058',labelcolor=fg,loc='lower left',fontsize=8)
fig.text(.095,.045,'Runs stop at return, departure, or the time cap. Trials along one line, not a basin map.',color=muted,fontsize=9)
fig.savefig('/tmp/ikeda-local.png',dpi=130,facecolor=bg)
Image.open('/tmp/ikeda-local.png').convert('RGB').save(sys.argv[2],quality=88)
