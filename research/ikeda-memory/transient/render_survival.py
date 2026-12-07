"""Render the survival and paired-time plots from the published CSV."""
import csv
from collections import defaultdict
from pathlib import Path
import sys

import matplotlib
matplotlib.use("Agg")
import matplotlib.pyplot as plt
import numpy as np

groups = defaultdict(list)
with open(sys.argv[1], newline="") as src:
    for row in csv.DictReader(src):
        groups[row["ensemble"], int(row["bits"])].append(
            (int(row["capture"]), int(row["cap"])))
plt.rcParams.update({"font.family":"DejaVu Sans", "font.size":11,
                     "svg.fonttype":"none", "svg.hashsalt":"ikeda-survival",
                     "axes.spines.top":False, "axes.spines.right":False})
fig, (ax, pair) = plt.subplots(1, 2, figsize=(10.8, 4.5),
                              gridspec_kw={"width_ratios":[1.25, 1]},
                              layout="constrained")
styles = {("near", 53):("#1d4ed8","-","Near · 53-bit"),
          ("near-distributed", 53):("#0891b2","-.","Near · 53-bit, reordered"),
          ("wide", 53):("#6d28d9","-","Wide · 53-bit"),
          ("near", 64):("#1d4ed8","--","Near · 64-bit"),
          ("wide", 64):("#6d28d9","--","Wide · 64-bit")}
for key, (color, ls, label) in styles.items():
    group=groups[key]
    # All published runs were captured. For a repeat with censored runs, stop
    # at the common cap; don't plot them as captures at that cap.
    caps = {cap for _, cap in group}
    assert len(caps) == 1
    cap = caps.pop()
    times = np.sort([t for t, _ in group if t])
    y = (len(group)-np.arange(len(times)+1))/len(group)
    x = np.r_[0, times]/1e6
    ax.step(np.r_[x,cap/1e6], np.r_[y,y[-1]], where="post", label=label,
            color=color, linestyle=ls, linewidth=1.6)
ax.axvline(1, color="#64748b", lw=1, alpha=.5)
ax.set(xlim=(0,4), ylim=(0,1.015), xlabel="Million iterations",
       ylabel="Fraction still outside the six-cycle")
ax.set_title("A   Waiting times across starts", loc="left", fontweight="bold")
ax.legend(loc="upper right", fontsize=8.5, frameon=False)
a,b = [[t/1e6 if t else np.nan for t,_ in groups[key]]
       for key in (("near",53),("near-distributed",53))]
pair.plot([0,4],[0,4], ls=":", lw=1.2, color="#64748b")
pair.scatter(a,b,s=18,color="#1d4ed8",alpha=.6,edgecolors="none")
if (a[103]>3.5 and .25<b[103]<.45):
    pair.scatter(a[103],b[103],s=35,color="#b45309",zorder=4)
    pair.annotate("Same start: 3.69m vs 0.36m", (a[103],b[103]),
                  xytext=(3.91,.68), ha="right", fontsize=8.5, color="#92400e",
                  arrowprops={"arrowstyle":"-","color":"#b45309"})
pair.set(xlim=(0,4),ylim=(0,4),xlabel="Ordinary expression · million iterations",
         ylabel="Reordered expression · million iterations")
pair.set_title("B   Same start, different rounding", loc="left", fontweight="bold")
for panel in (ax,pair):
    panel.grid(alpha=.2)
    panel.set_axisbelow(True)
output = Path(sys.argv[2])
fig.savefig(output, dpi=145)
