"""Convert the verbose grid CSV to one grid row per line (1=6, 2=18, 0=unresolved)."""
import csv
import sys

reader=csv.DictReader(sys.stdin)
grids={}
codes={0:"0",6:"1",18:"2"}
for r in reader:
    bits,i,j,p=map(int,(r["bits"],r["i"],r["j"],r["period"]))
    grid=grids.setdefault(bits,{})
    row=grid.setdefault(j,{})
    row[i]=codes[p]
assert grids.keys()=={53,64}, "Reference compact format requires two distinct precisions."
m=len(grids[53])
assert all(set(g)==set(range(m)) and all(set(row)==set(range(m)) for row in g.values())
           for g in grids.values())
writer=csv.writer(sys.stdout,lineterminator="\n")
writer.writerow(("j","bits53","bits64"))
for j in range(m):
    writer.writerow([j,*("".join(grids[b][j][i] for i in range(m)) for b in (53,64))])
