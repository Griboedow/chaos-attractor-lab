"""Smooth three-component link in the Cartesian harmonic Case 2479.

Verify the section, the homotopy to the original integer polygons, the
pairwise link magnitudes and a nonconstant Fox 7-coloring of each knot.
"""
from bisect import bisect_left
from fractions import Fraction as Q
from math import factorial
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory

from flow_eight import ROOT, contained, dyadic, intervals, read, require


DIR = ROOT/"results/shape_search_20261121/flows"


def transformed(points, matrix):
    a,b,c = matrix
    require(a[2]*cross(b,c)+b[2]*cross(c,a)+c[2]*cross(a,b)!=0, "camera")
    return [tuple(sum(x*y for x,y in zip(row,p)) for row in zip(*matrix))
            for p in points]


def sub(a,b):
    return tuple(x-y for x,y in zip(a,b))


def cross(u,v):
    return u[0]*v[1]-u[1]*v[0]


def diagram(polygons, matrix):
    segments = []
    for c,vertices in enumerate(polygons):
        p = transformed(vertices,matrix)
        n = len(p)
        for i,a in enumerate(p):
            u = sub(p[(i+1)%n],a)
            require(cross(u,sub(a,p[i-1]))!=0,"degenerate polygon corner")
            segments.append((c,i,a,u))
    crossings, events = [],set()
    for k,(c,i,a,u) in enumerate(segments):
        for d,j,b,v in segments[:k]:
            if c==d and (i-j)%n in (1,n-1):
                continue
            det = cross(u,v)
            w = sub(b,a)
            if det==0:
                require(cross(w,u)!=0,"collinear projection")
                continue
            sign = 1 if det>0 else -1
            r,t,scale = sign*cross(w,v),sign*cross(w,u),abs(det)
            if r<0 or t<0 or max(r,t)>scale:
                continue
            require(0<min(r,t)<=max(r,t)<scale,"vertex on crossing")
            z = (a[2]-b[2])*scale+u[2]*r-v[2]*t
            require(z!=0,"spatial intersection")
            x,y = i+Q(r,scale),j+Q(t,scale)
            require((c,x) not in events and (d,y) not in events,"multiple crossing")
            events.update(((c,x),(d,y)))
            if z>0:
                crossings.append((c,d,x,y,sign))
            else:
                crossings.append((d,c,y,x,-sign))
    return crossings


def fox(points, matrix):
    diagram_data = diagram([points],matrix)
    under = sorted(y for _,_,_,y,_ in diagram_data)
    n = len(under)
    mat = []
    for _,_,over,below,_ in diagram_data:
        row = [0]*n
        k = bisect_left(under,below)
        row[k-1] += 1
        row[k] += 1
        row[bisect_left(under,over)-1] -= 2
        mat.append(row)
    rank = 0
    for j in range(n):
        pivot = next((i for i in range(rank,n) if mat[i][j]%7),None)
        if pivot is None:
            continue
        mat[rank],mat[pivot] = mat[pivot],mat[rank]
        inv = pow(mat[rank][j],-1,7)
        for i in range(rank+1,n):
            mul = inv*mat[i][j]
            mat[i] = [(x-mul*y)%7 for x,y in zip(mat[i],mat[rank])]
        rank += 1
    require(n-rank>1,"nonconstant 7-coloring")
    print("Single-component diagram,",n,"crossings, Fox coloring dimension",n-rank)


def linking(points, matrix):
    signs = {(0,1):0,(1,2):0,(0,2):0}
    for c,d,_,_,s in diagram(points,matrix):
        if c!=d:
            signs[tuple(sorted((c,d)))] += s
    require(all(abs(s)==60 for s in signs.values()),"link sums")
    print("Every absolute pairwise linking number is 30.")


def solve(data, source):
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"flow_triplet"
        src = Path(__file__).with_suffix(".cpp")
        subprocess.run(["g++","-std=gnu++20","-O3","-frounding-math","-ffp-contract=off",
                        "-fno-fast-math",str(src),"-o",str(binary)],check=True)
        result = subprocess.run([str(binary)],input=data,text=True,
                                stdout=subprocess.PIPE,check=True)
    inputs, duration, pieces, status = result.stdout.splitlines()
    require(status=="complete","driver completion")
    values = list(map(dyadic,inputs.split()[1:]))
    params = source["parameters"]
    require(params == [params[0]]*3 and
            values[:12]==list(map(Q,params[0]+source["initial"])),"Cartesian parameters")
    main,lo,hi = values[12:]
    def atan(u):
        a = sum((-1)**k*u**(2*k+1)/(2*k+1) for k in range(40))
        return a,a+u**81/81
    a,b = atan(Q(1,5))
    u,v = atan(Q(1,239))
    require(contained((16*a-4*v-main,16*b-4*u-main),lo,hi),"pi")
    require(Q(1,factorial(21))<Q(2e-20),"Taylor remainder")
    period, = intervals(duration.split()[1:])
    require(contained(period,"94.6085704","94.6085708"),"period")
    print("Three attracting cycles, least period in (94.6085704, 94.6085708).")
    print("Homotopy",pieces)


def main():
    source, = [r for r in read(DIR/"manifest.json")["stable_cycles"] if r["case"]==2479]
    knot = read(DIR/"knot-witnesses/case-2479.json")
    link = read(DIR/"link-witnesses/case-2479.json")
    polygons = link["integer_polygons"]
    p = polygons[0]
    require(len(p)==len(knot["integer_vertices"])==640 and len(polygons)==3,"vertices")
    for j in range(3):
        require(polygons[j]==[row[j:]+row[:j] for row in p],"cyclic permutation")
    require(knot["quantization_per_rms"]==10**9 and
            min(knot["rms"],link["common_rms"])>0,"positive scales")
    inputs = []
    for a,b in zip(p,knot["integer_vertices"]):
        require(all(type(x) is int and abs(x)<2**53 for x in a+b),"exact vertices")
        inputs.extend(map(str,a+b))
    inputs.extend(x.hex() for x in (link["common_rms"],knot["rms"],*knot["center"]))
    solve(" ".join(inputs)+"\n",source)
    linking(polygons,link["views"][0]["camera"])
    fox(knot["integer_vertices"],knot["views"][0]["integer_matrix"])


if __name__=="__main__":
    main()
