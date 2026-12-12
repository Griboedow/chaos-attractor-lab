"""Recompute the coexistence proof for Case 180844. Requires g++ on x86-64.

Compile in a temporary directory, read the archived binary64 parameters and
starts, then check every C++ endpoint as an exact dyadic. No cached trajectory
or claim from the numerical return mesh is used as a flow enclosure.
"""
import argparse
from fractions import Fraction as Q
import json
from math import factorial
from pathlib import Path
import subprocess
from tempfile import TemporaryDirectory


SOURCE = Path(__file__).with_suffix(".cpp")
ROOT = SOURCE.parents[2]
RESULTS = ROOT / "results/shape_search_20261121"
FRONTIER = RESULTS / "frontiers/flows"
EXTENSION = RESULTS / "extension/flows"
CENTER = (Q(.99590502216817), Q(.86498061934567))
RADIUS = Q(1e-9)
ROOF = Q("6.656")


def read(path, **kw):
    return json.loads(path.read_text(encoding="utf-8"), **kw)


def require(ok, label):
    if not ok:
        raise ArithmeticError(label)


def dyadic(s):
    # Avoid a binary64 conversion for the long transient's binary128 data.
    mantissa, exponent = s.lower().split("p")
    first, _, tail = mantissa.partition(".")
    return int(first+tail,16) * Q(2)**(int(exponent)-4*len(tail))


def intervals(words):
    values = list(map(dyadic, words))
    pairs = list(zip(values[::2], values[1::2]))
    require(2*len(pairs) == len(values) and all(a <= b for a,b in pairs),
            "interval endpoints")
    return pairs


def contained(pair, lo, hi):
    return Q(lo) < pair[0] <= pair[1] < Q(hi)


def size(pair):
    return max(abs(pair[0]), abs(pair[1]))


def verify_constants(rows, par, graph):
    require(intervals(rows["params"][0]) == [(Q(x),Q(x)) for x in par],"parameters")
    if graph is not None:
        expected = [(Q(x),Q(x)) for x in [*graph,.99]]
        require(intervals(rows["graph"][0]) == expected,"polynomial")
    c, s, main, tail = intervals(rows["trig"][0])
    # Machin's identity. Each truncation is below arctan by the alternating test.
    def atan(u):
        a = sum((-1)**k*u**(2*k+1)/(2*k+1) for k in range(40))
        return a, a+u**81/81
    a,b = atan(Q(1,5))
    u,v = atan(Q(1,239))
    require(main[0] == main[1] and
            contained((16*a-4*v-main[0], 16*b-4*u-main[0]), *tail), "pi")
    phase = Q(par[-1])
    for offset, target in enumerate((c,s)):
        poly = sum((-1)**j*phase**(2*j+offset)/factorial(2*j+offset)
                   for j in range(30))
        rem = abs(phase)**(60+offset)/factorial(60+offset)
        require(contained((poly-rem, poly+rem), *target), "phase")
    require(Q(1, factorial(37)) < Q(1e-42), "long trigonometric tail")
    require(Q(.55)**163/163 < Q(1e-43), "long initial angle tail")
    require(Q(1, factorial(21)) < Q(2e-20), "trigonometric tail")
    require(Q(.55)**83/83 < Q(1e-20), "initial angle tail")


def verify_cycle(row):
    t, l, a, b, z, c, d = intervals(row)
    require(contained(t,"53.3720385","53.3720387"), "period")
    require(size(l) < Q(".51") and size(z) < Q(".29"), "strict cycle return")
    require(max(size(a)+size(b),size(c)+size(d)) < Q(".49"), "contraction")
    print("Seven cycles. Period in (53.3720385, 53.3720387), derivative norm < 0.49.")


def verify_seeds(rows, seeds):
    remaining = dict(seeds)
    for row in rows:
        number = int(row[0])
        require(list(map(dyadic,row[1:4])) == list(map(Q,remaining.pop(number))), number)
        t, l, z, d = intervals(row[4:])
        if number >= 10:
            require(contained(t,0,54) and
                    all(contained(a,b-RADIUS,b+RADIUS) for a,b in zip((l,z),CENTER)),
                    ("cycle node",number-10))
        else:
            require(contained(t,0,{0:19,4:13}[number]) and
                    contained(z,".98071",".99943") and size(d) < Q("1.5e-7"),
                    ("irregular start",number))
            print("Irregular start",number,"enters near t =",round(float(t[0]),6),
                  "and z =",round(float(z[0]),7))
    require(not remaining, "missing entry")
    print("All seven rotated-node representatives reach cycle boxes before t = 54.")


def verify_trap(rows):
    domains = {(980450,30):(5028,".980690","1.0005","1e-5"),
               (980690,10):(4968,".980710",".99943","1e-6")}
    for row in rows:
        lo, width, n = map(int,row[:3])
        count, z1,z2,dmax = domains.pop((lo,width))
        t,z,d,cohomology = intervals(row[3:])
        require(n == count and contained(t,"6.556","6.711") and
                contained(z,z1,z2) and size(d) < Q(dmax) and cohomology[1] < ROOF,
                ("domain",lo,width))
        print(n,"whole cells. Strict z bounds",z1,z2,"|d| <",dmax,
              "corrected flight time < 6.656.")
    require(not domains,"missing domain")


def verify_graph(rows, archived):
    # The binary64 and displayed decimal coordinates both fit the enlarged faces.
    rects = archived["rectangles"]
    require(len(rects)==23 and all(Q(".98045") < a < b < Q(".99945") for a,b in rects)
            and all(a[1] < b[0] for a,b in zip(rects,rects[1:])), "disjoint strips")
    images = {}
    for row in rows:
        x = dyadic(row[0])
        z,d = intervals(row[1:5])
        require(x not in images and size(d)<Q("3e-5"),"face")
        images[x] = z
    require(len(images) == 46, "whole faces")
    require(all(abs(Q(float(x))-x) < Q(1e-14) for ab in rects for x in ab), "rounding")
    A = [[0]*23 for _ in rects]
    margins = []
    for i,j,_,direction in archived["edges"]:
        require(direction in (-1,1) and not A[i][j], "orientation")
        left,right = rects[i][::direction]
        u,v = rects[j]
        lower = images[Q(float(left))][1]
        upper = images[Q(float(right))][0]
        margins.append(min(u-lower, upper-v))
        A[i][j] = 1
    require(len(margins)==161 and min(margins)>Q("8e-5"), "covering")
    print("46 faces, 161 edges, all margins > 0.00008.")
    indices = [1,2,3,4,5,10,11,12,13,14,15,16,17,18,19,20]
    for source in indices:
        reachable = {source}
        for _ in indices:
            reachable |= {j for i in reachable for j in indices if A[i][j]}
        require(reachable == set(indices), "strong connectivity")
    def apply(v):
        return [sum(A[i][j]*x for j,x in zip(indices,v)) for i in indices]
    v = [1]*len(indices)
    for _ in range(32):
        v = [x+y for x,y in zip(v,apply(v))]
    require(all(1000*y>6301*x for x,y in zip(v,apply(v))), "growth")
    # Compare exp(0.03950 * 7 * ROOF) with 6.301 by an exact upper sum.
    x = Q(".03950")*7*ROOF
    upper = sum(x**k/factorial(k) for k in range(20))
    upper += (x**20/factorial(20))/(1-x/21)
    require(upper<Q("6.301"),"entropy threshold")
    print("Time-one topological entropy > 0.03950.")


def verify_regular(rows, par, runs):
    verify_constants(rows,par,None)
    x,y,z,*bounds = rows["regular"][0]
    t,l,u = intervals(bounds)
    require([dyadic(x),dyadic(y),dyadic(z)] == list(map(Q,runs["initial"])), "regular seed")
    require(contained(t,900,930), "regular entry time")
    require(all(contained(a,b-RADIUS,b+RADIUS) for a,b in zip((l,u),CENTER)),
            "regular capture")
    print("Start 1 reaches cycle box 6 near t =",round(float(t[0]),6))


def run(data, regular=False):
    with TemporaryDirectory() as tmp:
        binary = Path(tmp)/"flow_eight"
        source = SOURCE.with_name("flow_eight_regular.cpp") if regular else SOURCE
        flags = ["-std=gnu++20","-O3","-frounding-math","-ffp-contract=off","-fno-fast-math"]
        links = ["-lquadmath"] if regular else []
        subprocess.run(["g++",*flags,str(source),*links,"-o",str(binary)],check=True)
        output = subprocess.run([str(binary)],text=True,input=data,
                                stdout=subprocess.PIPE,check=True).stdout
    rows = {}
    for line in output.splitlines():
        key,*values = line.split()
        rows.setdefault(key,[]).append(values)
    require(rows["complete"] == [[]], "incomplete run")
    return rows


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--regular",action="store_true",
                        help="run just the separate long-transient proof for start 1")
    args = parser.parse_args()
    report = read(FRONTIER/"interval-returns.json")["records"]["arb-center"]
    graph = read(FRONTIER/"coverings.json",parse_float=Q)
    manifest = {c["identifier"]:c for c in read(EXTENSION/"manifest.json")["cases"]}
    runs = read(EXTENSION/"chaotic-replays.json")
    par = report["parameter_binary64"]
    require(par == runs["parameters"] == manifest["stable"]["parameters"]
            == manifest["coexisting_chaotic_cloud"]["parameters"],"coefficient identity")
    if args.regular:
        one, = [c for c in runs["long_runs"] if c["start_index"]==1]
        print("Recomputing the long transient in binary128.",flush=True)
        proof = run(" ".join(x.hex() for x in one["initial"])+"\n",regular=True)
        verify_regular(proof,par,one)
        return
    seeds = {c["start_index"]:c["initial"] for c in runs["long_runs"]
             if c["start_index"] in (0,4)}
    require(seeds[0] == manifest["coexisting_chaotic_cloud"]["initial"],"irregular seed")
    seeds.update({10+i:x for i,x in enumerate(manifest["stable"]["nodes"])})
    require(len(seeds)==9, "entry count")
    inputs = [" ".join([str(i),*(x.hex() for x in xyz)]) for i,xyz in seeds.items()]
    inputs += [float(x).hex() for ab in graph["rectangles"] for x in ab]
    print("Recomputing the cycle, entries, whole domains and sevenfold faces.",flush=True)
    rows = run("\n".join(inputs)+"\n")
    verify_constants(rows,par,report["graph_binary64"])
    expected = [(x,x) for x in CENTER]+[(-RADIUS,RADIUS)]*2
    require(intervals(rows["box"][0]) == expected, "cycle chart")
    verify_cycle(rows["cycle"][0])
    verify_seeds(rows["seed"],seeds)
    verify_trap(rows["full"])
    verify_graph(rows["face"],graph)


if __name__ == "__main__":
    main()
